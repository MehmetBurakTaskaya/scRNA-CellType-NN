"""Leakage and split tests.

The preprocessing has three fitted pieces: the 2,000 highly variable genes, the per-gene mean and the
per-gene standard deviation. Each test below checks that these come from the training cells only and
are applied unchanged to the cells being predicted, and that the real splits never put one donor (or,
inside donor 1, one run) on both sides.

    python -m pytest tests -q
"""

import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "scripts"))
import pipeline as P  # noqa: E402  (imports torch before pandas)

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import pytest  # noqa: E402
import anndata as ad  # noqa: E402

N_GENES = 400
N_HVG = 50


def synthetic(n_cells, seed, boost_gene=None):
    rng = np.random.default_rng(seed)
    base = rng.gamma(0.5, 2.0, size=N_GENES)
    counts = rng.poisson(base * rng.uniform(0.5, 2.0, size=(n_cells, 1))).astype(np.float32)
    counts[:, 0] += 1  # every cell has counts
    if boost_gene is not None:
        # make one gene highly variable in this set only: high in a tenth of the cells. A moderate boost
        # keeps its mean inside a populated bin of the seurat dispersion normalisation; a huge one would
        # put it alone in the top bin, where its normalised dispersion is fixed and it is never picked.
        k = n_cells // 10
        counts[:k, boost_gene] += rng.poisson(20, size=k)
    genes = ["g%03d" % i for i in range(N_GENES)]
    names = ["s%d_c%d" % (seed, i) for i in range(n_cells)]
    return ad.AnnData(X=counts, obs=pd.DataFrame(index=names), var=pd.DataFrame(index=genes))


@pytest.fixture
def train():
    return synthetic(300, seed=1)


def fitted(train_set):
    return P.Preprocessor(n_hvg=N_HVG).fit(train_set)


def test_fitted_parameters_do_not_depend_on_the_test_cells(train):
    pre = fitted(train)
    before = pre.state()
    pre.transform(synthetic(120, seed=2))
    pre.transform(synthetic(80, seed=3, boost_gene=7))
    assert pre.state() == before
    assert len(pre.genes) == N_HVG


def test_a_gene_variable_only_in_the_test_set_is_not_selected(train):
    test = synthetic(200, seed=4, boost_gene=7)
    pre = fitted(train)
    assert "g007" not in pre.genes
    # the check has teeth: had the test cells been used, the gene would have been picked
    leaky = fitted(ad.concat([train, test]))
    assert "g007" in leaky.genes


def test_test_cells_are_scaled_with_training_moments(train):
    pre = fitted(train)
    test = synthetic(150, seed=5)
    got = pre.transform(test)
    H = P.lognorm(test.X)[:, pre.gene_index].toarray()
    expected = np.clip((H - pre.mean) / pre.std, -P.CLIP, P.CLIP)
    np.testing.assert_allclose(got, expected, rtol=1e-5, atol=1e-6)
    own = (H - H.mean(axis=0)) / np.where(H.std(axis=0) == 0, 1, H.std(axis=0))
    assert not np.allclose(got, own, atol=1e-3)  # i.e. not re-standardised on itself


def test_training_columns_are_standardised(train):
    pre = fitted(train)
    Z = pre.transform(train)
    unclipped = np.all(np.abs(Z) < P.CLIP, axis=0)
    assert unclipped.sum() > N_HVG // 2
    np.testing.assert_allclose(Z[:, unclipped].mean(axis=0), 0, atol=1e-4)
    np.testing.assert_allclose(Z[:, unclipped].std(axis=0), 1, atol=1e-3)


def test_each_cell_is_transformed_on_its_own(train):
    pre = fitted(train)
    test = synthetic(40, seed=6)
    batch = pre.transform(test)
    for i in (0, 17, 39):
        alone = pre.transform(test[i:i + 1])
        np.testing.assert_allclose(alone[0], batch[i], rtol=1e-6, atol=1e-6)


def test_gene_order_must_match(train):
    pre = fitted(train)
    test = synthetic(10, seed=7)
    shuffled = test[:, test.var_names[::-1]].copy()
    with pytest.raises(ValueError):
        pre.transform(shuffled)


def test_metric_follows_the_benchmark_rule():
    # per class 12 cells (the threshold is 10): A and B trained, C not (removed); 4 cells rejected
    y_true = ["A"] * 12 + ["B"] * 12 + ["C"] * 4
    y_pred = (["A"] * 8 + ["B"] * 2 + [P.UNKNOWN] * 2
              + ["B"] * 8 + ["A"] * 2 + [P.UNKNOWN] * 2
              + ["A", "B", "A", "B"])
    r = P.evaluate(y_true, y_pred, train_classes=["A", "B"])
    # assigned: 10 true A (8 right, 2 called B), 10 true B (8 right, 2 called A)
    # A: precision 8/10, recall 8/10 -> F1 0.8; B the same. Rejected cells count in neither.
    assert r["n_removed_untrained_class"] == 4
    assert r["f1"] == pytest.approx({"A": 0.8, "B": 0.8})
    assert r["median_f1"] == pytest.approx(0.8)
    assert r["pct_unlabeled"] == pytest.approx(100 * 4 / 24)
    assert r["accuracy"] == pytest.approx(0.8)
    # a trained class with fewer than 10 test cells is left out of the median
    small = P.evaluate(["A"] * 12 + ["B"] * 9, ["A"] * 12 + ["B"] * 9, train_classes=["A", "B"])
    assert small["classes"] == ["A"]


def test_classes_below_the_threshold_are_not_trained():
    labels = ["x"] * 10 + ["y"] * 9 + ["z"] * 50
    assert P.trainable_classes(labels) == ["x", "z"]


needs_data = pytest.mark.skipif(not os.path.exists(P.PBMC_H5AD), reason="run scripts/02_build_anndata.py first")


@pytest.fixture(scope="module")
def pbmc():
    return P.load_pbmc()


@needs_data
def test_experiments_never_share_a_donor(pbmc):
    for tr_p in P.TRAIN_PROTOCOLS:
        for te_p in P.TEST_PROTOCOLS:
            tr, te = P.experiment(pbmc, tr_p, te_p)
            assert set(tr.obs["sample"]) == {"pbmc1"} and set(te.obs["sample"]) == {"pbmc2"}
            assert set(tr.obs["donor_sex"]) == {"male"} and set(te.obs["donor_sex"]) == {"female"}
            assert set(tr.obs["protocol"]) == {tr_p} and set(te.obs["protocol"]) == {te_p}
            assert not set(tr.obs_names) & set(te.obs_names)


@needs_data
def test_validation_folds_split_by_run(pbmc):
    seen = []
    for tr_run, va_run in P.VALIDATION_FOLDS:
        tr, va = P.validation_fold(pbmc, tr_run, va_run)
        assert set(tr.obs["run"]) == {tr_run} and set(va.obs["run"]) == {va_run}
        for part in (tr, va):
            assert set(part.obs["dataset"]) == {"10Xv2.pbmc1"}
        assert not set(tr.obs_names) & set(va.obs_names)
        seen.append(set(va.obs_names))
    full = P.cells(pbmc, "10Xv2", "pbmc1")
    assert seen[0] | seen[1] == set(full.obs_names)
