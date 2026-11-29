"""Shared pieces: data loading, the splits, the leakage-free preprocessing, the models and the metric.

Everything that turns training cells into parameters (the highly variable genes, the per-gene mean and
standard deviation) is computed by Preprocessor.fit on the training cells alone and only applied to the
cells being predicted. Per-cell normalisation and log1p depend on nothing but the cell itself.
"""

import os

THREADS = 8
for _v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(_v, str(THREADS))

import torch  # before pandas: on this machine torch's DLLs fail to load when pandas comes first
torch.set_num_threads(THREADS)

import time

import numpy as np
import pandas as pd
import scipy.sparse as sp
import anndata as ad
import scanpy as sc
from sklearn.calibration import CalibratedClassifierCV
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import f1_score
from sklearn.neighbors import KNeighborsClassifier, NearestCentroid
from sklearn.svm import LinearSVC

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PBMC_H5AD = os.path.join(ROOT, "data", "processed", "pbmcbench.h5ad")
REJECTION_H5AD = os.path.join(ROOT, "data", "processed", "zheng68k_rejection.h5ad")
RESULTS = os.path.join(ROOT, "results")

N_HVG = 2000
TARGET_SUM = 1e4
CLIP = 10.0
MIN_CELLS = 10            # a class needs this many cells to be trained on and to enter the median
UNKNOWN = "Unknown"
REJECT_THRESHOLD = 0.7    # from the benchmark's SVM_rejection

TRAIN_PROTOCOLS = ["10Xv2", "Drop-seq", "inDrop", "Seq-Well"]
TEST_PROTOCOLS = TRAIN_PROTOCOLS + ["Smart-Seq2", "CEL-Seq2"]
VALIDATION_FOLDS = [("A", "B"), ("B", "A")]   # (train run, validation run) inside 10Xv2 pbmc1

C_GRID = [0.01, 0.1, 1.0]
K_GRID = [5, 9, 15]
MLP_GRID = [{"hidden": [256], "dropout": 0.2}, {"hidden": [256], "dropout": 0.5},
            {"hidden": [512, 128], "dropout": 0.2}, {"hidden": [512, 128], "dropout": 0.5}]
MLP_FIXED = {"lr": 1e-3, "weight_decay": 1e-4, "batch_size": 128, "max_epochs": 50, "patience": 5}
MLP_SEEDS = [0, 1, 2]


# ----------------------------------------------------------------------------------------- data

def load_pbmc():
    return ad.read_h5ad(PBMC_H5AD)


def cells(adata, protocol, sample, run=None):
    """A copy of the cells of one PbmcBench sample, optionally one run of it."""
    mask = (adata.obs["protocol"] == protocol) & (adata.obs["sample"] == sample)
    if run is not None:
        mask &= adata.obs["run"] == run
    if not mask.any():
        raise ValueError("no cells for %s %s %s" % (protocol, sample, run))
    return adata[mask.values].copy()


def validation_fold(adata, train_run, val_run):
    """Inside 10Xv2 pbmc1: train on one run, validate on the other (K3)."""
    return cells(adata, "10Xv2", "pbmc1", train_run), cells(adata, "10Xv2", "pbmc1", val_run)


def experiment(adata, train_protocol, test_protocol):
    """Train on donor 1 (pbmc1) of one protocol, test on donor 2 (pbmc2) of another (K1)."""
    return cells(adata, train_protocol, "pbmc1"), cells(adata, test_protocol, "pbmc2")


def trainable_classes(labels):
    """Classes with at least MIN_CELLS training cells (K2); the others are left out of training."""
    s = pd.Series(labels).value_counts()
    return sorted(s[s >= MIN_CELLS].index)


# ---------------------------------------------------------------------------------- preprocessing

def lognorm(counts):
    """Per-cell: scale each cell to TARGET_SUM counts, then log1p. Depends on nothing but the cell."""
    X = sp.csr_matrix(counts, dtype=np.float32, copy=True)
    totals = np.asarray(X.sum(axis=1)).ravel()
    if np.any(totals <= 0):
        raise ValueError("a cell has no counts")
    X = sp.diags((TARGET_SUM / totals).astype(np.float32)) @ X
    X = X.tocsr()
    np.log1p(X.data, out=X.data)
    return X


class Preprocessor:
    """normalise -> log1p -> 2,000 HVG -> standardise, with HVG and moments fitted on training cells only."""

    def __init__(self, n_hvg=N_HVG):
        self.n_hvg = n_hvg

    def fit(self, adata):
        L = lognorm(adata.X)
        detected = np.asarray((L > 0).sum(axis=0)).ravel() > 0
        tmp = ad.AnnData(X=L[:, detected], var=pd.DataFrame(index=adata.var_names[detected]))
        sc.pp.highly_variable_genes(tmp, flavor="seurat", n_top_genes=self.n_hvg)
        chosen = set(tmp.var_names[tmp.var["highly_variable"].values])
        self.genes_all = list(adata.var_names)
        self.gene_index = np.array([i for i, g in enumerate(self.genes_all) if g in chosen])
        self.genes = [self.genes_all[i] for i in self.gene_index]
        H = L[:, self.gene_index].toarray()
        self.mean = H.mean(axis=0)
        sd = H.std(axis=0)
        sd[sd == 0] = 1.0
        self.std = sd
        return self

    def transform(self, adata):
        if list(adata.var_names) != self.genes_all:
            raise ValueError("gene order differs from the training cells")
        H = lognorm(adata.X)[:, self.gene_index].toarray()
        Z = (H - self.mean) / self.std
        np.clip(Z, -CLIP, CLIP, out=Z)
        return Z.astype(np.float32)

    def state(self):
        return {"genes": self.genes, "mean": self.mean.tolist(), "std": self.std.tolist()}

    @classmethod
    def load(cls, path):
        z = np.load(path, allow_pickle=True)
        pre = cls()
        pre.gene_index, pre.mean, pre.std = z["gene_index"], z["mean"], z["std"]
        pre.genes, pre.genes_all = list(z["genes"]), list(z["genes_all"])
        return pre


def benchmark_input(adata):
    """The benchmark's own input for its general-purpose classifiers: log1p of raw counts, all genes."""
    X = sp.csr_matrix(adata.X, dtype=np.float32, copy=True)
    np.log1p(X.data, out=X.data)
    return X


# ------------------------------------------------------------------------------------------ models

def make_baseline(name, param=None):
    if name == "logreg":
        return LogisticRegression(C=param, max_iter=2000)
    # dual=True: the coordinate-descent solver, as in the benchmark's scikit-learn 0.19. With "auto",
    # scikit-learn 1.5 picks the primal solver when cells outnumber genes, and on this dense, scaled
    # input that took minutes per fit for the same objective (D8).
    if name in ("svm", "svm_benchmark_input"):
        return LinearSVC(C=param, dual=True, max_iter=10000, random_state=0)
    if name == "svm_rejection":
        return CalibratedClassifierCV(LinearSVC(C=param, dual=True, max_iter=10000, random_state=0),
                                      method="sigmoid", cv=3)
    if name == "nearest_centroid":
        return NearestCentroid()
    if name == "knn":
        return KNeighborsClassifier(n_neighbors=param)
    raise ValueError(name)


def predict_with_rejection(model, X, threshold=REJECT_THRESHOLD):
    proba = model.predict_proba(X)
    pred = model.classes_[proba.argmax(axis=1)].astype(object)
    top = proba.max(axis=1)
    pred[top < threshold] = UNKNOWN
    return pred, top


class MLP(torch.nn.Module):
    def __init__(self, n_in, hidden, n_out, dropout):
        super().__init__()
        layers, d = [], n_in
        for h in hidden:
            layers += [torch.nn.Linear(d, h), torch.nn.ReLU(), torch.nn.Dropout(dropout)]
            d = h
        layers.append(torch.nn.Linear(d, n_out))
        self.net = torch.nn.Sequential(*layers)

    def forward(self, x):
        return self.net(x)


def train_mlp(X, y, classes, hidden, dropout, seed, epochs=None, X_val=None, y_val=None, log=None):
    """Adam on cross-entropy. With a validation set: early stopping on validation loss, best weights
    restored. Without one: exactly `epochs` epochs. Returns (model, best_epoch, history)."""
    torch.manual_seed(seed)
    gen = torch.Generator().manual_seed(seed)
    index = {c: i for i, c in enumerate(classes)}
    Xt = torch.from_numpy(X)
    yt = torch.tensor([index[c] for c in y], dtype=torch.long)
    model = MLP(X.shape[1], hidden, len(classes), dropout)
    opt = torch.optim.Adam(model.parameters(), lr=MLP_FIXED["lr"], weight_decay=MLP_FIXED["weight_decay"])
    loss_fn = torch.nn.CrossEntropyLoss()
    if X_val is not None:
        keep = np.isin(y_val, classes)
        Xv = torch.from_numpy(X_val[keep])
        yv = torch.tensor([index[c] for c in np.asarray(y_val)[keep]], dtype=torch.long)
    n_epochs = epochs if epochs is not None else MLP_FIXED["max_epochs"]
    best, best_epoch, best_state, wait, history = np.inf, 0, None, 0, []
    for epoch in range(1, n_epochs + 1):
        model.train()
        order = torch.randperm(len(yt), generator=gen)
        total = 0.0
        for start in range(0, len(order), MLP_FIXED["batch_size"]):
            b = order[start:start + MLP_FIXED["batch_size"]]
            opt.zero_grad()
            loss = loss_fn(model(Xt[b]), yt[b])
            loss.backward()
            opt.step()
            total += loss.item() * len(b)
        row = {"epoch": epoch, "train_loss": total / len(yt)}
        if X_val is not None:
            model.eval()
            with torch.no_grad():
                row["val_loss"] = loss_fn(model(Xv), yv).item()
            if row["val_loss"] < best:
                best, best_epoch, wait = row["val_loss"], epoch, 0
                best_state = {k: v.clone() for k, v in model.state_dict().items()}
            else:
                wait += 1
        history.append(row)
        if log is not None:
            log.write("%s\n" % row)
        if X_val is not None and wait >= MLP_FIXED["patience"]:
            break
    if X_val is not None:
        model.load_state_dict(best_state)
    else:
        best_epoch = n_epochs
    model.eval()
    return model, best_epoch, history


def mlp_predict(model, classes, X):
    with torch.no_grad():
        proba = torch.softmax(model(torch.from_numpy(X)), dim=1).numpy()
    return np.asarray(classes, dtype=object)[proba.argmax(axis=1)], proba.max(axis=1)


# ------------------------------------------------------------------------------------------ metric

def evaluate(y_true, y_pred, train_classes, classes=None):
    """Median F1 as in K7 and the benchmark's evaluate.R.

    Test cells whose true class was not trained on are removed. Cells predicted UNKNOWN are left out of
    both precision and recall and reported as % unlabeled. The median is over the trained classes with at
    least MIN_CELLS test cells, or over `classes` when given (the common classes of K10)."""
    y_true = np.asarray(y_true, dtype=object)
    y_pred = np.asarray(y_pred, dtype=object)
    trained = np.isin(y_true, list(train_classes))
    yt, yp = y_true[trained], y_pred[trained]
    counts = pd.Series(yt).value_counts()
    if classes is None:
        classes = sorted(c for c in train_classes if counts.get(c, 0) >= MIN_CELLS)
    assigned = yp != UNKNOWN
    f1 = f1_score(yt[assigned], yp[assigned], labels=list(classes), average=None, zero_division=0)
    return {
        "median_f1": float(np.median(f1)),
        "macro_f1": float(np.mean(f1)),
        "f1": {c: float(v) for c, v in zip(classes, f1)},
        "accuracy": float(np.mean(yt[assigned] == yp[assigned])) if assigned.any() else 0.0,
        "pct_unlabeled": float(100 * (1 - assigned.mean())),
        "n_evaluated": int(trained.sum()),
        "n_removed_untrained_class": int((~trained).sum()),
        "classes": list(classes),
    }


# ------------------------------------------------------------------------------------- freezing

# The code that turns the frozen settings into test numbers. Its hashes are written into
# results/frozen_config.json before any test cell is predicted, and checked again when it runs.
FROZEN_CODE = ["scripts/pipeline.py", "scripts/06_train_final.py", "scripts/07_evaluate.py"]


def sha256_file(path):
    import hashlib
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def code_hashes():
    return {p: sha256_file(os.path.join(ROOT, p)) for p in FROZEN_CODE}


def check_code_hashes(cfg):
    now = code_hashes()
    changed = [p for p, h in cfg["code_sha256"].items() if now.get(p) != h]
    if changed:
        raise SystemExit("code changed since the configuration was frozen: %s" % ", ".join(changed))


class Timer:
    def __enter__(self):
        self.t0 = time.perf_counter()
        return self

    def __exit__(self, *exc):
        self.seconds = time.perf_counter() - self.t0
