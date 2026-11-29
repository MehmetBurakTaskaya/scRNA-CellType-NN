"""Unseen cell populations (K13, D10), on the benchmark's own rejection subset of Zheng 68K.

    python scripts/11_rejection.py    -> results/rejection.json, results/predictions/rejection_*.csv

Three tasks as in Abdelaal et al.: all T cells, the CD4+ T cells, or only the CD4+/CD45RO+ memory T cells
are left out of training and shown at test. The known classes are split 80 / 20 (stratified, seed 0);
the 20 % measures how often a model wrongly rejects a cell type it was trained on. Every model calls a
cell Unknown when its highest class probability is below 0.7.
"""

import json
import math
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pipeline as P  # noqa: E402  (torch first)

import anndata as ad  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from sklearn.model_selection import train_test_split  # noqa: E402

CD4 = ["CD4+ T Helper2", "CD4+/CD25 T Reg", "CD4+/CD45RA+/CD25- Naive T", "CD4+/CD45RO+ Memory"]
CD8 = ["CD8+ Cytotoxic T", "CD8+/CD45RA+ Naive Cytotoxic"]
TASKS = {"T cells": (CD4 + CD8, 5310), "CD4+ T cells": (CD4, 1235), "CD4+/CD45RO+ memory": (["CD4+/CD45RO+ Memory"], 337)}
STEPS = 52  # D9


def mlp_epochs(n):
    return max(2, int(round(STEPS / math.ceil(n / P.MLP_FIXED["batch_size"]))))


def summarise(pred, top, true_known=None, trained=None):
    pred = np.asarray(pred, dtype=object)
    rejected = pred == P.UNKNOWN
    out = {"pct_rejected": float(100 * rejected.mean()),
           "assigned_to": {k: int(v) for k, v in pd.Series(pred[~rejected]).value_counts().items()},
           "top_probability_quartiles": [float(q) for q in np.quantile(top, [0.25, 0.5, 0.75])]}
    if true_known is not None:
        out["median_f1_assigned"] = P.evaluate(true_known, pred, trained)["median_f1"]
    return out


def main():
    with open(os.path.join(P.RESULTS, "frozen_config.json"), encoding="utf-8") as f:
        cfg = json.load(f)
    hp = cfg["hyperparameters"]
    z = ad.read_h5ad(P.REJECTION_H5AD)
    lab = z.obs["label"].astype(str).to_numpy()
    report = {}
    for task, (unseen, expected) in TASKS.items():
        is_unseen = np.isin(lab, unseen)
        if is_unseen.sum() != expected:
            raise SystemExit("%s: %d unseen cells, expected %d" % (task, is_unseen.sum(), expected))
        known = np.flatnonzero(~is_unseen)
        tr_i, kt_i = train_test_split(known, test_size=0.2, stratify=lab[known], random_state=0)
        classes = P.trainable_classes(lab[tr_i])
        tr_i = tr_i[np.isin(lab[tr_i], classes)]
        tr, kt, un = z[np.sort(tr_i)].copy(), z[np.sort(kt_i)].copy(), z[is_unseen].copy()
        y = tr.obs["label"].astype(str).to_numpy()
        yk = kt.obs["label"].astype(str).to_numpy()
        pre = P.Preprocessor().fit(tr)
        X, Xk, Xu = pre.transform(tr), pre.transform(kt), pre.transform(un)
        res = {"n_train": int(tr.n_obs), "n_known_test": int(kt.n_obs), "n_unseen": int(un.n_obs),
               "trained_classes": classes, "unseen_classes": unseen, "models": {}}
        preds = pd.DataFrame({"cell": list(un.obs_names) + list(kt.obs_names),
                              "true": list(un.obs["label"].astype(str)) + list(yk),
                              "set": ["unseen"] * un.n_obs + ["known"] * kt.n_obs})
        for name, key, param in (("svm_rejection", "svm_rejection", hp["svm_rejection"]["param"]),
                                 ("logreg", "logreg", hp["logreg"]["param"])):
            model = P.make_baseline(key, param).fit(X, y)
            pu, tu = P.predict_with_rejection(model, Xu)
            pk, tk = P.predict_with_rejection(model, Xk)
            res["models"][name] = {"unseen": summarise(pu, tu), "known": summarise(pk, tk, yk, classes)}
            preds[name] = list(pu) + list(pk)
            preds[name + "_maxprob"] = list(tu) + list(tk)
        m = hp["mlp"]
        seeds = []
        for s in m["seeds"]:
            net, _, _ = P.train_mlp(X, y, classes, m["config"]["hidden"], m["config"]["dropout"], seed=s,
                                    epochs=mlp_epochs(tr.n_obs))
            pu, tu = P.mlp_predict(net, classes, Xu)
            pk, tk = P.mlp_predict(net, classes, Xk)
            pu, pk = pu.copy(), pk.copy()
            pu[tu < P.REJECT_THRESHOLD] = P.UNKNOWN
            pk[tk < P.REJECT_THRESHOLD] = P.UNKNOWN
            seeds.append({"unseen": summarise(pu, tu), "known": summarise(pk, tk, yk, classes)})
            preds["mlp_seed%d" % s] = list(pu) + list(pk)
            preds["mlp_seed%d_maxprob" % s] = list(tu) + list(tk)
        res["models"]["mlp"] = {"seeds": seeds, "epochs": mlp_epochs(tr.n_obs),
                                "unseen_pct_rejected_mean": float(np.mean([x["unseen"]["pct_rejected"] for x in seeds])),
                                "known_pct_rejected_mean": float(np.mean([x["known"]["pct_rejected"] for x in seeds]))}
        report[task] = res
        os.makedirs(os.path.join(P.RESULTS, "predictions"), exist_ok=True)
        slug = task.replace("+", "").replace("/", "_").replace(" ", "_").lower()
        preds.to_csv(os.path.join(P.RESULTS, "predictions", "rejection_%s.csv" % slug), index=False,
                     lineterminator="\n")
        print("%-22s unseen rejected: SVM_rej %.1f%%  LR %.1f%%  MLP %.1f%% | known wrongly rejected: %.1f%% %.1f%% %.1f%%" % (
            task, res["models"]["svm_rejection"]["unseen"]["pct_rejected"], res["models"]["logreg"]["unseen"]["pct_rejected"],
            res["models"]["mlp"]["unseen_pct_rejected_mean"], res["models"]["svm_rejection"]["known"]["pct_rejected"],
            res["models"]["logreg"]["known"]["pct_rejected"], res["models"]["mlp"]["known_pct_rejected_mean"]), flush=True)
    with open(os.path.join(P.RESULTS, "rejection.json"), "w", encoding="utf-8", newline="\n") as f:
        json.dump(report, f, indent=1)
    return 0


if __name__ == "__main__":
    sys.exit(main())
