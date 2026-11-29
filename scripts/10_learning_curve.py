"""Learning curve on the validation runs (K13, D9). The test donor is not loaded.

    python scripts/10_learning_curve.py    -> results/learning_curve.json

Training: class-stratified subsamples of 10x v2 run A (donor 1) of 100, 200, 400, 800, 1,600 and all
3,222 cells, three repeats each. Evaluation: run B. Models with their frozen settings: logistic
regression, linear SVM, MLP. The MLP gets the same number of optimizer steps at every size (D9).
The preprocessing is refitted on every subsample.
"""

import json
import math
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pipeline as P  # noqa: E402  (torch first)

import numpy as np  # noqa: E402
from sklearn.model_selection import train_test_split  # noqa: E402

SIZES = [100, 200, 400, 800, 1600, 3222]
REPEATS = [0, 1, 2]
STEPS = 52   # 2 epochs x 26 batches of 128 on the 3,222-cell validation fold, where "2 epochs" was chosen


def mlp_epochs(n):
    return max(2, int(round(STEPS / math.ceil(n / P.MLP_FIXED["batch_size"]))))


def main():
    with open(os.path.join(P.RESULTS, "frozen_config.json"), encoding="utf-8") as f:
        cfg = json.load(f)
    hp = cfg["hyperparameters"]
    adata = P.load_pbmc()
    full, val = P.validation_fold(adata, "A", "B")
    labels = full.obs["label"].astype(str).to_numpy()
    yv = val.obs["label"].astype(str).to_numpy()
    rows = []
    for r in REPEATS:
        for n in SIZES:
            if n >= full.n_obs:
                sub = full
            else:
                idx, _ = train_test_split(np.arange(full.n_obs), train_size=n, stratify=labels, random_state=r)
                sub = full[np.sort(idx)].copy()
            y = sub.obs["label"].astype(str).to_numpy()
            classes = P.trainable_classes(y)
            sub = sub[np.isin(y, classes)].copy()
            y = sub.obs["label"].astype(str).to_numpy()
            pre = P.Preprocessor().fit(sub)
            X, V = pre.transform(sub), pre.transform(val)
            row = {"repeat": r, "n": int(n), "n_trained_cells": int(sub.n_obs), "classes": classes}
            for name in ("logreg", "svm"):
                model = P.make_baseline(name, hp[name]["param"])
                with P.Timer() as t:
                    model.fit(X, y)
                row[name] = P.evaluate(yv, model.predict(V), classes)["median_f1"]
                row[name + "_fit_seconds"] = t.seconds
            m = hp["mlp"]
            with P.Timer() as t:
                net, _, _ = P.train_mlp(X, y, classes, m["config"]["hidden"], m["config"]["dropout"], seed=r,
                                        epochs=mlp_epochs(sub.n_obs))
            row["mlp"] = P.evaluate(yv, P.mlp_predict(net, classes, V)[0], classes)["median_f1"]
            row["mlp_fit_seconds"] = t.seconds
            row["mlp_epochs"] = mlp_epochs(sub.n_obs)
            row["n_eval_classes"] = len(P.evaluate(yv, yv, classes)["classes"])
            rows.append(row)
            print("repeat %d  n %5d  classes %d  LR %.3f  SVM %.3f  MLP %.3f (%d epochs)" % (
                r, n, len(classes), row["logreg"], row["svm"], row["mlp"], row["mlp_epochs"]), flush=True)
    win = None
    for n in SIZES:
        pts = [x for x in rows if x["n"] == n]
        if all(x["mlp"] - max(x["logreg"], x["svm"]) > 0 for x in pts):
            win = n
            break
    out = {"sizes": SIZES, "repeats": REPEATS, "steps": STEPS, "rows": rows,
           "first_size_where_mlp_beats_best_linear_in_every_repeat": win}
    with open(os.path.join(P.RESULTS, "learning_curve.json"), "w", encoding="utf-8", newline="\n") as f:
        json.dump(out, f, indent=1)
    print("first size where the MLP beats the best linear model in every repeat: %s" % (win or "none"))
    return 0


if __name__ == "__main__":
    sys.exit(main())
