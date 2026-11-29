"""Hyperparameter search on the validation folds only (K3, K5). The test donor is not loaded.

    python scripts/04_validation.py --part baselines    -> results/validation_baselines.json
    python scripts/04_validation.py --part mlp          -> results/validation_mlp.json, logs/validation_mlp.log
    python scripts/04_validation.py --part select       -> results/selected_hyperparameters.json

Folds: inside 10Xv2 pbmc1, train on run A and validate on run B, then the reverse. The preprocessing is
refitted on each fold's training run. The score is the fold-mean median F1 (D7c); ties go to the earlier
grid entry. SVM_rejection takes the C chosen for the linear SVM (K5).
"""

import argparse
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pipeline as P  # noqa: E402  (torch first)

import numpy as np  # noqa: E402

OUT_BASE = os.path.join(P.RESULTS, "validation_baselines.json")
OUT_MLP = os.path.join(P.RESULTS, "validation_mlp.json")
OUT_SEL = os.path.join(P.RESULTS, "selected_hyperparameters.json")
LOG_MLP = os.path.join(P.ROOT, "logs", "validation_mlp.log")


def dump(obj, path):
    with open(path, "w", encoding="utf-8", newline="\n") as f:
        json.dump(obj, f, indent=1)


def folds():
    adata = P.load_pbmc()
    for tr_run, va_run in P.VALIDATION_FOLDS:
        tr, va = P.validation_fold(adata, tr_run, va_run)
        keep = np.isin(tr.obs["label"].astype(str), P.trainable_classes(tr.obs["label"].astype(str)))
        tr = tr[keep].copy()
        classes = P.trainable_classes(tr.obs["label"].astype(str))
        with P.Timer() as t:
            pre = P.Preprocessor().fit(tr)
            Xtr, Xva = pre.transform(tr), pre.transform(va)
        yield {"name": "%s->%s" % (tr_run, va_run), "classes": classes, "pre_seconds": t.seconds,
               "Xtr": Xtr, "Xva": Xva, "Btr": P.benchmark_input(tr), "Bva": P.benchmark_input(va),
               "ytr": tr.obs["label"].astype(str).to_numpy(), "yva": va.obs["label"].astype(str).to_numpy()}


def fit_score(name, param, f, rejection=False):
    model = P.make_baseline(name, param)
    Xtr, Xva = (f["Btr"], f["Bva"]) if name == "svm_benchmark_input" else (f["Xtr"], f["Xva"])
    with P.Timer() as t_fit:
        model.fit(Xtr, f["ytr"])
    with P.Timer() as t_pred:
        pred = P.predict_with_rejection(model, Xva)[0] if rejection else model.predict(Xva)
    r = P.evaluate(f["yva"], pred, f["classes"])
    return {"model": name, "param": param, "fold": f["name"], "median_f1": r["median_f1"],
            "macro_f1": r["macro_f1"], "accuracy": r["accuracy"], "pct_unlabeled": r["pct_unlabeled"],
            "f1": r["f1"], "fit_seconds": t_fit.seconds, "predict_seconds": t_pred.seconds}


def best(rows, model, grid):
    means = []
    for p in grid:
        s = [r["median_f1"] for r in rows if r["model"] == model and r["param"] == p]
        means.append(float(np.mean(s)))
    i = int(np.argmax(means))        # argmax returns the first maximum: earlier grid entry wins ties
    return grid[i], means


def part_baselines():
    rows, pre = [], []
    for f in folds():
        pre.append({"fold": f["name"], "preprocess_seconds": f["pre_seconds"]})
        for name, grid in (("logreg", P.C_GRID), ("svm", P.C_GRID), ("svm_benchmark_input", P.C_GRID),
                           ("nearest_centroid", [None]), ("knn", P.K_GRID)):
            for p in grid:
                rows.append(fit_score(name, p, f))
                print("%-20s %-6s %s  median F1 %.3f  fit %.1f s" % (
                    name, p, f["name"], rows[-1]["median_f1"], rows[-1]["fit_seconds"]), flush=True)
    c_svm, _ = best(rows, "svm", P.C_GRID)
    for f in folds():
        rows.append(fit_score("svm_rejection", c_svm, f, rejection=True))
        print("%-20s %-6s %s  median F1 %.3f  unlabeled %.1f%%" % (
            "svm_rejection", c_svm, f["name"], rows[-1]["median_f1"], rows[-1]["pct_unlabeled"]), flush=True)
    dump({"folds": [n for n, _ in P.VALIDATION_FOLDS], "preprocessing": pre, "rows": rows}, OUT_BASE)


def part_mlp():
    rows = []
    os.makedirs(os.path.dirname(LOG_MLP), exist_ok=True)
    with open(LOG_MLP, "w", encoding="utf-8", newline="\n") as log:
        for f in folds():
            for i, cfg in enumerate(P.MLP_GRID):
                log.write("== fold %s config %d %s seed 0\n" % (f["name"], i, cfg))
                with P.Timer() as t_fit:
                    model, best_epoch, hist = P.train_mlp(f["Xtr"], f["ytr"], f["classes"], cfg["hidden"],
                                                          cfg["dropout"], seed=0, X_val=f["Xva"],
                                                          y_val=f["yva"], log=log)
                with P.Timer() as t_pred:
                    pred, _ = P.mlp_predict(model, f["classes"], f["Xva"])
                r = P.evaluate(f["yva"], pred, f["classes"])
                rows.append({"model": "mlp", "param": i, "config": cfg, "fold": f["name"],
                             "best_epoch": best_epoch, "epochs_run": len(hist),
                             "median_f1": r["median_f1"], "macro_f1": r["macro_f1"],
                             "accuracy": r["accuracy"], "f1": r["f1"],
                             "fit_seconds": t_fit.seconds, "predict_seconds": t_pred.seconds})
                print("mlp config %d %-28s %s  median F1 %.3f  best epoch %d/%d  fit %.1f s" % (
                    i, cfg, f["name"], r["median_f1"], best_epoch, len(hist), t_fit.seconds), flush=True)
    dump({"seed": 0, "fixed": P.MLP_FIXED, "grid": P.MLP_GRID, "rows": rows}, OUT_MLP)


def part_select():
    with open(OUT_BASE, encoding="utf-8") as f:
        base = json.load(f)["rows"]
    with open(OUT_MLP, encoding="utf-8") as f:
        mlp = json.load(f)["rows"]
    sel = {}
    for name, grid in (("logreg", P.C_GRID), ("svm", P.C_GRID), ("svm_benchmark_input", P.C_GRID),
                       ("knn", P.K_GRID)):
        p, means = best(base, name, grid)
        sel[name] = {"param": p, "grid": grid, "fold_mean_median_f1": means}
    sel["nearest_centroid"] = {"param": None}
    sel["svm_rejection"] = {"param": sel["svm"]["param"], "threshold": P.REJECT_THRESHOLD}
    i, means = best(mlp, "mlp", list(range(len(P.MLP_GRID))))
    epochs = [r["best_epoch"] for r in mlp if r["param"] == i]
    sel["mlp"] = {"config": P.MLP_GRID[i], "config_index": i, "fold_mean_median_f1": means,
                  "best_epochs": epochs, "final_epochs": int(round(float(np.mean(epochs)))),
                  "fixed": P.MLP_FIXED, "seeds": P.MLP_SEEDS}
    dump(sel, OUT_SEL)
    print(json.dumps(sel, indent=1))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--part", choices=["baselines", "mlp", "select"], required=True)
    a = ap.parse_args()
    {"baselines": part_baselines, "mlp": part_mlp, "select": part_select}[a.part]()
    return 0


if __name__ == "__main__":
    sys.exit(main())
