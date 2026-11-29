"""The single evaluation on donor 2 (pbmc2). Each (model, training set, test set) is predicted once.

    python scripts/07_evaluate.py --set within   10Xv2 -> 10Xv2 only: the within-dataset result (C6)
    python scripts/07_evaluate.py --set grid     every training x test protocol of K1 (C7)

The frozen configuration and the hashes of the code are checked first. A prediction file that already
exists is never overwritten: evaluating a test set again needs a dated, post-hoc addendum and the
--rerun flag, and the earlier file is kept next to the new one.

Outputs: results/predictions/<train>__<test>.csv (one column per model and seed) and
results/test_metrics_<set>.json; for --set within also the paired bootstrap of K9.
"""

import argparse
import datetime
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pipeline as P  # noqa: E402  (torch first)

import joblib  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import torch  # noqa: E402

BASELINES = ["logreg", "svm", "svm_rejection", "nearest_centroid", "knn", "svm_benchmark_input"]
PRED_DIR = os.path.join(P.RESULTS, "predictions")


def load_models(protocol, cfg):
    d = os.path.join(P.RESULTS, "models", protocol)
    with open(os.path.join(P.RESULTS, "training_%s.json" % protocol), encoding="utf-8") as f:
        training = json.load(f)
    classes = training["classes"]
    models = {name: joblib.load(os.path.join(d, name + ".joblib")) for name in BASELINES}
    m = cfg["hyperparameters"]["mlp"]
    mlps = {}
    for seed in m["seeds"]:
        net = P.MLP(P.N_HVG, m["config"]["hidden"], len(classes), m["config"]["dropout"])
        net.load_state_dict(torch.load(os.path.join(d, "mlp_seed%d.pt" % seed)))
        net.eval()
        mlps[seed] = net
    return P.Preprocessor.load(os.path.join(d, "preprocessor.npz")), models, mlps, classes


def predict_pair(adata, train_protocol, test_protocol, cfg, rerun):
    path = os.path.join(PRED_DIR, "%s__%s.csv" % (train_protocol, test_protocol))
    pre, models, mlps, classes = load_models(train_protocol, cfg)
    if os.path.exists(path):
        if not rerun:
            # already predicted (the within pair reappears in the grid): read it, never predict again
            print("%s -> %s: reusing %s" % (train_protocol, test_protocol, os.path.relpath(path, P.ROOT)))
            return pd.read_csv(path, dtype={"true": str}), classes, {"reused": True}
        os.replace(path, path.replace(".csv", ".before_%s.csv" % datetime.date.today().isoformat()))
    te = P.cells(adata, test_protocol, "pbmc2")
    y = te.obs["label"].astype(str).to_numpy()
    out = pd.DataFrame({"cell": te.obs_names, "true": y})
    times = {}
    with P.Timer() as t:
        X = pre.transform(te)
    times["preprocess"] = t.seconds
    B = P.benchmark_input(te)
    for name, model in models.items():
        with P.Timer() as t:
            if name == "svm_rejection":
                pred, top = P.predict_with_rejection(model, X)
                out[name + "_maxprob"] = top
            else:
                pred = model.predict(B if name == "svm_benchmark_input" else X)
        out[name] = pred
        times[name] = t.seconds
    for seed, net in mlps.items():
        with P.Timer() as t:
            pred, top = P.mlp_predict(net, classes, X)
        out["mlp_seed%d" % seed] = pred
        out["mlp_seed%d_maxprob" % seed] = top
        times["mlp_seed%d" % seed] = t.seconds
    os.makedirs(PRED_DIR, exist_ok=True)
    out.to_csv(path, index=False, lineterminator="\n")
    return out, classes, times


def metrics_for(out, classes, seeds):
    res = {}
    for name in BASELINES:
        res[name] = P.evaluate(out["true"], out[name], classes)
    per_seed = [P.evaluate(out["true"], out["mlp_seed%d" % s], classes) for s in seeds]
    for s, r in zip(seeds, per_seed):
        res["mlp_seed%d" % s] = r
    meds = [r["median_f1"] for r in per_seed]
    res["mlp"] = {"median_f1": float(np.mean(meds)), "median_f1_sd": float(np.std(meds, ddof=1)),
                  "macro_f1": float(np.mean([r["macro_f1"] for r in per_seed])),
                  "accuracy": float(np.mean([r["accuracy"] for r in per_seed])),
                  "f1": {c: float(np.mean([r["f1"][c] for r in per_seed])) for c in per_seed[0]["f1"]},
                  "pct_unlabeled": 0.0, "classes": per_seed[0]["classes"],
                  "n_evaluated": per_seed[0]["n_evaluated"],
                  "n_removed_untrained_class": per_seed[0]["n_removed_untrained_class"]}
    return res


def bootstrap(out, classes, seeds, boot):
    """K9: paired, stratified by true class, over the evaluated test cells."""
    rng = np.random.default_rng(boot["seed"])
    y = out["true"].to_numpy(dtype=object)
    keep = np.isin(y, classes)
    sub = out[keep].reset_index(drop=True)
    strata = [np.flatnonzero(sub["true"].to_numpy(dtype=object) == c) for c in sorted(set(sub["true"]))]
    eval_classes = P.evaluate(out["true"], out["logreg"], classes)["classes"]
    deltas = {b: [] for b in boot["comparisons"]}
    for _ in range(boot["reps"]):
        idx = np.concatenate([rng.choice(s, size=len(s), replace=True) for s in strata])
        r = sub.iloc[idx]
        score = lambda col: P.evaluate(r["true"], r[col], classes, classes=eval_classes)["median_f1"]  # noqa: E731
        mlp = np.mean([score("mlp_seed%d" % s) for s in seeds])
        for b in boot["comparisons"]:
            deltas[b].append(mlp - score(b))
    res = {}
    lo_q, hi_q = (1 - boot["ci"]) / 2, 1 - (1 - boot["ci"]) / 2
    for b, d in deltas.items():
        d = np.asarray(d)
        lo, hi = float(np.quantile(d, lo_q)), float(np.quantile(d, hi_q))
        verdict = "mlp wins" if lo > 0 else ("baseline wins" if hi < 0 else "tie")
        res["mlp_minus_" + b] = {"mean": float(d.mean()), "ci_low": lo, "ci_high": hi, "verdict": verdict,
                                 "within_equivalence_margin": bool(-boot["margin"] <= lo and hi <= boot["margin"]),
                                 "reps": boot["reps"]}
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--set", choices=["within", "grid"], required=True)
    ap.add_argument("--rerun", action="store_true", help="only with a dated post-hoc addendum")
    a = ap.parse_args()
    with open(os.path.join(P.RESULTS, "frozen_config.json"), encoding="utf-8") as f:
        cfg = json.load(f)
    P.check_code_hashes(cfg)
    pairs = [tuple(p) for p in cfg["experiments"][a.set]]
    seeds = cfg["hyperparameters"]["mlp"]["seeds"]
    adata = P.load_pbmc()
    report = {"set": a.set, "evaluated": datetime.datetime.now().isoformat(timespec="seconds"), "pairs": {}}
    for tr_p, te_p in pairs:
        out, classes, times = predict_pair(adata, tr_p, te_p, cfg, a.rerun)
        res = metrics_for(out, classes, seeds)
        entry = {"train": tr_p, "test": te_p, "n_test_cells": int(len(out)), "predict_seconds": times,
                 "metrics": res}
        if a.set == "within":
            entry["bootstrap"] = bootstrap(out, classes, seeds, cfg["bootstrap"])
        report["pairs"]["%s->%s" % (tr_p, te_p)] = entry
        print("%-10s -> %-10s  " % (tr_p, te_p) + "  ".join(
            "%s %.3f" % (k, res[k]["median_f1"]) for k in ["logreg", "svm", "svm_rejection", "mlp"]), flush=True)
    with open(os.path.join(P.RESULTS, "test_metrics_%s.json" % a.set), "w", encoding="utf-8", newline="\n") as f:
        json.dump(report, f, indent=1)
    return 0


if __name__ == "__main__":
    sys.exit(main())
