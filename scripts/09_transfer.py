"""Cross-protocol analysis of the grid (K10) and the three consistency conditions of K14.

    python scripts/09_transfer.py    -> results/transfer_analysis.json

Reads the stored grid predictions; predicts nothing. Main models: logistic regression, linear SVM and
the MLP (median F1 averaged over its three seeds).

K10: for training protocol P and test protocol Q != P (the four full training protocols, 12 pairs), the
drop is F1(P -> P) - F1(P -> Q), both on donor 2 and both computed on the classes the two experiments
share; averaged over the three models. The model gap is max - min of the three models in the
off-diagonal experiment on the same classes. The claim holds if the median drop exceeds the median gap.
"""

import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pipeline as P  # noqa: E402

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

MAIN = ["logreg", "svm", "mlp"]
SEEDS = [0, 1, 2]


def load_json(name):
    with open(os.path.join(P.RESULTS, name), encoding="utf-8") as f:
        return json.load(f)


def predictions(tr, te):
    return pd.read_csv(os.path.join(P.RESULTS, "predictions", "%s__%s.csv" % (tr, te)), dtype={"true": str})


def score(df, trained, model, classes):
    if model == "mlp":
        return float(np.mean([P.evaluate(df["true"], df["mlp_seed%d" % s], trained, classes=classes)["median_f1"]
                              for s in SEEDS]))
    return P.evaluate(df["true"], df[model], trained, classes=classes)["median_f1"]


def main():
    grid = load_json("test_metrics_grid.json")["pairs"]
    trained = {p: load_json("training_%s.json" % p)["classes"] for p in P.TRAIN_PROTOCOLS}
    rows = []
    for tr in P.TRAIN_PROTOCOLS:
        diag_df = predictions(tr, tr)
        diag_classes = grid["%s->%s" % (tr, tr)]["metrics"]["logreg"]["classes"]
        for te in P.TRAIN_PROTOCOLS:
            if te == tr:
                continue
            off_df = predictions(tr, te)
            off_classes = grid["%s->%s" % (tr, te)]["metrics"]["logreg"]["classes"]
            common = sorted(set(diag_classes) & set(off_classes))
            d = {m: score(diag_df, trained[tr], m, common) for m in MAIN}
            o = {m: score(off_df, trained[tr], m, common) for m in MAIN}
            drops = {m: d[m] - o[m] for m in MAIN}
            rows.append({"train": tr, "test": te, "common_classes": common,
                         "diagonal": d, "off_diagonal": o, "drop": drops,
                         "mean_drop": float(np.mean(list(drops.values()))),
                         "model_gap": float(max(o.values()) - min(o.values()))})
    med_drop = float(np.median([r["mean_drop"] for r in rows]))
    med_gap = float(np.median([r["model_gap"] for r in rows]))
    k10 = {"pairs": rows, "median_drop": med_drop, "median_model_gap": med_gap,
           "claim_holds": med_drop > med_gap,
           "pairs_drop_exceeds_gap": int(sum(r["mean_drop"] > r["model_gap"] for r in rows)),
           "n_pairs": len(rows)}

    # K14 condition 1: within-dataset verdicts; condition 2: training times on 10x v2
    within = load_json("test_metrics_within.json")["pairs"]["10Xv2->10Xv2"]
    t = load_json("training_10Xv2.json")["models"]
    mlp_fit = float(np.median([t["mlp_seed%d" % s]["fit_seconds"] for s in SEEDS]))
    best_linear = max(("logreg", "svm"), key=lambda k: within["metrics"][k]["median_f1"])
    c1 = within["bootstrap"]["mlp_minus_%s" % best_linear]["verdict"] in ("tie", "baseline wins")
    c2 = t["svm"]["fit_seconds"] < mlp_fit
    # K14 condition 3 (D11)
    below = int(sum(r["mean_drop"] > 0 for r in rows))
    columns = {}
    for te in P.TEST_PROTOCOLS:
        vals = [grid["%s->%s" % (tr, te)]["metrics"][m]["median_f1"] for tr in P.TRAIN_PROTOCOLS for m in MAIN]
        columns[te] = float(np.mean(vals))
    lowest_two = sorted(columns, key=columns.get)[:2]
    c3 = below >= 7 and "Smart-Seq2" in lowest_two
    k14 = {
        "condition_1_mlp_does_not_beat_best_linear": {"best_linear": best_linear, "holds": bool(c1),
                                                      "verdict": within["bootstrap"]["mlp_minus_%s" % best_linear]["verdict"]},
        "condition_2_svm_trains_faster_than_mlp": {"svm_fit_seconds": t["svm"]["fit_seconds"],
                                                   "mlp_fit_seconds_median": mlp_fit, "holds": bool(c2)},
        "condition_3_cross_protocol_below_diagonal": {"pairs_below_diagonal": below, "of": len(rows),
                                                      "column_means": columns, "lowest_two_columns": lowest_two,
                                                      "holds": bool(c3)},
    }
    out = {"k10": k10, "k14": k14}
    with open(os.path.join(P.RESULTS, "transfer_analysis.json"), "w", encoding="utf-8", newline="\n") as f:
        json.dump(out, f, indent=1)
    print("K10: median drop %.3f vs median model gap %.3f -> claim %s (%d / %d pairs)" % (
        med_drop, med_gap, "holds" if k10["claim_holds"] else "does not hold",
        k10["pairs_drop_exceeds_gap"], len(rows)))
    for name, c in k14.items():
        print("K14 %s: %s" % (name, "holds" if c["holds"] else "does not hold"))
    return 0


if __name__ == "__main__":
    sys.exit(main())
