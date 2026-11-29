"""Markdown tables from the stored results. Nothing is fitted or predicted here.

    python scripts/08_tables.py      -> results/table_within.md (and the C7 tables when their inputs exist)
"""

import json
import os
import statistics
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RES = os.path.join(ROOT, "results")
MODELS = [("logreg", "Logistic regression"), ("svm", "Linear SVM"),
          ("svm_rejection", "Linear SVM with rejection"), ("nearest_centroid", "Nearest centroid"),
          ("knn", "kNN (k = 5)"), ("svm_benchmark_input", "Linear SVM, benchmark input*"), ("mlp", "MLP (3 seeds)")]


def load(name):
    path = os.path.join(RES, name)
    if not os.path.exists(path):
        return None
    with open(path, encoding="utf-8") as f:
        return json.load(f)


def seconds(d, model):
    if model == "mlp":
        return statistics.median(d["mlp_seed%d" % s] if not isinstance(d["mlp_seed%d" % s], dict)
                                 else d["mlp_seed%d" % s]["fit_seconds"] for s in (0, 1, 2))
    return d[model] if not isinstance(d[model], dict) else d[model]["fit_seconds"]


def within_table():
    r = load("test_metrics_within.json")
    t = load("training_10Xv2.json")
    if r is None or t is None:
        return None
    e = r["pairs"]["10Xv2->10Xv2"]
    m, pt = e["metrics"], e["predict_seconds"]
    lines = ["## Within dataset: 10x v2, donor 1 -> donor 2\n",
             "Trained on %s cells of donor 1, tested once on %s cells of donor 2; %d classes in the median.\n" % (
                 "{:,}".format(t["n_cells"]), "{:,}".format(e["n_test_cells"]), len(m["logreg"]["classes"])),
             "| Model | Median F1 | Macro F1 | Accuracy | % unlabeled | Train (s) | Predict (s) |",
             "|---|---|---|---|---|---|---|"]
    for key, label in MODELS:
        x = m[key]
        med = "%.3f" % x["median_f1"]
        if key == "mlp":
            med = "%.3f ± %.3f" % (x["median_f1"], x["median_f1_sd"])
        lines.append("| %s | %s | %.3f | %.3f | %.1f | %.2f | %.3f |" % (
            label, med, x["macro_f1"], x["accuracy"], x["pct_unlabeled"],
            seconds(t["models"], key), seconds(pt, key)))
    lines += ["", "\\* log1p of raw counts on all genes, no normalisation, no scaling (the benchmark's input).",
              "Accuracy and F1 leave out the cells a rejecting model calls Unknown. MLP: mean ± sd over seeds; "
              "times are medians over seeds.", "", "Paired bootstrap of the median F1 difference "
              "(%d resamples, stratified by class, 95 %% interval):\n" % e["bootstrap"]["mlp_minus_logreg"]["reps"],
              "| Comparison | Difference | 95 % interval | Verdict | Inside ±0.02 |", "|---|---|---|---|---|"]
    for k, label in (("mlp_minus_logreg", "MLP − logistic regression"), ("mlp_minus_svm", "MLP − linear SVM")):
        b = e["bootstrap"][k]
        lines.append("| %s | %+.3f | [%+.3f, %+.3f] | %s | %s |" % (
            label, b["mean"], b["ci_low"], b["ci_high"], b["verdict"], "yes" if b["within_equivalence_margin"] else "no"))
    lines += ["", "F1 per class:\n", "| Class | " + " | ".join(l for _, l in MODELS) + " |",
              "|---|" + "---|" * len(MODELS)]
    for c in m["logreg"]["classes"]:
        lines.append("| %s | %s |" % (c, " | ".join("%.3f" % m[k]["f1"][c] for k, _ in MODELS)))
    return "\n".join(lines) + "\n"


def main():
    sys.stdout.reconfigure(encoding="utf-8")   # the Windows console code page cannot print "−" or "±"
    out = within_table()
    if out:
        with open(os.path.join(RES, "table_within.md"), "w", encoding="utf-8", newline="\n") as f:
            f.write(out)
        print(out)
    return 0


if __name__ == "__main__":
    sys.exit(main())
