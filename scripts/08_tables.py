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


def grid_table():
    g = load("test_metrics_grid.json")
    if g is None:
        return None
    g = g["pairs"]
    trains = ["10Xv2", "Drop-seq", "inDrop", "Seq-Well"]
    tests = trains + ["Smart-Seq2", "CEL-Seq2"]
    lines = ["## Cross-protocol grid: median F1 (train on donor 1, test on donor 2)\n",
             "Diagonal (same protocol, other donor) in bold. Each cell uses its own evaluation classes.\n"]
    for key, label in (("logreg", "Logistic regression"), ("svm", "Linear SVM"), ("mlp", "MLP (mean of 3 seeds)"),
                       ("svm_rejection", "Linear SVM with rejection (% unlabeled in brackets)")):
        lines += ["### %s\n" % label, "| Train \\ test | " + " | ".join(tests) + " |", "|---|" + "---|" * len(tests)]
        for r in trains:
            cells = []
            for c in tests:
                x = g["%s->%s" % (r, c)]["metrics"][key]
                s = "%.3f" % x["median_f1"]
                if key == "svm_rejection":
                    s += " (%.0f)" % x["pct_unlabeled"]
                cells.append("**%s**" % s if r == c else s)
            lines.append("| %s | %s |" % (r, " | ".join(cells)))
        lines.append("")
    a = load("transfer_analysis.json")
    if a:
        k = a["k10"]
        lines += ["## Drop against model gap (K10)\n",
                  "| Train → test | Shared classes | Drop LR | Drop SVM | Drop MLP | Mean drop | Model gap |",
                  "|---|---|---|---|---|---|---|"]
        for p in sorted(k["pairs"], key=lambda p: -p["mean_drop"]):
            lines.append("| %s → %s | %d | %+.3f | %+.3f | %+.3f | %+.3f | %.3f |" % (
                p["train"], p["test"], len(p["common_classes"]), p["drop"]["logreg"], p["drop"]["svm"],
                p["drop"]["mlp"], p["mean_drop"], p["model_gap"]))
        lines += ["", "Median drop %.3f, median model gap %.3f; the drop exceeds the gap in %d of %d pairs." % (
            k["median_drop"], k["median_model_gap"], k["pairs_drop_exceeds_gap"], k["n_pairs"])]
    return "\n".join(lines) + "\n"


def curve_table():
    lc = load("learning_curve.json")
    if lc is None:
        return None
    lines = ["## Learning curve (validation: train on run A subsamples, evaluate on run B)\n",
             "| Training cells | Classes | Logistic regression | Linear SVM | MLP | MLP epochs | MLP − best linear (per repeat) |",
             "|---|---|---|---|---|---|---|"]
    for n in lc["sizes"]:
        rows = [r for r in lc["rows"] if r["n"] == n]
        mean = lambda k: sum(r[k] for r in rows) / len(rows)  # noqa: E731
        diffs = ", ".join("%+.3f" % (r["mlp"] - max(r["logreg"], r["svm"])) for r in rows)
        lines.append("| %s | %d | %.3f | %.3f | %.3f | %d | %s |" % (
            "{:,}".format(n), rows[0]["n_eval_classes"], mean("logreg"), mean("svm"), mean("mlp"),
            rows[0]["mlp_epochs"], diffs))
    w = lc["first_size_where_mlp_beats_best_linear_in_every_repeat"]
    lines += ["", "First size at which the MLP beats the better linear model in all three repeats: %s." % (w or "none")]
    return "\n".join(lines) + "\n"


def rejection_table():
    r = load("rejection.json")
    if r is None:
        return None
    lines = ["## Unseen populations (Zheng 68K rejection subset; threshold 0.7 on the top class probability)\n",
             "| Left out | Unseen cells | Model | Unseen called Unknown (%) | Known called Unknown (%) | Most unseen cells assigned to |",
             "|---|---|---|---|---|---|"]
    for task, v in r.items():
        for k, label in (("svm_rejection", "Linear SVM + rejection"), ("logreg", "Logistic regression"), ("mlp", "MLP")):
            m = v["models"][k]
            if k == "mlp":
                u, kn = m["unseen_pct_rejected_mean"], m["known_pct_rejected_mean"]
                counts = {}
                for s in m["seeds"]:
                    for c, n in s["unseen"]["assigned_to"].items():
                        counts[c] = counts.get(c, 0) + n / len(m["seeds"])
            else:
                u, kn, counts = m["unseen"]["pct_rejected"], m["known"]["pct_rejected"], m["unseen"]["assigned_to"]
            top = sorted(counts.items(), key=lambda x: -x[1])[0]
            lines.append("| %s | %s | %s | %.1f | %.1f | %s (%.0f %% of unseen) |" % (
                task, "{:,}".format(v["n_unseen"]), label, u, kn, top[0], 100 * top[1] / v["n_unseen"]))
    return "\n".join(lines) + "\n"


def main():
    sys.stdout.reconfigure(encoding="utf-8")   # the Windows console code page cannot print "−" or "±"
    for name, fn in (("table_within.md", within_table), ("table_grid.md", grid_table),
                     ("table_learning_curve.md", curve_table), ("table_rejection.md", rejection_table)):
        out = fn()
        if out:
            with open(os.path.join(RES, name), "w", encoding="utf-8", newline="\n") as f:
                f.write(out)
            print(out)
    return 0


if __name__ == "__main__":
    sys.exit(main())
