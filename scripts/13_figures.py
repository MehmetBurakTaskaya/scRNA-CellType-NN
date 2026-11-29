"""Figures from the stored results. Nothing is fitted or predicted here.

    python scripts/13_figures.py    -> figures/fig0..fig6 (.png and .pdf)

Colours: logistic regression, linear SVM (and its rejecting variant) and the MLP keep one colour each in
every figure (blue, orange, aqua; a colour-blind-checked set); other models are grey. Magnitudes use a
single blue ramp.
"""

import json
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap  # noqa: E402
import numpy as np  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RES = os.path.join(ROOT, "results")
FIG = os.path.join(ROOT, "figures")

SURFACE, INK, INK2, GRID = "#fcfcfb", "#0b0b0b", "#52514e", "#e6e5e0"
BLUE, ORANGE, AQUA, GREY = "#2a78d6", "#eb6834", "#1baf7a", "#9a9993"
COLOR = {"logreg": BLUE, "svm": ORANGE, "svm_rejection": ORANGE, "mlp": AQUA}
NAME = {"logreg": "Logistic regression", "svm": "Linear SVM", "svm_rejection": "Linear SVM + rejection",
        "nearest_centroid": "Nearest centroid", "knn": "kNN (k = 5)",
        "svm_benchmark_input": "Linear SVM, benchmark input", "mlp": "MLP"}
RAMP = LinearSegmentedColormap.from_list("blue", ["#f4f8fd", "#cde2fb", "#86b6ef", "#3987e5", "#256abf",
                                                  "#184f95", "#0d366b"])
SHORT = {"B cell": "B", "CD14+ monocyte": "CD14 mono", "CD16+ monocyte": "CD16 mono", "CD4+ T cell": "CD4 T",
         "Cytotoxic T cell": "Cytotoxic T", "Dendritic cell": "DC", "Megakaryocyte": "Megakaryocyte",
         "Natural killer cell": "NK", "Plasmacytoid dendritic cell": "pDC"}

plt.rcParams.update({
    "figure.facecolor": SURFACE, "axes.facecolor": SURFACE, "savefig.facecolor": SURFACE,
    "axes.edgecolor": GRID, "axes.labelcolor": INK2, "xtick.color": INK2, "ytick.color": INK2,
    "text.color": INK, "font.size": 9, "axes.titlesize": 10, "axes.titleweight": "bold",
    "axes.spines.top": False, "axes.spines.right": False, "axes.grid": False, "legend.frameon": False,
    "lines.linewidth": 2,
})


def load(name):
    with open(os.path.join(RES, name), encoding="utf-8") as f:
        return json.load(f)


def save(fig, name):
    os.makedirs(FIG, exist_ok=True)
    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(FIG, "%s.%s" % (name, ext)), dpi=200, bbox_inches="tight",
                    metadata={"CreationDate": None} if ext == "pdf" else None)
    plt.close(fig)


def xgrid(ax):
    ax.xaxis.grid(True, color=GRID, linewidth=0.8)
    ax.set_axisbelow(True)


def fig0_summary():
    """The three main results in one picture, for the top of the README."""
    e = load("test_metrics_within.json")["pairs"]["10Xv2->10Xv2"]
    m, boot = e["metrics"], e["bootstrap"]
    k10 = load("transfer_analysis.json")["k10"]
    rej = load("rejection.json")["T cells"]
    fig, (a, b, c) = plt.subplots(1, 3, figsize=(15, 4.0), gridspec_kw={"width_ratios": [1, 1, 1.35], "wspace": 0.45})

    # A: within one protocol, the three main models
    rows = [("mlp", "MLP"), ("svm", "Linear SVM"), ("logreg", "Logistic regression")]
    for yi, (k, label) in enumerate(rows):
        v = m[k]["median_f1"]
        if k == "mlp":
            a.errorbar(v, yi, xerr=m[k]["median_f1_sd"], color=INK, capsize=3, linewidth=1, zorder=2)
        a.scatter(v, yi, s=110, color=COLOR[k], edgecolor=SURFACE, linewidth=1.5, zorder=3)
        label_v = "%.3f ± %.3f" % (v, m[k]["median_f1_sd"]) if k == "mlp" else "%.3f" % v
        a.text(v + (m[k]["median_f1_sd"] if k == "mlp" else 0) + 0.006, yi, label_v, va="center", color=INK2,
               fontsize=9)
    a.set_yticks(range(len(rows)), [label for _, label in rows])
    a.set_xlim(0.85, 0.96)
    a.set_ylim(-0.6, 2.6)
    a.set_xlabel("Median F1, tested on a second donor")
    a.set_title("Within one protocol: a tie", loc="left")
    lr, sv = boot["mlp_minus_logreg"], boot["mlp_minus_svm"]
    a.text(0, -0.2, "95 %% intervals of the difference include 0:\nMLP − LR  %+.3f [%+.3f, %+.3f]\nMLP − SVM  %+.3f [%+.3f, %+.3f]" % (
        lr["mean"], lr["ci_low"], lr["ci_high"], sv["mean"], sv["ci_low"], sv["ci_high"]),
        transform=a.transAxes, va="top", fontsize=8.5, color=INK2)
    xgrid(a)

    # B: across protocols, the drop against the gap between models
    vals = [("Gap between\nthe three models", k10["median_model_gap"], ORANGE),
            ("Drop when the\nprotocol changes", k10["median_drop"], BLUE)]
    for yi, (label, v, col) in enumerate(vals):
        b.barh(yi, v, color=col, height=0.55, edgecolor=SURFACE, linewidth=2)
        b.text(v + 0.0015, yi, "%.3f" % v, va="center", color=INK2, fontsize=9)
    b.set_yticks(range(len(vals)), [label for label, _, _ in vals])
    b.set_xlim(0, 0.085)
    b.set_ylim(-0.6, 1.6)
    b.set_xlabel("Median F1 difference over 12 protocol pairs")
    b.set_title("Across protocols: the protocol costs more", loc="left")
    b.text(0, -0.2, "but only weakly: the drop exceeds the\nmodel gap in %d of %d pairs" % (
        k10["pairs_drop_exceeds_gap"], k10["n_pairs"]), transform=b.transAxes, va="top", fontsize=8.5, color=INK2)
    xgrid(b)

    # C: unseen T cells, where they went
    n = rej["n_unseen"]
    def shares(k):
        if k == "mlp":
            seeds = rej["models"]["mlp"]["seeds"]
            get = lambda lab: np.mean([s["unseen"]["assigned_to"].get(lab, 0) for s in seeds])  # noqa: E731
            unk = rej["models"]["mlp"]["unseen_pct_rejected_mean"]
        else:
            d = rej["models"][k]["unseen"]["assigned_to"]
            get = lambda lab: d.get(lab, 0)  # noqa: E731
            unk = rej["models"][k]["unseen"]["pct_rejected"]
        bcell, nk = 100 * get("CD19+ B") / n, 100 * get("CD56+ NK") / n
        return [("B cell", bcell, "#6250d6"), ("NK cell", nk, "#e87ba4"), ("Unknown", unk, GREY),
                ("other", max(0.0, 100 - bcell - nk - unk), GRID)]
    crow = [("mlp", "MLP"), ("logreg", "Logistic regression"), ("svm_rejection", "Linear SVM\n+ rejection")]
    for yi, (k, label) in enumerate(crow):
        left = 0.0
        for name, pct, col in shares(k):
            c.barh(yi, pct, left=left, color=col, height=0.55, edgecolor=SURFACE, linewidth=2)
            if pct >= 8:
                c.text(left + pct / 2, yi, "%.0f %%" % pct, ha="center", va="center", fontsize=9,
                       color="white" if name == "B cell" else INK)
            left += pct
    for name, x in (("B cell", 34), ("NK", 78), ("Unknown", 93)):
        c.text(x, 2.42, name, ha="center", fontsize=8.5, color=INK2)
    c.set_yticks(range(len(crow)), [label for _, label in crow])
    c.set_xlim(0, 100)
    c.set_ylim(-0.6, 2.75)
    c.set_xlabel("%% of the %s T cells left out of training" % "{:,}".format(n))
    c.set_title("Unseen cell types: confidently mislabelled", loc="left")
    c.text(0, -0.2, "With every T cell left out of training, most were called B cells;\n"
           "few were called Unknown (the source reported the same)", transform=c.transAxes, va="top",
           fontsize=8.5, color=INK2)
    save(fig, "fig0_summary")


def fig1_within():
    e = load("test_metrics_within.json")["pairs"]["10Xv2->10Xv2"]
    t = load("training_10Xv2.json")["models"]
    m = e["metrics"]
    order = ["logreg", "svm", "mlp", "svm_benchmark_input", "nearest_centroid", "svm_rejection", "knn"]
    fits = {k: t[k]["fit_seconds"] for k in order if k != "mlp"}
    fits["mlp"] = float(np.median([t["mlp_seed%d" % s]["fit_seconds"] for s in (0, 1, 2)]))
    y = np.arange(len(order))[::-1]
    fig, (a, b) = plt.subplots(1, 2, figsize=(10, 3.4), gridspec_kw={"width_ratios": [1.6, 1], "wspace": 0.12})
    for yi, k in zip(y, order):
        c = COLOR.get(k, GREY)
        a.barh(yi, m[k]["median_f1"], color=c, height=0.62, edgecolor=SURFACE, linewidth=2)
        label, x_text = "%.3f" % m[k]["median_f1"], m[k]["median_f1"] + 0.012
        if k == "mlp":
            a.errorbar(m[k]["median_f1"], yi, xerr=m[k]["median_f1_sd"], color=INK, capsize=3, linewidth=1)
            label = "%.3f ± %.3f" % (m[k]["median_f1"], m[k]["median_f1_sd"])
            x_text += m[k]["median_f1_sd"] + 0.012
        if k == "svm_rejection":
            label += " (%.0f %% unlabeled)" % m[k]["pct_unlabeled"]
        a.text(x_text, yi, label, va="center", color=INK2, fontsize=8)
        b.barh(yi, fits[k], color=c, height=0.62, edgecolor=SURFACE, linewidth=2)
        b.text(fits[k] * 1.15, yi, "%.2f s" % fits[k], va="center", color=INK2, fontsize=8)
    a.set_yticks(y, [NAME[k] for k in order])
    a.set_xlim(0, 1.42)
    a.set_xticks([0, 0.25, 0.5, 0.75, 1.0])
    a.set_xlabel("Median F1 on donor 2")
    a.set_title("Within dataset: 10x v2, donor 1 → donor 2", loc="left")
    b.set_xscale("log")
    b.set_xlim(0.01, 200)
    b.set_yticks([])
    b.set_xlabel("Training time (s, log scale)")
    b.set_title("Training time", loc="left")
    xgrid(a)
    xgrid(b)
    save(fig, "fig1_within_dataset")


def heat(ax, M, rows, cols, vmax=1.0, fmt="%.2f", highlight=None):
    ax.imshow(M, cmap=RAMP, vmin=0, vmax=vmax, aspect="auto")
    for i in range(M.shape[0]):
        for j in range(M.shape[1]):
            v = M[i, j]
            ax.text(j, i, fmt % v, ha="center", va="center", fontsize=7.5,
                    color="white" if v > 0.62 * vmax else INK)
            if highlight and highlight(i, j):
                ax.add_patch(plt.Rectangle((j - 0.5, i - 0.5), 1, 1, fill=False, edgecolor=INK, linewidth=1.4))
    ax.set_xticks(range(len(cols)), cols, rotation=40, ha="right")
    ax.set_yticks(range(len(rows)), rows)
    for s in ax.spines.values():
        s.set_visible(False)


def fig2_confusion():
    b = load("biology.json")["confusion_within"]
    classes = list(b["logreg"].keys())
    fig, axes = plt.subplots(1, 2, figsize=(10, 4.3), gridspec_kw={"wspace": 0.42})
    for ax, k, title in ((axes[0], "logreg", "Logistic regression"), (axes[1], "mlp", "MLP (three seeds pooled)")):
        C = np.array([[b[k][r][c] for c in classes] for r in classes], dtype=float)
        F = C / C.sum(axis=1, keepdims=True)
        heat(ax, F, [SHORT[c] for c in classes], [SHORT[c] for c in classes], highlight=lambda i, j: i == j)
        ax.set_title(title, loc="left")
        ax.set_xlabel("Predicted")
    axes[0].set_ylabel("Label (each row sums to 1)")
    save(fig, "fig2_confusion_within")


def fig3_grid():
    g = load("test_metrics_grid.json")["pairs"]
    trains = ["10Xv2", "Drop-seq", "inDrop", "Seq-Well"]
    tests = trains + ["Smart-Seq2", "CEL-Seq2"]
    fig, axes = plt.subplots(1, 3, figsize=(12, 3.3), gridspec_kw={"wspace": 0.12})
    for ax, k in zip(axes, ("logreg", "svm", "mlp")):
        M = np.array([[g["%s->%s" % (r, c)]["metrics"][k]["median_f1"] for c in tests] for r in trains])
        heat(ax, M, trains, tests, highlight=lambda i, j: trains[i] == tests[j])
        ax.set_title(NAME[k], loc="left")
        ax.set_xlabel("Test protocol (donor 2)")
        if ax is axes[0]:
            ax.set_ylabel("Training protocol (donor 1)")
        else:
            ax.set_yticks([])
    save(fig, "fig3_cross_protocol_grid")


def fig4_transfer():
    a = load("transfer_analysis.json")["k10"]
    rows = sorted(a["pairs"], key=lambda r: r["mean_drop"])
    y = np.arange(len(rows))
    fig, ax = plt.subplots(figsize=(6.6, 4.2))
    for yi, r in zip(y, rows):
        ax.plot([r["mean_drop"], r["model_gap"]], [yi, yi], color=GRID, linewidth=2, zorder=1)
    ax.scatter([r["mean_drop"] for r in rows], y, s=42, color=BLUE, zorder=3, label="Drop: same protocol − other protocol",
               edgecolor=SURFACE, linewidth=1.5)
    ax.scatter([r["model_gap"] for r in rows], y, s=42, color=ORANGE, zorder=3, marker="D",
               label="Gap between the three models", edgecolor=SURFACE, linewidth=1.5)
    ax.axvline(a["median_drop"], color=BLUE, linewidth=1, linestyle="--")
    ax.axvline(a["median_model_gap"], color=ORANGE, linewidth=1, linestyle=":")
    ax.axvline(0, color=INK2, linewidth=0.8)
    ax.text(a["median_drop"], len(rows) - 0.3, " median drop %.3f" % a["median_drop"], color=INK2, fontsize=8)
    ax.text(a["median_model_gap"], -0.9, "median gap %.3f " % a["median_model_gap"], color=INK2, fontsize=8, ha="right")
    ax.set_yticks(y, ["%s → %s" % (r["train"], r["test"]) for r in rows])
    ax.set_xlabel("Median F1 difference (classes the two experiments share)")
    ax.set_title("Protocol shift vs. model choice (12 pairs)", loc="left")
    ax.legend(loc="lower right", fontsize=8)
    ax.set_ylim(-1.4, len(rows) - 0.1)
    xgrid(ax)
    save(fig, "fig4_drop_vs_model_gap")


def fig5_learning_curve():
    lc = load("learning_curve.json")
    sizes = lc["sizes"]
    fig, ax = plt.subplots(figsize=(6.2, 3.8))
    for k in ("logreg", "svm", "mlp"):
        vals = np.array([[r[k] for r in lc["rows"] if r["n"] == n] for n in sizes])
        ax.fill_between(sizes, vals.min(axis=1), vals.max(axis=1), color=COLOR[k], alpha=0.15, linewidth=0)
        ax.plot(sizes, vals.mean(axis=1), color=COLOR[k], marker="o", markersize=5, label=NAME[k])
        ax.text(sizes[-1] * 1.08, vals.mean(axis=1)[-1], NAME[k], color=INK2, fontsize=8, va="center")
    ncls = [lc["rows"][i]["n_eval_classes"] for i in range(len(sizes))]
    for n, c in zip(sizes, ncls):
        ax.text(n, 0.665, "%d cl." % c, ha="center", color=INK2, fontsize=7.5)
    ax.set_xscale("log")
    ax.set_xticks(sizes, [str(s) for s in sizes])
    ax.minorticks_off()
    ax.set_xlim(80, 9000)
    ax.set_ylim(0.65, 1.0)
    ax.set_xlabel("Training cells (run A of donor 1; log scale)")
    ax.set_ylabel("Median F1 on run B")
    ax.set_title("Learning curve (mean and range of three subsamples)", loc="left")
    ax.yaxis.grid(True, color=GRID, linewidth=0.8)
    ax.set_axisbelow(True)
    save(fig, "fig5_learning_curve")


def fig6_rejection():
    r = load("rejection.json")
    tasks = list(r.keys())
    models = [("svm_rejection", "Linear SVM + rejection"), ("logreg", "Logistic regression"), ("mlp", "MLP")]
    fig, axes = plt.subplots(1, 2, figsize=(10, 3.4), gridspec_kw={"wspace": 0.25})
    w = 0.26
    for ax, which, title in ((axes[0], "unseen", "Unseen cells called Unknown"),
                             (axes[1], "known", "Known cells wrongly called Unknown")):
        for i, (k, label) in enumerate(models):
            vals = []
            for t in tasks:
                mm = r[t]["models"][k]
                vals.append(mm["%s_pct_rejected_mean" % which] if k == "mlp" else mm[which]["pct_rejected"])
            x = np.arange(len(tasks)) + (i - 1) * w
            ax.bar(x, vals, width=w, color=COLOR[k], edgecolor=SURFACE, linewidth=2, label=label)
            for xi, v in zip(x, vals):
                ax.text(xi, v + 1.5, "%.0f" % v, ha="center", fontsize=7.5, color=INK2)
        ax.set_xticks(range(len(tasks)), ["%s\nleft out" % t.replace("CD4+/CD45RO+ memory", "CD4+/CD45RO+\nmemory")
                                          for t in tasks], fontsize=8)
        ax.set_ylim(0, 105)
        ax.set_ylabel("% of cells")
        ax.set_title(title, loc="left")
        ax.yaxis.grid(True, color=GRID, linewidth=0.8)
        ax.set_axisbelow(True)
    axes[0].legend(loc="upper left", fontsize=8)
    save(fig, "fig6_rejection")


def main():
    fig0_summary()
    fig1_within()
    fig2_confusion()
    fig3_grid()
    fig4_transfer()
    fig5_learning_curve()
    fig6_rejection()
    print("figures written to figures/")
    return 0


if __name__ == "__main__":
    sys.exit(main())
