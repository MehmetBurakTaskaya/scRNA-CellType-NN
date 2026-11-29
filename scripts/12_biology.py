"""Material for reading the confusion matrix as biology. Descriptive only; nothing is fitted.

    python scripts/12_biology.py    -> results/biology.json, results/table_biology.md

1. Confusion matrices of the within-dataset test (10x v2, donor 1 -> donor 2) for logistic regression,
   the linear SVM and the MLP (counts summed over its three seeds).
2. For a panel of textbook marker genes: the fraction of test cells of each labelled class in which the
   gene is detected (count > 0), and whether the gene was among the 2,000 genes the models saw.
3. For the Zheng 68K rejection subset: where the unseen cells went, and the detection of naive and memory
   markers across the T-cell classes.
"""

import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pipeline as P  # noqa: E402  (torch first)

import anndata as ad  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

PBMC_MARKERS = ["CD3E", "CD4", "CD8A", "CD8B", "IL7R", "CCR7", "GZMK", "GZMB", "PRF1", "NKG7", "GNLY",
                "KLRD1", "NCAM1", "FCGR3A", "CD14", "LYZ", "MS4A7", "MS4A1", "CD79A", "FCER1A", "CLEC10A",
                "LILRA4", "IL3RA", "PPBP", "PF4"]
T_MARKERS = ["CD4", "CD8A", "CCR7", "SELL", "LEF1", "TCF7", "IL7R", "S100A4", "FOXP3", "IL2RA", "CTLA4",
             "GZMK", "GZMB", "NKG7", "PTPRC"]
SEEDS = [0, 1, 2]


def confusion(true, pred, rows, cols):
    t = pd.crosstab(pd.Series(true, name="true"), pd.Series(pred, name="pred"))
    return t.reindex(index=rows, columns=cols, fill_value=0)


def detection(adata, genes):
    present = [g for g in genes if g in adata.var_names]
    X = adata[:, present].X
    det = (X > 0)
    lab = adata.obs["label"].astype(str).to_numpy()
    out = {}
    for c in sorted(set(lab)):
        rows = det[lab == c]
        out[c] = {g: float(v) for g, v in zip(present, np.asarray(rows.mean(axis=0)).ravel())}
    return out, sorted(set(genes) - set(present))


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    pred = pd.read_csv(os.path.join(P.RESULTS, "predictions", "10Xv2__10Xv2.csv"), dtype={"true": str})
    with open(os.path.join(P.RESULTS, "training_10Xv2.json"), encoding="utf-8") as f:
        classes = json.load(f)["classes"]
    conf = {}
    for m in ("logreg", "svm"):
        conf[m] = confusion(pred["true"], pred[m], classes, classes)
    conf["mlp"] = sum(confusion(pred["true"], pred["mlp_seed%d" % s], classes, classes) for s in SEEDS)
    top = {}
    for m, c in conf.items():
        frac = c.div(c.sum(axis=1), axis=0)
        pairs = [(r, k, float(frac.loc[r, k]), int(c.loc[r, k])) for r in classes for k in classes if r != k]
        top[m] = sorted(pairs, key=lambda x: -x[2])[:6]

    pbmc = P.load_pbmc()
    test = P.cells(pbmc, "10Xv2", "pbmc2")
    det, missing = detection(test, PBMC_MARKERS)
    hvg = set(P.Preprocessor.load(os.path.join(P.RESULTS, "models", "10Xv2", "preprocessor.npz")).genes)
    in_hvg = {g: g in hvg for g in PBMC_MARKERS}

    z = ad.read_h5ad(P.REJECTION_H5AD)
    tz = z[z.obs["label"].astype(str).str.contains("CD4|CD8")].copy()
    zdet, zmissing = detection(tz, T_MARKERS)
    with open(os.path.join(P.RESULTS, "rejection.json"), encoding="utf-8") as f:
        rej = json.load(f)
    unseen = {}
    for task, v in rej.items():
        mlp_counts = {}
        for s in v["models"]["mlp"]["seeds"]:
            for k, n in s["unseen"]["assigned_to"].items():
                mlp_counts[k] = mlp_counts.get(k, 0) + n / len(SEEDS)
        unseen[task] = {"svm_rejection": v["models"]["svm_rejection"]["unseen"]["assigned_to"],
                        "logreg": v["models"]["logreg"]["unseen"]["assigned_to"],
                        "mlp_mean_over_seeds": {k: round(n, 1) for k, n in mlp_counts.items()},
                        "n_unseen": v["n_unseen"]}

    out = {"confusion_within": {m: c.to_dict(orient="index") for m, c in conf.items()},
           "top_confusions_within": top, "marker_detection_10Xv2_pbmc2": det, "markers_missing": missing,
           "marker_in_model_genes": in_hvg, "zheng_t_marker_detection": zdet, "zheng_markers_missing": zmissing,
           "unseen_assignment": unseen}
    with open(os.path.join(P.RESULTS, "biology.json"), "w", encoding="utf-8", newline="\n") as f:
        json.dump(out, f, indent=1)

    short = {"B cell": "B", "CD14+ monocyte": "CD14 mono", "CD16+ monocyte": "CD16 mono", "CD4+ T cell": "CD4 T",
             "Cytotoxic T cell": "Cyto T", "Dendritic cell": "DC", "Megakaryocyte": "Mk",
             "Natural killer cell": "NK", "Plasmacytoid dendritic cell": "pDC"}
    lines = ["## Confusion, within dataset (rows: label, columns: prediction; row fractions)\n"]
    for m, label in (("logreg", "Logistic regression"), ("mlp", "MLP, three seeds pooled")):
        c = conf[m]
        frac = c.div(c.sum(axis=1), axis=0)
        lines += ["### %s\n" % label, "| label \\ predicted | " + " | ".join(short[k] for k in classes) + " |",
                  "|---|" + "---|" * len(classes)]
        for r in classes:
            lines.append("| %s | %s |" % (short[r], " | ".join(
                ("**%.2f**" if r == k else "%.2f") % frac.loc[r, k] for k in classes)))
        lines.append("")
    lines += ["## Marker detection in the donor-2 10x v2 cells (fraction of cells with a count > 0)\n",
              "| Gene | in model genes | " + " | ".join(short[k] for k in classes) + " |",
              "|---|---|" + "---|" * len(classes)]
    for g in PBMC_MARKERS:
        if g in missing:
            continue
        lines.append("| %s | %s | %s |" % (g, "yes" if in_hvg[g] else "no",
                                          " | ".join("%.2f" % det[k][g] for k in classes)))
    zc = sorted(zdet)
    lines += ["", "## T-cell markers in the Zheng 68K rejection subset (fraction detected)\n",
              "| Gene | " + " | ".join(zc) + " |", "|---|" + "---|" * len(zc)]
    for g in T_MARKERS:
        if g in zmissing:
            continue
        lines.append("| %s | %s |" % (g, " | ".join("%.2f" % zdet[k][g] for k in zc)))
    with open(os.path.join(P.RESULTS, "table_biology.md"), "w", encoding="utf-8", newline="\n") as f:
        f.write("\n".join(lines) + "\n")
    print("\n".join(lines))
    print("\nTop confusions:", json.dumps(top, indent=0))
    print("\nUnseen assignment:", json.dumps(unseen, indent=0))
    return 0


if __name__ == "__main__":
    sys.exit(main())
