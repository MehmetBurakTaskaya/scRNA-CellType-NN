"""Print the count tables of docs/data-dictionary.md from results/data_summary.json.

    python scripts/03_summary_tables.py > results/data_tables.md

Only counts: cells, genes, labels per sample. No expression statistic beyond the per-cell medians
already stored by scripts/02_build_anndata.py.
"""

import json
import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ORDER = ["10Xv2", "10Xv3", "Drop-seq", "inDrop", "Seq-Well", "CEL-Seq2", "Smart-Seq2"]


def fmt(n):
    return "{:,}".format(n)


def main():
    with open(os.path.join(ROOT, "results", "data_summary.json"), encoding="utf-8") as f:
        s = json.load(f)

    p = s["pbmcbench"]
    g = p["groups"]
    labels = sorted(p["labels"])
    print("## PbmcBench: cells per sample\n")
    print("| Protocol | Sample | Cells | Genes detected | Median genes / cell | Median counts / cell | Classes |")
    print("|---|---|---|---|---|---|---|")
    for proto in ORDER:
        for sample in ("pbmc1", "pbmc2"):
            key = "%s.%s" % (proto, sample)
            if key not in g:
                continue
            d = g[key]
            print("| %s | %s | %s | %s | %s | %s | %d |" % (
                proto, sample, fmt(d["cells"]), fmt(d["genes_detected"]),
                fmt(int(d["median_genes_per_cell"])), fmt(int(d["median_counts_per_cell"])), len(d["labels"])))
    print("\nAll samples: %s cells x %s genes in the table; counts are integer: %s.\n" % (
        fmt(p["cells"]), fmt(p["genes_in_table"]), p["counts_are_integer"]))

    print("## PbmcBench: cells per class and sample\n")
    cols = [(proto, sample) for proto in ORDER for sample in ("pbmc1", "pbmc2")
            if "%s.%s" % (proto, sample) in g]
    print("| Class | " + " | ".join("%s %s" % (pr, sa[-1]) for pr, sa in cols) + " |")
    print("|---|" + "---|" * len(cols))
    for lab in labels:
        row = [str(g["%s.%s" % c]["labels"].get(lab, 0)) for c in cols]
        print("| %s | %s |" % (lab, " | ".join(row)))
    print("\nColumn headers: protocol and donor (1 = pbmc1, 2 = pbmc2).\n")

    print("## PbmcBench: runs inside each sample\n")
    print("| Sample | Run | Cells |")
    print("|---|---|---|")
    for k, v in sorted(p["runs"].items()):
        ds, run = k.rsplit(".", 1)
        print("| %s | %s | %s |" % (ds, run, fmt(v)))

    for name, title in (("zheng68k_rejection", "Zheng 68K, 11 % subsample (rejection experiment)"),
                        ("zheng_sorted", "Zheng sorted")):
        d = s[name]
        print("\n## %s\n" % title)
        print("%s cells x %s genes; %s genes detected; median %s genes and %s counts per cell; "
              "counts are integer: %s.\n" % (
                  fmt(d["cells"]), fmt(d["genes_in_table"]), fmt(d["genes_detected"]),
                  fmt(int(d["median_genes_per_cell"])), fmt(int(d["median_counts_per_cell"])),
                  d["counts_are_integer"]))
        print("| Class | Cells |")
        print("|---|---|")
        for lab, n in sorted(d["labels"].items()):
            print("| %s | %s |" % (lab, fmt(n)))
    return 0


if __name__ == "__main__":
    sys.exit(main())
