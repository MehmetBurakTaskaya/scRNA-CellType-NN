"""Convert the downloaded CSV tables into sparse AnnData files and count what is in them.

    python scripts/02_build_anndata.py

The benchmark ships dense cell x gene CSV files (2.1 GB for PbmcBench alone). They are read in chunks
of 1,000 cells, each chunk is turned into a sparse float32 matrix at once, so the dense table is never
held in memory: a dense float32 copy of PbmcBench would be 30,975 x 33,694 x 4 bytes = 4.2 GB.

Outputs
  data/processed/pbmcbench.h5ad        13 PbmcBench samples (7 protocols x 2 donors, no 10Xv3 for pbmc2)
  data/processed/zheng_sorted.h5ad     10 bead-enriched populations, 2,000 cells each
  data/processed/zheng68k_rejection.h5ad   the 11 % stratified subsample used for unseen populations
  results/data_summary.json            every count quoted in docs/data-dictionary.md

Nothing here looks at expression beyond counting cells, genes and labels; no gene is selected and
nothing is scaled. Those steps belong to the training split only (the preprocessing step).
"""

import json
import os
import re
import sys
import time

import numpy as np
import pandas as pd
import scipy.sparse as sp
import anndata as ad

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RAW = os.path.join(ROOT, "data", "raw")
OUT = os.path.join(ROOT, "data", "processed")
RESULTS = os.path.join(ROOT, "results")

PBMC_DIR = os.path.join(RAW, "Inter-dataset", "PbmcBench", "Prior-knowledge-classifiers data")
SOURCES = {
    "pbmcbench": (os.path.join(PBMC_DIR, "Marker_Genes_Classifiers_data.csv"),
                  os.path.join(PBMC_DIR, "Marker_Genes_Classifiers_Labels.csv")),
    "zheng_sorted": (os.path.join(RAW, "Intra-dataset", "Zheng sorted", "Filtered_DownSampled_SortedPBMC_data.csv"),
                     os.path.join(RAW, "Intra-dataset", "Zheng sorted", "Labels.csv")),
    "zheng68k_rejection": (os.path.join(RAW, "Rejection", "Unseen populations", "Rejection_data.csv"),
                           os.path.join(RAW, "Rejection", "Unseen populations", "Rejection_Labels.csv")),
}

# Row ranges of the concatenated PbmcBench table, 1-based and inclusive, from the benchmark's
# Statisitics.xlsx (Sheet3, "Marker_Genes_Classifiers"). Used only to cross-check the parsed names.
PBMC_RANGES = {
    "Smart-Seq2.pbmc1": (1, 253), "10Xv2.pbmc1": (254, 6697), "10Xv3.pbmc1": (6698, 9919),
    "CEL-Seq2.pbmc1": (9920, 10172), "Drop-seq.pbmc1": (10173, 13394), "inDrop.pbmc1": (13395, 16616),
    "Seq-Well.pbmc1": (16617, 19792), "Smart-Seq2.pbmc2": (19793, 20065), "10Xv2.pbmc2": (20066, 23427),
    "CEL-Seq2.pbmc2": (23428, 23700), "Drop-seq.pbmc2": (23701, 27062), "inDrop.pbmc2": (27063, 30424),
    "Seq-Well.pbmc2": (30425, 30975),
}
PROTOCOL_TOKENS = [("SM2", "Smart-Seq2"), ("10X_v2", "10Xv2"), ("10X_v3", "10Xv3"), ("Celseq2", "CEL-Seq2"),
                   ("Drop", "Drop-seq"), ("inDrops", "inDrop"), ("Seqwell", "Seq-Well")]
# Donor sex from GEO GSE132044: every PBMC1 sample is "Sex: Male", every PBMC2 sample "Sex: Female".
DONOR_SEX = {"pbmc1": "male", "pbmc2": "female"}


def parse_pbmc_name(name):
    m = re.match(r"^(pbmc[12])_(.*)$", name)
    if not m:
        raise ValueError("unexpected PbmcBench cell name %r" % name)
    sample, rest = m.groups()
    for token, protocol in PROTOCOL_TOKENS:
        # pbmc2 writes "10X_V2", pbmc1 "10X_v2"
        if rest.lower().startswith(token.lower() + "_"):
            first = rest[len(token) + 1:].split("_")[0]
            run = "-"
            if token == "10X_v2" and first in ("A", "B"):
                run = first                        # pbmc1 only: two separate 10x v2 runs
            elif token == "Celseq2":
                run = "plate" + first
            return sample, protocol, run
    raise ValueError("no protocol token in %r" % name)


def read_sparse(csv_path, chunk=1000):
    """Return (csr float32 counts, cell names, gene names, all_integer flag)."""
    t0 = time.time()
    with open(csv_path, encoding="utf-8") as f:
        genes = [g.strip('"') for g in f.readline().rstrip("\n").split(",")[1:]]
    blocks, cells, integer = [], [], True
    reader = pd.read_csv(csv_path, index_col=0, chunksize=chunk, engine="c")
    for i, df in enumerate(reader):
        if list(df.columns) != genes:
            raise ValueError("column order changed inside %s" % csv_path)
        v = df.to_numpy()
        if integer and not np.all(np.equal(np.mod(v, 1), 0)):
            integer = False
        blocks.append(sp.csr_matrix(v.astype(np.float32)))
        cells.extend(df.index.astype(str))
        print("  %s: %d cells read, %.0f s" % (os.path.basename(csv_path), len(cells), time.time() - t0),
              flush=True)
    return sp.vstack(blocks).tocsr(), cells, genes, integer


def read_labels(path):
    lab = pd.read_csv(path)
    if list(lab.columns) != ["x"]:
        raise ValueError("unexpected label header in %s: %s" % (path, list(lab.columns)))
    return lab["x"].astype(str).to_numpy()


def describe(adata, group_cols):
    X = adata.X
    genes_per_cell = np.diff(X.indptr)
    counts_per_cell = np.asarray(X.sum(axis=1)).ravel()
    out = {
        "cells": int(adata.n_obs), "genes_in_table": int(adata.n_vars),
        "genes_detected": int((X.getnnz(axis=0) > 0).sum()),
        "median_genes_per_cell": float(np.median(genes_per_cell)),
        "median_counts_per_cell": float(np.median(counts_per_cell)),
        "nonzero_fraction": float(X.nnz / (adata.n_obs * adata.n_vars)),
        "labels": {k: int(v) for k, v in adata.obs["label"].value_counts().sort_index().items()},
    }
    if group_cols:
        groups = {}
        for key, idx in adata.obs.groupby(group_cols, observed=True).indices.items():
            key = ".".join(key) if isinstance(key, tuple) else str(key)
            sub = adata[idx]
            Xs = sub.X
            groups[key] = {
                "cells": int(sub.n_obs),
                "genes_detected": int((Xs.getnnz(axis=0) > 0).sum()),
                "median_genes_per_cell": float(np.median(np.diff(Xs.indptr))),
                "median_counts_per_cell": float(np.median(np.asarray(Xs.sum(axis=1)).ravel())),
                "labels": {k: int(v) for k, v in sub.obs["label"].value_counts().sort_index().items()},
            }
        out["groups"] = groups
    return out


def main():
    os.makedirs(OUT, exist_ok=True)
    os.makedirs(RESULTS, exist_ok=True)
    summary = {}
    for name, (csv_path, lab_path) in SOURCES.items():
        print("== %s" % name, flush=True)
        X, cells, genes, integer = read_sparse(csv_path)
        labels = read_labels(lab_path)
        if len(labels) != X.shape[0]:
            raise ValueError("%s: %d labels for %d cells" % (name, len(labels), X.shape[0]))
        obs = pd.DataFrame({"label": labels}, index=pd.Index(cells, name="cell"))
        if not obs.index.is_unique:
            raise ValueError("%s: duplicated cell names" % name)
        group_cols = None
        if name == "pbmcbench":
            parsed = [parse_pbmc_name(c) for c in cells]
            obs["sample"] = [p[0] for p in parsed]
            obs["protocol"] = [p[1] for p in parsed]
            obs["run"] = [p[2] for p in parsed]
            obs["donor_sex"] = obs["sample"].map(DONOR_SEX)
            obs["dataset"] = obs["protocol"] + "." + obs["sample"]
            for ds, (a, b) in PBMC_RANGES.items():
                got = set(obs["dataset"].iloc[a - 1:b])
                if got != {ds}:
                    raise ValueError("rows %d-%d should be %s, found %s" % (a, b, ds, got))
            if b != X.shape[0]:
                raise ValueError("PbmcBench has %d rows, ranges end at %d" % (X.shape[0], b))
            group_cols = ["protocol", "sample"]
        for col in obs.columns:
            obs[col] = obs[col].astype("category")
        adata = ad.AnnData(X=X, obs=obs, var=pd.DataFrame(index=pd.Index(genes, name="gene")))
        adata.uns["source_csv"] = os.path.relpath(csv_path, ROOT).replace(os.sep, "/")
        adata.uns["counts_are_integer"] = bool(integer)
        path = os.path.join(OUT, name + ".h5ad")
        adata.write_h5ad(path)
        s = describe(adata, group_cols)
        s["counts_are_integer"] = bool(integer)
        s["h5ad_bytes"] = os.path.getsize(path)
        if name == "pbmcbench":
            s["runs"] = {".".join(k): int(v) for k, v in
                         obs.groupby(["dataset", "run"], observed=True).size().items()}
        summary[name] = s
        print("  wrote %s (%.0f MB), %d x %d, nnz %.1f%%" % (os.path.relpath(path, ROOT), s["h5ad_bytes"] / 1e6,
              adata.n_obs, adata.n_vars, 100 * s["nonzero_fraction"]), flush=True)
    with open(os.path.join(RESULTS, "data_summary.json"), "w", encoding="utf-8", newline="\n") as f:
        json.dump(summary, f, indent=1)
    return 0


if __name__ == "__main__":
    sys.exit(main())
