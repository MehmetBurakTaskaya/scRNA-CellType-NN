"""Train the final models of one or more training protocols on all of donor 1 (pbmc1).

    python scripts/06_train_final.py --protocols 10Xv2
    python scripts/06_train_final.py --protocols Drop-seq inDrop Seq-Well

Every setting comes from results/frozen_config.json; nothing is chosen here. No test cell is loaded.
Fitted models go to results/models/<protocol>/ (not versioned); fit times and training curves to
results/training_<protocol>.json and logs/train_mlp_<protocol>_seed<k>.log.
"""

import argparse
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pipeline as P  # noqa: E402  (torch first)

import joblib  # noqa: E402
import numpy as np  # noqa: E402
import torch  # noqa: E402

BASELINES = ["logreg", "svm", "svm_rejection", "nearest_centroid", "knn", "svm_benchmark_input"]


def load_frozen():
    with open(os.path.join(P.RESULTS, "frozen_config.json"), encoding="utf-8") as f:
        cfg = json.load(f)
    P.check_code_hashes(cfg)
    return cfg


def train_protocol(adata, protocol, cfg):
    hp = cfg["hyperparameters"]
    out = os.path.join(P.RESULTS, "models", protocol)
    os.makedirs(out, exist_ok=True)
    tr = P.cells(adata, protocol, "pbmc1")
    labels = tr.obs["label"].astype(str).to_numpy()
    classes = P.trainable_classes(labels)
    dropped = sorted(set(labels) - set(classes))
    tr = tr[np.isin(labels, classes)].copy()
    y = tr.obs["label"].astype(str).to_numpy()
    with P.Timer() as t_pre:
        pre = P.Preprocessor().fit(tr)
        X = pre.transform(tr)
    np.savez(os.path.join(out, "preprocessor.npz"), gene_index=pre.gene_index, mean=pre.mean, std=pre.std,
             genes=np.array(pre.genes, dtype=object), genes_all=np.array(pre.genes_all, dtype=object))
    B = P.benchmark_input(tr)
    report = {"protocol": protocol, "n_cells": int(tr.n_obs), "classes": classes,
              "classes_dropped_below_threshold": dropped, "preprocess_seconds": t_pre.seconds, "models": {}}
    for name in BASELINES:
        model = P.make_baseline(name, hp[name]["param"])
        with P.Timer() as t:
            model.fit(B if name == "svm_benchmark_input" else X, y)
        joblib.dump(model, os.path.join(out, name + ".joblib"))
        report["models"][name] = {"param": hp[name]["param"], "fit_seconds": t.seconds}
        print("%-10s %-20s fit %.2f s" % (protocol, name, t.seconds), flush=True)
    m = hp["mlp"]
    for seed in m["seeds"]:
        log_path = os.path.join(P.ROOT, "logs", "train_mlp_%s_seed%d.log" % (protocol, seed))
        with open(log_path, "w", encoding="utf-8", newline="\n") as log, P.Timer() as t:
            model, _, hist = P.train_mlp(X, y, classes, m["config"]["hidden"], m["config"]["dropout"], seed,
                                         epochs=m["final_epochs"], log=log)
        torch.save(model.state_dict(), os.path.join(out, "mlp_seed%d.pt" % seed))
        report["models"]["mlp_seed%d" % seed] = {"config": m["config"], "epochs": m["final_epochs"],
                                                 "fit_seconds": t.seconds,
                                                 "final_train_loss": hist[-1]["train_loss"]}
        print("%-10s %-20s fit %.2f s  final train loss %.4f" % (
            protocol, "mlp seed %d" % seed, t.seconds, hist[-1]["train_loss"]), flush=True)
    with open(os.path.join(P.RESULTS, "training_%s.json" % protocol), "w", encoding="utf-8", newline="\n") as f:
        json.dump(report, f, indent=1)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--protocols", nargs="+", required=True, choices=P.TRAIN_PROTOCOLS)
    a = ap.parse_args()
    cfg = load_frozen()
    adata = P.load_pbmc()
    for protocol in a.protocols:
        train_protocol(adata, protocol, cfg)
    return 0


if __name__ == "__main__":
    sys.exit(main())
