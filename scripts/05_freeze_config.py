"""Freeze every setting before any test cell is predicted (K12).

    python scripts/05_freeze_config.py

Writes results/frozen_config.json: the selected hyperparameters, the pipeline constants, the experiment
list, the bootstrap settings, and the sha256 of the code that will produce the test numbers
(scripts/pipeline.py, 06_train_final.py, 07_evaluate.py). Its own sha256 goes to
results/frozen_config.sha256. Both files are committed before scripts/06 and 07 run; 06 and 07 refuse
to run if the code has changed since.
"""

import datetime
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pipeline as P  # noqa: E402


def main():
    path = os.path.join(P.RESULTS, "frozen_config.json")
    if os.path.exists(path):
        raise SystemExit("%s exists; the configuration is already frozen" % path)
    with open(os.path.join(P.RESULTS, "selected_hyperparameters.json"), encoding="utf-8") as f:
        hp = json.load(f)
    cfg = {
        "frozen": datetime.datetime.now().isoformat(timespec="seconds"),
        "hyperparameters": hp,
        "selected_hyperparameters_sha256": P.sha256_file(os.path.join(P.RESULTS, "selected_hyperparameters.json")),
        "pipeline": {"n_hvg": P.N_HVG, "hvg_flavor": "seurat", "target_sum": P.TARGET_SUM, "clip": P.CLIP,
                     "min_cells": P.MIN_CELLS, "reject_threshold": P.REJECT_THRESHOLD,
                     "threads": P.THREADS, "train_sample": "pbmc1", "test_sample": "pbmc2",
                     "validation_folds": P.VALIDATION_FOLDS},
        "experiments": {
            "within": [["10Xv2", "10Xv2"]],
            "grid": [[tr, te] for tr in P.TRAIN_PROTOCOLS for te in P.TEST_PROTOCOLS],
        },
        "bootstrap": {"reps": 2000, "seed": 0, "ci": 0.95, "margin": 0.02,
                      "comparisons": ["logreg", "svm"], "stratified_by": "true class"},
        "code_sha256": P.code_hashes(),
    }
    with open(path, "w", encoding="utf-8", newline="\n") as f:
        json.dump(cfg, f, indent=1)
    digest = P.sha256_file(path)
    with open(os.path.join(P.RESULTS, "frozen_config.sha256"), "w", encoding="utf-8", newline="\n") as f:
        f.write("%s  frozen_config.json\n" % digest)
    print(digest)
    return 0


if __name__ == "__main__":
    sys.exit(main())
