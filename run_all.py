"""The single command. Rebuilds every table and figure.

    python run_all.py                 tables and figures from the stored predictions (seconds)
    python run_all.py --from-scratch  everything: download, conversion, tests, search, training,
                                      the one evaluation on donor 2, and all analyses (about 20 minutes)

By default nothing is fitted: the predictions in results/predictions/ and the metrics next to them are
taken as given, and the cross-protocol analysis, the tables and the figures are rebuilt from them. That
needs nothing but the repository.

--from-scratch runs the chain in order. The search must select the settings stored in
results/frozen_config.json (it stops otherwise), and the code that trains and predicts must match the
hashes stored there. The stored test predictions are deleted first so that they are regenerated rather
than reused; they remain in the git history.
"""

import argparse
import glob
import json
import os
import subprocess
import sys
import time

ROOT = os.path.dirname(os.path.abspath(__file__))
PY = sys.executable

FETCH = ["Marker_Genes_Classifiers_data.csv", "Marker_Genes_Classifiers_Labels.csv",
         "Unseen populations/Rejection_data.csv", "Unseen populations/Rejection_Labels.csv",
         "Unseen populations/ReadME.txt", "Unseen populations/Statistics.xlsx",
         "PbmcBench/ReadME.txt", "PbmcBench/Statisitics.xlsx",
         "Zheng sorted/Filtered_DownSampled_SortedPBMC_data.csv", "Zheng sorted/Labels.csv"]

LIGHT = [
    ("cross-protocol analysis", ["scripts/09_transfer.py"]),
    ("tables", ["scripts/08_tables.py"]),
    ("figures", ["scripts/13_figures.py"]),
]

HEAVY_BEFORE_TEST = [
    ("list the Zenodo archive", ["scripts/01_download_data.py", "--list"]),
    ("fetch the needed members (about 110 MB)", ["scripts/01_download_data.py", "--fetch"] + FETCH),
    ("sparse conversion and counts", ["scripts/02_build_anndata.py"]),
    ("data dictionary tables", ["scripts/03_summary_tables.py"]),
    ("leakage and split tests", ["-m", "pytest", "tests", "-q", "-p", "no:cacheprovider"]),
    ("baseline search on validation", ["scripts/04_validation.py", "--part", "baselines"]),
    ("MLP search on validation", ["scripts/04_validation.py", "--part", "mlp"]),
    ("selection", ["scripts/04_validation.py", "--part", "select"]),
]

HEAVY_AFTER_CHECK = [
    ("train on donor 1", ["scripts/06_train_final.py", "--protocols", "10Xv2", "Drop-seq", "inDrop", "Seq-Well"]),
    ("the one evaluation, within", ["scripts/07_evaluate.py", "--set", "within"]),
    ("the one evaluation, grid", ["scripts/07_evaluate.py", "--set", "grid"]),
    ("learning curve", ["scripts/10_learning_curve.py"]),
    ("unseen populations", ["scripts/11_rejection.py"]),
    ("confusion and marker tables", ["scripts/12_biology.py"]),
]


def run(label, args, stdout=None):
    print("\n=== %s" % label, flush=True)
    t0 = time.time()
    proc = subprocess.run([PY, "-I"] + args if args[0] != "-m" else [PY] + args, cwd=ROOT, stdout=stdout)
    if proc.returncode != 0:
        raise SystemExit("FAILED (%s): exit %d" % (label, proc.returncode))
    print("--- %s: %.0f s" % (label, time.time() - t0), flush=True)


def check_selection():
    with open(os.path.join(ROOT, "results", "frozen_config.json"), encoding="utf-8") as f:
        frozen = json.load(f)["hyperparameters"]
    with open(os.path.join(ROOT, "results", "selected_hyperparameters.json"), encoding="utf-8") as f:
        now = json.load(f)
    keys = ["logreg", "svm", "svm_benchmark_input", "knn", "svm_rejection"]
    same = all(frozen[k]["param"] == now[k]["param"] for k in keys) and \
        frozen["mlp"]["config"] == now["mlp"]["config"] and frozen["mlp"]["final_epochs"] == now["mlp"]["final_epochs"]
    if not same:
        raise SystemExit("the search selected settings that differ from results/frozen_config.json; stopping")
    print("selection matches the frozen configuration", flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--from-scratch", action="store_true",
                    help="download, retrain and re-evaluate everything (about 20 minutes)")
    args = ap.parse_args()
    t0 = time.time()
    if args.from_scratch:
        for label, step in HEAVY_BEFORE_TEST:
            if step[0] == "scripts/03_summary_tables.py":
                with open(os.path.join(ROOT, "results", "data_tables.md"), "w", encoding="utf-8") as out:
                    run(label, step, stdout=out)
            else:
                run(label, step)
        check_selection()
        for path in glob.glob(os.path.join(ROOT, "results", "predictions", "*.csv")) + \
                glob.glob(os.path.join(ROOT, "results", "test_metrics_*.json")):
            os.remove(path)
        for label, step in HEAVY_AFTER_CHECK:
            run(label, step)
    for label, step in LIGHT:
        run(label, step)
    print("\nall done in %.1f min" % ((time.time() - t0) / 60))
    return 0


if __name__ == "__main__":
    sys.exit(main())
