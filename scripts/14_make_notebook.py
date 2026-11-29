"""Write and execute notebook/walkthrough.ipynb: the results in reading order, from the stored files.

    python scripts/14_make_notebook.py

The notebook trains nothing and predicts nothing; it reads results/ and figures/ and recomputes one
confusion matrix from the stored predictions as a check. Not part of run_all.py: the executed notebook
is versioned, so rebuild it only when its text changes.
"""

import os
import sys

import nbformat
from nbclient import NotebookClient

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

CELLS = [
    ("md", """# Simple classifiers against a small neural network for PBMC cell-type annotation

This notebook reads the stored results of the repository in the order of the README and draws nothing
new: every number comes from `results/` and every figure from `figures/`. The analysis plan, the data and
the limits are described in the README."""),
    ("code", """import json
from pathlib import Path

import pandas as pd
from IPython.display import Image, Markdown, display

ROOT = Path.cwd().parent if Path.cwd().name == "notebook" else Path.cwd()
R, F = ROOT / "results", ROOT / "figures"

def table(name):
    display(Markdown((R / name).read_text(encoding="utf-8")))

cfg = json.loads((R / "frozen_config.json").read_text(encoding="utf-8"))
print("configuration frozen:", cfg["frozen"])
hp = cfg["hyperparameters"]
print({k: v.get("param", v.get("config")) for k, v in hp.items()})
print("MLP final epochs:", hp["mlp"]["final_epochs"], "seeds:", hp["mlp"]["seeds"])"""),
    ("md", """## 1. The data

Two donors (pbmc1 male, pbmc2 female), seven protocols. Training is always on donor 1, testing always on
donor 2."""),
    ("code", """table("data_tables.md")"""),
    ("md", """## 2. Within one protocol (10x v2, donor 1 → donor 2)

The question of part (a): does the MLP beat logistic regression or the linear SVM? A paired bootstrap of
the median-F1 difference decides; an interval that contains zero is a tie."""),
    ("code", """table("table_within.md")
display(Image(filename=str(F / "fig1_within_dataset.png")))"""),
    ("md", """### The confusion matrix, recomputed from the stored predictions

The same table as `fig2`, rebuilt here from `results/predictions/10Xv2__10Xv2.csv` as a check."""),
    ("code", """p = pd.read_csv(R / "predictions" / "10Xv2__10Xv2.csv")
conf = pd.crosstab(p["true"], p["logreg"], normalize="index").round(2)
display(conf)
display(Image(filename=str(F / "fig2_confusion_within.png")))"""),
    ("code", """table("table_biology.md")"""),
    ("md", """## 3. Across protocols

Part (b): changing the protocol should cost more than changing the model. Each cell of the grid is one
evaluation on donor 2; the diagonal keeps the protocol and changes only the donor."""),
    ("code", """table("table_grid.md")
display(Image(filename=str(F / "fig3_cross_protocol_grid.png")))
display(Image(filename=str(F / "fig4_drop_vs_model_gap.png")))"""),
    ("md", """## 4. Learning curve (validation runs only)"""),
    ("code", """table("table_learning_curve.md")
display(Image(filename=str(F / "fig5_learning_curve.png")))"""),
    ("md", """## 5. Cell types the model has never seen"""),
    ("code", """table("table_rejection.md")
display(Image(filename=str(F / "fig6_rejection.png")))"""),
    ("md", """## 6. Consistency with the source, by the three conditions written before testing"""),
    ("code", """k14 = json.loads((R / "transfer_analysis.json").read_text(encoding="utf-8"))["k14"]
for name, c in k14.items():
    print("%-50s %s" % (name, "holds" if c["holds"] else "does not hold"))"""),
    ("md", """## Summary

- Within one protocol the MLP ties with the linear models (neither bootstrap interval excludes zero).
- Across protocols the median drop (0.069) exceeds the median model gap (0.055), but only in half of
  the pairs individually; the MLP is the least robust of the three under protocol shift.
- The most common error, cytotoxic T cells called CD4 T cells, is shared by every model and traces to a few
  low-count lineage genes that were dropped out or not among the 2,000 genes used.
- With a cell type absent from training, every model labels most of those cells confidently as something
  else; the rejection threshold mostly flags ambiguity between known T-cell subtypes."""),
]


def main():
    nb = nbformat.v4.new_notebook()
    nb.cells = [nbformat.v4.new_markdown_cell(src) if kind == "md" else nbformat.v4.new_code_cell(src)
                for kind, src in CELLS]
    nb.metadata["kernelspec"] = {"name": "python3", "display_name": "Python 3", "language": "python"}
    NotebookClient(nb, timeout=300, kernel_name="python3",
                   resources={"metadata": {"path": os.path.join(ROOT, "notebook")}}).execute()
    os.makedirs(os.path.join(ROOT, "notebook"), exist_ok=True)
    path = os.path.join(ROOT, "notebook", "walkthrough.ipynb")
    with open(path, "w", encoding="utf-8", newline="\n") as f:
        nbformat.write(nb, f)
    print("wrote", os.path.relpath(path, ROOT))
    return 0


if __name__ == "__main__":
    sys.exit(main())
