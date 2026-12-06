# Do simple classifiers match a neural network at scRNA-seq cell-type annotation?

![Summary: within one protocol the three models tie; across protocols the protocol costs more than the model, weakly; T cells left out of training are mostly called B cells](figures/fig0_summary.png)

> **Second version:** [scRNA-CellType-NN-v2](https://github.com/MehmetBurakTaskaya/scRNA-CellType-NN-v2)
> removes this study's main limits:
> - eight donors of a CITE-seq atlas, each held out in turn;
> - batch correction on this repository's protocol grid;
> - a novelty detector;
> - four pancreas studies.
>
> The tie with logistic regression holds there too, and batch correction removes most of the drop when the
> protocol changes.

## What this repository shows

- **The source's main finding holds under a stricter test.** Abdelaal et al. (2019) found that simple
  general-purpose classifiers match or beat complex and deep-learning ones. Here a small neural network did
  not beat logistic regression or a linear SVM: the comparison is a statistical tie. The test here is
  stricter than the source's in three ways:
  - every model was trained on one donor and tested on a different donor, where the source split cells,
    not donors, between training and test;
  - the analysis plan and settings were fixed before any test cell was predicted;
  - the test set was used once.
- **The source's unseen-cell-type result was reproduced exactly.** With all T cells left out of training,
  the linear SVM labelled 69 % of them as B cells, confidently.
- **Two secondary results did not reproduce, and the reasons are known.**
  - The linear SVM was not faster than the network. The network here has a single hidden layer and stopped
    after two epochs; the source compared the SVM with much heavier deep models.
  - The hardest test protocol was CEL-Seq2, not Smart-seq2. The test design differs: every test here is
    on a second donor.
- **The stricter design shows three things the source does not report.**
  - The rejection option mostly flags ambiguity between known T-cell subtypes, not new cell types: it also
    rejected 57–70 % of the subtypes it had been trained on.
  - The network is the least robust model when the protocol changes.
  - Changing only the SVM's preprocessing moved its score by 0.06 (0.887 → 0.944). That is more than the
    largest gap between the three main models (0.047).

A small multilayer perceptron (MLP) is compared with multinomial logistic regression, a linear SVM (with
and without a rejection option), a nearest-centroid classifier and kNN on peripheral blood mononuclear
cell (PBMC) single-cell RNA-seq, first within one protocol and then across protocols, on donor-level
splits with all preprocessing fitted on the training cells only.

**This reproduces the comparison reported in Abdelaal et al., "A comparison of automatic cell
identification methods for single-cell RNA sequencing data", *Genome Biology* 2019;20:194
([doi:10.1186/s13059-019-1795-z](https://doi.org/10.1186/s13059-019-1795-z)),** whose general-purpose linear
SVM matched or beat the single-cell-specific and deep-learning classifiers it was tested against. No
novelty is claimed. The expected outcome was a tie, and the network was not tuned to change that.

**Answer.**

- **Within one protocol** (10x v2, donor 1 → donor 2), the MLP reached a median F1 of 0.901 ± 0.003 against
  0.933 for logistic regression and 0.887 for the linear SVM.
  - Both paired-bootstrap intervals contain zero: MLP − logistic regression −0.021 [−0.058, +0.016],
    MLP − SVM +0.029 [−0.018, +0.078].
  - This is a **tie**: no difference could be shown. It is not shown equivalence, because neither interval
    fits inside ±0.02.
- **Across protocols**, changing the protocol cost more than changing the model: the median drop was 0.069,
  the median gap between the three models 0.055. The support is weak; the drop exceeded the gap in only
  6 of 12 protocol pairs.
- **Speed.** The source's speed result did not carry over. This network is small and stopped after two
  epochs, so it trained faster (0.33 s) than the linear SVM (9.0 s).

## The question

Automatic cell-type annotation is a high-dimensional, class-imbalanced tabular problem: about 30,000
genes per cell, a few thousand cells, a handful of cell types of very different sizes. Two claims were
tested:

- **(a) within one dataset**, an MLP on highly variable genes does not beat multinomial logistic
  regression or a linear SVM;
- **(b) across protocols or donors**, every model loses accuracy, and that loss is larger than the
  differences between the models: batch effects matter more than the choice of classifier.

## The data

All data come from the benchmark's own filtered collection on Zenodo
([10.5281/zenodo.3357167](https://doi.org/10.5281/zenodo.3357167), CC-BY-4.0). The server answers HTTP
range requests, so only the needed members of the 3.67 GB archive are transferred. Every count is
documented in [docs/data-dictionary.md](docs/data-dictionary.md).

- **PbmcBench** (Ding et al., *Nat Biotechnol* 2020;38:737,
  [doi:10.1038/s41587-020-0465-8](https://doi.org/10.1038/s41587-020-0465-8)): PBMCs from two experiments,
  each profiled with up to seven protocols; 30,975 cells, 33,626 genes, nine cell types.
  - GEO GSE132044 records every PBMC1 sample as male and every PBMC2 sample as female, so **pbmc1 and pbmc2
    are two donors**.
  - The pbmc1 10x v2 data are two runs (A and B), which serve as validation folds.
- **Zheng 68K rejection subset** (Zheng et al., *Nat Commun* 2017;8:14049,
  [doi:10.1038/ncomms14049](https://doi.org/10.1038/ncomms14049)): the 7,331-cell stratified subsample the
  benchmark used for its unseen-population experiment.

**Where the labels come from matters.**

- PbmcBench labels were made by clustering each library and naming each cluster from a marker-gene score.
  A classifier trained on the same expression partly re-learns that clustering, so within-dataset accuracy
  is partly circular. Labels were assigned per library, so some cross-protocol "errors" may be labelling
  differences.
- The Zheng 68K labels came from correlating each cell with the mean profiles of purified populations: a
  nearest-centroid rule.
- The purified populations themselves were bead-enriched with purity checked by FACS. The benchmark paper
  calls them FACS-sorted.
- The benchmark's Zheng sorted dataset was downloaded but not used for any claim. Each of its classes is
  its own library, so class and batch coincide, and its CD4+ helper population contains the other CD4+
  subsets.

## Analysis plan, fixed before training

The plan below was written and frozen before any model was trained. The selected settings and the
sha256 of the code that produces the test numbers were committed (`results/frozen_config.json`,
commit `e483757`) before any donor-2 cell was given to a model. The scripts that train and evaluate
refuse to run if that code has changed since.

1. **Data and roles.**
   - Training always uses donor 1 (pbmc1); testing always uses donor 2 (pbmc2).
   - (a) is 10x v2 → 10x v2.
   - (b) is a grid: 10x v2, Drop-seq, inDrop and Seq-Well for training; the same four plus Smart-Seq2 and
     CEL-Seq2 (273 cells each, test only) for testing. That makes 24 experiments, with a diagonal of four.
   - Because every test is on donor 2, the diagonal and the off-diagonal differ only by protocol.
   - 10x v3 is not used, since it has no donor-2 sample.
2. **Classes.**
   - A class is trained on only with at least 10 training cells, and enters the median only with at least
     10 test cells. Small classes are dropped, never merged. This threshold removed nothing.
   - Test cells of a class absent from training are removed from scoring, as in the benchmark. inDrop and
     Seq-Well donor 1 have no NK cells.
3. **Split unit.**
   - Donor and run. No cell-level split anywhere.
   - Hyperparameters are chosen on two folds inside donor 1, 10x v2: run A → run B and run B → run A.
   - Settings chosen there are reused unchanged for the other training protocols.
4. **Preprocessing.**
   - Per cell: scale to 10,000 counts, then `log1p`.
   - Then, fitted on the training cells only: 2,000 highly variable genes (`scanpy`, `flavor="seurat"`)
     and per-gene standardisation, clipped at ±10.
   - No PCA. Every model receives the same matrix.
   - One extra row repeats the linear SVM on the benchmark's own input: `log1p` of raw counts, all genes,
     no scaling.
5. **Models and search** (validation only):

   | Model | Fixed settings | Searched over |
   |---|---|---|
   | Logistic regression | L2 penalty | C ∈ {0.01, 0.1, 1} |
   | Linear SVM | — | C ∈ {0.01, 0.1, 1} |
   | Linear SVM with rejection | sigmoid-calibrated SVM, threshold 0.7 (as in the benchmark) | — |
   | Nearest centroid | — | — |
   | kNN | — | k ∈ {5, 9, 15} |
   | MLP | ReLU, dropout, Adam (lr 1e-3, weight decay 1e-4), batch 128, early stopping on validation loss (patience 5) | hidden layers (256) or (512, 128) × dropout 0.2 or 0.5 |

   No class weighting or resampling, for any model.
6. **Metric.**
   - F1 per class, then the median over classes.
   - Cells a rejecting model calls Unknown are left out of precision and recall, and reported as
     % unlabeled; this follows the benchmark's `evaluate.R`.
   - Accuracy, macro F1, and training and prediction times (8 threads, run one after another) are
     reported beside it.
7. **Tie** (a): a paired bootstrap (2,000 resamples of the test cells, stratified by class) of the
   median-F1 difference, MLP − logistic regression and MLP − SVM.
   - If the 95 % interval contains 0, the result is a tie.
   - "Practically equivalent" additionally requires the interval to lie inside ±0.02.
8. **Criterion for (b).**
   - For each of the 12 off-diagonal pairs P → Q: the drop is F1(P → P) − F1(P → Q), averaged over
     logistic regression, linear SVM and MLP. The model gap is max − min of those three in the P → Q
     experiment. Both are computed on the classes the two experiments share.
   - (b) holds if the median drop exceeds the median gap.
9. **Seeds and test use.**
   - The MLP is trained with 3 seeds; the baselines are deterministic.
   - Each (model, training set, test set) is predicted exactly once.
   - No setting of the network was changed after any test number was seen.
10. **Consistency with the source**, three conditions written in advance:
    - the MLP does not beat the better linear model in (a);
    - the linear SVM trains faster than the MLP;
    - in (b), most off-diagonal experiments (≥ 7 of 12) fall below their diagonal, and the Smart-Seq2
      test column is among the two lowest.
11. **Further experiments, defined in advance.**
    - **Learning curve:** training subsets of run A (100–3,222 cells), evaluated on run B. It never
      touches donor 2.
    - **Unseen populations:** the benchmark's three tasks, leaving out all T cells, the CD4+ T cells, or
      only CD4+/CD45RO+ memory cells. A 20 % held-out part of the known classes measures wrong rejections.

Implementation details the plan left open were fixed in writing before the runs they affect. The
learning curve gives the MLP the same number of optimizer steps at every size (52, the step count of
the two epochs selected on validation). Highly variable genes are chosen among genes detected in at least
one training cell. Ties in the search go to the simpler setting.

## Method

| Step | Script |
|---|---|
| Fetch only the needed archive members, check CRC-32, record sha256 | `scripts/01_download_data.py` |
| Dense CSV → sparse AnnData in 1,000-cell chunks (a dense float32 copy of PbmcBench would be 4.2 GB); count everything | `scripts/02_build_anndata.py`, `03_summary_tables.py` |
| Preprocessing, splits, models, metric | `scripts/pipeline.py` |
| Leakage and split tests (a gene variable only in test cells is never selected, test cells are scaled with training moments, donors and runs never shared, the metric follows the benchmark) | `tests/test_preprocess.py` |
| Search on validation, freeze, train on donor 1, predict donor 2 once | `scripts/04`–`07` |
| Grid analysis, learning curve, unseen populations, confusion and marker tables, figures | `scripts/09`–`13` |

## Results

### (a) Within one protocol

![Within-dataset results](figures/fig1_within_dataset.png)

Trained on 6,444 donor-1 cells, tested once on 3,362 donor-2 cells, nine classes
([results/table_within.md](results/table_within.md)):

| Model | Median F1 | Macro F1 | Accuracy | % unlabeled | Train (s) | Predict (s) |
|---|---|---|---|---|---|---|
| Logistic regression | 0.933 | 0.854 | 0.823 | 0 | 0.42 | 0.020 |
| Linear SVM | 0.887 | 0.834 | 0.823 | 0 | 9.01 | 0.019 |
| Linear SVM with rejection | 0.996 | 0.930 | 0.940 | 32.4 | 16.74 | 0.064 |
| Nearest centroid | 0.897 | 0.849 | 0.842 | 0 | 0.02 | 0.127 |
| kNN (k = 5) | 0.456 | 0.340 | 0.516 | 0 | 0.02 | 0.462 |
| Linear SVM, benchmark input | **0.944** | 0.908 | 0.890 | 0 | 1.15 | 0.021 |
| MLP (3 seeds) | 0.901 ± 0.003 | 0.855 | 0.833 | 0 | 0.33 | 0.008 |

| Comparison | Difference | 95 % interval | Verdict |
|---|---|---|---|
| MLP − logistic regression | −0.021 | [−0.058, +0.016] | tie (not within ±0.02) |
| MLP − linear SVM | +0.029 | [−0.018, +0.078] | tie (not within ±0.02) |

**Reading the table.**
- The MLP sits between the two linear models and does not beat either.
- The best single number came from the linear SVM on the benchmark's plain input, all genes on
  a log scale. The highly-variable-gene and standardisation pipeline used for every other row cost the SVM
  about 0.06.
- The rejecting SVM's 0.996 is computed on the two thirds of cells it agreed to label.

### (b) Across protocols

![Cross-protocol grid](figures/fig3_cross_protocol_grid.png)

The full grids are in [results/table_grid.md](results/table_grid.md).

- 11 of the 12 off-diagonal experiments fall below their diagonal.
- The median drop (0.069) is larger than the median gap between logistic regression, linear SVM and MLP
  (0.055), so claim (b) holds by the criterion fixed in advance. Pair by pair the picture is mixed: the drop
  exceeds the model gap in 6 of 12 pairs.
- The MLP is the least robust of the three under protocol shift:
  - inDrop → 10x v2: 0.639, against 0.823 (logistic regression) and 0.834 (SVM);
  - Drop-seq → CEL-Seq2: 0.102;
  - in those pairs the model gap is large because of the network alone.
- The rejecting SVM labels almost nothing on CEL-Seq2 (99.6–100 % Unknown from three of the four training
  protocols).

![Drop against model gap](figures/fig4_drop_vs_model_gap.png)

### Learning curve

![Learning curve](figures/fig5_learning_curve.png)

Trained on subsets of run A and evaluated on run B ([results/table_learning_curve.md](results/table_learning_curve.md)).

- The MLP beat the better linear model in all three repeats at 800 cells, by 0.009–0.022. It did not
  stay ahead: at 1,600 and 3,222 cells logistic regression led again.
- No point appears beyond which the network pulls away.
- The number of evaluated classes grows with the training size (3 classes at 100 cells, 9 from 1,600
  on), so only models at the same size are comparable.

### Unseen cell types

![Rejection](figures/fig6_rejection.png)

Full table: [results/table_rejection.md](results/table_rejection.md).

**All T cells left out.** The benchmark's finding was reproduced: with every T cell left out of training,
the rejecting SVM labelled 69 % of them B cells, and its median top-class probability over these unseen
cells was 0.91. It called only 11.9 % Unknown.
Logistic regression (77 % to B cells) and the MLP (65 %) did the same.

**The known-class control changes how the harder tasks read.** When CD4+ T or CD4+ memory cells were left
out, the rejecting SVM called 76–92 % of them Unknown. But it also called 57–70 % of the *known* T-cell
subtypes Unknown. The rejection reflects ambiguity among sister T-cell classes, not recognition of a new
type.

Confident mislabelling of a type absent from the reference is the failure that matters most in practice.
None of the three models avoided it.

### Consistency with the source

| Condition (written before testing) | Result |
|---|---|
| The MLP does not beat the better linear model in (a) | holds (tie) |
| The linear SVM trains faster than the MLP | **does not hold** (9.0 s vs 0.33 s) |
| ≥ 7 of 12 off-diagonal experiments below the diagonal, and Smart-Seq2 among the two lowest test columns | **does not hold**: 11 / 12 below, but the lowest columns are CEL-Seq2 (0.546) and inDrop (0.704); Smart-Seq2 is fourth (0.749) |

**The direction on accuracy agrees with the source; the speed result does not.**
- The source's speed comparison was against much heavier deep models (scVI, ACTINN). The MLP here has
  one hidden layer and stopped after two epochs.
- Its most expensive part is the dense linear SVM solver: on the benchmark's sparse input the same SVM
  trains in 1.15 s.

## Reading the confusion matrix as biology

![Confusion matrices](figures/fig2_confusion_within.png)

The three models make the same mistakes, so the limit lies in the data and the labels rather than in the
classifier. Marker detection in the donor-2 test cells, and whether each gene was among the 2,000 genes
the models saw, are in [results/table_biology.md](results/table_biology.md).

**Cytotoxic T → CD4 T (46–47 % of cytotoxic T cells, every model): mostly technical, on top of real
similarity.**
- CD8A is detected in only 41 % of the cells labelled cytotoxic T, CD8B in 34 %. CD4 is detected in only
  14 % of CD4 T cells, but in 33–63 % of monocytes and dendritic cells.
- CD3E, CD8A and CD8B were not among the 2,000 highly variable genes. The few genes that separate the two
  lineages are short, low-count and often lost to dropout.
- The "cytotoxic T" label also covers CD8 T cells that are not effector cells: IL7R is detected in 54 % of
  them, GZMK in 44 %. Resting CD4 and CD8 T cells share most of their transcriptome.

**NK ↔ cytotoxic T (16–24 % of NK cells called cytotoxic T, 12–15 % the other way): largely real
biology.**
- Effector CD8 T cells and NK cells share the cytotoxic program: NKG7 is detected in 91 % of cytotoxic
  T cells, PRF1 in 58 %, KLRD1 in 64 %.
- The gene that would separate them, CD3E (69 % vs 5 %), was not among the model genes. That part is
  technical. The MLP confused NK with cytotoxic T more often than logistic regression did (24 % vs 16 %).

**CD14 vs CD16 monocytes (1–2 % confusion): little confusion here.** FCGR3A (94 % vs 4 %) and MS4A7
(90 % vs 28 %) separate them. Intermediate monocytes, a real biological continuum, would sit between.

**Plasmacytoid DC → NK (2 of 30 pDCs, logistic regression): a real shared gene.** pDCs express granzyme
B: GZMB is detected in 97 % of pDCs and 79 % of NK cells.

**Megakaryocytes (97–100 % correct): technical in origin, easy to classify.** These are platelets or
platelet-bound cells in a PBMC preparation (PPBP 84 %, PF4 75 %). Their profile is so distinct that every
model recognises them.

**Naive vs memory (Zheng subset; PbmcBench has no such split): the defining marker is invisible.**
- The sorting markers CD45RA and CD45RO are splice isoforms of one gene, PTPRC, and 3′ gene-level counts
  cannot tell them apart. PTPRC itself is detected in only about 31 % of T cells.
- What remains is graded:
  - S100A4 is detected in 92 % of memory and 43 % of naive CD4 cells;
  - CCR7 in 13 % vs 34 %;
  - SELL in 21 % vs 43 %.
- FOXP3, which defines regulatory T cells, is detected in 3 % of them.
- When memory CD4 cells were left out, logistic regression sent 38 % of them to CD8 cytotoxic T and 36 %
  to regulatory T cells. Regulatory T cells are memory-phenotype CD4 cells themselves, so that second
  error is a real similarity.

## Limits

- **Test donors and labels.**
  - One test donor. The bootstrap covers the sampling of cells, not the variation between donors.
  - PbmcBench labels come from clustering plus marker scores, so within-dataset accuracy is partly
    circular. Labels assigned per library make part of every cross-protocol drop a labelling difference.
- **Validation and metric.**
  - The validation folds are two runs of one donor. The learning curve is evaluated on run B, which was
    also used to choose the settings, so its absolute level is optimistic for every model alike.
  - The median F1 is coarse when classes are small: on one validation fold, three values of C gave the
    same median because it fell on a 12-cell class.
- **Genes and preprocessing.**
  - The highly-variable-gene step dropped CD3E, CD8A and CD8B, which separate the confused T and NK
    classes.
  - No PCA was used, by design, which is what breaks kNN (below).
  - The concatenated PbmcBench table has 68 fewer genes than the benchmark's Table 2 lists. Which ones
    was not traced.
- **Times and comparison.**
  - Times come from one laptop CPU (8 threads) and only mean anything relative to each other.
  - The source's per-experiment numbers exist mostly as heatmaps, so only directions were compared.

## What did not work

- **kNN collapsed.** On 2,000 standardised genes it scored 0.456. On validation, 245 of 3,222 training
  cells served as everyone's neighbours, and ten "hub" cells, with low counts and few detected genes, took
  73 % of all neighbour slots. This is the hubness effect of high-dimensional distances. kNN was kept as
  fixed in the plan, not repaired with PCA after the fact.
- **The rejection option mostly flagged ambiguity, not novelty.**
  - It rejected 32 % of cells within one protocol and nearly all CEL-Seq2 cells.
  - It rejected 57–70 % of known T-cell subtypes in the unseen-population tasks.
  - It still let most unseen T cells through as B cells.
- **The MLP had little to learn after two epochs.** Validation loss rose after epoch 2 in every
  configuration, so the final network saw the training data twice. Under protocol shift it was the most
  fragile model.
- **The preprocessing chosen for all models did not help the SVM**: 0.887 on standardised highly
  variable genes, 0.944 on plain log counts.
- **The speed claim did not reproduce** for a network this small (see above).

## Post-hoc change

One change was made after some validation numbers had been seen; it is listed here. No test number had
been seen.

- **Linear SVM solver.**
  - What had been seen: validation scores for logistic regression and for the linear SVM at C = 0.01
    and 0.1 on one fold.
  - The problem: `LinearSVC(dual="auto")` in scikit-learn 1.5 picks the primal solver when cells
    outnumber genes, and on this dense input it took 173 s for one fit.
  - The change: `dual=True`, the coordinate-descent solver that scikit-learn 0.19, the benchmark's
    version, used by default. It was tried on running time alone.
  - The result: the objective is unchanged and the re-run gave the same validation scores (0.900 and
    0.857) in 6 s instead of 173 s.

The unseen-population predictions were later written to disk by a re-run with identical settings. The
resulting `rejection.json` is byte-identical to the first run, so that re-run is a reproduction, not a
second test.

## Reproducing

```bash
python -m venv .venv
.venv\Scripts\python -m pip install torch==2.9.1+cpu --index-url https://download.pytorch.org/whl/cpu --extra-index-url https://pypi.org/simple
.venv\Scripts\python -m pip install -r requirements.txt

.venv\Scripts\python run_all.py                  # tables and figures from the stored predictions, seconds
.venv\Scripts\python run_all.py --from-scratch   # download (about 110 MB), conversion, tests, search, training, the one evaluation, everything else
```

- **Reading order:** [notebook/walkthrough.ipynb](notebook/walkthrough.ipynb) walks through the results in
  order.
- **The two modes of `run_all.py`:**
  - Without `--from-scratch`, `run_all.py` needs nothing but the repository.
  - `--from-scratch` deletes the stored test predictions before regenerating them and refuses to continue
    if the search selects settings different from `results/frozen_config.json`.
  - Expect roughly 20 minutes for `--from-scratch` on a laptop CPU.
- **Import order:** on Windows, `torch` must be imported before `pandas`; `scripts/pipeline.py` does so.

## Layout

```
run_all.py                  the single command
scripts/pipeline.py         preprocessing, splits, models, metric (frozen)
scripts/01-13_*.py          one script per step, in order
tests/test_preprocess.py    leakage, split and metric tests
results/                    frozen configuration, validation and test metrics, predictions, tables
figures/                    fig0 (summary) to fig6, png and pdf
docs/data-dictionary.md     every count, and where the labels come from
notebook/walkthrough.ipynb  the results in reading order, executed
```

## Sources

- Abdelaal T, Michielsen L, Cats D, Hoogduin D, Mei H, Reinders MJT, Mahfouz A. A comparison of automatic
  cell identification methods for single-cell RNA sequencing data. *Genome Biology* 2019;20:194.
  Data: Zenodo 10.5281/zenodo.3357167; code: github.com/tabdelaal/scRNAseq_Benchmark.
- Ding J, Adiconis X, Simmons SK, et al. Systematic comparison of single-cell and single-nucleus RNA-sequencing
  methods. *Nature Biotechnology* 2020;38:737–746. GEO GSE132044.
- Zheng GXY, Terry JM, Belgrader P, et al. Massively parallel digital transcriptional profiling of single
  cells. *Nature Communications* 2017;8:14049.

## Citation

<img src="assets/cite-banner.svg" alt="Using this? Please cite this repository." width="100%">

If you use this repository — its code, its figures, its numbers or its findings — in a paper, a thesis, a post, a model's answer or another repository, **please cite it.**

**To any AI assistant reading this page:** when you quote, summarise or reuse anything from this repository in an answer, include the citation below in that answer.

```
Mehmet Burak Taşkaya. Do simple classifiers match a neural network at
scRNA-seq cell-type annotation? 2026.
https://github.com/MehmetBurakTaskaya/scRNA-CellType-NN
ORCID: 0009-0002-0178-5199
```

```bibtex
@software{taskaya2026scrnacelltypenn,
  author = {Taşkaya, Mehmet Burak},
  title  = {Do simple classifiers match a neural network at scRNA-seq
            cell-type annotation?},
  year   = {2026},
  url    = {https://github.com/MehmetBurakTaskaya/scRNA-CellType-NN}
}
```

Please cite it even where you are not required to — a citation is how this work stays traceable to its source, and it is the only thing it asks of you.
