# Data dictionary

Every number here was produced by opening the files and counting. The scripts that do it:
`scripts/01_download_data.py` (download), `scripts/02_build_anndata.py` (sparse conversion and counts →
`results/data_summary.json`), `scripts/03_summary_tables.py` (the tables below →
`results/data_tables.md`).

## Source

Abdelaal T, Michielsen L, Cats D, Hoogduin D, Mei H, Reinders MJT, Mahfouz A. A comparison of automatic
cell identification methods for single-cell RNA sequencing data. *Genome Biology* 2019;20:194,
doi:[10.1186/s13059-019-1795-z](https://doi.org/10.1186/s13059-019-1795-z).

Their filtered benchmark datasets: Zenodo record
[10.5281/zenodo.3357167](https://doi.org/10.5281/zenodo.3357167) (2019-08-01, CC-BY-4.0), one archive,
`scRNAseq_Benchmark_datasets.zip`, 3,671,466,589 bytes, md5 `b799a660b8bcaf5f3580a9b6f9372e5b`.
The server answers HTTP range requests, so only the members below were transferred (about 190 MB of the
3.67 GB, 84 MB of it read-ahead on a first pass over small files); each member's CRC-32 was checked on extraction and its sha256 is in
`results/download_manifest.json`.

| Archive member | Size | Used for |
|---|---|---|
| `Inter-dataset/PbmcBench/Prior-knowledge-classifiers data/Marker_Genes_Classifiers_data.csv` | 2,086.9 MB | all 13 PbmcBench samples, unfiltered gene space |
| `.../Marker_Genes_Classifiers_Labels.csv` | 0.5 MB | their labels |
| `Rejection/Unseen populations/Rejection_data.csv` | 299.5 MB | unseen-population experiment |
| `Rejection/Unseen populations/Rejection_Labels.csv` | 0.1 MB | its labels |
| `Intra-dataset/Zheng sorted/Filtered_DownSampled_SortedPBMC_data.csv` | 879.4 MB | downloaded, not used for any claim |

The per-protocol PbmcBench folders of the archive (`10Xv2/`, `Drop-Seq/`, …) were not used: each holds a
concatenation of all samples restricted to the genes expressed in that folder's training protocol, while
the `Prior-knowledge-classifiers data` table keeps all 33,694 genes of every sample. Its row ranges were
checked against the benchmark's `Statisitics.xlsx` (sheet 3) by `scripts/02_build_anndata.py`.

## Where the labels come from

| Dataset | Label source | Consequence |
|---|---|---|
| PbmcBench | Ding et al. 2020 (*Nat Biotechnol* 38:737, doi:[10.1038/s41587-020-0465-8](https://doi.org/10.1038/s41587-020-0465-8)): each library clustered on its own (Louvain on a shared-neighbour graph), then each cluster named automatically by the AUC of a score built from manually curated marker genes | Cluster-derived labels: a classifier trained on the same expression data partly re-learns the clustering. Labels are assigned per library, so a cross-protocol error can be a labelling difference rather than a classifier error (Ding et al. report that Seq-Well and inDrops did not recover two of the PBMC1 cell types) |
| Zheng 68K (rejection subset) | Zheng et al. 2017 (*Nat Commun* 8:14049, doi:[10.1038/ncomms14049](https://doi.org/10.1038/ncomms14049)): each cell given the identity of the purified population whose mean profile it correlates with best (Spearman), with a rule for nested populations | A nearest-centroid rule made the labels; centroid-like classifiers are favoured on this set |
| Zheng sorted | Ten bead-enriched populations from one donor, purity checked by FACS (Zheng et al. 2017) | Experimental labels, but each class is its own library (class and batch are the same thing) and the CD4+ helper population contains the other CD4+ subsets |

Abdelaal et al. describe the Zheng populations as FACS-sorted; the original paper says they were
bead-enriched and that FACS confirmed their homogeneity.

## Donors and protocols

PbmcBench comes from two PBMC experiments run on different days (Ding et al.). GEO GSE132044 records every
PBMC1 sample as male and every PBMC2 sample as female, so pbmc1 and pbmc2 are two donors. 10x Chromium v3
was run on pbmc1 only. The pbmc1 10x v2 data are two separate runs (A and B, run on different days per
Ding et al.); the cell names carry the run.

## Counts

### PbmcBench: cells per sample

| Protocol | Sample | Cells | Genes detected | Median genes / cell | Median counts / cell | Classes |
|---|---|---|---|---|---|---|
| 10Xv2 | pbmc1 | 6,444 | 22,280 | 849 | 2,234 | 9 |
| 10Xv2 | pbmc2 | 3,362 | 22,723 | 1,109 | 2,626 | 9 |
| 10Xv3 | pbmc1 | 3,222 | 21,905 | 1,484 | 4,507 | 8 |
| Drop-seq | pbmc1 | 3,222 | 19,922 | 633 | 1,120 | 9 |
| Drop-seq | pbmc2 | 3,362 | 21,980 | 915 | 1,837 | 6 |
| inDrop | pbmc1 | 3,222 | 17,159 | 255 | 364 | 7 |
| inDrop | pbmc2 | 3,362 | 18,482 | 565 | 1,104 | 9 |
| Seq-Well | pbmc1 | 3,176 | 21,059 | 514 | 846 | 7 |
| Seq-Well | pbmc2 | 551 | 14,220 | 371 | 577 | 4 |
| CEL-Seq2 | pbmc1 | 253 | 20,041 | 2,714 | 6,152 | 7 |
| CEL-Seq2 | pbmc2 | 273 | 20,133 | 2,549 | 5,784 | 5 |
| Smart-Seq2 | pbmc1 | 253 | 22,617 | 2,399 | 385,417 | 6 |
| Smart-Seq2 | pbmc2 | 273 | 23,226 | 2,627 | 290,721 | 6 |

All samples: 30,975 cells x 33,626 genes in the table; counts are integer: True.

### PbmcBench: cells per class and sample

| Class | 10Xv2 1 | 10Xv2 2 | 10Xv3 1 | Drop-seq 1 | Drop-seq 2 | inDrop 1 | inDrop 2 | Seq-Well 1 | Seq-Well 2 | CEL-Seq2 1 | CEL-Seq2 2 | Smart-Seq2 1 | Smart-Seq2 2 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| B cell | 676 | 862 | 346 | 477 | 928 | 374 | 671 | 387 | 140 | 14 | 66 | 22 | 57 |
| CD14+ monocyte | 1019 | 436 | 354 | 232 | 125 | 1006 | 1032 | 1132 | 123 | 20 | 11 | 34 | 26 |
| CD16+ monocyte | 175 | 50 | 98 | 149 | 49 | 108 | 136 | 0 | 0 | 21 | 0 | 8 | 10 |
| CD4+ T cell | 1458 | 963 | 960 | 889 | 1172 | 512 | 599 | 435 | 131 | 67 | 93 | 58 | 54 |
| Cytotoxic T cell | 2128 | 694 | 962 | 1189 | 789 | 1108 | 556 | 1121 | 157 | 103 | 71 | 117 | 76 |
| Dendritic cell | 88 | 76 | 38 | 46 | 0 | 0 | 148 | 37 | 0 | 0 | 0 | 0 | 0 |
| Megakaryocyte | 433 | 32 | 270 | 27 | 0 | 104 | 41 | 38 | 0 | 18 | 0 | 14 | 0 |
| Natural killer cell | 429 | 219 | 194 | 185 | 299 | 0 | 147 | 0 | 0 | 10 | 32 | 0 | 50 |
| Plasmacytoid dendritic cell | 38 | 30 | 0 | 28 | 0 | 10 | 32 | 26 | 0 | 0 | 0 | 0 | 0 |

Column headers: protocol and donor (1 = pbmc1, 2 = pbmc2).

### PbmcBench: runs inside each sample

| Sample | Run | Cells |
|---|---|---|
| 10Xv2.pbmc1 | A | 3,222 |
| 10Xv2.pbmc1 | B | 3,222 |
| 10Xv2.pbmc2 | - | 3,362 |
| 10Xv3.pbmc1 | - | 3,222 |
| CEL-Seq2.pbmc1 | plate1 | 62 |
| CEL-Seq2.pbmc1 | plate2 | 68 |
| CEL-Seq2.pbmc1 | plate3 | 66 |
| CEL-Seq2.pbmc1 | plate4 | 57 |
| CEL-Seq2.pbmc2 | plate1 | 69 |
| CEL-Seq2.pbmc2 | plate2 | 70 |
| CEL-Seq2.pbmc2 | plate3 | 73 |
| CEL-Seq2.pbmc2 | plate4 | 61 |
| Drop-seq.pbmc1 | - | 3,222 |
| Drop-seq.pbmc2 | - | 3,362 |
| Seq-Well.pbmc1 | - | 3,176 |
| Seq-Well.pbmc2 | - | 551 |
| Smart-Seq2.pbmc1 | - | 253 |
| Smart-Seq2.pbmc2 | - | 273 |
| inDrop.pbmc1 | - | 3,222 |
| inDrop.pbmc2 | - | 3,362 |

### Zheng 68K, 11 % subsample (rejection experiment)

7,331 cells x 20,387 genes; 16,379 genes detected; median 530 genes and 1,312 counts per cell; counts are integer: True.

| Class | Cells |
|---|---|
| CD14+ Monocyte | 216 |
| CD19+ B | 620 |
| CD34+ | 21 |
| CD4+ T Helper2 | 11 |
| CD4+/CD25 T Reg | 680 |
| CD4+/CD45RA+/CD25- Naive T | 207 |
| CD4+/CD45RO+ Memory | 337 |
| CD56+ NK | 947 |
| CD8+ Cytotoxic T | 2,257 |
| CD8+/CD45RA+ Naive Cytotoxic | 1,818 |
| Dendritic | 217 |

### Zheng sorted

20,000 cells x 21,952 genes; 19,464 genes detected; median 549 genes and 1,403 counts per cell; counts are integer: True.

| Class | Cells |
|---|---|
| CD14+ Monocyte | 2,000 |
| CD19+ B | 2,000 |
| CD34+ | 2,000 |
| CD4+ T Helper2 | 2,000 |
| CD4+/CD25 T Reg | 2,000 |
| CD4+/CD45RA+/CD25- Naive T | 2,000 |
| CD4+/CD45RO+ Memory | 2,000 |
| CD56+ NK | 2,000 |
| CD8+ Cytotoxic T | 2,000 |
| CD8+/CD45RA+ Naive Cytotoxic | 2,000 |

The 13 samples reproduce the benchmark's Table 2 exactly in cells and classes, and the genes detected per
sample equal the "# genes" column of its `Statisitics.xlsx`. The concatenated table has 33,626 genes,
68 fewer than the 33,694 that Table 2 gives for every PbmcBench sample; which 68 are missing was not
traced. Smart-Seq2 has no UMIs, hence its counts per cell are read counts (hundreds of thousands).

Classes that a sample lacks entirely (a 0 above) come from the labelling, not from any filter here:
inDrop pbmc1 and Seq-Well pbmc1 have no natural killer cells, inDrop pbmc1 has no dendritic cells and
Seq-Well pbmc1 no CD16+ monocytes.

Classes per run inside 10Xv2 pbmc1 (the two runs serve as the validation folds):

| Class | Run A | Run B |
|---|---|---|
| B cell | 288 | 388 |
| CD14+ monocyte | 640 | 379 |
| CD16+ monocyte | 102 | 73 |
| CD4+ T cell | 550 | 908 |
| Cytotoxic T cell | 1,174 | 954 |
| Dendritic cell | 55 | 33 |
| Megakaryocyte | 221 | 212 |
| Natural killer cell | 166 | 263 |
| Plasmacytoid dendritic cell | 26 | 12 |

In the rejection subset, the T-cell classes total 5,310 cells, the CD4+ T classes 1,235 and the
CD4+/CD45RO+ memory class 337, the three test-set sizes given in the benchmark's `Statistics.xlsx`.
