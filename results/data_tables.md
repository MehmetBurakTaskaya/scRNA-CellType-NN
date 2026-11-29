## PbmcBench: cells per sample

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

## PbmcBench: cells per class and sample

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

## PbmcBench: runs inside each sample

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

## Zheng 68K, 11 % subsample (rejection experiment)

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

## Zheng sorted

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
