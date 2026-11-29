## Within dataset: 10x v2, donor 1 -> donor 2

Trained on 6,444 cells of donor 1, tested once on 3,362 cells of donor 2; 9 classes in the median.

| Model | Median F1 | Macro F1 | Accuracy | % unlabeled | Train (s) | Predict (s) |
|---|---|---|---|---|---|---|
| Logistic regression | 0.933 | 0.854 | 0.823 | 0.0 | 0.42 | 0.020 |
| Linear SVM | 0.887 | 0.834 | 0.823 | 0.0 | 9.01 | 0.019 |
| Linear SVM with rejection | 0.996 | 0.930 | 0.940 | 32.4 | 16.74 | 0.064 |
| Nearest centroid | 0.897 | 0.849 | 0.842 | 0.0 | 0.02 | 0.127 |
| kNN (k = 5) | 0.456 | 0.340 | 0.516 | 0.0 | 0.02 | 0.462 |
| Linear SVM, benchmark input* | 0.944 | 0.908 | 0.890 | 0.0 | 1.15 | 0.021 |
| MLP (3 seeds) | 0.901 ± 0.003 | 0.855 | 0.833 | 0.0 | 0.33 | 0.008 |

\* log1p of raw counts on all genes, no normalisation, no scaling (the benchmark's input).
Accuracy and F1 leave out the cells a rejecting model calls Unknown. MLP: mean ± sd over seeds; times are medians over seeds.

Paired bootstrap of the median F1 difference (2000 resamples, stratified by class, 95 % interval):

| Comparison | Difference | 95 % interval | Verdict | Inside ±0.02 |
|---|---|---|---|---|
| MLP − logistic regression | -0.021 | [-0.058, +0.016] | tie | no |
| MLP − linear SVM | +0.029 | [-0.018, +0.078] | tie | no |

F1 per class:

| Class | Logistic regression | Linear SVM | Linear SVM with rejection | Nearest centroid | kNN (k = 5) | Linear SVM, benchmark input* | MLP (3 seeds) |
|---|---|---|---|---|---|---|---|
| B cell | 0.988 | 0.974 | 0.998 | 0.994 | 0.590 | 0.992 | 0.991 |
| CD14+ monocyte | 0.977 | 0.979 | 0.996 | 0.956 | 0.850 | 0.977 | 0.961 |
| CD16+ monocyte | 0.933 | 0.887 | 1.000 | 0.862 | 0.000 | 0.949 | 0.896 |
| CD4+ T cell | 0.803 | 0.808 | 0.928 | 0.866 | 0.456 | 0.862 | 0.822 |
| Cytotoxic T cell | 0.501 | 0.522 | 0.683 | 0.516 | 0.470 | 0.707 | 0.540 |
| Dendritic cell | 0.942 | 0.889 | 1.000 | 0.897 | 0.000 | 0.944 | 0.894 |
| Megakaryocyte | 0.912 | 0.873 | 1.000 | 0.933 | 0.512 | 0.886 | 0.941 |
| Natural killer cell | 0.676 | 0.674 | 0.806 | 0.653 | 0.000 | 0.885 | 0.676 |
| Plasmacytoid dendritic cell | 0.949 | 0.900 | 0.957 | 0.968 | 0.182 | 0.967 | 0.978 |
