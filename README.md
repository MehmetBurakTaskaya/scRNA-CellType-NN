# Do simple classifiers match a neural network at scRNA-seq cell-type annotation?

Work in progress.

A small multilayer perceptron is compared with multinomial logistic regression, a linear SVM (with and
without a rejection option) and nearest-centroid / kNN classifiers on peripheral blood mononuclear cell
(PBMC) single-cell RNA-seq data, first within one protocol and then across protocols. The comparison
follows the benchmark of Abdelaal et al., *Genome Biology* 2019;20:194
([doi:10.1186/s13059-019-1795-z](https://doi.org/10.1186/s13059-019-1795-z)), whose general-purpose
linear SVM matched or beat the single-cell-specific and deep-learning methods it was tested against.
No novelty is claimed; the aim is a leakage-free re-run of that comparison.
