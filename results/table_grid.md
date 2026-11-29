## Cross-protocol grid: median F1 (train on donor 1, test on donor 2)

Diagonal (same protocol, other donor) in bold. Each cell uses its own evaluation classes.

### Logistic regression

| Train \ test | 10Xv2 | Drop-seq | inDrop | Seq-Well | Smart-Seq2 | CEL-Seq2 |
|---|---|---|---|---|---|---|
| 10Xv2 | **0.933** | 0.742 | 0.701 | 0.743 | 0.772 | 0.579 |
| Drop-seq | 0.724 | **0.793** | 0.645 | 0.708 | 0.668 | 0.643 |
| inDrop | 0.823 | 0.803 | **0.797** | 0.805 | 0.851 | 0.708 |
| Seq-Well | 0.862 | 0.607 | 0.635 | **0.782** | 0.699 | 0.624 |

### Linear SVM

| Train \ test | 10Xv2 | Drop-seq | inDrop | Seq-Well | Smart-Seq2 | CEL-Seq2 |
|---|---|---|---|---|---|---|
| 10Xv2 | **0.887** | 0.733 | 0.720 | 0.757 | 0.783 | 0.586 |
| Drop-seq | 0.722 | **0.776** | 0.652 | 0.675 | 0.590 | 0.531 |
| inDrop | 0.834 | 0.782 | **0.798** | 0.778 | 0.840 | 0.754 |
| Seq-Well | 0.852 | 0.594 | 0.692 | **0.788** | 0.782 | 0.604 |

### MLP (mean of 3 seeds)

| Train \ test | 10Xv2 | Drop-seq | inDrop | Seq-Well | Smart-Seq2 | CEL-Seq2 |
|---|---|---|---|---|---|---|
| 10Xv2 | **0.901** | 0.766 | 0.674 | 0.799 | 0.755 | 0.573 |
| Drop-seq | 0.595 | **0.738** | 0.649 | 0.710 | 0.626 | 0.102 |
| inDrop | 0.639 | 0.684 | **0.820** | 0.853 | 0.830 | 0.385 |
| Seq-Well | 0.857 | 0.659 | 0.663 | **0.818** | 0.792 | 0.466 |

### Linear SVM with rejection (% unlabeled in brackets)

| Train \ test | 10Xv2 | Drop-seq | inDrop | Seq-Well | Smart-Seq2 | CEL-Seq2 |
|---|---|---|---|---|---|---|
| 10Xv2 | **0.996 (32)** | 0.896 (46) | 0.879 (42) | 0.902 (42) | 0.919 (58) | 1.000 (88) |
| Drop-seq | 0.857 (75) | **0.896 (44)** | 0.800 (56) | 0.889 (44) | 0.667 (90) | 0.000 (100) |
| inDrop | 0.959 (73) | 0.948 (81) | **0.933 (41)** | 0.965 (43) | 0.000 (99) | 0.000 (100) |
| Seq-Well | 0.781 (59) | 0.824 (51) | 0.759 (41) | **0.892 (43)** | 0.965 (54) | 0.000 (100) |

## Drop against model gap (K10)

| Train → test | Shared classes | Drop LR | Drop SVM | Drop MLP | Mean drop | Model gap |
|---|---|---|---|---|---|---|
| 10Xv2 → inDrop | 9 | +0.233 | +0.167 | +0.227 | +0.209 | 0.045 |
| Seq-Well → Drop-seq | 4 | +0.175 | +0.194 | +0.159 | +0.176 | 0.065 |
| Drop-seq → inDrop | 6 | +0.119 | +0.154 | +0.108 | +0.127 | 0.053 |
| 10Xv2 → Seq-Well | 4 | +0.147 | +0.134 | +0.092 | +0.124 | 0.056 |
| 10Xv2 → Drop-seq | 6 | +0.126 | +0.115 | +0.093 | +0.111 | 0.033 |
| Drop-seq → 10Xv2 | 6 | +0.032 | +0.085 | +0.120 | +0.079 | 0.143 |
| Drop-seq → Seq-Well | 4 | +0.047 | +0.065 | +0.067 | +0.059 | 0.034 |
| inDrop → Drop-seq | 5 | -0.006 | +0.016 | +0.138 | +0.049 | 0.119 |
| Seq-Well → inDrop | 4 | +0.029 | +0.056 | +0.039 | +0.041 | 0.047 |
| inDrop → 10Xv2 | 7 | -0.026 | -0.036 | +0.181 | +0.040 | 0.195 |
| inDrop → Seq-Well | 4 | +0.030 | +0.050 | -0.005 | +0.025 | 0.075 |
| Seq-Well → 10Xv2 | 4 | -0.022 | +0.009 | -0.010 | -0.008 | 0.050 |

Median drop 0.069, median model gap 0.055; the drop exceeds the gap in 6 of 12 pairs.
