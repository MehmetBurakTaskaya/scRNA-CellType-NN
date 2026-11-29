## Learning curve (validation: train on run A subsamples, evaluate on run B)

| Training cells | Classes | Logistic regression | Linear SVM | MLP | MLP epochs | MLP − best linear (per repeat) |
|---|---|---|---|---|---|---|
| 100 | 3 | 0.761 | 0.838 | 0.797 | 52 | -0.034, -0.052, -0.038 |
| 200 | 6 | 0.753 | 0.838 | 0.803 | 26 | -0.042, -0.030, -0.036 |
| 400 | 7 | 0.812 | 0.918 | 0.800 | 13 | -0.155, -0.149, -0.050 |
| 800 | 8 | 0.871 | 0.851 | 0.885 | 7 | +0.009, +0.012, +0.022 |
| 1,600 | 9 | 0.939 | 0.909 | 0.911 | 4 | -0.056, -0.008, -0.021 |
| 3,222 | 9 | 0.957 | 0.900 | 0.919 | 2 | -0.047, -0.064, +0.000 |

First size at which the MLP beats the better linear model in all three repeats: 800.
