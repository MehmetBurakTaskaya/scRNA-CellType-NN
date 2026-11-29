## Unseen populations (Zheng 68K rejection subset; threshold 0.7 on the top class probability)

| Left out | Unseen cells | Model | Unseen called Unknown (%) | Known called Unknown (%) | Most unseen cells assigned to |
|---|---|---|---|---|---|
| T cells | 5,310 | Linear SVM + rejection | 11.9 | 8.1 | CD19+ B (69 % of unseen) |
| T cells | 5,310 | Logistic regression | 5.5 | 3.7 | CD19+ B (77 % of unseen) |
| T cells | 5,310 | MLP | 15.1 | 7.3 | CD19+ B (65 % of unseen) |
| CD4+ T cells | 1,235 | Linear SVM + rejection | 76.0 | 57.0 | CD8+ Cytotoxic T (14 % of unseen) |
| CD4+ T cells | 1,235 | Logistic regression | 9.6 | 8.7 | CD8+/CD45RA+ Naive Cytotoxic (44 % of unseen) |
| CD4+ T cells | 1,235 | MLP | 45.1 | 29.8 | CD8+ Cytotoxic T (33 % of unseen) |
| CD4+/CD45RO+ memory | 337 | Linear SVM + rejection | 91.7 | 69.5 | CD8+ Cytotoxic T (7 % of unseen) |
| CD4+/CD45RO+ memory | 337 | Logistic regression | 13.1 | 11.2 | CD8+ Cytotoxic T (38 % of unseen) |
| CD4+/CD45RO+ memory | 337 | MLP | 55.6 | 39.9 | CD4+/CD25 T Reg (22 % of unseen) |
