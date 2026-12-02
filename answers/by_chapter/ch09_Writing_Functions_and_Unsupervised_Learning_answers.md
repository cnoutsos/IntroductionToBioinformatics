# Chapter 9: Writing Functions and Unsupervised Learning

**1. `rev_comp()`.**

```r
rev_comp <- function(seq) {
  comp <- chartr("ACGTacgt", "TGCAtgca", seq)
  paste(rev(strsplit(comp, "")[[1]]), collapse = "")
}
rev_comp("ATGCCCGGGTTT")
## [1] "AAACCCGGGCAT"
```

**2. `grade()` with an optional argument.**

```r
grade <- function(x, drop_lowest = TRUE) {
  x[is.na(x)] <- 0
  if (drop_lowest) x <- x[-which.min(x)]
  mean(x)
}
grade(student2)                        # 91
grade(student2, drop_lowest = FALSE)   # 79.625
```

**3.** Supervised learning trains on labeled examples to predict a known output (e.g., predicting whether a tumor sample is malignant from its expression profile, using samples with known diagnoses). Unsupervised learning finds structure in unlabeled data (e.g., clustering single cells into cell types by expression, or PCA of samples).

**4.** K-means starts from random centers and converges to a *local* minimum of the within-cluster sum of squares, which depends on the start. `nstart` runs the algorithm many times and keeps the best solution. With `nstart = 1` you may get a poor, unstable clustering that changes from run to run. Demonstration (`answers/answer_code/ch09`): for six simulated groups, ten single-start runs gave within-cluster sums of squares between 166 and 495, whereas 20 starts reliably found the best solution (166).

**5.** K-means always returns exactly k clusters, so it will split the two real groups into five artificial sub-clusters (in the example, clusters of 13, 7, 11, 17 and 12 points). Detect the problem with an elbow plot (the within-cluster sum of squares drops sharply only from k = 1 to 2: 1168 → 155 → 127 → 98 …), silhouette scores or gap statistics, by visualizing the clusters (e.g., on a PCA plot), and by checking whether clusters are stable and biologically meaningful.

**6.** Complete linkage defines the distance between clusters as the distance between their *farthest* members, producing compact clusters of similar diameter. Single linkage uses the *closest* pair, so clusters can grow by adding one nearby point at a time — **single linkage** produces long, chain-like clusters ("chaining").

**7.** The largest source of variation is a technical batch effect (library preparation date), larger than the treatment effect. Check whether dates are confounded with treatment. If the design is balanced (each date includes treated and control samples), include batch as a covariate in the model (e.g., `design = ~ batch + condition` in DESeq2) and, for visualization, remove the batch effect (e.g., `limma::removeBatchEffect`, ComBat). If batch and treatment are completely confounded, the effects cannot be separated and the experiment must be redesigned or repeated.

**8.** The data have no dominant low-dimensional structure: variation is spread across many dimensions (many independent sources of variation, or mostly noise). A two-dimensional PCA plot therefore represents the data poorly, and apparent patterns in it should be interpreted cautiously; look at more PCs and the scree plot.

**9.** Loadings are the weights of each original variable (gene) in a principal component. Genes with large absolute loadings on the PC that separates the groups (e.g., PC1) contribute most to that separation; rank genes by absolute loading (`pca$rotation[, 1]` in R, `pca.components_[0]` in scikit-learn) and inspect the top genes; the sign indicates in which direction along the PC the gene is higher.

**10. Try It — USArrests.** PC1 explains 62.0% of the variance and PC2 24.7%. Loadings (R signs; Python gives the opposite, equally valid, sign for PC1):

| Variable | PC1 | PC2 |
|---|---|---|
| Murder | −0.536 | −0.418 |
| Assault | −0.583 | −0.188 |
| UrbanPop | −0.278 | 0.873 |
| Rape | −0.543 | 0.167 |

The three crime variables (**Assault, Rape and Murder**) contribute most, and about equally, to PC1, which is therefore an overall "crime rate" axis; **UrbanPop** dominates PC2 (urbanization). In the biplot, the three crime arrows point in similar directions and UrbanPop points roughly perpendicular to them.

![Answer Figure 9.1: Biplot of the PCA of USArrests (states as points, variable loadings as arrows).](../figures_and_results/ch09_q10_biplot_R.png)
