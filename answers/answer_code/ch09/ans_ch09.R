# Chapter 9 answers (R)
# Q1: reverse complement
rev_comp <- function(seq) {
  comp <- chartr("ACGTacgt", "TGCAtgca", seq)
  paste(rev(strsplit(comp, "")[[1]]), collapse = "")
}
rev_comp("ATGCCCGGGTTT")

# Q2: grade() with an optional drop_lowest argument
grade <- function(x, drop_lowest = TRUE) {
  x[is.na(x)] <- 0
  if (drop_lowest) x <- x[-which.min(x)]
  mean(x)
}
student2 <- c(100, NA, 90, 90, 90, 90, 97, 80)
grade(student2); grade(student2, drop_lowest = FALSE)

# Q4/Q5: effect of nstart and of choosing too many clusters
set.seed(42); tmp <- c(rnorm(30, -3), rnorm(30, 3)); x <- cbind(x = tmp, y = rev(tmp))
table(kmeans(x, centers = 5, nstart = 20)$cluster)       # 5 clusters forced on 2 groups
wss <- sapply(1:6, function(k) kmeans(x, centers = k, nstart = 20)$tot.withinss)
round(wss, 1)                                             # elbow at k = 2

# Q10: PCA of USArrests
pca <- prcomp(USArrests, scale. = TRUE)
summary(pca)$importance[2, ]
round(pca$rotation[, 1:2], 3)
png("ch09_q10_biplot_R.png", width = 900, height = 900, res = 130); biplot(pca, cex = 0.6); invisible(dev.off())
