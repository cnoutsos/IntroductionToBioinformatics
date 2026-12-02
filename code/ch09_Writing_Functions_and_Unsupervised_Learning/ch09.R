# Chapter 9: Writing Functions and Unsupervised Learning
# Code from 'Introduction to Bioinformatics'. Run from inside the datasets/ folder:
#   cd datasets && Rscript ../code/ch09_Writing_Functions_and_Unsupervised_Learning/ch09.R

# ---- Section 9.1 Why write your own functions? ----
name <- function(arg1, arg2 = default) {
  # body
}

# ---- Section 9.1 Why write your own functions? ----
gc_content <- function(seq) {
  bases <- strsplit(toupper(seq), "")[[1]]
  100 * sum(bases %in% c("G", "C")) / length(bases)
}
gc_content("ATGCGCAT")

# ---- Section 9.1 Why write your own functions? ----
student1 <- c(100, 100, 100, 100, 100, 100, 100, 90)
student2 <- c(100, NA, 90, 90, 90, 90, 97, 80)
student3 <- c(90, NA, NA, NA, NA, NA, NA, NA)

# ---- Section 9.1 Why write your own functions? ----
grade <- function(x) {
  # Treat missing homework as zero
  x[is.na(x)] <- 0
  # Drop the lowest score and average the rest
  mean(x[-which.min(x)])
}
grade(student1)
grade(student2)
grade(student3)

# ---- Section 9.1 Why write your own functions? ----
classify_gc <- function(seq, threshold = 60) {
  gc <- gc_content(seq)
  if (gc >= threshold) {
    "GC-rich"
  } else {
    "not GC-rich"
  }
}

# ---- Section 9.1 Why write your own functions? ----
seqs <- c("GCGCGCGG", "ATATTATA", "ATGCATGC")
for (s in seqs) {
  print(classify_gc(s))
}

# ---- Section 9.1 Why write your own functions? ----
sapply(seqs, gc_content)

# ---- Section 9.3 K-means clustering ----
set.seed(42)
tmp <- c(rnorm(30, -3), rnorm(30, 3))
x <- cbind(x = tmp, y = rev(tmp))

km <- kmeans(x, centers = 2, nstart = 20)
km$size
round(km$centers, 2)
plot(x, col = km$cluster + 1, pch = 16)
points(km$centers, col = "blue", pch = 15, cex = 2)

# ---- Section 9.3 K-means clustering ----
wss <- sapply(1:6, function(k) kmeans(x, centers = k, nstart = 20)$tot.withinss)
round(wss, 1)
plot(1:6, wss, type = "b", xlab = "k", ylab = "Total within-cluster SS")

# ---- Section 9.4 Hierarchical clustering ----
hc <- hclust(dist(x))       # dist() computes all pairwise distances
plot(hc)
abline(h = 6, col = "red", lty = 2)
grps <- cutree(hc, k = 2)   # or cutree(hc, h = 6)
table(grps, km$cluster)

# ---- Section 9.5 Dimensionality reduction and PCA ----
set.seed(2)
data <- matrix(nrow = 100, ncol = 10)
colnames(data) <- c(paste0("wt", 1:5), paste0("ko", 1:5))
rownames(data) <- paste0("gene", 1:100)
for (i in 1:100) {
  wt.values <- rpois(5, lambda = sample(10:1000, 1))
  ko.values <- rpois(5, lambda = sample(10:1000, 1))
  data[i, ] <- c(wt.values, ko.values)
}
head(data, 3)

# ---- Section 9.5 Dimensionality reduction and PCA ----
pca <- prcomp(t(data), scale. = TRUE)
summary(pca)$importance[, 1:4]

# ---- Section 9.5 Dimensionality reduction and PCA ----
pca.var.per <- round(pca$sdev^2 / sum(pca$sdev^2) * 100, 1)
plot(pca$x[, 1], pca$x[, 2],
     col = c(rep("red", 5), rep("blue", 5)), pch = 16,
     xlab = paste0("PC1 (", pca.var.per[1], "%)"),
     ylab = paste0("PC2 (", pca.var.per[2], "%)"))
barplot(pca.var.per, names.arg = paste0("PC", 1:10),
        ylab = "Percent variation")

# ---- Section 9.5 Dimensionality reduction and PCA ----
loading_scores <- pca$rotation[, 1]
names(sort(abs(loading_scores), decreasing = TRUE))[1:5]

# ---- Section 9.6 Hands-on: clustering samples and genes of an RNA-seq experiment ----
counts <- read.csv("rnaseq_counts.csv", row.names = 1)
logc <- log2(counts[rowSums(counts) >= 10, ] + 1)
nrow(logc)
pca <- prcomp(t(logc))                           # samples as rows
round(summary(pca)$importance[2, 1:3] * 100, 1)  # % variance
round(pca$x[, 1], 2)
hc <- hclust(dist(t(logc)))                      # cluster the samples
cutree(hc, k = 2)
z <- t(scale(t(logc)))                           # z-score each gene
set.seed(1)
km <- kmeans(z, centers = 3, nstart = 25)        # cluster the genes
split(rownames(z), km$cluster)
