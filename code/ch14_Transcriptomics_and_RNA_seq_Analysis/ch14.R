# Chapter 14: Transcriptomics and RNA-seq Analysis
# Code from 'Introduction to Bioinformatics'. Run from inside the datasets/ folder:
#   cd datasets && Rscript ../code/ch14_Transcriptomics_and_RNA_seq_Analysis/ch14.R

# ---- Section 14.4 From FASTQ to counts: the analysis pipeline ----
# (illustrative - needs extra data, software, a GPU or a slow remote service)
# fc <- read.delim("counts/gene_counts.txt", comment.char = "#", check.names = FALSE)
# counts <- as.matrix(fc[, 7:ncol(fc)]); rownames(counts) <- fc$Geneid

# ---- Section 14.5 Normalization ----
counts <- as.matrix(read.csv("rnaseq_counts.csv", row.names = 1))
cpm <- t(t(counts) / colSums(counts)) * 1e6
round(cpm[c("GENE005", "GENE016"), ], 0)
counts <- counts[rowSums(counts) >= 10, ]
ref <- rowMeans(log(counts))                       # log geometric mean per gene
ok  <- is.finite(ref)
sf  <- apply(counts[ok, ], 2, function(x) exp(median(log(x) - ref[ok])))
round(sf, 3)

# ---- Section 14.6 Statistical testing for differential expression ----
p <- c(0.001, 0.008, 0.039, 0.041, 0.042, 0.06, 0.074, 0.205, 0.212, 0.216)
round(p.adjust(p, method = "BH"), 3)

# ---- Section 14.7 Differential expression in R and Python with DESeq2 ----
library(DESeq2)
counts <- as.matrix(read.csv("rnaseq_counts.csv", row.names = 1))
coldata <- data.frame(row.names = colnames(counts),
                      condition = factor(rep(c("control", "treated"), each = 3),
                                         levels = c("control", "treated")))
coldata

# ---- Section 14.7 Differential expression in R and Python with DESeq2 ----
dds <- DESeqDataSetFromMatrix(countData = counts, colData = coldata,
                              design = ~ condition)
dds <- dds[rowSums(counts(dds)) >= 10, ]   # remove genes with very few reads
nrow(dds)
dds <- DESeq(dds)       # size factors, dispersions, model fitting, testing
round(sizeFactors(dds), 3)

# ---- Section 14.7 Differential expression in R and Python with DESeq2 ----
res <- results(dds, contrast = c("condition", "treated", "control"))
res <- res[order(res$padj), ]
signif(as.data.frame(res)[1:6, c("baseMean", "log2FoldChange", "pvalue", "padj")], 3)
write.csv(as.data.frame(res), "deseq2_results.csv")

# ---- Section 14.7 Differential expression in R and Python with DESeq2 ----
# (illustrative - needs extra data, software, a GPU or a slow remote service)
# vsd <- vst(dds, blind = FALSE)     # use rlog() or varianceStabilizingTransformation() for very small data sets
# plotPCA(vsd, intgroup = "condition")

# ---- Section 14.7 Differential expression in R and Python with DESeq2 ----
library(ggplot2)
df <- as.data.frame(res)
df$status <- "NS"
df$status[df$padj < 0.05 & df$log2FoldChange > 1]  <- "Up"
df$status[df$padj < 0.05 & df$log2FoldChange < -1] <- "Down"
ggplot(df, aes(log2FoldChange, -log10(padj), col = status)) +
  geom_point() +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
  scale_color_manual(values = c(Down = "blue", NS = "gray", Up = "red")) +
  theme_bw()
