# Chapter 14, Q11: differential expression after dexamethasone treatment.
# The A549 chr10 FASTQ files could not be processed here, so the analysis below uses the
# closely related, published 'airway' data set (Himes et al. 2014, GEO GSE52778): four airway
# smooth-muscle cell lines, each untreated or treated with 1 uM dexamethasone for 18 h.
# The FASTQ-to-counts steps for A549 are in ch14_a549_pipeline.sh.
suppressPackageStartupMessages({ library(airway); library(DESeq2); library(pheatmap); library(ggplot2) })
data("airway")
counts <- assay(airway)
coldata <- data.frame(row.names = colnames(airway),
                      cell = colData(airway)$cell,
                      dex  = relevel(colData(airway)$dex, ref = "untrt"))
write.csv(counts, "airway_counts.csv"); write.csv(coldata, "airway_samples.csv")
dim(counts)
dds <- DESeqDataSetFromMatrix(counts, coldata, design = ~ cell + dex)   # paired design
dds <- dds[rowSums(counts(dds)) >= 10, ]
dds <- DESeq(dds, quiet = TRUE)
res <- results(dds, contrast = c("dex", "trt", "untrt"), alpha = 0.05)
summary(res)
cat("significant at padj < 0.05:", sum(res$padj < 0.05, na.rm = TRUE), "\n")
cat("  up:", sum(res$padj < 0.05 & res$log2FoldChange > 0, na.rm = TRUE),
    " down:", sum(res$padj < 0.05 & res$log2FoldChange < 0, na.rm = TRUE), "\n")

# add gene symbols
library(org.Hs.eg.db)
res$symbol <- mapIds(org.Hs.eg.db, rownames(res), "SYMBOL", "ENSEMBL", multiVals = "first")
top <- head(res[order(res$padj), ], 10)
print(as.data.frame(top)[, c("symbol", "baseMean", "log2FoldChange", "padj")], digits = 3)
write.csv(as.data.frame(res[order(res$padj), ]), "airway_deseq2_results.csv")

# volcano plot
df <- as.data.frame(res); df <- df[!is.na(df$padj), ]
df$status <- ifelse(df$padj < 0.05 & df$log2FoldChange > 1, "Up",
             ifelse(df$padj < 0.05 & df$log2FoldChange < -1, "Down", "NS"))
p <- ggplot(df, aes(log2FoldChange, -log10(padj), col = status)) + geom_point(size = 0.6) +
  scale_color_manual(values = c(Down = "blue", NS = "gray", Up = "red")) +
  geom_vline(xintercept = c(-1, 1), lty = 2) + geom_hline(yintercept = -log10(0.05), lty = 2) + theme_bw()
ggsave("ch14_q11_volcano_R.png", p, width = 6, height = 4.5)

# heat map of the top 20 genes
vsd <- vst(dds, blind = FALSE)
top20 <- rownames(res)[order(res$padj)][1:20]
mat <- assay(vsd)[top20, ]; rownames(mat) <- res[top20, "symbol"]
pheatmap(mat, scale = "row", annotation_col = coldata, filename = "ch14_q11_heatmap_R.png",
         width = 6, height = 6)
