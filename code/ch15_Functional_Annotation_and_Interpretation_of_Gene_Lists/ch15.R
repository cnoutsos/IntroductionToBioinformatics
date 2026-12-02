# Chapter 15: Functional Annotation and Interpretation of Gene Lists
# Code from 'Introduction to Bioinformatics'. Run from inside the datasets/ folder:
#   cd datasets && Rscript ../code/ch15_Functional_Annotation_and_Interpretation_of_Gene_Lists/ch15.R

# ---- Section 15.3 Over-representation analysis ----
# P(X >= 20) when drawing 500 genes from 15,000, of which 150 are annotated
phyper(20 - 1, m = 150, n = 15000 - 150, k = 500, lower.tail = FALSE)
fisher.test(matrix(c(20, 480, 130, 14370), nrow = 2),
            alternative = "greater")$p.value

# ---- Section 15.5 Tools ----
# (illustrative - needs extra data, software, a GPU or a slow remote service)
# library(clusterProfiler)
# library(org.Hs.eg.db)
#
# # sig_genes: Ensembl IDs of significant genes; universe: all tested genes
# ego <- enrichGO(gene          = sig_genes,
#                 universe      = universe,
#                 OrgDb         = org.Hs.eg.db,
#                 keyType       = "ENSEMBL",
#                 ont           = "BP",          # Biological Process
#                 pAdjustMethod = "BH",
#                 qvalueCutoff  = 0.05)
# head(as.data.frame(ego))
# dotplot(ego, showCategory = 15)
#
# # GSEA on a named, decreasingly sorted vector of log2 fold changes
# gse <- gseGO(geneList = ranked_lfc, OrgDb = org.Hs.eg.db,
#              keyType = "ENSEMBL", ont = "BP")

# ---- Section 15.8 Hands-on: enrichment analysis through web APIs in R and Python ----
library(httr)
library(jsonlite)
genes <- c("FKBP5", "TSC22D3", "PER1", "DUSP1", "KLF9", "ZBTB16",
           "SGK1", "CEBPD", "ERRFI1", "NFKBIA", "KLF15", "ZFP36")
r <- POST("https://biit.cs.ut.ee/gprofiler/api/gost/profile/",
          body = list(organism = "hsapiens", query = genes,
                      sources = c("GO:BP", "KEGG", "REAC"), user_threshold = 0.05),
          encode = "json")
res <- fromJSON(content(r, as = "text", encoding = "UTF-8"))$result
res <- res[order(res$p_value), ]
head(res[, c("native", "p_value", "intersection_size", "term_size")], 4)
