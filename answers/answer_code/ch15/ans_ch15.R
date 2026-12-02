# Chapter 15: Q2 in R, and Q7 through the g:Profiler API
cat("Q2: expected", 200 * 100 / 10000, " fold", 12 / (200 * 100 / 10000),
    " p =", signif(phyper(11, 100, 9900, 200, lower.tail = FALSE), 3), "\n")
library(httr); library(jsonlite)
res <- read.csv("airway_deseq2_results.csv", row.names = 1)
tested <- res[!is.na(res$padj), ]
up <- rownames(tested)[tested$padj < 0.05 & tested$log2FoldChange > 1]
r <- POST("https://biit.cs.ut.ee/gprofiler/api/gost/profile/", encode = "json", timeout(300),
          body = list(organism = "hsapiens", query = up, sources = list("GO:BP"),   # list() keeps it a JSON array
                      domain_scope = "custom", background = rownames(tested), user_threshold = 0.05))
go <- fromJSON(content(r, as = "text", encoding = "UTF-8"))$result
go <- go[order(go$p_value), c("native", "name", "p_value", "intersection_size", "term_size")]
head(go, 12)
