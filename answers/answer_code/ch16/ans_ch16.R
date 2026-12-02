# Chapter 16 answer code (R). Run from the book's data directory:
#   cd book/data && Rscript ../new/answer_code/ch16/ans_ch16.R
# Writes no files.
suppressPackageStartupMessages({library(Biostrings); library(limma)})
PROTON <- 1.00727646677; WATER <- 18.0105646837
aa <- c(G = 57.021464, A = 71.037114, S = 87.032028, P = 97.052764, V = 99.068414,
        T = 101.047678, C = 103.009185, L = 113.084064, I = 113.084064, N = 114.042927,
        D = 115.026943, Q = 128.058578, K = 128.094963, E = 129.042593, M = 131.040485,
        H = 137.058912, F = 147.068414, R = 156.101111, Y = 163.063329, W = 186.079313)

# Q2
M <- 1500.70
cat("Q2 m/z (3+):", round((M + 3 * PROTON) / 3, 4), " isotope spacing:", round(1.003355 / 3, 4), "\n")
# Q5
cat("Q5 FDR:", 20 / 2000, "\n")

# Q11: HbC (Glu6Lys) and HbE (Glu26Lys)
hba <- substring(as.character(readAAStringSet("hbb_protein.fasta")[[1]]), 2)
trypsin <- function(s) {
  cut <- gregexpr("[KR](?=[^P])", s, perl = TRUE)[[1]]
  substring(s, c(1, cut + 1), c(cut, nchar(s)))
}
pep_mass <- function(p) sum(aa[strsplit(p, "")[[1]]]) + WATER
variant <- function(s, pos, new) { substr(s, pos, pos) <- new; s }
for (v in list(c("HbS", 6, "V"), c("HbC", 6, "K"), c("HbE", 26, "K"))) {
  s <- variant(hba, as.integer(v[2]), v[3])
  new <- setdiff(trypsin(s), trypsin(hba))
  cat("Q11", v[1], "lost:", setdiff(trypsin(hba), trypsin(s)), "\n")
  print(data.frame(peptide = new, M = round(sapply(new, pep_mass), 4),
                   mz2 = round((sapply(new, pep_mass) + 2 * PROTON) / 2, 4)), row.names = FALSE)
}

# Q8 / Q12: proteomics
lfq <- read.csv("proteomics_lfq.csv", row.names = 1)
genes <- setNames(lfq$gene, rownames(lfq))
print(lfq[lfq$gene %in% c("SERPINH1", "HSPA1A;HSPA1B", "HSPA6"), ])
x <- log2(as.matrix(lfq[, -1])); x[is.infinite(x)] <- NA
ctrl <- 1:3; heat <- 4:6
x <- x[rowSums(!is.na(x[, ctrl])) >= 2 | rowSums(!is.na(x[, heat])) >= 2, ]
med <- apply(x, 2, median, na.rm = TRUE)
x <- sweep(x, 2, med) + mean(med)
# Q12: limma on observed values only (no imputation), >= 2 values per group
x2 <- x[rowSums(!is.na(x[, ctrl])) >= 2 & rowSums(!is.na(x[, heat])) >= 2, ]
design <- model.matrix(~ factor(rep(c("ctrl", "heat"), each = 3)))
fit <- eBayes(lmFit(x2, design))
top <- topTable(fit, coef = 2, number = Inf)
top$gene <- genes[rownames(top)]
sig <- top$adj.P.Val < 0.05 & abs(top$logFC) > 1
cat("Q12 proteins tested:", nrow(x2), " significant:", sum(sig), "\n")
print(top[sig, c("gene", "logFC", "adj.P.Val")], digits = 3)
cat("dropped by the stricter filter:", sort(genes[setdiff(rownames(x), rownames(x2))]), "\n")
cat("HSPA6 heat mean (log2):", round(mean(x["P17066", heat]), 2), " control values:", x["P17066", ctrl], "\n")

# Q13: metabolite t-tests
feat <- read.csv("metabolite_features.csv", row.names = 1)
L <- log2(as.matrix(feat[, grep("^(wet|dry)_", colnames(feat))]))
wet <- grep("wet_", colnames(L)); dry <- grep("dry_", colnames(L))
p <- apply(L, 1, function(v) t.test(v[dry], v[wet], var.equal = TRUE)$p.value)
res <- data.frame(log2FC = rowMeans(L[, dry]) - rowMeans(L[, wet]), p = p, padj = p.adjust(p, "BH"))
cat("Q13 significant features (FDR 5%):\n")
print(res[res$padj < 0.05, ][order(res$p[res$padj < 0.05]), ], digits = 3)

# In-text Try It: 10 ppm
ref <- read.csv("metabolite_reference.csv")
mono <- c(C = 12, H = 1.00782503207, N = 14.0030740048, O = 15.99491461956, S = 31.97207100)
fm <- function(f) { p <- regmatches(f, gregexpr("[A-Z][a-z]?[0-9]*", f))[[1]]
  n <- suppressWarnings(as.numeric(sub("^[A-Za-z]+", "", p))); n[is.na(n)] <- 1
  sum(mono[sub("[0-9]+$", "", p)] * n) }
ref$M <- sapply(ref$formula, fm)
cand <- merge(ref, data.frame(adduct = c("[M+H]+", "[M+Na]+"), shift = c(PROTON, 22.98922070)))
h <- merge(data.frame(feature = rownames(feat), mz = feat$mz), cand)
h$ppm <- round((h$mz - (h$M + h$shift)) / (h$M + h$shift) * 1e6, 2)
cat("Try It (10 ppm): matches with 5 < |ppm| <= 10:\n")
print(h[abs(h$ppm) > 5 & abs(h$ppm) <= 10, c("feature", "name", "adduct", "ppm")], row.names = FALSE)
