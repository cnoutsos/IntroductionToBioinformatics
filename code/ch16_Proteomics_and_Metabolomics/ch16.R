# Chapter 16: Proteomics and Metabolomics
# Code from 'Introduction to Bioinformatics'. Run from inside the datasets/ folder:
#   cd datasets && Rscript ../code/ch16_Proteomics_and_Metabolomics/ch16.R

# ---- Section 16.11 Hands-on: peptides, proteins and metabolites in R and Python ----
suppressPackageStartupMessages(library(Biostrings))
hbb <- as.character(readAAStringSet("hbb_protein.fasta")[[1]])
hba <- substring(hbb, 2)                       # mature chain: remove initiator Met
hbs <- hba; substr(hbs, 6, 6) <- "V"           # Glu6Val
substr(hba, 1, 10); substr(hbs, 1, 10)
aa <- c(G = 57.021464, A = 71.037114, S = 87.032028, P = 97.052764, V = 99.068414,
        T = 101.047678, C = 103.009185, L = 113.084064, I = 113.084064, N = 114.042927,
        D = 115.026943, Q = 128.058578, K = 128.094963, E = 129.042593, M = 131.040485,
        H = 137.058912, F = 147.068414, R = 156.101111, Y = 163.063329, W = 186.079313)
WATER <- 18.0105646837; PROTON <- 1.00727646677
trypsin <- function(s) {
  cut <- gregexpr("[KR](?=[^P])", s, perl = TRUE)[[1]]   # positions of cleavage sites
  substring(s, c(1, cut + 1), c(cut, nchar(s)))
}
pep_mass <- function(p) sum(aa[strsplit(p, "")[[1]]]) + WATER
mz <- function(M, z) (M + z * PROTON) / z
pep_a <- trypsin(hba); pep_s <- trypsin(hbs)
length(pep_a); head(pep_a, 4)
tab <- data.frame(peptide = pep_a,
                  mono_mass = sapply(pep_a, pep_mass),
                  mz_2plus = sapply(pep_a, function(p) mz(pep_mass(p), 2)), row.names = NULL)
print(head(tab, 4), digits = 8)

# ---- Section 16.11 Hands-on: peptides, proteins and metabolites in R and Python ----
setdiff(pep_a, pep_s); setdiff(pep_s, pep_a)
mA <- pep_mass("VHLTPEEK"); mS <- pep_mass("VHLTPVEK")
round(c(HbA = mA, HbS = mS, difference = mS - mA), 4)
round(c(HbA_2plus = mz(mA, 2), HbS_2plus = mz(mS, 2)), 4)

# ---- Section 16.11 Hands-on: peptides, proteins and metabolites in R and Python ----
by_ions <- function(p) {
  r <- aa[strsplit(p, "")[[1]]]; n <- length(r)
  data.frame(i = 1:(n - 1),
             b = cumsum(r)[1:(n - 1)] + PROTON,
             y = cumsum(rev(r))[1:(n - 1)] + WATER + PROTON, row.names = NULL)
}
ions_s <- by_ions("VHLTPVEK"); ions_a <- by_ions("VHLTPEEK")
out <- transform(round(ions_s, 4), b_shift = round(ions_s$b - ions_a$b, 3),
                 y_shift = round(ions_s$y - ions_a$y, 3))
print(out, row.names = FALSE)

# ---- Section 16.11 Hands-on: peptides, proteins and metabolites in R and Python ----
lfq <- read.csv("proteomics_lfq.csv", row.names = 1)
genes <- setNames(lfq$gene, rownames(lfq))
x <- log2(as.matrix(lfq[, -1])); x[is.infinite(x)] <- NA      # log2(0) = -Inf -> NA
ctrl <- 1:3; heat <- 4:6
keep <- rowSums(!is.na(x[, ctrl])) >= 2 | rowSums(!is.na(x[, heat])) >= 2
x <- x[keep, ]
c(proteins = nrow(x), missing = sum(is.na(x)))
med <- apply(x, 2, median, na.rm = TRUE)
x <- sweep(x, 2, med) + mean(med)                              # median normalization
imp <- colMeans(x, na.rm = TRUE) - 1.8 * apply(x, 2, sd, na.rm = TRUE)
round(imp, 2)
for (j in 1:6) x[is.na(x[, j]), j] <- imp[j]                   # left-shifted imputation

# ---- Section 16.11 Hands-on: peptides, proteins and metabolites in R and Python ----
tt <- apply(x, 1, function(v) t.test(v[heat], v[ctrl], var.equal = TRUE)$p.value)
res <- data.frame(gene = genes[rownames(x)],
                  log2FC = rowMeans(x[, heat]) - rowMeans(x[, ctrl]),
                  p = tt, padj = p.adjust(tt, method = "BH"))
res <- res[order(res$p), ]
print(head(res, 6), digits = 3)
sum(res$padj < 0.05)

# ---- Section 16.11 Hands-on: peptides, proteins and metabolites in R and Python ----
suppressPackageStartupMessages(library(limma))
group <- factor(rep(c("ctrl", "heat"), each = 3))
design <- model.matrix(~ group)
fit <- eBayes(lmFit(x, design))
top <- topTable(fit, coef = "groupheat", number = Inf)
top$gene <- genes[rownames(top)]
print(head(top[, c("gene", "logFC", "P.Value", "adj.P.Val")], 6), digits = 3)
sig <- top$adj.P.Val < 0.05 & abs(top$logFC) > 1
sum(sig); top$gene[sig]

# ---- Section 16.11 Hands-on: peptides, proteins and metabolites in R and Python ----
library(ggplot2)
top$status <- ifelse(sig, ifelse(top$logFC > 0, "Up", "Down"), "NS")
p <- ggplot(top, aes(logFC, -log10(adj.P.Val), col = status)) +
  geom_point() +
  geom_text(data = top[sig, ], aes(label = gene), vjust = -0.6, size = 3, show.legend = FALSE) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
  scale_color_manual(values = c(Down = "blue", NS = "gray", Up = "red")) +
  labs(x = "log2 fold change (heat / control)", y = "-log10 adjusted p-value") + theme_bw()
ggsave("volcano_proteomics_r.png", p, width = 6, height = 4.5, dpi = 150)

# ---- Section 16.11 Hands-on: peptides, proteins and metabolites in R and Python ----
feat <- read.csv("metabolite_features.csv")
ref  <- read.csv("metabolite_reference.csv")
mono <- c(C = 12, H = 1.00782503207, N = 14.0030740048, O = 15.99491461956, S = 31.97207100)
formula_mass <- function(f) {
  parts <- regmatches(f, gregexpr("[A-Z][a-z]?[0-9]*", f))[[1]]
  el <- sub("[0-9]+$", "", parts)
  n  <- suppressWarnings(as.numeric(sub("^[A-Za-z]+", "", parts)))
  n[is.na(n)] <- 1                                # "O" means one oxygen
  sum(mono[el] * n)
}
ref$mono_mass <- sapply(ref$formula, formula_mass)
print(head(ref, 4), digits = 9)

# ---- Section 16.11 Hands-on: peptides, proteins and metabolites in R and Python ----
adducts <- c("[M+H]+" = 1.00727646677, "[M+Na]+" = 22.98922070)
cand <- merge(ref, data.frame(adduct = names(adducts), shift = adducts))
cand$theo_mz <- cand$mono_mass + cand$shift
hits <- merge(feat[, c("feature_id", "mz", "rt_min")], cand[, c("name", "adduct", "theo_mz")])
hits$ppm <- (hits$mz - hits$theo_mz) / hits$theo_mz * 1e6
hits <- hits[abs(hits$ppm) <= 5, c("feature_id", "mz", "rt_min", "name", "adduct", "ppm")]
hits <- hits[order(hits$feature_id), ]
hits$ppm <- round(hits$ppm, 2)
print(hits, row.names = FALSE, digits = 8)
setdiff(feat$feature_id, hits$feature_id)          # features with no candidate

# ---- Section 16.11 Hands-on: peptides, proteins and metabolites in R and Python ----
X <- t(log2(as.matrix(feat[, -(1:3)])))           # samples as rows
colnames(X) <- feat$feature_id
pca <- prcomp(X, center = TRUE, scale. = TRUE)
round(100 * pca$sdev^2 / sum(pca$sdev^2), 1)[1:3]
round(pca$x[, 1:2], 2)
load1 <- pca$rotation[, 1]
head(feat$feature_id[order(-abs(load1))], 5)
