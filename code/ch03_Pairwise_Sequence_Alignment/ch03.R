# Chapter 3: Pairwise Sequence Alignment
# Code from 'Introduction to Bioinformatics'. Run from inside the datasets/ folder:
#   cd datasets && Rscript ../code/ch03_Pairwise_Sequence_Alignment/ch03.R

# ---- Section 3.8 Hands-on: alignment in R, Python and the shell ----
nw_score <- function(s1, s2, match = 1, mismatch = -1, gap = -2) {
  a <- strsplit(s1, "")[[1]]
  b <- strsplit(s2, "")[[1]]
  n <- length(a); m <- length(b)
  S <- matrix(0, nrow = n + 1, ncol = m + 1,
              dimnames = list(c("-", a), c("-", b)))
  S[, 1] <- gap * (0:n)          # first column
  S[1, ] <- gap * (0:m)          # first row
  for (i in 2:(n + 1)) {
    for (j in 2:(m + 1)) {
      diag <- S[i-1, j-1] + ifelse(a[i-1] == b[j-1], match, mismatch)
      up   <- S[i-1, j] + gap
      left <- S[i, j-1] + gap
      S[i, j] <- max(diag, up, left)
    }
  }
  S
}

nw_score("DPME", "DPLE")

# ---- Section 3.8 Hands-on: alignment in R, Python and the shell ----
library(Biostrings)
if (requireNamespace("pwalign", quietly = TRUE)) library(pwalign)  # Bioconductor >= 3.19
mat <- nucleotideSubstitutionMatrix(match = 1, mismatch = -1, baseOnly = TRUE)
aln <- pairwiseAlignment("CATGTTA", "CACTGTA", type = "global",
                         substitutionMatrix = mat,
                         gapOpening = 0, gapExtension = 2)
aln

# Protein alignment with BLOSUM62 and affine gaps
pairwiseAlignment(AAString("HEAGAWGHEE"), AAString("PAWHEAE"),
                  substitutionMatrix = "BLOSUM62",
                  gapOpening = 10, gapExtension = 1, type = "local")

# ---- Section 3.8 Hands-on: alignment in R, Python and the shell ----
dotplot_simple <- function(s1, s2) {
  a <- strsplit(s1, "")[[1]]; b <- strsplit(s2, "")[[1]]
  M <- outer(a, b, "==")                  # TRUE where residues match
  image(1:length(a), 1:length(b), M, col = c("white", "black"),
        xlab = "Sequence 1", ylab = "Sequence 2")
}
hbb <- as.character(readAAStringSet("hbb_protein.fasta")[[1]])
dotplot_simple(hbb, hbb)                   # self-comparison: a clean diagonal
