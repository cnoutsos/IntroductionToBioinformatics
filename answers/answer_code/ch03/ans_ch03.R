# Chapter 3: check hand alignments (Q4, Q5) with Biostrings
library(Biostrings)   # Bioconductor >= 3.19: library(pwalign)
mat <- nucleotideSubstitutionMatrix(match = 2, mismatch = -1, baseOnly = TRUE)
for (p in list(c("GTTATC", "TATAGC"), c("ATGC", "AGTTC"))) {
  aln <- pairwiseAlignment(p[1], p[2], substitutionMatrix = mat,
                           gapOpening = 0, gapExtension = 2, type = "global")
  print(aln)
}
cat("Q9:", format(300 * 250e6 * 350, scientific = TRUE), "cells\n")
