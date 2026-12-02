# Chapter 10, Q7 in R
counts <- read.csv("rnaseq_counts.csv", row.names = 1)
kept <- counts[rowSums(counts) >= 10, ]
cat(nrow(kept), "genes kept\n")
