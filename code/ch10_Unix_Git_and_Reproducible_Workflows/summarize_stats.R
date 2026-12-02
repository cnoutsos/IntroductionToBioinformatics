#!/usr/bin/env Rscript
# summarize_stats.R - summarize the output of fasta_stats.py
args <- commandArgs(trailingOnly = TRUE)
stats <- read.delim(args[1])
cat("Sequences:", nrow(stats), "\n")
cat("Median length:", median(stats$length), "\n")
print(stats[order(-stats$hydrophobic_pct), ][1:3, ])
png(args[2], width = 800, height = 600, res = 120)
plot(stats$length, stats$hydrophobic_pct, pch = 19,
     xlab = "Length (aa)", ylab = "% hydrophobic residues")
invisible(dev.off())
