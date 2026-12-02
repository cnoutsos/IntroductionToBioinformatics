# Appendix E - R implementations of the sequence-level pseudocode tasks (E.1-E.9)
# Base R only. Run from inside the datasets/ folder:
#   Rscript ../code/appendixE_pseudocode/pseudocode_tasks.R
bases <- c("T", "C", "A", "G")
aas <- strsplit("FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG", "")[[1]]
codon_table <- setNames(aas, apply(expand.grid(bases, bases, bases)[, 3:1], 1, paste, collapse = ""))

read_fasta <- function(path) {                                   # E.1
  lines <- readLines(path); seqs <- character(); name <- NULL
  for (line in trimws(lines)) {
    if (startsWith(line, ">")) { name <- strsplit(substring(line, 2), " ")[[1]][1]; seqs[name] <- "" }
    else if (!is.null(name)) seqs[name] <- paste0(seqs[name], line)
  }
  seqs
}
gc_content <- function(dna) {                                    # E.2
  b <- strsplit(toupper(dna), "")[[1]]
  100 * sum(b %in% c("G", "C")) / sum(b %in% c("A", "C", "G", "T"))
}
reverse_complement <- function(dna) {                            # E.3
  comp <- c(A = "T", T = "A", G = "C", C = "G")
  b <- rev(strsplit(toupper(dna), "")[[1]])
  out <- comp[b]; out[is.na(out)] <- "N"
  paste(out, collapse = "")
}
translate <- function(dna) {                                     # E.4
  n <- floor(nchar(dna) / 3)                                     # ignore an incomplete final codon
  codons <- substring(toupper(dna), seq(1, by = 3, length.out = n), seq(3, by = 3, length.out = n))
  aa <- codon_table[codons]; aa[is.na(aa)] <- "X"
  stop_at <- match("*", aa)
  if (!is.na(stop_at)) aa <- aa[1:stop_at]
  paste(aa, collapse = "")
}
find_orfs <- function(dna, min_len = 30) {                       # E.5 (both strands)
  res <- NULL
  for (strand in c("+", "-")) {
    s <- if (strand == "+") toupper(dna) else reverse_complement(dna)
    for (frame in 0:2) {
      start <- NA
      for (i in seq(frame + 1, nchar(s) - 2, by = 3)) {
        codon <- substr(s, i, i + 2)
        if (codon == "ATG" && is.na(start)) start <- i
        else if (codon %in% c("TAA", "TAG", "TGA") && !is.na(start)) {
          if (i + 3 - start >= min_len)
            res <- rbind(res, data.frame(strand = strand, frame = frame + 1, start = start,
                                         end = i + 2, length = i + 3 - start))
          start <- NA                                            # resume after the stop codon
        }
      }
    }
  }
  res
}
find_motif <- function(dna, motif) {                             # E.6 (both strands)
  dna <- toupper(dna); m <- nchar(motif)
  pos <- function(s) which(substring(s, 1:(nchar(s) - m + 1), m:nchar(s)) == motif)
  list(forward = pos(dna), reverse = sort(nchar(dna) - pos(reverse_complement(dna)) - m + 2))
}
percent_identity <- function(a, b) {                             # E.7 (aligned, gaps skipped)
  x <- strsplit(a, "")[[1]]; y <- strsplit(b, "")[[1]]
  ok <- x != "-" & y != "-"
  matches <- sum(x[ok] == y[ok])
  c(matches = matches, mismatches = sum(ok) - matches, identity = 100 * matches / sum(ok))
}

seqs <- read_fasta("practice_sequences.fasta")
cat("E.1 sequences:", length(seqs), "\n")
for (n in names(seqs)) cat(sprintf("E.2 %s: GC = %.1f%%\n", n, gc_content(seqs[n])))
cat("E.3 reverse complement of first 20 nt:", reverse_complement(substr(seqs[1], 1, 20)), "\n")
hbb <- read_fasta("hbb_variants.fasta")
cat("E.4 HbA protein starts:", substr(translate(hbb[1]), 1, 10), " HbS:", substr(translate(hbb[2]), 1, 10), "\n")
for (n in names(seqs)) { o <- find_orfs(seqs[n], min_len = 15); if (!is.null(o)) { cat("E.5", n, "\n"); print(o) } }
for (n in names(seqs)) {
  m <- find_motif(seqs[n], "TATAAT")
  if (length(m$forward) + length(m$reverse) > 0)
    cat("E.6", n, "TATAAT forward:", m$forward, " reverse:", m$reverse, "\n")
}
cat("E.7 HbA vs HbS:\n"); print(round(percent_identity(hbb[1], hbb[2]), 2))

# E.8-E.9: filter genes and test for differential expression
counts <- read.csv("rnaseq_counts.csv", row.names = 1)
keep <- rowSums(counts >= 10) >= 3                              # >= 10 reads in at least 3 samples
counts <- counts[keep, ]
norm <- sweep(counts, 2, colSums(counts) / mean(colSums(counts)), "/")   # library-size scaling
logc <- log2(norm + 1)
lfc <- rowMeans(logc[, 4:6]) - rowMeans(logc[, 1:3])
p <- apply(logc, 1, function(x) t.test(x[4:6], x[1:3], var.equal = TRUE)$p.value)
res <- data.frame(log2FC = round(lfc, 2), padj = round(p.adjust(p, "BH"), 4))
cat("E.8 genes kept:", sum(keep), "of", length(keep), "\n")
cat("E.9 differentially expressed (padj < 0.05, |log2FC| > 1):\n")
print(res[res$padj < 0.05 & abs(res$log2FC) > 1, ])
