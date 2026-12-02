# Chapter 10: Unix, Git and Reproducible Workflows
# Code from 'Introduction to Bioinformatics'. Run from inside the datasets/ folder:
#   cd datasets && Rscript ../code/ch10_Unix_Git_and_Reproducible_Workflows/ch10.R

# ---- Section 10.5 Processes, remote servers and software ----
for (f in list.files(pattern = "\\.fasta$")) {
  n <- sum(startsWith(readLines(f), ">"))
  cat(f, ": ", n, " sequences\n", sep = "")
}

# ---- Section 10.6 Plan first: pseudocode ----
find_orfs <- function(dna, min_len = 30) {
  stops <- c("TAA", "TAG", "TGA")
  out <- NULL
  for (frame in 0:2) {
    start <- NA
    for (i in seq(frame + 1, nchar(dna) - 2, by = 3)) {
      codon <- substr(dna, i, i + 2)
      if (codon == "ATG" && is.na(start)) start <- i
      else if (codon %in% stops && !is.na(start)) {
        len <- i + 3 - start
        if (len >= min_len) out <- rbind(out, data.frame(frame = frame + 1,
                                           start = start, end = i + 2, length = len))
        start <- NA
      }
    }
  }
  out
}
seq3 <- "GGGCACAATGGCTAAAGGTGTTTTCCGTTAAGGGCCCATGAAATTTGGGCATTAG"
find_orfs(seq3, min_len = 15)
