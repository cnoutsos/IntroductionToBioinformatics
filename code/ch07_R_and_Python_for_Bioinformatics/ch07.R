# Chapter 7: R and Python for Bioinformatics
# Code from 'Introduction to Bioinformatics'. Run from inside the datasets/ folder:
#   cd datasets && Rscript ../code/ch07_R_and_Python_for_Bioinformatics/ch07.R

# ---- Section 7.3 Calculations ----
5 + 3
5 / 3
3^2
2 * (1 + 1)
sqrt(25)
exp(1)
log(10, base = 10)

# ---- Section 7.4 Objects and assignment ----
x <- 3 * 4
x

# ---- Section 7.4 Objects and assignment ----
# (illustrative - needs extra data, software, a GPU or a slow remote service)
# r_rocks <- 2^3
# R_rocks

# ---- Section 7.5 Calling functions and getting help ----
seq(1, 10, by = 2)
round(3.14159, digits = 2)

# ---- Section 7.5 Calling functions and getting help ----
dna <- "atgGCgttA"
toupper(dna); nchar(dna); substr(dna, 1, 3)
chartr("T", "U", toupper(dna))

# ---- Section 7.5 Calling functions and getting help ----
# (illustrative - needs extra data, software, a GPU or a slow remote service)
# ?log                             # documentation for a known function
# example(log)                     # run the examples from the help page
# help.search("cross tabulate")    # search all help pages
# apropos("log")                   # functions whose names contain "log"

# ---- Section 7.6 Vectors, arrays and vectorization ----
x <- c(56, 95.3, 0.4)     # c() combines values into a vector
y <- c(3.2, 1.1, 0.2)
length(x)

# ---- Section 7.6 Vectors, arrays and vectorization ----
x + y
x / y
round(sqrt(x), 3)

# ---- Section 7.6 Vectors, arrays and vectorization ----
x[2]
x[c(1, 3)]
x[-1]            # negative index: everything EXCEPT the first element
x[x > 50]        # logical indexing
x[4]             # beyond the end

# ---- Section 7.6 Vectors, arrays and vectorization ----
grades <- c(alice = 80, barry = 99, chandra = 60, chris = 100)
grades["barry"]
names(which.max(grades))
sort(grades)

# ---- Section 7.6 Vectors, arrays and vectorization ----
seq <- "ATGCCCGGGTTT"
revcomp <- paste(rev(strsplit(chartr("ATGC", "TACG", seq), "")[[1]]), collapse = "")
revcomp

# ---- Section 7.7 Data types and data structures ----
var <- c(1, "G", "4", 0.05, TRUE)
var
class(var)

# ---- Section 7.7 Data types and data structures ----
dat <- data.frame(id = c("a", "b", "c", "d", "e"), x = 1:5,
                  y = c(2.1, 3.9, 6.2, 7.8, 10.1))
dat$y               # a column
dat[dat$x > 3, ]    # rows where x > 3

# ---- Section 7.8 Reading and exploring data ----
counts <- read.csv("rnaseq_counts.csv", row.names = 1)
head(counts, 3)
dim(counts)
colMeans(counts)

# ---- Section 7.8 Reading and exploring data ----
keep <- rowSums(counts) >= 30              # a logical vector
sum(keep)
ctrl <- rowMeans(counts[, 1:3])
trt  <- rowMeans(counts[, 4:6])
lfc  <- log2((trt + 1) / (ctrl + 1))       # +1 avoids log of zero
round(sort(lfc[keep]), 2)

# ---- Section 7.9 Scripts, projects and reproducibility ----
# (illustrative - needs extra data, software, a GPU or a slow remote service)
# install.packages("ggplot2")        # from CRAN - once
# library(ggplot2)                   # each session
# install.packages("BiocManager")    # Bioconductor packages
# BiocManager::install("DESeq2")

# ---- Section 7.9 Scripts, projects and reproducibility ----
# (illustrative - needs extra data, software, a GPU or a slow remote service)
# sessionInfo()

# ---- Section 7.10 Hands-on: a first analysis in both languages ----
counts <- read.csv("rnaseq_counts.csv", row.names = 1)
res <- data.frame(total = rowSums(counts),
                  ctrl  = rowMeans(counts[, 1:3]),
                  trt   = rowMeans(counts[, 4:6]))
res$lfc <- log2((res$trt + 1) / (res$ctrl + 1))
res <- res[order(res$lfc, rownames(res)), ]   # break ties by gene name
head(round(res, 2), 3)
write.csv(res, "gene_summary_R.csv")

# ---- Section 7.10 Hands-on: a first analysis in both languages ----
lines <- readLines("practice_sequences.fasta")
hdr <- grep("^>", lines)
seqs <- sapply(seq_along(hdr), function(i) {
  end <- if (i < length(hdr)) hdr[i + 1] - 1 else length(lines)
  paste(lines[(hdr[i] + 1):end], collapse = "")
})
names(seqs) <- sub("^>", "", lines[hdr])
gc <- sapply(strsplit(seqs, ""), function(b) 100 * mean(b %in% c("G", "C")))
round(gc, 1)
