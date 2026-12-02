# Chapter 1: What Is Bioinformatics?
# Code from 'Introduction to Bioinformatics'. Run from inside the datasets/ folder:
#   cd datasets && Rscript ../code/ch01_What_Is_Bioinformatics/ch01.R

# ---- Section 1.10 Hands-on: the sickle cell investigation in code ----
library(Biostrings)
dna <- readDNAStringSet("hbb_variants.fasta")
width(dna)                               # lengths of the two coding sequences
prot <- translate(dna)
prot

# Which nucleotide positions differ?
a <- strsplit(as.character(dna[[1]]), "")[[1]]
b <- strsplit(as.character(dna[[2]]), "")[[1]]
pos <- which(a != b)
pos
codon <- (pos - 1) %/% 3 + 1             # codon number (counting ATG as 1)
substr(as.character(dna[[1]]), 3*codon - 2, 3*codon)
substr(as.character(dna[[2]]), 3*codon - 2, 3*codon)
c(normal = as.character(prot[[1]][codon]), sickle = as.character(prot[[2]][codon]))

# ---- Section 1.10 Hands-on: the sickle cell investigation in code ----
library(rentrez)
rec <- entrez_fetch(db = "nuccore", id = "NM_000518.5", rettype = "fasta")
cat(substr(rec, 1, 80))
