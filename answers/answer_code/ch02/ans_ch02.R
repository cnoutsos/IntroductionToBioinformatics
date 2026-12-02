# Chapter 2 answers that can be checked with code
library(rentrez); library(jsonlite)
q <- 'Trp53[Gene Name] AND "Mus musculus"[Organism] AND refseq[filter] AND mRNA[filter]'
res <- entrez_search(db = "nuccore", term = q)
cat("Q3:", res$count, "records\n")
Q <- utf8ToInt("5") - 33
cat("Q6: Q =", Q, " P(error) =", 10^(-Q / 10), "\n")
d <- fromJSON("https://rest.uniprot.org/uniprotkb/P01116.json")
f <- d$features
gtp <- f$location$start$value[f$type == "Binding site" & f$ligand$name %in% "GTP"]
cat("Q8: length", d$sequence$length, "\n")
cat("Q8: GTP-binding residues", paste0(strsplit(d$sequence$value, "")[[1]][gtp], gtp), "\n")
