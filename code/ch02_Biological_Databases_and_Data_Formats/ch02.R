# Chapter 2: Biological Databases and Data Formats
# Code from 'Introduction to Bioinformatics'. Run from inside the datasets/ folder:
#   cd datasets && Rscript ../code/ch02_Biological_Databases_and_Data_Formats/ch02.R

# ---- Section 2.7 Hands-on: databases and file formats in code ----
library(rentrez)
q <- 'KRAS[Gene Name] AND "Homo sapiens"[Organism] AND refseq[filter] AND mRNA[filter]'
res <- entrez_search(db = "nuccore", term = q)
res$count
summ <- entrez_summary(db = "nuccore", id = res$ids[1:3])
unname(extract_from_esummary(summ, "caption"))

# ---- Section 2.7 Hands-on: databases and file formats in code ----
url <- "https://rest.uniprot.org/uniprotkb/search?query=gene:KRAS+AND+organism_id:9606+AND+reviewed:true&fields=accession,gene_primary,length&format=tsv"
kras <- read.delim(url)
kras

# ---- Section 2.7 Hands-on: databases and file formats in code ----
library(Biostrings)
prot <- readAAStringSet("hbb_protein.fasta")
names(prot); width(prot)
alphabetFrequency(prot)[, c("L", "V", "A", "H")]   # count selected residues

# ---- Section 2.7 Hands-on: databases and file formats in code ----
fq <- readLines("sample.fastq")
quals <- fq[seq(4, length(fq), by = 4)]              # every 4th line
phred <- lapply(quals, function(q) utf8ToInt(q) - 33)
sapply(phred, mean)
sapply(phred, function(q) mean(10^(-q/10) > 0.01))  # fraction of bases with Q < 20
