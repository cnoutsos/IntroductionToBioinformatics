# Chapter 4: Database Searching with BLAST
# Code from 'Introduction to Bioinformatics'. Run from inside the datasets/ folder:
#   cd datasets && Rscript ../code/ch04_Database_Searching_with_BLAST/ch04.R

# ---- Section 4.11 Hands-on: BLAST from the command line, R and Python ----
cols <- c("sseqid", "pident", "length", "evalue", "bitscore", "stitle")
hits <- read.delim("hbb_vs_human.tsv", header = FALSE, col.names = cols)
hits <- hits[!duplicated(hits$sseqid), ]           # keep best HSP per subject
hits$name <- sub(" \\[Homo sapiens\\]", "", hits$stitle)
signif_hits <- subset(hits, evalue < 1e-3 & name != "hemoglobin subunit beta")
signif_hits[, c("name", "pident", "evalue")]
plot(hits$pident, -log10(hits$evalue), pch = 19,
     xlab = "Percent identity", ylab = "-log10(E-value)")
text(hits$pident, -log10(hits$evalue), hits$name, pos = 4, cex = 0.6)

# ---- Section 4.11 Hands-on: BLAST from the command line, R and Python ----
out <- system2("blastp", c("-query", "hbb_protein.fasta", "-db", "human_prot",
                           "-evalue", "1e-10", "-outfmt", shQuote("6 sseqid pident evalue")),
               stdout = TRUE)
length(out); head(out, 2)

# ---- Section 4.12 Hands-on: finding homologs of yeast cytochrome c ----
library(Biostrings)
data(BLOSUM62)
cyc1 <- strsplit("CLQCHTVEKGG", "")[[1]]
cyc7 <- strsplit("CQQCHTIEEGG", "")[[1]]
S <- sum(BLOSUM62[cbind(cyc1, cyc7)])
bits <- (0.318 * S - log(0.134)) / log(2)
E <- 109 * 2e8 * 2^(-bits)          # query of 109 residues, database of 2 x 10^8
round(c(S = S, bits = bits, E = E), 1)

# ---- Section 4.12 Hands-on: finding homologs of yeast cytochrome c ----
cmd <- paste("blastp -query cyc1_yeast.fasta -db homolog_db -dbsize 300000000000",
             "-outfmt '6 sseqid pident evalue stitle'")
hits <- read.table(pipe(cmd), sep = "\t", quote = "",
                   col.names = c("id", "pident", "evalue", "title"))
hits$organism <- sub(" OX=.*", "", sub(".*OS=", "", hits$title))
hits$organism <- sub(" \\(strain.*", "", hits$organism)
query_org <- hits$organism[1]                     # the self-hit
hits$relationship <- ifelse(hits$organism == query_org, "same species: paralog?",
                            "other species: ortholog?")
hits[-1, c("organism", "pident", "evalue", "relationship")]
