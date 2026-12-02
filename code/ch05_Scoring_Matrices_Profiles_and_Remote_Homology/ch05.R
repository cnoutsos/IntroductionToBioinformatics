# Chapter 5: Scoring Matrices, Profiles and Remote Homology
# Code from 'Introduction to Bioinformatics'. Run from inside the datasets/ folder:
#   cd datasets && Rscript ../code/ch05_Scoring_Matrices_Profiles_and_Remote_Homology/ch05.R

# ---- Section 5.8 Hands-on: PSSMs, PSI-BLAST and HMMER ----
sites <- c("CCAAATTAGGAAA", "CCAAATTCGGATA", "CCCATTTCGAAAA", "CCTATTTAGTATA",
           "CCAAATTAGGAAA", "CCAAATTGGCAAA", "TCTATTTTGGAAA", "CCAATTTTCAAAA",
           "CCAAATTAGGAAA", "CCTATTAAGAAAA")
mat <- do.call(rbind, strsplit(sites, ""))            # 10 x 13 character matrix
counts <- sapply(1:ncol(mat), function(k)
                 table(factor(mat[, k], levels = c("A", "C", "G", "T"))))
counts[, 1:5]
Z <- length(sites); p <- 0.25
pssm <- log(((counts + p) / (Z + 1)) / p)
round(pssm[, 1:5], 1)

score_seq <- function(s, pssm) {
  b <- strsplit(s, "")[[1]]
  sum(pssm[cbind(match(b, rownames(pssm)), seq_along(b))])
}
score_seq("CCTATTTAGGATA", pssm)
max_score <- sum(apply(pssm, 2, max))
max_score

# ---- Section 5.8 Hands-on: PSSMs, PSI-BLAST and HMMER ----
lines <- grep("^#", readLines("pfam_hits.tbl"), invert = TRUE, value = TRUE)
f <- strsplit(lines, " +")
hmm_hits <- data.frame(target = sapply(f, `[`, 1),
                       evalue = as.numeric(sapply(f, `[`, 5)),
                       bits   = as.numeric(sapply(f, `[`, 6)))
nrow(hmm_hits)
setdiff(sub(" .*", "", sub(">", "", grep(">", readLines("human_proteins.fasta"),
                                         value = TRUE))), hmm_hits$target)
