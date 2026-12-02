# Answer code for Chapter 6 review questions (R).
# Run from the data directory:
#   cd /home/claude/book/data && Rscript /home/claude/book/new/answer_code/ch06/ans_ch06.R
# Writes no files.
suppressMessages({library(ape); library(phangorn)})

cat("Q3: number of trees for 6 sequences\n")
n_unrooted <- function(n) prod(seq(1, 2 * n - 5, by = 2))
n_rooted   <- function(n) prod(seq(1, 2 * n - 3, by = 2))
print(c(unrooted = n_unrooted(6), rooted = n_rooted(6)))

cat("\nQ4: p-distance and Jukes-Cantor distance, 75 differences in 500 sites\n")
jc <- function(p) -3/4 * log(1 - 4/3 * p)
p <- 75 / 500
print(c(p = p, jc = round(jc(p), 4)))
print(jc(0.75))          # log(0) -> Inf

cat("\nQ6: parsimony scores\n")
seqs <- c(W = "AAGCTA", X = "AAGTTC", Y = "GTCCTA", Z = "GTCTTC")
mat <- do.call(rbind, strsplit(seqs, ""))
dat <- phyDat(mat, type = "DNA")
trees <- c(T1 = "((W,X),(Y,Z));", T2 = "((W,Y),(X,Z));", T3 = "((W,Z),(X,Y));")
print(sapply(trees, function(s) parsimony(read.tree(text = s), dat)))
# per-site costs
print(t(sapply(trees, function(s) parsimony(read.tree(text = s), dat, site = "site")[attr(dat, "index")])))
informative <- apply(mat, 2, function(col) sum(table(col) >= 2) >= 2)
print(which(informative))

cat("\nQ7: BIC comparison of LG+G4 and LG+I+G4 (values from globins.iqtree, Section 6.11)\n")
lnl <- c(LG_G4 = -2701.865, LG_I_G4 = -2701.361)
bic <- c(LG_G4 = 5584.113, LG_I_G4 = 5588.115)
n_sites <- 150
print(c(delta_minus2lnL = round(-2 * (lnl[["LG_I_G4"]] - lnl[["LG_G4"]]), 3),
        penalty_one_param = round(log(n_sites), 3),
        delta_BIC = round(bic[["LG_I_G4"]] - bic[["LG_G4"]], 3)))
