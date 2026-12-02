# Chapter 12: Protein Structure Prediction in the Age of AI
# Code from 'Introduction to Bioinformatics'. Run from inside the datasets/ folder:
#   cd datasets && Rscript ../code/ch12_Protein_Structure_Prediction_in_the_Age_of_AI/ch12.R

# ---- Section 12.8 Hands-on: retrieving, predicting and evaluating structures ----
library(jsonlite)
library(bio3d)
meta <- fromJSON("https://alphafold.ebi.ac.uk/api/prediction/P68871")
meta$entryId
download.file(meta$cifUrl, "AF_P68871.cif", quiet = TRUE)
af <- read.cif("AF_P68871.cif")
ca <- af$atom[af$calpha, ]
plddt <- ca$b
c(n = length(plddt), mean = round(mean(plddt), 1), min = round(min(plddt), 1))
ca$resno[plddt < 70]              # low-confidence residues
pae <- fromJSON(meta$paeDocUrl)$predicted_aligned_error[[1]]
dim(pae); round(mean(pae), 2)
plot(ca$resno, plddt, type = "l", xlab = "Residue", ylab = "pLDDT", ylim = c(0, 100))

# Superimpose on the crystal structure (2HBS chain B numbering lacks Met1)
xtal <- read.cif("2HBS.cif")
xb <- xtal$atom[atom.select(xtal, chain = "B", elety = "CA")$atom, ]
common <- xb$resno[(xb$resno + 1) %in% ca$resno]
fx <- as.vector(t(as.matrix(xb[match(common, xb$resno), c("x", "y", "z")])))
mv <- as.vector(t(as.matrix(ca[match(common + 1, ca$resno), c("x", "y", "z")])))
length(common); round(rmsd(fx, fit.xyz(fx, mv)), 2)

# ---- Section 12.8 Hands-on: retrieving, predicting and evaluating structures ----
library(httr)
seq <- paste(readLines("hbb_protein.fasta")[-1], collapse = "")
r <- POST("https://api.esmatlas.com/foldSequence/v1/pdb/", body = seq)
writeLines(content(r, as = "text", encoding = "UTF-8"), "esmfold_hbb_R.pdb")
esm <- read.pdb("esmfold_hbb_R.pdb")
round(mean(esm$atom$b[esm$calpha]), 2)             # mean pLDDT (0-1 scale)
