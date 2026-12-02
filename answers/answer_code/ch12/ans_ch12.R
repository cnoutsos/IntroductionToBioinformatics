# Chapter 12, Q10 in R: pLDDT and PAE of the AlphaFold model of human p53
library(jsonlite); library(bio3d)
meta <- fromJSON("https://alphafold.ebi.ac.uk/api/prediction/P04637")
meta <- meta[meta$entryId == "AF-P04637-F1", ]      # the API also returns isoform models
download.file(meta$cifUrl, "AF_P04637.cif", quiet = TRUE)
af <- read.cif("AF_P04637.cif")
ca <- af$atom[af$calpha, ]
cat("length", nrow(ca), " mean pLDDT", round(mean(ca$b), 1), "\n")
table(cut(ca$b, c(0, 50, 70, 90, 100), right = FALSE))
pae <- fromJSON(meta$paeDocUrl)$predicted_aligned_error[[1]]
cat("mean PAE in DNA-binding domain (95-292):", round(mean(pae[95:292, 95:292]), 1), "\n")
png("ch12_q10_p53_plddt_R.png", width = 1000, height = 500, res = 120)
plot(ca$resno, ca$b, type = "l", xlab = "Residue", ylab = "pLDDT", ylim = c(0, 100))
abline(h = c(50, 70, 90), lty = 2, col = "gray"); invisible(dev.off())
