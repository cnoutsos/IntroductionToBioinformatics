# Chapter 13: Genome Informatics and High-Throughput Sequencing
# Code from 'Introduction to Bioinformatics'. Run from inside the datasets/ folder:
#   cd datasets && Rscript ../code/ch13_Genome_Informatics_and_High_Throughput_Sequencing/ch13.R

# ---- Section 13.7 Hands-on: calling the sickle cell variant from sequencing reads ----
depth <- read.table("depth.txt", col.names = c("contig", "pos", "depth"))
summary(depth$depth)
vcf <- read.table("variants.vcf", comment.char = "#", sep = "\t",
                  colClasses = c(V4 = "character", V5 = "character"))
vcf[, c(2, 4, 5, 10)]
plot(depth$pos, depth$depth, type = "l", xlab = "Position in region",
     ylab = "Read depth")
abline(v = vcf$V2, col = "red", lty = 2)
