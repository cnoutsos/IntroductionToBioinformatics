# Chapter 18: Designing and Reporting a Bioinformatics Research Project
# Code from 'Introduction to Bioinformatics'. Run from inside the datasets/ folder:
#   cd datasets && Rscript ../code/ch18_Designing_and_Reporting_a_Bioinformatics_Research_Project/ch18.R

# ---- Section 18.9 Hands-on: starting your project with code ----
library(rentrez)
s <- entrez_search(db = "gene", term = "HBB[Gene Name] AND Homo sapiens[Organism]")
g <- entrez_summary(db = "gene", id = s$ids[1])
c(g$name, g$description, g$maplocation)
p <- entrez_search(db = "pubmed",
                   term = "HBB[Title/Abstract] AND sickle cell[Title/Abstract]")
p$count
