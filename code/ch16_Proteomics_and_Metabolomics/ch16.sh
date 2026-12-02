#!/bin/bash
set -eu   # stop on errors (pipefail omitted: commands piped into head are normal here)
# Chapter 16: Proteomics and Metabolomics
# Code from 'Introduction to Bioinformatics'. Run from inside the datasets/ folder:
#   cd datasets && bash ../code/ch16_Proteomics_and_Metabolomics/ch16.sh

# ---- Section 16.11 Hands-on: peptides, proteins and metabolites in R and Python ----
grep -v ">" hbb_protein.fasta | tr -d '\n' | cut -c2- > hba.txt
perl -pe 's/([KR])(?=[^P])/$1\n/g' hba.txt | head -4
perl -pe 's/([KR])(?=[^P])/$1\n/g' hba.txt | wc -l

# ---- Section 16.11 Hands-on: peptides, proteins and metabolites in R and Python ----
head -3 proteomics_lfq.csv
awk -F, 'NR > 1 {for (j = 3; j <= 8; j++) if ($j == 0) z[j]++} END {for (j = 3; j <= 8; j++) printf "%d ", z[j]; print ""}' proteomics_lfq.csv
