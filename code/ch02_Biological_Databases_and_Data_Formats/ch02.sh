#!/bin/bash
set -eu   # stop on errors (pipefail omitted: commands piped into head are normal here)
# Chapter 2: Biological Databases and Data Formats
# Code from 'Introduction to Bioinformatics'. Run from inside the datasets/ folder:
#   cd datasets && bash ../code/ch02_Biological_Databases_and_Data_Formats/ch02.sh

# ---- Section 2.7 Hands-on: databases and file formats in code ----
curl -s "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=protein&id=NP_000509.1&rettype=fasta" > hbb_ncbi.fasta
head -2 hbb_ncbi.fasta

# ---- Section 2.7 Hands-on: databases and file formats in code ----
curl -s "https://rest.uniprot.org/uniprotkb/P01116.fasta" | head -2

# ---- Section 2.7 Hands-on: databases and file formats in code ----
echo "Reads: $(( $(wc -l < sample.fastq) / 4 ))"
awk 'NR % 4 == 2 {print length($0)}' sample.fastq    # read lengths
