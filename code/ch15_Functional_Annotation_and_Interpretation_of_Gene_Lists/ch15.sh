#!/bin/bash
set -eu   # stop on errors (pipefail omitted: commands piped into head are normal here)
# Chapter 15: Functional Annotation and Interpretation of Gene Lists
# Code from 'Introduction to Bioinformatics'. Run from inside the datasets/ folder:
#   cd datasets && bash ../code/ch15_Functional_Annotation_and_Interpretation_of_Gene_Lists/ch15.sh

# ---- Section 15.8 Hands-on: enrichment analysis through web APIs in R and Python ----
curl -s "https://string-db.org/api/tsv/network?identifiers=FKBP5%0dTSC22D3%0dPER1%0dDUSP1%0dKLF9%0dSGK1%0dNFKBIA%0dZFP36&species=9606" \
      | cut -f3,4,6 | head -4
