#!/bin/bash
set -eu   # stop on errors (pipefail omitted: commands piped into head are normal here)
# Chapter 6: Multiple Sequence Alignment and Molecular Phylogenetics
# Code from 'Introduction to Bioinformatics'. Run from inside the datasets/ folder:
#   cd datasets && bash ../code/ch06_Multiple_Sequence_Alignment_and_Molecular_Phylogenetics/ch06.sh

# ---- Section 6.10 Hands-on: building a vertebrate globin data set ----
# (illustrative - needs extra data, software, a GPU or a slow remote service)
# EUTILS="https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
# curl -s "$EUTILS?db=protein&id=NP_000509.1&rettype=fasta&email=your.name@university.edu"
# while read label acc; do

# ---- Section 6.10 Hands-on: building a vertebrate globin data set ----
grep -c ">" vertebrate_globins.fasta
grep ">" vertebrate_globins.fasta | head -3

# ---- Section 6.11 Hands-on: alignment and trees from the command line, R and Python ----
muscle -align vertebrate_globins.fasta -output globins_muscle.fa 2> /dev/null
mafft --auto --quiet vertebrate_globins.fasta > globins_mafft.fa
awk '/^>/ {n++; next} n == 1 {len += length($0)} END {print n, "sequences,", len, "columns"}' globins_muscle.fa
awk '/^>/ {if (id) printf "%-23s %s\n", id, substr(s, 1, 56); id = substr($1, 2); s = ""; next} \
      {s = s $0} END {printf "%-23s %s\n", id, substr(s, 1, 56)}' globins_muscle.fa

# ---- Section 6.11 Hands-on: alignment and trees from the command line, R and Python ----
iqtree2 -s globins_muscle.fa -m MFP -B 1000 --seed 1 -T 1 --prefix globins -quiet
grep "Best-fit model" globins.iqtree
grep -A6 "List of models sorted by BIC" globins.iqtree | awk 'NR > 3 {print $1, $2, $9}'
grep -E "Gamma shape alpha|Log-likelihood of the tree" globins.iqtree
ls globins.*

# ---- Section 6.11 Hands-on: alignment and trees from the command line, R and Python ----
FastTree -lg -gamma -quiet globins_muscle.fa > globins_fasttree.nwk
cut -c1-70 globins_fasttree.nwk
