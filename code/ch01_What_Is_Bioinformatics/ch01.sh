#!/bin/bash
set -eu   # stop on errors (pipefail omitted: commands piped into head are normal here)
# Chapter 1: What Is Bioinformatics?
# Code from 'Introduction to Bioinformatics'. Run from inside the datasets/ folder:
#   cd datasets && bash ../code/ch01_What_Is_Bioinformatics/ch01.sh

# ---- Section 1.10 Hands-on: the sickle cell investigation in code ----
grep -c ">" hbb_variants.fasta          # how many sequences?
grep ">" hbb_variants.fasta             # their names
grep -v ">" hbb_variants.fasta | head -1   # first sequence line

# ---- Section 1.10 Hands-on: the sickle cell investigation in code ----
# (illustrative - needs extra data, software, a GPU or a slow remote service)
# blastn -query hbb_variants.fasta -db nt -remote -max_target_seqs 5 \
#          -outfmt "6 qseqid sseqid pident length evalue stitle" | head
