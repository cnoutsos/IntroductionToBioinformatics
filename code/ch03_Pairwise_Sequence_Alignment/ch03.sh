#!/bin/bash
set -eu   # stop on errors (pipefail omitted: commands piped into head are normal here)
# Chapter 3: Pairwise Sequence Alignment
# Code from 'Introduction to Bioinformatics'. Run from inside the datasets/ folder:
#   cd datasets && bash ../code/ch03_Pairwise_Sequence_Alignment/ch03.sh

# ---- Section 3.8 Hands-on: alignment in R, Python and the shell ----
printf ">s1\nCATGTTA\n" > s1.fa; printf ">s2\nCACTGTA\n" > s2.fa
needle -asequence s1.fa -bsequence s2.fa -gapopen 10 -gapextend 0.5 \
         -outfile s1_s2.needle -auto
grep -E "Identity|Gaps|Score" s1_s2.needle
