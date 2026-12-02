#!/bin/bash
set -eu   # stop on errors (pipefail omitted: commands piped into head are normal here)
# Chapter 7: R and Python for Bioinformatics
# Code from 'Introduction to Bioinformatics'. Run from inside the datasets/ folder:
#   cd datasets && bash ../code/ch07_R_and_Python_for_Bioinformatics/ch07.sh

# ---- Section 7.2 Getting started: RStudio, Jupyter and scripts ----
# (illustrative - needs extra data, software, a GPU or a slow remote service)
# conda create -n bioinfo -c conda-forge -c bioconda python=3.12 numpy pandas \
#       matplotlib seaborn scipy scikit-learn biopython jupyterlab r-base r-tidyverse
# conda activate bioinfo
# jupyter lab                 # opens JupyterLab in your web browser

# ---- Section 7.9 Scripts, projects and reproducibility ----
# (illustrative - needs extra data, software, a GPU or a slow remote service)
# pip install pandas seaborn biopython          # from PyPI
# conda install -c bioconda -c conda-forge pydeseq2 biopython   # or with conda

# ---- Section 7.10 Hands-on: a first analysis in both languages ----
grep -c ">" practice_sequences.fasta                     # number of sequences
tail -n +2 rnaseq_counts.csv | sort -t, -k2,2nr | head -3 | cut -d, -f1,2
