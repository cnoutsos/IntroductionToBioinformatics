#!/bin/bash
# Chapter 10, Q10: a model sequence of commands for a course repository
set -euo pipefail
mkdir -p bioinfo-course && cd bioinfo-course
mkdir -p ch07 ch08 ch09 data
printf "# Introduction to Bioinformatics - coursework\n\nChapters 6-8: R and Python basics, visualization, clustering and PCA.\nRun scripts from the data/ folder.\n" > README.md
printf "*.png\n.Rhistory\n.ipynb_checkpoints/\n" > .gitignore
git init -q
git add README.md .gitignore && git commit -q -m "Start course repository with README and .gitignore"
echo 'counts <- read.csv("../data/rnaseq_counts.csv", row.names = 1)' > ch07/basics.R
git add ch07 && git commit -q -m "Add Chapter 7 script reading the count table"
echo 'import pandas as pd' > ch08/plots.py
git add ch08 && git commit -q -m "Add Chapter 8 plotting script"
git log --oneline
# To publish: create an empty repository on GitHub, then
#   git remote add origin https://github.com/<user>/bioinfo-course.git
#   git push -u origin main
