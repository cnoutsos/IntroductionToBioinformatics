#!/bin/bash
set -eu   # stop on errors (pipefail omitted: commands piped into head are normal here)
# Chapter 18: Designing and Reporting a Bioinformatics Research Project
# Code from 'Introduction to Bioinformatics'. Run from inside the datasets/ folder:
#   cd datasets && bash ../code/ch18_Designing_and_Reporting_a_Bioinformatics_Research_Project/ch18.sh

# ---- Section 18.9 Hands-on: starting your project with code ----
mkdir -p my_project/{data/raw,data/processed,scripts,results/figures,results/tables,report}
cd my_project
printf "# My bioinformatics project\n\nQuestion:\nData sources:\nHow to run: bash scripts/run_all.sh\n" > README.md
printf "data/raw/\nresults/\n*.bam\n*.fastq.gz\n" > .gitignore
find . -type d | sort

# ---- Section 18.9 Hands-on: starting your project with code ----
# (illustrative - needs extra data, software, a GPU or a slow remote service)
# #!/bin/bash
# # scripts/run_all.sh - reproduce every result from the raw data
# set -euo pipefail
# python3 scripts/01_download.py            # fetch sequences / data
# bash    scripts/02_align.sh               # MUSCLE, BLAST, HMMER ...
# Rscript scripts/03_analysis.R             # statistics and figures
# quarto render report/report.qmd           # build the report
