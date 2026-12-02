#!/bin/bash
set -eu   # stop on errors (pipefail omitted: commands piped into head are normal here)
# Chapter 10: Unix, Git and Reproducible Workflows
# Code from 'Introduction to Bioinformatics'. Run from inside the datasets/ folder:
#   cd datasets && bash ../code/ch10_Unix_Git_and_Reproducible_Workflows/ch10.sh

# ---- Section 10.3 Looking inside files ----
# (illustrative - needs extra data, software, a GPU or a slow remote service)
# head -n 4 reads.fastq          # first 4 lines
# tail -n 20 results.txt         # last 20 lines
# less genome.gff                # scroll through a file (q to quit)
# cat small_file.txt             # print a whole (small) file
# wc -l reads.fastq              # count lines
# zcat reads.fastq.gz | head     # peek inside a compressed file

# ---- Section 10.4 Redirection, pipes and text-processing tools ----
# (illustrative - needs extra data, software, a GPU or a slow remote service)
# grep ">" proteins.fasta > headers.txt     # write (overwrites!)
# grep ">" more.fasta >> headers.txt        # append

# ---- Section 10.4 Redirection, pipes and text-processing tools ----
# (illustrative - needs extra data, software, a GPU or a slow remote service)
# grep -c ">" proteins.fasta
# echo $(( $(wc -l < reads.fastq) / 4 ))
# grep -v "^#" genes.gtf | awk '$3 == "gene"' | cut -f1 | sort | uniq -c | sort -nr | head

# ---- Section 10.5 Processes, remote servers and software ----
# (illustrative - needs extra data, software, a GPU or a slow remote service)
# ssh username@server.university.edu
# scp results.csv username@server.university.edu:~/project/
# rsync -av data/ username@server.university.edu:~/project/data/

# ---- Section 10.5 Processes, remote servers and software ----
# (illustrative - needs extra data, software, a GPU or a slow remote service)
# conda create -n rnaseq -c conda-forge -c bioconda fastqc star samtools subread
# conda activate rnaseq
# conda env export > environment.yml     # record the environment

# ---- Section 10.5 Processes, remote servers and software ----
# write the helper script count_seqs.sh (also provided in this folder)
cat > count_seqs.sh <<'END_OF_SCRIPT'
#!/bin/bash
# count_seqs.sh - count sequences in every FASTA file in the current directory
for f in *.fasta; do
    n=$(grep -c ">" "$f")
    echo "$f: $n sequences"
done
END_OF_SCRIPT

# ---- Section 10.5 Processes, remote servers and software ----
bash count_seqs.sh | head -3

# ---- Section 10.7 Version control with Git ----
# (illustrative - needs extra data, software, a GPU or a slow remote service)
# git config --global user.name "Your Name"          # one-time setup
# git config --global user.email "you@example.edu"
# git init                     # start tracking the current folder
# git status                   # what has changed?
# git add analysis.R           # stage a file
# git commit -m "Add PCA of globin expression data"
# git log --oneline            # view history
# git diff                     # see unstaged changes

# ---- Section 10.7 Version control with Git ----
# (illustrative - needs extra data, software, a GPU or a slow remote service)
# git branch -M main           # name the branch "main" (older Git calls it "master")
# git remote add origin https://github.com/username/globin-analysis.git
# git push -u origin main      # upload commits
# git pull                     # download collaborators' commits
# git clone https://github.com/username/other-project.git   # copy a repo

# ---- Section 10.8 Hands-on: a small reproducible pipeline in Bash, Python and R ----
grep ">" human_proteins.fasta | head -3
grep ">" human_proteins.fasta | grep -c "hemoglobin"
awk '/^>/ {if (name) print name, len; name=$1; len=0; next} {len += length($0)} END {print name, len}' human_proteins.fasta | sort -k2,2n | head -3

# ---- Section 10.8 Hands-on: a small reproducible pipeline in Bash, Python and R ----
# write the helper script fasta_stats.py (also provided in this folder)
cat > fasta_stats.py <<'END_OF_SCRIPT'
#!/usr/bin/env python3
# fasta_stats.py - report length and composition of each sequence in a FASTA file
import argparse
from Bio import SeqIO

parser = argparse.ArgumentParser(description="Per-sequence statistics for a FASTA file")
parser.add_argument("fasta", help="input FASTA file")
parser.add_argument("-o", "--out", default="stats.tsv", help="output TSV file")
args = parser.parse_args()

with open(args.out, "w") as out:
    out.write("id\tlength\thydrophobic_pct\n")
    for rec in SeqIO.parse(args.fasta, "fasta"):
        s = str(rec.seq).upper()
        hyd = 100 * sum(s.count(a) for a in "AVILMFWC") / len(s)
        out.write(f"{rec.id}\t{len(s)}\t{hyd:.1f}\n")
print(f"wrote {args.out}")
END_OF_SCRIPT

# ---- Section 10.8 Hands-on: a small reproducible pipeline in Bash, Python and R ----
# write the helper script summarize_stats.R (also provided in this folder)
cat > summarize_stats.R <<'END_OF_SCRIPT'
#!/usr/bin/env Rscript
# summarize_stats.R - summarize the output of fasta_stats.py
args <- commandArgs(trailingOnly = TRUE)
stats <- read.delim(args[1])
cat("Sequences:", nrow(stats), "\n")
cat("Median length:", median(stats$length), "\n")
print(stats[order(-stats$hydrophobic_pct), ][1:3, ])
png(args[2], width = 800, height = 600, res = 120)
plot(stats$length, stats$hydrophobic_pct, pch = 19,
     xlab = "Length (aa)", ylab = "% hydrophobic residues")
invisible(dev.off())
END_OF_SCRIPT

# ---- Section 10.8 Hands-on: a small reproducible pipeline in Bash, Python and R ----
# write the helper script pipeline.sh (also provided in this folder)
cat > pipeline.sh <<'END_OF_SCRIPT'
#!/bin/bash
# pipeline.sh - run the whole analysis from raw data to figure
set -euo pipefail
mkdir -p results
python3 fasta_stats.py human_proteins.fasta -o results/stats.tsv
Rscript summarize_stats.R results/stats.tsv results/length_vs_hydrophobicity.png
echo "Done: $(ls results | wc -l) files in results/"
END_OF_SCRIPT

# ---- Section 10.8 Hands-on: a small reproducible pipeline in Bash, Python and R ----
# (illustrative - needs extra data, software, a GPU or a slow remote service)
# bash pipeline.sh

# ---- Section 10.8 Hands-on: a small reproducible pipeline in Bash, Python and R ----
# (illustrative - needs extra data, software, a GPU or a slow remote service)
# name: fasta-pipeline
# channels: [conda-forge, bioconda]
# dependencies:
#   - python=3.11
#   - biopython
#   - r-base=4.3
#   - blast
#   - hmmer

# ---- Section 10.8 Hands-on: a small reproducible pipeline in Bash, Python and R ----
# (illustrative - needs extra data, software, a GPU or a slow remote service)
# git init -q
# printf "results/\n*.png\n" > .gitignore
# git add fasta_stats.py summarize_stats.R pipeline.sh environment.yml .gitignore
# git -c user.name="Student" -c user.email="student@example.edu" commit -q -m "Add FASTA statistics pipeline"
# git log --oneline | wc -l
