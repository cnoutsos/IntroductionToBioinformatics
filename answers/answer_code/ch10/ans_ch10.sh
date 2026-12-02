#!/bin/bash
# Chapter 10 answers (run inside the datasets/ folder)
set -euo pipefail
echo "Q1: absolute path: $(pwd)/hbb_protein.fasta ; relative path: hbb_protein.fasta"
# Q2 (a) creates project/, project/data and project/results in one command
mkdir -p /tmp/q2demo/project/{data,results} && ls /tmp/q2demo/project
# Q2 (c) total number of residues (sequence characters) in a FASTA file
grep -v ">" human_proteins.fasta | tr -d '\n' | wc -c
# Q3: count human sequences in a FASTA file
grep ">" human_proteins.fasta | grep -c "Homo sapiens"
# Q5: > overwrites, >> appends
echo first > q5.txt; echo second > q5.txt; echo third >> q5.txt; cat q5.txt; rm q5.txt
# Q7 implemented with awk: keep genes whose total count >= 10 (header kept)
awk -F, 'NR == 1 {print; next} {s = 0; for (i = 2; i <= NF; i++) s += $i; if (s >= 10) print}' \
    rnaseq_counts.csv > /tmp/filtered_counts.csv
echo "Q7: $(($(wc -l < /tmp/filtered_counts.csv) - 1)) genes kept"
