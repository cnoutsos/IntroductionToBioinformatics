#!/bin/bash
# Chapter 13, Q10: FastQC on the book's FASTQ files (the same program Galaxy runs)
set -euo pipefail
mkdir -p fastqc_out
fastqc -q -o fastqc_out sample.fastq reads.fastq
for f in fastqc_out/*_fastqc.zip; do
  echo "== $f"; unzip -p "$f" "*/summary.txt" | cut -f1,2
done
