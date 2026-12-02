#!/bin/bash
# pipeline.sh - run the whole analysis from raw data to figure
set -euo pipefail
mkdir -p results
python3 fasta_stats.py human_proteins.fasta -o results/stats.tsv
Rscript summarize_stats.R results/stats.tsv results/length_vs_hydrophobicity.png
echo "Done: $(ls results | wc -l) files in results/"
