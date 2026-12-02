#!/bin/bash
set -eu   # stop on errors (pipefail omitted: commands piped into head are normal here)
# Chapter 12: Protein Structure Prediction in the Age of AI
# Code from 'Introduction to Bioinformatics'. Run from inside the datasets/ folder:
#   cd datasets && bash ../code/ch12_Protein_Structure_Prediction_in_the_Age_of_AI/ch12.sh

# ---- Section 12.8 Hands-on: retrieving, predicting and evaluating structures ----
curl -s https://alphafold.ebi.ac.uk/api/prediction/P68871 | python3 -m json.tool | grep -E '"entryId"|"cifUrl"'
curl -s -o AF_P68871.cif https://alphafold.ebi.ac.uk/files/AF-P68871-F1-model_v6.cif
grep -c "^ATOM" AF_P68871.cif

# ---- Section 12.8 Hands-on: retrieving, predicting and evaluating structures ----
seq=$(grep -v ">" hbb_protein.fasta | tr -d '\n')
curl -s -X POST --data "$seq" https://api.esmatlas.com/foldSequence/v1/pdb/ > esmfold_hbb.pdb
head -2 esmfold_hbb.pdb

# ---- Section 12.8 Hands-on: retrieving, predicting and evaluating structures ----
# (illustrative - needs extra data, software, a GPU or a slow remote service)
# pip install "colabfold[alphafold]"           # or use the ColabFold notebook
# colabfold_batch --num-models 5 --amber hbb_protein.fasta colabfold_out/
# ls colabfold_out/*rank_001*
