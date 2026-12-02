#!/bin/bash
set -eu   # stop on errors (pipefail omitted: commands piped into head are normal here)
# Chapter 5: Scoring Matrices, Profiles and Remote Homology
# Code from 'Introduction to Bioinformatics'. Run from inside the datasets/ folder:
#   cd datasets && bash ../code/ch05_Scoring_Matrices_Profiles_and_Remote_Homology/ch05.sh

# ---- Section 5.8 Hands-on: PSSMs, PSI-BLAST and HMMER ----
makeblastdb -in human_proteins.fasta -dbtype prot -out human_prot > /dev/null  # if not already built
psiblast -query hbb_protein.fasta -db human_prot -num_iterations 3 \
           -outfmt "6 sseqid pident evalue" -out psi.tsv \
           -out_ascii_pssm hbb.pssm 2> /dev/null
grep NP_005359 psi.tsv          # myoglobin
grep -A3 "Last position-specific" hbb.pssm | cut -c1-60

# ---- Section 5.8 Hands-on: PSSMs, PSI-BLAST and HMMER ----
curl -s -o PF00042.hmm.gz \
    "https://www.ebi.ac.uk/interpro/wwwapi//entry/pfam/PF00042?annotation=hmm"
gunzip -f PF00042.hmm.gz
head -3 PF00042.hmm
hmmsearch --tblout pfam_hits.tbl -E 1e-3 PF00042.hmm human_proteins.fasta > /dev/null
grep -v "^#" pfam_hits.tbl | awk '{print $1, $5, $6}'

# ---- Section 5.8 Hands-on: PSSMs, PSI-BLAST and HMMER ----
muscle -align human_proteins.fasta -output all_aligned.fa 2> /dev/null
hmmbuild my_profile.hmm all_aligned.fa | grep -A2 "^# idx"
