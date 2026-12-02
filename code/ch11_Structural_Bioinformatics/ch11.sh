#!/bin/bash
set -eu   # stop on errors (pipefail omitted: commands piped into head are normal here)
# Chapter 11: Structural Bioinformatics
# Code from 'Introduction to Bioinformatics'. Run from inside the datasets/ folder:
#   cd datasets && bash ../code/ch11_Structural_Bioinformatics/ch11.sh

# ---- Section 11.9 Hands-on: why does Val6 make hemoglobin stick? ----
curl -s -O https://files.rcsb.org/download/2HBS.cif
curl -s -O https://files.rcsb.org/download/4MPM.cif
grep -c "^ATOM" 2HBS.cif                              # protein atoms
grep "^HETATM" 2HBS.cif | awk '{print $6}' | sort | uniq -c   # hetero groups
grep "_reflns.d_resolution_high" 2HBS.cif 4MPM.cif

# ---- Section 11.9 Hands-on: why does Val6 make hemoglobin stick? ----
# (illustrative - needs extra data, software, a GPU or a slow remote service)
# open 2hbs
# color bychain
# show /H:6 /B:85,88 atoms
# style /H:6 /B:85,88 sphere
# view /H:6
# save val6_pocket.png width 1200 supersample 3
