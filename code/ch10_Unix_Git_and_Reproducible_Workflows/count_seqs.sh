#!/bin/bash
# count_seqs.sh - count sequences in every FASTA file in the current directory
for f in *.fasta; do
    n=$(grep -c ">" "$f")
    echo "$f: $n sequences"
done
