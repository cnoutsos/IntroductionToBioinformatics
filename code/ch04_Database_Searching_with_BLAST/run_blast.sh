#!/bin/bash
# run_blast.sh - search each query file against a database
db=human_prot
mkdir -p results
for q in hbb_protein.fasta hbb_variants.fasta; do
    name=$(basename "$q" .fasta)
    if grep -q "^>.*coding" "$q"; then prog=blastx; else prog=blastp; fi
    $prog -query "$q" -db "$db" -evalue 1e-5 -outfmt 6 > "results/${name}.tsv"
    echo "$name: $prog, $(cut -f2 results/${name}.tsv | sort -u | wc -l) subjects"
done
