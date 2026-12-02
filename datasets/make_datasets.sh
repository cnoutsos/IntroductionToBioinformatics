#!/bin/bash
# make_datasets.sh - regenerate the public (downloadable) data sets used in the book
# Requires: curl, python3 with Biopython. Run from inside this datasets/ folder.
set -euo pipefail
EU="https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"

# Human HBB protein (NP_000509.1)
curl -s "${EU}?db=protein&id=NP_000509.1&rettype=fasta" > hbb_protein_ncbi.fasta

# 12 human globins + 3 unrelated control proteins (Chapters 4, 5, 6, 10)
ids="NP_000509.1,NP_000510.1,NP_000549.1,NP_000550.2,NP_000175.1,NP_005321.1,NP_005323.1,NP_001003938.1,NP_005322.1,NP_005359.1,NP_067080.1,NP_599030.1,NP_004976.2,NP_000198.1,NP_000230.1"
curl -s "${EU}?db=protein&id=${ids}&rettype=fasta" > human_proteins.fasta

# 5 kb of chromosome 11 around HBB, GRCh38 (Chapter 13)
curl -s "${EU}?db=nuccore&id=NC_000011.10&seq_start=5225001&seq_stop=5230000&rettype=fasta" \
  | sed '1s/.*/>hbb_region NC_000011.10:5225001-5230000 Homo sapiens chromosome 11, GRCh38.p14/' > hbb_region.fasta

# Crystal structures (Chapters 1, 2, 5, 11, 12)
curl -s -O https://files.rcsb.org/download/2HBS.cif
curl -s -O https://files.rcsb.org/download/4MPM.cif

# Simulated reads from a heterozygous sickle-cell carrier (Chapter 13)
python3 simulate_reads.py

# Cytochrome c and alcohol dehydrogenase proteins from UniProt (Chapter 4, Section 4.12)
: > homolog_db.fasta
for acc in P00044 P00045 P00004 P99999 P84029 P00068 P00334 P91615 Q24641; do
  curl -s "https://rest.uniprot.org/uniprotkb/${acc}.fasta" >> homolog_db.fasta; sleep 0.3
done
awk '/^>/ {p = /ADH_DROME/; if (p) print ">unknown_query identity withheld"; next} p' homolog_db.fasta \
  | awk 'NR == 1 {print; next} {s = s $0} END {for (i = 1; i <= length(s); i += 60) print substr(s, i, 60)}' > unknown_query.fasta

# Beta- and alpha-globins from 13 vertebrates (Chapter 6)
bash make_vertebrate_globins.sh > vertebrate_globins.fasta

# Simulated proteomics and metabolomics tables (Chapter 16; fixed seed)
python3 simulate_proteomics.py

echo "Done. Synthetic teaching files (rnaseq_counts.csv, practice_sequences.fasta, sample.fastq,"
echo "hbb_variants.fasta, globin_alignment.fa) are distributed with the book and are not downloaded."
