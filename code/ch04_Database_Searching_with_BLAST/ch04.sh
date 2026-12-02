#!/bin/bash
set -eu   # stop on errors (pipefail omitted: commands piped into head are normal here)
# Chapter 4: Database Searching with BLAST
# Code from 'Introduction to Bioinformatics'. Run from inside the datasets/ folder:
#   cd datasets && bash ../code/ch04_Database_Searching_with_BLAST/ch04.sh

# ---- Section 4.10 BLAST beyond the web page ----
# (illustrative - needs extra data, software, a GPU or a slow remote service)
# makeblastdb -in my_proteins.fasta -dbtype prot -out mydb
# blastp -query query.fasta -db mydb -evalue 1e-5 \
#          -outfmt 6 -max_target_seqs 10 -out results.tsv

# ---- Section 4.11 Hands-on: BLAST from the command line, R and Python ----
blastp -version
ids="NP_000509.1,NP_000510.1,NP_000549.1,NP_000550.2,NP_000175.1,NP_005321.1,\
NP_005323.1,NP_001003938.1,NP_005322.1,NP_005359.1,NP_067080.1,NP_599030.1,\
NP_004976.2,NP_000198.1,NP_000230.1"
curl -s "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=protein&id=${ids}&rettype=fasta" > human_proteins.fasta
grep -c ">" human_proteins.fasta

# ---- Section 4.11 Hands-on: BLAST from the command line, R and Python ----
makeblastdb -in human_proteins.fasta -dbtype prot -out human_prot -parse_seqids
ls human_prot.*

# ---- Section 4.11 Hands-on: BLAST from the command line, R and Python ----
blastp -query hbb_protein.fasta -db human_prot -evalue 10 \
         -outfmt "6 sseqid pident length evalue bitscore stitle" \
         -out hbb_vs_human.tsv
cut -f1-5 hbb_vs_human.tsv

# ---- Section 4.11 Hands-on: BLAST from the command line, R and Python ----
blastx -query hbb_variants.fasta -db human_prot -max_target_seqs 5 \
         -outfmt "6 qseqid sseqid pident length mismatch evalue" | head -3
blastx -query hbb_variants.fasta -db human_prot -max_target_seqs 1 \
         -outfmt "6 qseqid sseqid pident mismatch" | grep sickle | head -1

# ---- Section 4.11 Hands-on: BLAST from the command line, R and Python ----
# (illustrative - needs extra data, software, a GPU or a slow remote service)
# blastp -query hbb_protein.fasta -db swissprot -remote \
#          -entrez_query "Homo sapiens[Organism]" -max_target_seqs 20 \
#          -outfmt "6 sacc pident length evalue stitle" -out hbb_swissprot.tsv

# ---- Section 4.11 Hands-on: BLAST from the command line, R and Python ----
# write the helper script run_blast.sh (also provided in this folder)
cat > run_blast.sh <<'END_OF_SCRIPT'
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
END_OF_SCRIPT

# ---- Section 4.11 Hands-on: BLAST from the command line, R and Python ----
bash run_blast.sh

# ---- Section 4.12 Hands-on: finding homologs of yeast cytochrome c ----
awk '/^>/ {p = /CYC1_YEAST/} p' homolog_db.fasta > cyc1_yeast.fasta
makeblastdb -in homolog_db.fasta -dbtype prot -out homolog_db > /dev/null
blastp -query cyc1_yeast.fasta -db homolog_db -dbsize 300000000000 \
    -outfmt "6 sseqid pident length bitscore evalue" | cut -d'|' -f3-
