#!/bin/bash
set -eu   # stop on errors (pipefail omitted: commands piped into head are normal here)
# Chapter 13: Genome Informatics and High-Throughput Sequencing
# Code from 'Introduction to Bioinformatics'. Run from inside the datasets/ folder:
#   cd datasets && bash ../code/ch13_Genome_Informatics_and_High_Throughput_Sequencing/ch13.sh

# ---- Section 13.7 Hands-on: calling the sickle cell variant from sequencing reads ----
curl -s "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=NC_000011.10&seq_start=5225001&seq_stop=5230000&rettype=fasta" > hbb_region.fasta
head -1 hbb_region.fasta
sed -i.bak '1s/.*/>hbb_region/' hbb_region.fasta      # give the contig a short name
grep -v ">" hbb_region.fasta | tr -d '\n' | wc -c

# ---- Section 13.7 Hands-on: calling the sickle cell variant from sequencing reads ----
# write the helper script simulate_reads.py (also provided in this folder)
cat > simulate_reads.py <<'END_OF_SCRIPT'
#!/usr/bin/env python3
# simulate_reads.py - simulate 100-bp reads from a heterozygous sickle-cell carrier
import random
from Bio import SeqIO

random.seed(1)
ref = str(SeqIO.read("hbb_region.fasta", "fasta").seq).upper()
pos = 2002 - 1                           # 0-based position of the sickle SNV
assert ref[pos] == "T"
hap_normal = ref
hap_sickle = ref[:pos] + "A" + ref[pos + 1:]
comp = str.maketrans("ACGT", "TGCA")

with open("reads.fastq", "w") as fq:
    for n in range(2000):                            # ~40x coverage
        hap = random.choice([hap_normal, hap_sickle])
        start = random.randint(0, len(hap) - 100)
        read = list(hap[start:start + 100])
        for i in range(len(read)):                   # ~0.5% of bases randomized (~0.4% errors)
            if random.random() < 0.005:
                read[i] = random.choice("ACGT")
        read = "".join(read)
        if random.random() < 0.5:                    # reads come from both strands
            read = read.translate(comp)[::-1]
        fq.write(f"@read{n}\n{read}\n+\n{'I' * 100}\n")
print("wrote 2000 reads")
END_OF_SCRIPT

# ---- Section 13.7 Hands-on: calling the sickle cell variant from sequencing reads ----
python3 simulate_reads.py
head -2 reads.fastq | cut -c1-60

# ---- Section 13.7 Hands-on: calling the sickle cell variant from sequencing reads ----
bwa index hbb_region.fasta 2> /dev/null
bwa mem hbb_region.fasta reads.fastq 2> /dev/null | samtools sort -o reads.bam -
samtools index reads.bam
samtools flagstat reads.bam | grep -E "in total|mapped \("
samtools view reads.bam | head -2 | cut -f1-6
samtools depth -a reads.bam > depth.txt
awk '{s += $3} END {printf "mean depth %.1f\n", s/NR}' depth.txt

# ---- Section 13.7 Hands-on: calling the sickle cell variant from sequencing reads ----
bcftools mpileup -f hbb_region.fasta reads.bam 2> /dev/null | \
      bcftools call -mv -Ov -o variants.vcf 2> /dev/null
grep -v "^##" variants.vcf | cut -f1-6,10
