# Chapter 13: Genome Informatics and High-Throughput Sequencing
# Code from 'Introduction to Bioinformatics'. Run from inside the datasets/ folder:
#   cd datasets && python3 ../code/ch13_Genome_Informatics_and_High_Throughput_Sequencing/ch13.py

# ---- Section 13.7 Hands-on: calling the sickle cell variant from sequencing reads ----
import pysam
from collections import Counter

bam = pysam.AlignmentFile("reads.bam", "rb")
bases = Counter()
for col in bam.pileup("hbb_region", 2001, 2002, truncate=True):   # 0-based start
    for read in col.pileups:
        if not read.is_del and not read.is_refskip:
            bases[read.alignment.query_sequence[read.query_position]] += 1
print(dict(bases))

import pandas as pd
vcf = pd.read_csv("variants.vcf", sep="\t", comment="#", header=None,
                  names=["chrom", "pos", "id", "ref", "alt", "qual", "filter",
                         "info", "format", "sample"])
vcf["genomic_pos"] = vcf.pos + 5225000
print(vcf[["pos", "genomic_pos", "ref", "alt", "qual"]].to_string(index=False))
