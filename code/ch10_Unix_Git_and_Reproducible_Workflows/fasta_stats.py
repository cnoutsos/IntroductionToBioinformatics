#!/usr/bin/env python3
# fasta_stats.py - report length and composition of each sequence in a FASTA file
import argparse
from Bio import SeqIO

parser = argparse.ArgumentParser(description="Per-sequence statistics for a FASTA file")
parser.add_argument("fasta", help="input FASTA file")
parser.add_argument("-o", "--out", default="stats.tsv", help="output TSV file")
args = parser.parse_args()

with open(args.out, "w") as out:
    out.write("id\tlength\thydrophobic_pct\n")
    for rec in SeqIO.parse(args.fasta, "fasta"):
        s = str(rec.seq).upper()
        hyd = 100 * sum(s.count(a) for a in "AVILMFWC") / len(s)
        out.write(f"{rec.id}\t{len(s)}\t{hyd:.1f}\n")
print(f"wrote {args.out}")
