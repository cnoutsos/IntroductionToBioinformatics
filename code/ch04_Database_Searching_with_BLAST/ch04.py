# Chapter 4: Database Searching with BLAST
# Code from 'Introduction to Bioinformatics'. Run from inside the datasets/ folder:
#   cd datasets && python3 ../code/ch04_Database_Searching_with_BLAST/ch04.py

# ---- Section 4.11 Hands-on: BLAST from the command line, R and Python ----
# (illustrative - needs extra data, software, a GPU or a slow remote service)
# from Bio.Blast import NCBIWWW, NCBIXML
# fasta = open("hbb_protein.fasta").read()
# handle = NCBIWWW.qblast("blastp", "swissprot", fasta,
#                         entrez_query="Homo sapiens[Organism]", hitlist_size=20)
# record = NCBIXML.read(handle)
# for aln in record.alignments[:5]:
#     hsp = aln.hsps[0]
#     print(aln.accession, round(100 * hsp.identities / hsp.align_length, 1), hsp.expect)

# ---- Section 4.11 Hands-on: BLAST from the command line, R and Python ----
import pandas as pd
import matplotlib.pyplot as plt

cols = ["sseqid", "pident", "length", "evalue", "bitscore", "stitle"]
hits = pd.read_csv("hbb_vs_human.tsv", sep="\t", names=cols)
hits = hits.drop_duplicates("sseqid")                 # best HSP per subject
hits["name"] = hits["stitle"].str.replace(" [Homo sapiens]", "", regex=False)
sig = hits[(hits.evalue < 1e-3) & (hits.name != "hemoglobin subunit beta")]
print(sig[["name", "pident", "evalue"]].to_string(index=False))

ax = hits.plot.scatter(x="pident", y="bitscore")
for _, r in hits.iterrows():
    ax.annotate(r["name"], (r.pident, r.bitscore), fontsize=6)
plt.savefig("blast_hits.png", dpi=150)

# ---- Section 4.11 Hands-on: BLAST from the command line, R and Python ----
import subprocess, io
cmd = ["blastp", "-query", "hbb_protein.fasta", "-db", "human_prot",
       "-evalue", "1e-10", "-outfmt", "6 sseqid pident evalue"]
out = subprocess.run(cmd, capture_output=True, text=True, check=True).stdout
tab = pd.read_csv(io.StringIO(out), sep="\t", names=["sseqid", "pident", "evalue"])
print(len(tab), tab.sseqid.iloc[0])

# ---- Section 4.12 Hands-on: finding homologs of yeast cytochrome c ----
import math
from Bio.Align import substitution_matrices
B62 = substitution_matrices.load("BLOSUM62")
S = sum(B62[a][b] for a, b in zip("CLQCHTVEKGG", "CQQCHTIEEGG"))
bits = (0.318 * S - math.log(0.134)) / math.log(2)
E = 109 * 2e8 * 2 ** -bits
print(S, round(bits, 1), round(E, 1))

# ---- Section 4.12 Hands-on: finding homologs of yeast cytochrome c ----
import re, subprocess
import pandas as pd
cmd = ["blastp", "-query", "cyc1_yeast.fasta", "-db", "homolog_db",
       "-dbsize", "300000000000", "-outfmt", "6 sseqid pident evalue stitle"]
out = subprocess.run(cmd, capture_output=True, text=True).stdout
hits = pd.DataFrame([line.split("\t") for line in out.strip().split("\n")],
                    columns=["id", "pident", "evalue", "title"])
hits["organism"] = hits.title.str.extract(r"OS=(.*?)(?: \(strain.*)? OX=")[0]
query_org = hits.organism[0]                       # the self-hit
hits["relationship"] = ["same species: paralog?" if o == query_org
                        else "other species: ortholog?" for o in hits.organism]
print(hits.loc[1:, ["organism", "pident", "evalue", "relationship"]].to_string())
