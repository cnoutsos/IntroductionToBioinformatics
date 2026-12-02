# Chapter 2: Biological Databases and Data Formats
# Code from 'Introduction to Bioinformatics'. Run from inside the datasets/ folder:
#   cd datasets && python3 ../code/ch02_Biological_Databases_and_Data_Formats/ch02.py

# ---- Section 2.7 Hands-on: databases and file formats in code ----
from Bio import Entrez
Entrez.email = "your.name@university.edu"
q = 'KRAS[Gene Name] AND "Homo sapiens"[Organism] AND refseq[filter] AND mRNA[filter]'
res = Entrez.read(Entrez.esearch(db="nuccore", term=q))
print(res["Count"])
summ = Entrez.read(Entrez.esummary(db="nuccore", id=",".join(res["IdList"][:3])))
print([s["Caption"] for s in summ])

# ---- Section 2.7 Hands-on: databases and file formats in code ----
import pandas as pd
url = ("https://rest.uniprot.org/uniprotkb/search?query=gene:KRAS+AND+"
       "organism_id:9606+AND+reviewed:true&fields=accession,gene_primary,length&format=tsv")
kras = pd.read_csv(url, sep="\t")
print(kras)

# ---- Section 2.7 Hands-on: databases and file formats in code ----
from Bio import SeqIO
from collections import Counter
rec = SeqIO.read("hbb_protein.fasta", "fasta")
print(rec.id, len(rec.seq))
counts = Counter(rec.seq)
print({aa: counts[aa] for aa in "LVAH"})

# ---- Section 2.7 Hands-on: databases and file formats in code ----
from Bio import SeqIO
for rec in SeqIO.parse("sample.fastq", "fastq"):
    q = rec.letter_annotations["phred_quality"]
    print(rec.id, round(sum(q) / len(q), 2), sum(x < 20 for x in q))
