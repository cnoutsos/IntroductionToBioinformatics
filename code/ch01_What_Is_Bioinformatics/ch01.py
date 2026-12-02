# Chapter 1: What Is Bioinformatics?
# Code from 'Introduction to Bioinformatics'. Run from inside the datasets/ folder:
#   cd datasets && python3 ../code/ch01_What_Is_Bioinformatics/ch01.py

# ---- Section 1.10 Hands-on: the sickle cell investigation in code ----
from Bio import SeqIO

records = list(SeqIO.parse("hbb_variants.fasta", "fasta"))
normal, sickle = records[0].seq, records[1].seq
print(len(normal), len(sickle))

diffs = [i for i, (x, y) in enumerate(zip(normal, sickle)) if x != y]
print([i + 1 for i in diffs])            # Python counts from 0; report 1-based
codon = diffs[0] // 3                    # 0-based codon index
print(normal[3*codon:3*codon+3], "->", sickle[3*codon:3*codon+3])
print(normal.translate()[codon], "->", sickle.translate()[codon])
print("Mature-protein position:", codon)  # 0-based index = numbering without Met

# ---- Section 1.10 Hands-on: the sickle cell investigation in code ----
from Bio import Entrez, SeqIO
Entrez.email = "your.name@university.edu"          # required by NCBI
handle = Entrez.efetch(db="nuccore", id="NM_000518.5", rettype="gb", retmode="text")
gb = SeqIO.read(handle, "genbank")
print(gb.id, len(gb.seq), gb.description)
cds = [f for f in gb.features if f.type == "CDS"][0]
print(cds.location, cds.qualifiers["protein_id"][0])
