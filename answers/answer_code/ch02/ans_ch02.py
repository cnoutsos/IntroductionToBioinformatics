# Chapter 2 answers that can be checked with code
import json, urllib.request
from Bio import Entrez
Entrez.email = "your.name@university.edu"

# Q3: RefSeq mRNA records for mouse Trp53
q = 'Trp53[Gene Name] AND "Mus musculus"[Organism] AND refseq[filter] AND mRNA[filter]'
res = Entrez.read(Entrez.esearch(db="nuccore", term=q))
summ = Entrez.read(Entrez.esummary(db="nuccore", id=",".join(res["IdList"])))
print("Q3:", res["Count"], "records:", sorted(s["Caption"] for s in summ))

# Q6: Phred score of quality character '5'
q_char = "5"
Q = ord(q_char) - 33
print("Q6: ASCII", ord(q_char), "-> Q =", Q, "-> P(error) =", 10 ** (-Q / 10))

# Q7: resolution of 2HBS and 4MPM from the mmCIF files
for f in ["2HBS.cif", "4MPM.cif"]:
    for line in open(f):
        if line.startswith("_reflns.d_resolution_high"):
            print("Q7:", f, line.split()[1], "A")

# Q8: KRAS length and GTP-binding residues from UniProt
d = json.load(urllib.request.urlopen("https://rest.uniprot.org/uniprotkb/P01116.json"))
gtp = [f["location"]["start"]["value"] for f in d["features"]
       if f["type"] == "Binding site" and f.get("ligand", {}).get("name") == "GTP"]
seq = d["sequence"]["value"]
print("Q8: length", d["sequence"]["length"])
print("Q8: GTP-binding residues", [f"{seq[p-1]}{p}" for p in gtp])
