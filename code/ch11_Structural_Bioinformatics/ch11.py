# Chapter 11: Structural Bioinformatics
# Code from 'Introduction to Bioinformatics'. Run from inside the datasets/ folder:
#   cd datasets && python3 ../code/ch11_Structural_Bioinformatics/ch11.py

# ---- Section 11.5 Structural bioinformatics in R and Python ----
from Bio.PDB import MMCIFParser
structure = MMCIFParser(QUIET=True).get_structure("2HBS", "2HBS.cif")
model = structure[0]                                  # first (only) model
print([chain.id for chain in model])
n_atoms = sum(1 for _ in model.get_atoms())
print(n_atoms)

# ---- Section 11.5 Structural bioinformatics in R and Python ----
print({ch.id: len([r for r in ch if r.id[0] == " "]) for ch in model})  # amino acids only
val6 = model["B"][6]
print(val6.get_resname(), val6["CA"].get_bfactor())

# ---- Section 11.6 Combining conservation with structure: the globin family ----
from Bio import SeqIO
from collections import Counter
aln = {rec.id: str(rec.seq) for rec in SeqIO.parse("globin_alignment.fa", "fasta")}
seqs = list(aln.values())
L = len(seqs[0])
cons = []
for k in range(L):
    column = [s[k] for s in seqs]
    residues = [c for c in column if c != "-"]
    top = Counter(residues).most_common(1)[0][1] if residues else 0
    cons.append(top / len(column))
ranked = sorted(range(L), key=lambda k: -cons[k])[:3]
print([(k + 1, aln["beta"][k], cons[k]) for k in ranked])

# ---- Section 11.6 Combining conservation with structure: the globin family ----
import numpy as np
import pandas as pd
import seaborn as sns

def identity(a, b):
    pairs = [(x, y) for x, y in zip(a, b) if x != "-" and y != "-"]
    return sum(x == y for x, y in pairs) / len(pairs)

names = list(aln)
ide = pd.DataFrame([[identity(aln[i], aln[j]) for j in names] for i in names],
                   index=names, columns=names)
sub = ["beta", "alpha", "myoglobin-1", "neuroglobin"]
print(ide.loc[sub, sub].round(2))
sns.clustermap(1 - ide, cmap="RdYlBu_r").savefig("globin_identity.png", dpi=150)

# ---- Section 11.9 Hands-on: why does Val6 make hemoglobin stick? ----
from Bio import SeqIO
from Bio.PDB import MMCIFParser, Superimposer

aln = {r.id: str(r.seq) for r in SeqIO.parse("globin_alignment.fa", "fasta")}
parser = MMCIFParser(QUIET=True)
hb = parser.get_structure("hb", "2HBS.cif")[0]["B"]
ng = parser.get_structure("ng", "4MPM.cif")[0]["A"]
i = j = 0
fixed, moving = [], []
for x, y in zip(aln["beta"], aln["neuroglobin"]):
    i += x != "-"                      # position in beta, counting Met
    j += y != "-"                      # position in neuroglobin
    if x != "-" and y != "-" and (i - 1) in hb and j in ng:
        fixed.append(hb[i - 1]["CA"])
        moving.append(ng[j]["CA"])
sup = Superimposer()
sup.set_atoms(fixed, moving)
print(len(fixed), round(sup.rms, 2))

# ---- Section 11.9 Hands-on: why does Val6 make hemoglobin stick? ----
import numpy as np
from Bio.SVDSuperimposer import SVDSuperimposer
F = np.array([a.coord for a in fixed]); M = np.array([a.coord for a in moving])
keep = list(range(len(F)))
svd = SVDSuperimposer()
while True:
    svd.set(F[keep], M[keep]); svd.run()
    if svd.get_rms() <= 1.5:
        break
    d = np.linalg.norm(F[keep] - svd.get_transformed(), axis=1)
    keep.pop(int(np.argmax(d)))                # drop the worst-fitting pair
print(len(keep), round(svd.get_rms(), 2))

# ---- Section 11.9 Hands-on: why does Val6 make hemoglobin stick? ----
from Bio.PDB import NeighborSearch
model = parser.get_structure("2HBS", "2HBS.cif")[0]
ns = NeighborSearch(list(model.get_atoms()))
contacts = set()
for atom in model["H"][6]:
    for other in ns.search(atom.coord, 4.5):
        res = other.get_parent()
        chain = res.get_parent().id
        if chain != "H" and res.id[0] == " ":
            contacts.add((chain, res.get_resname(), res.id[1]))
print(sorted(contacts, key=lambda c: c[2]))

# ---- Section 11.9 Hands-on: why does Val6 make hemoglobin stick? ----
# (illustrative - needs extra data, software, a GPU or a slow remote service)
# import py3Dmol
# view = py3Dmol.view(query="pdb:2HBS")
# view.setStyle({"cartoon": {"color": "spectrum"}})
# view.addStyle({"chain": "H", "resi": 6}, {"sphere": {"color": "black"}})
# view.addStyle({"chain": "B", "resi": [85, 88]}, {"sphere": {"color": "orange"}})
# view.zoomTo({"chain": "H", "resi": 6})
# view.show()
