# Chapter 12, Q10: example answer using human p53 (UniProt P04637)
import json, urllib.request
import numpy as np
from Bio.PDB import MMCIFParser, Superimposer, PDBList

meta = json.load(urllib.request.urlopen("https://alphafold.ebi.ac.uk/api/prediction/P04637"))[0]
urllib.request.urlretrieve(meta["cifUrl"], "AF_P04637.cif")
urllib.request.urlretrieve(meta["paeDocUrl"], "AF_P04637_pae.json")
af = MMCIFParser(QUIET=True).get_structure("af", "AF_P04637.cif")[0]["A"]
res = [r for r in af]
plddt = np.array([r["CA"].get_bfactor() for r in res])
print("length", len(plddt), "mean pLDDT", round(plddt.mean(), 1))
for lo, hi, label in [(90, 101, "very high"), (70, 90, "confident"), (50, 70, "low"), (0, 50, "very low")]:
    print(f"  pLDDT {label:9s}: {np.sum((plddt >= lo) & (plddt < hi))} residues")

def runs(mask):
    out, start = [], None
    for i, m in enumerate(mask, start=1):
        if m and start is None: start = i
        if not m and start is not None: out.append((start, i - 1)); start = None
    if start is not None: out.append((start, len(mask)))
    return [r for r in out if r[1] - r[0] >= 9]
print("regions with pLDDT < 50 (>= 10 residues):", runs(plddt < 50))

pae = np.array(json.load(open("AF_P04637_pae.json"))[0]["predicted_aligned_error"])
dbd = slice(94, 292)                   # DNA-binding domain, residues 95-292 (0-based slice)
print("mean PAE within DNA-binding domain:", round(pae[dbd, dbd].mean(), 1), "A")
print("mean PAE DBD -> N-terminal region 1-60:", round(pae[dbd, 0:60].mean(), 1), "A")

# compare the DNA-binding domain with a crystal structure (PDB 2OCJ, chain A)
fn = PDBList(verbose=False).retrieve_pdb_file("2OCJ", file_format="mmCif", pdir=".")
x = MMCIFParser(QUIET=True).get_structure("x", fn)[0]["A"]
pairs = [(x[i]["CA"], af[i]["CA"]) for i in range(95, 293) if i in x and "CA" in x[i]]
sup = Superimposer(); sup.set_atoms([p[0] for p in pairs], [p[1] for p in pairs])
print(f"2OCJ vs AlphaFold, DNA-binding domain: RMSD {sup.rms:.2f} A over {len(pairs)} C-alpha atoms")
