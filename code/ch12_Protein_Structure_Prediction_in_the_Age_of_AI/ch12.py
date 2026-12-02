# Chapter 12: Protein Structure Prediction in the Age of AI
# Code from 'Introduction to Bioinformatics'. Run from inside the datasets/ folder:
#   cd datasets && python3 ../code/ch12_Protein_Structure_Prediction_in_the_Age_of_AI/ch12.py

# ---- Section 12.8 Hands-on: retrieving, predicting and evaluating structures ----
import json, urllib.request
import numpy as np
from Bio.PDB import MMCIFParser, PDBParser, Superimposer

meta = json.load(urllib.request.urlopen(
    "https://alphafold.ebi.ac.uk/api/prediction/P68871"))[0]
urllib.request.urlretrieve(meta["cifUrl"], "AF_P68871.cif")
urllib.request.urlretrieve(meta["paeDocUrl"], "AF_P68871_pae.json")

parser = MMCIFParser(QUIET=True)
af = parser.get_structure("af", "AF_P68871.cif")[0]["A"]
plddt = np.array([res["CA"].get_bfactor() for res in af])
print(len(plddt), round(plddt.mean(), 1), round(plddt.min(), 1))
pae = np.array(json.load(open("AF_P68871_pae.json"))[0]["predicted_aligned_error"])
print(pae.shape, round(pae.mean(), 2))

xtal = parser.get_structure("x", "2HBS.cif")[0]["B"]
pairs = [(xtal[i]["CA"], af[i + 1]["CA"]) for i in range(1, 147)
         if i in xtal and (i + 1) in af]
sup = Superimposer()
sup.set_atoms([p[0] for p in pairs], [p[1] for p in pairs])
print(len(pairs), round(sup.rms, 2))

# ---- Section 12.8 Hands-on: retrieving, predicting and evaluating structures ----
from Bio import SeqIO
seq = str(SeqIO.read("hbb_protein.fasta", "fasta").seq)
req = urllib.request.Request("https://api.esmatlas.com/foldSequence/v1/pdb/",
                             data=seq.encode(), method="POST")
open("esmfold_hbb.pdb", "w").write(urllib.request.urlopen(req).read().decode())
esm = PDBParser(QUIET=True).get_structure("esm", "esmfold_hbb.pdb")[0]["A"]
print(round(np.mean([r["CA"].get_bfactor() for r in esm]), 2))   # mean pLDDT (0-1)
sup.set_atoms([af[i]["CA"] for i in range(1, 148)], [esm[i]["CA"] for i in range(1, 148)])
print(round(sup.rms, 2))                                         # AlphaFold vs ESMFold

# ---- Section 12.8 Hands-on: retrieving, predicting and evaluating structures ----
# (illustrative - needs extra data, software, a GPU or a slow remote service)
# import torch
# from transformers import AutoTokenizer, EsmModel
# name = "facebook/esm2_t6_8M_UR50D"             # 8-million-parameter ESM-2
# tokenizer, model = AutoTokenizer.from_pretrained(name), EsmModel.from_pretrained(name)
# inputs = tokenizer(seq, return_tensors="pt")
# with torch.no_grad():
#     emb = model(**inputs).last_hidden_state[0, 1:-1]   # drop start/end tokens
# print(emb.shape)                                   # torch.Size([147, 320])
# protein_vector = emb.mean(dim=0)                   # one 320-number summary per protein
