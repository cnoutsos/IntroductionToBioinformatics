# Chapter 5: Scoring Matrices, Profiles and Remote Homology
# Code from 'Introduction to Bioinformatics'. Run from inside the datasets/ folder:
#   cd datasets && python3 ../code/ch05_Scoring_Matrices_Profiles_and_Remote_Homology/ch05.py

# ---- Section 5.8 Hands-on: PSSMs, PSI-BLAST and HMMER ----
import numpy as np

sites = ["CCAAATTAGGAAA", "CCAAATTCGGATA", "CCCATTTCGAAAA", "CCTATTTAGTATA",
         "CCAAATTAGGAAA", "CCAAATTGGCAAA", "TCTATTTTGGAAA", "CCAATTTTCAAAA",
         "CCAAATTAGGAAA", "CCTATTAAGAAAA"]
bases = "ACGT"
counts = np.array([[sum(s[k] == b for s in sites) for k in range(len(sites[0]))]
                   for b in bases])
Z, p = len(sites), 0.25
pssm = np.log(((counts + p) / (Z + 1)) / p)
print(np.round(pssm[:, :5], 1))

def score_seq(s, pssm):
    return sum(pssm[bases.index(c), k] for k, c in enumerate(s))

def scan(dna, pssm, frac=0.6):
    """Report every window scoring above frac x the maximum possible score."""
    w, best = pssm.shape[1], pssm.max(axis=0).sum()
    hits = []
    for i in range(len(dna) - w + 1):
        s = score_seq(dna[i:i + w], pssm)
        if s >= frac * best:
            hits.append((i + 1, dna[i:i + w], round(float(s), 2)))
    return hits

print(round(score_seq("CCTATTTAGGATA", pssm), 2))
print(scan("GGGGCCAAATTAGGAAAGGGGTTTTTTTTTTTTTCCTATTTCGAAAAGG", pssm))

# ---- Section 5.8 Hands-on: PSSMs, PSI-BLAST and HMMER ----
import pandas as pd
rows = [line.split()[:6] for line in open("pfam_hits.tbl") if not line.startswith("#")]
hmm_hits = pd.DataFrame(rows).iloc[:, [0, 4, 5]]
hmm_hits.columns = ["target", "evalue", "bits"]
hmm_hits[["evalue", "bits"]] = hmm_hits[["evalue", "bits"]].astype(float)
print(len(hmm_hits), hmm_hits.bits.min(), hmm_hits.bits.max())
