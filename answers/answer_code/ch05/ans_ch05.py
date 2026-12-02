# Chapter 5: Q4 (score a sequence with the book's PSSM) and Q10 (build your own PSSM)
import numpy as np
BASES = "ACGT"

def build_pssm(sites, pseudo=0.25):
    L = len(sites[0]); Z = len(sites)
    counts = np.array([[sum(s[k] == b for s in sites) for k in range(L)] for b in BASES])
    return np.log(((counts + pseudo) / (Z + 1)) / 0.25)

def score(seq, pssm):
    return sum(pssm[BASES.index(c), k] for k, c in enumerate(seq))

# Q4: the ten binding sites from Section 5.3
book_sites = ["CCAAATTAGGAAA", "CCAAATTCGGATA", "CCCATTTCGAAAA", "CCTATTTAGTATA",
              "CCAAATTAGGAAA", "CCAAATTGGCAAA", "TCTATTTTGGAAA", "CCAATTTTCAAAA",
              "CCAAATTAGGAAA", "CCTATTAAGAAAA"]
P = build_pssm(book_sites)
s_exact = score("TCAATTTTCAAAA", P)
s_round = score("TCAATTTTCAAAA", np.round(P, 1))
best = P.max(axis=0).sum()
print(f"Q4: score = {s_exact:.2f} (with rounded table values {s_round:.1f}); "
      f"threshold 0.6 x {best:.2f} = {0.6 * best:.2f}; binding site? {s_exact >= 0.6 * best}")

# Q10: a PSSM from five TATA-box-like motifs
my_sites = ["TATAAT", "TATAAA", "TATATT", "TAAAAT", "TATGAT"]
P2 = build_pssm(my_sites)
best2 = P2.max(axis=0).sum()
for s in ["TATAAT", "GCGCGC"]:
    print(f"Q10: {s} score {score(s, P2):6.2f}  (max {best2:.2f}, 60% threshold {0.6 * best2:.2f})")
