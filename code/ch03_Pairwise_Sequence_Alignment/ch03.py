# Chapter 3: Pairwise Sequence Alignment
# Code from 'Introduction to Bioinformatics'. Run from inside the datasets/ folder:
#   cd datasets && python3 ../code/ch03_Pairwise_Sequence_Alignment/ch03.py

# ---- Section 3.8 Hands-on: alignment in R, Python and the shell ----
def needleman_wunsch(a, b, match=1, mismatch=-1, gap=-2):
    n, m = len(a), len(b)
    S = [[0] * (m + 1) for _ in range(n + 1)]
    for i in range(1, n + 1): S[i][0] = i * gap
    for j in range(1, m + 1): S[0][j] = j * gap
    for i in range(1, n + 1):
        for j in range(1, m + 1):
            s = match if a[i-1] == b[j-1] else mismatch
            S[i][j] = max(S[i-1][j-1] + s, S[i-1][j] + gap, S[i][j-1] + gap)
    # traceback from the bottom-right cell
    i, j, top, bottom = n, m, "", ""
    while i > 0 or j > 0:
        s = match if i > 0 and j > 0 and a[i-1] == b[j-1] else mismatch
        if i > 0 and j > 0 and S[i][j] == S[i-1][j-1] + s:
            top, bottom, i, j = a[i-1] + top, b[j-1] + bottom, i - 1, j - 1
        elif i > 0 and S[i][j] == S[i-1][j] + gap:
            top, bottom, i = a[i-1] + top, "-" + bottom, i - 1
        else:
            top, bottom, j = "-" + top, b[j-1] + bottom, j - 1
    return S[n][m], top, bottom

print(needleman_wunsch("DPME", "DPLE"))
print(needleman_wunsch("CATGTTA", "CACTGTA"))
print(needleman_wunsch("CATGTTA", "CACTGTA", gap=-3))

# ---- Section 3.8 Hands-on: alignment in R, Python and the shell ----
from Bio import Align
from Bio.Align import substitution_matrices

aligner = Align.PairwiseAligner(mode="global", match_score=1,
                                mismatch_score=-1, gap_score=-2)
alignments = aligner.align("CATGTTA", "CACTGTA")
print(alignments.score, len(alignments))
print(alignments[0])

# Protein local alignment with BLOSUM62 and affine gaps
aligner = Align.PairwiseAligner(mode="local", open_gap_score=-11,
                                extend_gap_score=-1)
aligner.substitution_matrix = substitution_matrices.load("BLOSUM62")
local = aligner.align("HEAGAWGHEE", "PAWHEAE")
print(local.score, len(local))
print(local[1])

# ---- Section 3.8 Hands-on: alignment in R, Python and the shell ----
import numpy as np
import matplotlib.pyplot as plt
from Bio import SeqIO

hbb = str(SeqIO.read("hbb_protein.fasta", "fasta").seq)
M = np.equal.outer(np.array(list(hbb)), np.array(list(hbb)))
plt.imshow(M, cmap="Greys", origin="lower")
plt.xlabel("Sequence 1"); plt.ylabel("Sequence 2")
plt.savefig("dotplot.png", dpi=150)
