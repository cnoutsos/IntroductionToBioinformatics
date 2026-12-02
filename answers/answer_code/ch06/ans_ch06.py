"""Answer code for Chapter 6 review questions (Python).
Run from the data directory:
    cd /home/claude/book/data && python3 /home/claude/book/new/answer_code/ch06/ans_ch06.py
Writes no files.
"""
import math
from io import StringIO
import numpy as np
from Bio import Phylo
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio.Align import MultipleSeqAlignment
from Bio.Phylo.TreeConstruction import ParsimonyScorer

print("Q3: number of trees for 6 sequences")
print({"unrooted": math.prod(range(1, 2 * 6 - 4, 2)), "rooted": math.prod(range(1, 2 * 6 - 2, 2))})

print("\nQ4: p-distance and Jukes-Cantor distance")
p = 75 / 500
print({"p": p, "jc": round(-0.75 * math.log(1 - 4 / 3 * p), 4)})
with np.errstate(divide="ignore"):
    print(-0.75 * np.log(1 - 4 / 3 * 0.75))

print("\nQ6: parsimony scores")
seqs = {"W": "AAGCTA", "X": "AAGTTC", "Y": "GTCCTA", "Z": "GTCTTC"}
aln = MultipleSeqAlignment([SeqRecord(Seq(s), id=k) for k, s in seqs.items()])
trees = {"T1": "((W:1,X:1):1,(Y:1,Z:1):1);", "T2": "((W:1,Y:1):1,(X:1,Z:1):1);",
         "T3": "((W:1,Z:1):1,(X:1,Y:1):1);"}
print({k: ParsimonyScorer().get_score(Phylo.read(StringIO(t), "newick"), aln) for k, t in trees.items()})
cols = list(zip(*seqs.values()))
informative = [i + 1 for i, c in enumerate(cols) if sum(c.count(x) >= 2 for x in set(c)) >= 2]
print("informative sites:", informative)

print("\nQ7: BIC comparison (values from globins.iqtree, Section 6.11)")
d2 = -2 * (-2701.361 - (-2701.865))
print({"delta_minus2lnL": round(d2, 3), "penalty_one_param": round(math.log(150), 3),
       "delta_BIC": round(5588.115 - 5584.113, 3)})
