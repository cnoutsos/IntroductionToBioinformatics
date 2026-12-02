# Chapter 7: R and Python for Bioinformatics
# Code from 'Introduction to Bioinformatics'. Run from inside the datasets/ folder:
#   cd datasets && python3 ../code/ch07_R_and_Python_for_Bioinformatics/ch07.py

# ---- Section 7.3 Calculations ----
import math
print(5 + 3, 5 / 3, 3**2, 2 * (1 + 1))
print(math.sqrt(25), math.exp(1), math.log(10, 10))
print(7 // 2, 7 % 2)          # integer division and remainder

# ---- Section 7.4 Objects and assignment ----
x = 3 * 4
print(x)

# ---- Section 7.4 Objects and assignment ----
# (illustrative - needs extra data, software, a GPU or a slow remote service)
# r_rocks = 2**3
# print(R_rocks)

# ---- Section 7.5 Calling functions and getting help ----
print(list(range(1, 11, 2)))
print(round(3.14159, ndigits=2))

# ---- Section 7.5 Calling functions and getting help ----
dna = "atgGCgttA"
print(dna.upper(), dna.upper().count("G"), dna.upper().replace("T", "U"))
print(len(dna), dna[0:3], dna[::-1])        # length, first codon, reversed

# ---- Section 7.5 Calling functions and getting help ----
# (illustrative - needs extra data, software, a GPU or a slow remote service)
# help(len)                        # documentation
# import pandas as pd
# pd.read_csv?                     # in IPython/Jupyter: quick help
# dir(str)                         # list methods available on strings

# ---- Section 7.6 Vectors, arrays and vectorization ----
import numpy as np
x = np.array([56, 95.3, 0.4])
y = np.array([3.2, 1.1, 0.2])
print(len(x))

# ---- Section 7.6 Vectors, arrays and vectorization ----
print(x + y)
print(np.round(np.sqrt(x), 3))
print([56, 95.3] + [3.2, 1.1])     # lists are concatenated, not added!

# ---- Section 7.6 Vectors, arrays and vectorization ----
print(x[1])            # the SECOND element
print(x[[0, 2]])
print(x[-1])           # negative index: the LAST element
print(x[x > 50])       # logical (Boolean) indexing
print(x[1:3])          # slice: positions 1 and 2 (end excluded)

# ---- Section 7.6 Vectors, arrays and vectorization ----
grades = {"alice": 80, "barry": 99, "chandra": 60, "chris": 100}
print(grades["barry"])
print(max(grades, key=grades.get))
print(sorted(grades.items(), key=lambda kv: kv[1]))

# ---- Section 7.6 Vectors, arrays and vectorization ----
complement = {"A": "T", "T": "A", "G": "C", "C": "G"}
seq = "ATGCCCGGGTTT"
revcomp = "".join(complement[b] for b in reversed(seq))
print(revcomp)

# ---- Section 7.7 Data types and data structures ----
print(np.array([1, "G", "4", 0.05, True]))
print(type([1, "G", True]))      # a list can mix types

# ---- Section 7.7 Data types and data structures ----
import pandas as pd
dat = pd.DataFrame({"id": list("abcde"), "x": range(1, 6),
                    "y": [2.1, 3.9, 6.2, 7.8, 10.1]})
print(dat["y"].tolist())
print(dat[dat.x > 3])

# ---- Section 7.8 Reading and exploring data ----
counts = pd.read_csv("rnaseq_counts.csv", index_col=0)
print(counts.head(3))
print(counts.shape)
print(counts.mean().round(2).to_dict())

# ---- Section 7.8 Reading and exploring data ----
keep = counts.sum(axis=1) >= 30
print(keep.sum())
ctrl = counts.iloc[:, 0:3].mean(axis=1)
trt = counts.iloc[:, 3:6].mean(axis=1)
lfc = np.log2((trt + 1) / (ctrl + 1))
print(lfc[keep].sort_values().round(2).to_dict())

# ---- Section 7.9 Scripts, projects and reproducibility ----
import sys, pandas, numpy
print(sys.version.split()[0], "pandas", pandas.__version__, "numpy", numpy.__version__)

# ---- Section 7.10 Hands-on: a first analysis in both languages ----
import numpy as np
import pandas as pd
counts = pd.read_csv("rnaseq_counts.csv", index_col=0)
res = pd.DataFrame({"total": counts.sum(axis=1),
                    "ctrl": counts.iloc[:, :3].mean(axis=1),
                    "trt": counts.iloc[:, 3:].mean(axis=1)})
res["lfc"] = np.log2((res.trt + 1) / (res.ctrl + 1))
res = res.sort_values(["lfc", "gene_id"])            # break ties by gene name
print(res.head(3).round(2))
res.to_csv("gene_summary_py.csv")

# ---- Section 7.10 Hands-on: a first analysis in both languages ----
seqs, name = {}, None
for line in open("practice_sequences.fasta"):
    line = line.strip()
    if line.startswith(">"):
        name = line[1:]
        seqs[name] = ""
    else:
        seqs[name] += line
for name, s in seqs.items():
    gc = 100 * (s.count("G") + s.count("C")) / len(s)
    print(f"{name:42s} {gc:5.1f}")
