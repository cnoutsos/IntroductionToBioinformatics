# Chapter 7 answers (Python)
import math
import numpy as np
import pandas as pd
print([1, 2, 3] * 2)                   # Q2e: list repetition
print(np.array([1, 2, 3]) * 2)         # Q2f: element-wise
x = np.array([10, 20, 30]); print(x[1], x[-1])   # Q3
lengths = {"alpha": 142, "beta": 147, "myoglobin": 154, "neuroglobin": 151}   # Q4
print(max(lengths, key=lengths.get))
counts = pd.read_csv("rnaseq_counts.csv", index_col=0)                         # Q7
print(counts.iloc[:, :3].mean(axis=1).idxmax())
print(1 + 2 * (3 + 4))                                  # Q8a
print(round(math.log(4**3 + 3**2 + 1), 4))              # Q8b
print(round(math.sqrt((4 + 3) * (2 + 1)), 4))           # Q8c
print(round(((1 + 2) / (3 + 4))**2, 4))                 # Q8d
