# Chapter 10, Q7: filter an RNA-seq count table (implementation of the pseudocode)
import csv
kept = []
with open("rnaseq_counts.csv") as f:
    reader = csv.reader(f)
    header = next(reader)
    for row in reader:
        if sum(int(v) for v in row[1:]) >= 10:
            kept.append(row)
print(len(kept), "genes kept:", [r[0] for r in kept])
