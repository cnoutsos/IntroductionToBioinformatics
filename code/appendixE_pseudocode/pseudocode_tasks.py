# Appendix E - Python implementations of the sequence-level pseudocode tasks (E.1-E.9)
# Run from inside the datasets/ folder:  python3 ../code/appendixE_pseudocode/pseudocode_tasks.py
import math

CODON = {}
bases = "TCAG"
aas = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
for i, a in enumerate(bases):
    for j, b in enumerate(bases):
        for k, c in enumerate(bases):
            CODON[a + b + c] = aas[16 * i + 4 * j + k]

def read_fasta(path):                      # E.1
    seqs, name = {}, None
    for line in open(path):
        line = line.strip()
        if line.startswith(">"):
            name = line[1:].split()[0]; seqs[name] = ""
        elif name:
            seqs[name] += line
    return seqs

def gc_content(dna):                       # E.2
    dna = dna.upper()
    acgt = sum(dna.count(b) for b in "ACGT")
    return 100 * (dna.count("G") + dna.count("C")) / acgt

def reverse_complement(dna):               # E.3
    comp = {"A": "T", "T": "A", "G": "C", "C": "G"}
    return "".join(comp.get(b, "N") for b in reversed(dna.upper()))

def translate(dna):                        # E.4
    protein = ""
    for i in range(0, len(dna) - 2, 3):    # ignore an incomplete final codon
        aa = CODON.get(dna[i:i + 3].upper(), "X")
        protein += aa
        if aa == "*":
            break
    return protein

def find_orfs(dna, min_len=30):            # E.5 (both strands, three frames each)
    orfs = []
    for strand, s in (("+", dna.upper()), ("-", reverse_complement(dna))):
        for frame in range(3):
            start = None
            for i in range(frame, len(s) - 2, 3):
                codon = s[i:i + 3]
                if codon == "ATG" and start is None:
                    start = i
                elif codon in ("TAA", "TAG", "TGA") and start is not None:
                    if i + 3 - start >= min_len:
                        orfs.append((strand, frame + 1, start + 1, i + 3, i + 3 - start))
                    start = None           # resume scanning after the stop codon
    return orfs

def find_motif(dna, motif):                # E.6 (both strands)
    dna, motif = dna.upper(), motif.upper()
    fwd = [i + 1 for i in range(len(dna) - len(motif) + 1) if dna[i:i + len(motif)] == motif]
    rc = reverse_complement(dna)
    rev = [len(dna) - i - len(motif) + 1 for i in range(len(rc) - len(motif) + 1)
           if rc[i:i + len(motif)] == motif]
    return fwd, sorted(rev)

def percent_identity(a, b):                # E.7 (aligned sequences, gaps skipped)
    pairs = [(x, y) for x, y in zip(a, b) if x != "-" and y != "-"]
    matches = sum(x == y for x, y in pairs)
    return matches, len(pairs) - matches, 100 * matches / len(pairs)

seqs = read_fasta("practice_sequences.fasta")
print("E.1 sequences:", len(seqs))
for name, s in seqs.items():
    print(f"E.2 {name}: GC = {gc_content(s):.1f}%")
first = next(iter(seqs.values()))
print("E.3 reverse complement of first 20 nt:", reverse_complement(first[:20]))
hbb = read_fasta("hbb_variants.fasta")
normal, sickle = hbb.values()
print("E.4 HbA protein starts:", translate(normal)[:10], " HbS:", translate(sickle)[:10])
for name, s in seqs.items():
    o = find_orfs(s, min_len=15)
    if o:
        print("E.5", name, o)
for name, s in seqs.items():
    f, r = find_motif(s, "TATAAT")
    if f or r:
        print("E.6", name, "TATAAT forward:", f, "reverse:", r)
print("E.7 HbA vs HbS (matches, mismatches, % identity):", percent_identity(normal, sickle))

# E.8-E.9: filter genes and test for differential expression
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests
counts = pd.read_csv("rnaseq_counts.csv", index_col=0)
keep = (counts >= 10).sum(axis=1) >= 3          # >= 10 reads in at least 3 samples
counts = counts[keep]
norm = counts / (counts.sum() / counts.sum().mean())   # simple library-size scaling
logc = (norm + 1).apply(lambda x: x.apply(math.log2))
ctrl, trt = logc.iloc[:, :3], logc.iloc[:, 3:]
lfc = trt.mean(axis=1) - ctrl.mean(axis=1)
p = stats.ttest_ind(trt, ctrl, axis=1).pvalue
padj = multipletests(p, method="fdr_bh")[1]
res = pd.DataFrame({"log2FC": lfc.round(2), "padj": padj}, index=counts.index)
print("E.8 genes kept:", int(keep.sum()), "of", len(keep))
print("E.9 differentially expressed (padj < 0.05, |log2FC| > 1):")
print(res[(res.padj < 0.05) & (res.log2FC.abs() > 1)].round(4).to_string())
