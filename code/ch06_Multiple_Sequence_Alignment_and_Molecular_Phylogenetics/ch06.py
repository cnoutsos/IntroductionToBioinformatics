# Chapter 6: Multiple Sequence Alignment and Molecular Phylogenetics
# Code from 'Introduction to Bioinformatics'. Run from inside the datasets/ folder:
#   cd datasets && python3 ../code/ch06_Multiple_Sequence_Alignment_and_Molecular_Phylogenetics/ch06.py

# ---- Section 6.3 Reading phylogenetic trees ----
import math
def n_unrooted(n):
    return math.prod(range(1, 2 * n - 4, 2))
def n_rooted(n):
    return math.prod(range(1, 2 * n - 2, 2))
print([n_unrooted(n) for n in (4, 5, 10, 19)])
print(n_rooted(10))

# ---- Section 6.4 Distances and the Jukes–Cantor correction ----
import numpy as np
def jc(p):
    return -3 / 4 * np.log(1 - 4 / 3 * np.asarray(p))
print(jc(60 / 300))
print(np.round(jc([0.1, 0.3, 0.5, 0.7]), 3))

# ---- Section 6.6 Character-based methods: parsimony, likelihood and Bayesian inference ----
from io import StringIO
from Bio import Phylo
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio.Align import MultipleSeqAlignment
from Bio.Phylo.TreeConstruction import ParsimonyScorer

seqs = {"A": "ACGTAA", "B": "ACGTTG", "C": "ATGCTA", "D": "ATACAG"}
dat = MultipleSeqAlignment([SeqRecord(Seq(s), id=k) for k, s in seqs.items()])
trees = {"T1": "((A:1,B:1):1,(C:1,D:1):1);", "T2": "((A:1,C:1):1,(B:1,D:1):1);",
         "T3": "((A:1,D:1):1,(B:1,C:1):1);"}
scorer = ParsimonyScorer()
print({k: scorer.get_score(Phylo.read(StringIO(t), "newick"), dat) for k, t in trees.items()})

# ---- Section 6.11 Hands-on: alignment and trees from the command line, R and Python ----
import pandas as pd
from Bio import AlignIO
aln = AlignIO.read("globins_muscle.fa", "fasta")
names = [rec.id for rec in aln]           # .id is the first word of the header
print(len(aln), "sequences with", aln.get_alignment_length(), "columns")
alphas = [n for n in names if n.endswith("HBA")]
print(alphas)
m = np.array([list(str(rec.seq)) for rec in aln])
gap_frac = (m == "-").mean(axis=0)
print({"columns": m.shape[1], "with_gaps": int((gap_frac > 0).sum()),
       "kept_if_trimmed": int((gap_frac <= 0.2).sum())})

# ---- Section 6.11 Hands-on: alignment and trees from the command line, R and Python ----
from Bio.Phylo.TreeConstruction import DistanceCalculator
def pdist(m):
    """p-distance with pairwise deletion of gapped columns."""
    n = m.shape[0]
    d = np.zeros((n, n))
    for i in range(n - 1):
        for j in range(i + 1, n):
            ok = (m[i] != "-") & (m[j] != "-")
            d[i, j] = d[j, i] = np.mean(m[i, ok] != m[j, ok])
    return d

p_def = DistanceCalculator("identity").get_distance(aln)       # default
p_pair = pdist(m)                                              # pairwise deletion
i, j = names.index("Homo_sapiens_HBB"), names.index("Homo_sapiens_HBA")
print({"default": round(p_def["Homo_sapiens_HBB", "Homo_sapiens_HBA"], 4),
       "pairwise": round(float(p_pair[i, j]), 4)})
sel = {"human": "Homo_sapiens_HBB", "gorilla": "Gorilla_gorilla_HBB",
       "mouse": "Mus_musculus_HBB", "chicken": "Gallus_gallus_HBB",
       "zebrafish": "Danio_rerio_HBB", "human_HBA": "Homo_sapiens_HBA"}
idx = [names.index(s) for s in sel.values()]
short = list(sel.keys())
print(pd.DataFrame(p_pair[np.ix_(idx, idx[:4])], index=short, columns=short[:4]).round(3))

# ---- Section 6.11 Hands-on: alignment and trees from the command line, R and Python ----
from Bio.Phylo.TreeConstruction import DistanceMatrix, DistanceTreeConstructor
def to_dm(D, names):
    """Convert a square numpy matrix to Biopython's lower-triangular DistanceMatrix."""
    return DistanceMatrix(names, [list(D[i, :i + 1]) for i in range(len(names))])

D = -np.log(1 - p_pair)                                 # Poisson correction
constructor = DistanceTreeConstructor()
def root_on(tree, outgroup):
    """Root a tree on the branch leading to a group of tips (like ape's root())."""
    # rooting on an ingroup tip first guarantees that the outgroup forms a clade
    tree.root_with_outgroup(next(t for t in tree.get_terminals() if t.name not in outgroup))
    tree.root_with_outgroup(*outgroup, outgroup_branch_length=0)

tr_nj = constructor.nj(to_dm(D, names))
root_on(tr_nj, alphas)
tr_upgma = constructor.upgma(to_dm(D, names))
def monophyletic(tree, taxa):
    return bool(tree.is_monophyletic([tree.find_any(name=n) for n in taxa]))
print({"nj": monophyletic(tr_nj, alphas), "upgma": monophyletic(tr_upgma, alphas)})
betas = [n for n in names if n not in alphas]
def topology(clade):
    """Newick-like string of a clade's branching order, without branch lengths."""
    if clade.is_terminal():
        return clade.name.replace("_HBB", "")
    return "(" + ",".join(topology(c) for c in clade.clades) + ")"
beta_part = [c for c in tr_nj.root.clades
             if not set(alphas) & {t.name for t in c.get_terminals()}][0]
print(topology(beta_part) + ";")

# ---- Section 6.11 Hands-on: alignment and trees from the command line, R and Python ----
def split_key(side, all_names):
    """Represent a bipartition by the side that does not contain a fixed reference tip."""
    ref = sorted(all_names)[0]
    return frozenset(side) if ref not in side else frozenset(all_names - set(side))

def tree_splits(tree):
    all_names = {t.name for t in tree.get_terminals()}
    out = set()
    for c in tree.get_nonterminals():
        side = {t.name for t in c.get_terminals()}
        if 1 < len(side) < len(all_names) - 1:
            out.add(split_key(side, all_names))
    return out

rng = np.random.default_rng(1)
boot = []
for b in range(100):
    cols = rng.integers(0, m.shape[1], m.shape[1])      # resample columns with replacement
    boot.append(tree_splits(constructor.nj(to_dm(-np.log(1 - pdist(m[:, cols])), names))))
all_names = set(names)
for c in tr_nj.get_nonterminals():
    c.name = None                                       # drop Biopython's "Inner" labels
    side = {t.name for t in c.get_terminals()}
    if len(side) < len(names):
        key = split_key(side, all_names)
        c.confidence = 100 * np.mean([key in s for s in boot])

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
tr_nj.ladderize(reverse=True)
fig, ax = plt.subplots(figsize=(8, 7))
Phylo.draw(tr_nj, axes=ax, do_show=False,
           branch_labels=lambda c: f"{c.confidence:.0f}" if c.confidence is not None else "")
fig.savefig("globin_nj_py.png", dpi=200)

# ---- Section 6.11 Hands-on: alignment and trees from the command line, R and Python ----
iq = Phylo.read("globins.treefile", "newick")
ft = Phylo.read("globins_fasttree.nwk", "newick")
support = {split_key({t.name for t in c.get_terminals()}, all_names): c.confidence
           for c in iq.get_nonterminals() if c.confidence is not None}
iq_rooted = Phylo.read("globins.treefile", "newick")
root_on(iq_rooted, alphas)
for c in iq_rooted.get_nonterminals():
    side = {t.name for t in c.get_terminals()}
    c.confidence = support.get(split_key(side, all_names)) if len(side) < len(names) else None
iq_rooted.ladderize(reverse=True)
fig, ax = plt.subplots(figsize=(8, 7))
Phylo.draw(iq_rooted, axes=ax, do_show=False,
           branch_labels=lambda c: f"{c.confidence:.0f}" if c.confidence is not None else "")
fig.savefig("globin_iqtree_py.png", dpi=200)
iq_lnl = [line.strip() for line in open("globins.iqtree") if "Log-likelihood of the tree" in line]
print(iq_lnl)

# ---- Section 6.11 Hands-on: alignment and trees from the command line, R and Python ----
def clade_support(tree, taxa):
    all_names = {t.name for t in tree.get_terminals()}
    taxa = set(taxa)
    for c in tree.get_nonterminals():
        side = {t.name for t in c.get_terminals()}
        if side == taxa or side == all_names - taxa:
            return c.confidence
    return None                                   # the group is not in the tree

groups = {
    "Great apes":       ["Homo_sapiens_HBB", "Pan_troglodytes_HBB", "Gorilla_gorilla_HBB"],
    "Primates":         ["Homo_sapiens_HBB", "Pan_troglodytes_HBB", "Gorilla_gorilla_HBB",
                         "Macaca_mulatta_HBB"],
    "Rodents":          ["Mus_musculus_HBB", "Rattus_norvegicus_HBB"],
    "Primates+rodents": ["Homo_sapiens_HBB", "Pan_troglodytes_HBB", "Gorilla_gorilla_HBB",
                         "Macaca_mulatta_HBB", "Mus_musculus_HBB", "Rattus_norvegicus_HBB"],
    "Cow+pig":          ["Bos_taurus_HBB", "Sus_scrofa_HBB"],
    "Mammal HBB":       [n for n in betas if n not in ("Gallus_gallus_HBB",
                         "Xenopus_tropicalis_HBB", "Danio_rerio_HBB")],
    "Mammal HBA":       ["Homo_sapiens_HBA", "Mus_musculus_HBA", "Bos_taurus_HBA"],
    "Alpha-globins":    alphas}

def pct(x):
    return None if x is None else round(100 * x)

table = pd.DataFrame({
    "NJ_boot":     {g: clade_support(tr_nj, t) for g, t in groups.items()},
    "IQ_UFBoot":   {g: clade_support(iq, t) for g, t in groups.items()},
    "FastTree_SH": {g: pct(clade_support(ft, t)) for g, t in groups.items()}})
print(table.round(0).astype("Int64"))
def rf(t1, t2):
    """Robinson-Foulds distance: number of splits found in one tree but not the other."""
    return len(tree_splits(t1) ^ tree_splits(t2))
print(rf(tr_nj, iq), rf(iq, ft))
