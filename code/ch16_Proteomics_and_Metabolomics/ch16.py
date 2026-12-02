# Chapter 16: Proteomics and Metabolomics
# Code from 'Introduction to Bioinformatics'. Run from inside the datasets/ folder:
#   cd datasets && python3 ../code/ch16_Proteomics_and_Metabolomics/ch16.py

# ---- Section 16.11 Hands-on: peptides, proteins and metabolites in R and Python ----
import pandas as pd
from Bio import SeqIO
from pyteomics import parser, mass
hbb = str(next(SeqIO.parse("hbb_protein.fasta", "fasta")).seq)
hba = hbb[1:]                                    # mature chain: remove initiator Met
hbs = hba[:5] + "V" + hba[6:]                    # Glu6Val
print(hba[:10], hbs[:10])
rule = r"[KR](?=[^P])"                           # trypsin: after K or R, not before P
pep_a = [p for i, p in parser.icleave(hba, rule)]
pep_s = [p for i, p in parser.icleave(hbs, rule)]
print(len(pep_a), pep_a[:4])
tab = pd.DataFrame({"peptide": pep_a,
                    "mono_mass": [mass.calculate_mass(sequence=p) for p in pep_a],
                    "mz_2plus": [mass.calculate_mass(sequence=p, charge=2) for p in pep_a]})
print(tab.head(4).round(4).to_string(index=False))

# ---- Section 16.11 Hands-on: peptides, proteins and metabolites in R and Python ----
print(sorted(set(pep_a) ^ set(pep_s)))           # symmetric difference
mA = mass.calculate_mass(sequence="VHLTPEEK")
mS = mass.calculate_mass(sequence="VHLTPVEK")
print(round(mA, 4), round(mS, 4), round(mS - mA, 4))
print(round(mass.calculate_mass(sequence="VHLTPEEK", charge=2), 4),
      round(mass.calculate_mass(sequence="VHLTPVEK", charge=2), 4))

# ---- Section 16.11 Hands-on: peptides, proteins and metabolites in R and Python ----
def by_ions(p):
    n = len(p)
    return pd.DataFrame({"i": range(1, n),
        "b": [mass.fast_mass(p[:i], ion_type="b", charge=1) for i in range(1, n)],
        "y": [mass.fast_mass(p[-i:], ion_type="y", charge=1) for i in range(1, n)]})
ions_s = by_ions("VHLTPVEK"); ions_a = by_ions("VHLTPEEK")
ions_s["b_shift"] = (ions_s.b - ions_a.b).round(3)
ions_s["y_shift"] = (ions_s.y - ions_a.y).round(3)
print(ions_s.round(4).to_string(index=False))

# ---- Section 16.11 Hands-on: peptides, proteins and metabolites in R and Python ----
import numpy as np
lfq = pd.read_csv("proteomics_lfq.csv", index_col=0)
genes = lfq.pop("gene")
x = np.log2(lfq.replace(0, np.nan))
ctrl, heat = x.columns[:3], x.columns[3:]
keep = (x[ctrl].notna().sum(axis=1) >= 2) | (x[heat].notna().sum(axis=1) >= 2)
x = x[keep]
print(len(x), int(x.isna().sum().sum()))
x = x - x.median() + x.median().mean()                         # median normalization
imp = x.mean() - 1.8 * x.std()
print(imp.round(2).to_dict())
x = x.fillna(imp)                                              # left-shifted imputation

# ---- Section 16.11 Hands-on: peptides, proteins and metabolites in R and Python ----
from scipy import stats
from statsmodels.stats.multitest import multipletests
t, p = stats.ttest_ind(x[heat], x[ctrl], axis=1)
res = pd.DataFrame({"gene": genes[x.index],
                    "log2FC": x[heat].mean(axis=1) - x[ctrl].mean(axis=1), "p": p})
res["padj"] = multipletests(res.p, method="fdr_bh")[1]
res = res.sort_values("p")
print(res.head(6).to_string(float_format=lambda v: f"{v:.3g}"))
print((res.padj < 0.05).sum())

# ---- Section 16.11 Hands-on: peptides, proteins and metabolites in R and Python ----
import patsy
from inmoose.limma import lmFit, eBayes, topTable
meta = pd.DataFrame({"group": ["ctrl"] * 3 + ["heat"] * 3}, index=x.columns)
design = patsy.dmatrix("~ group", meta)
fit = eBayes(lmFit(x, design))
top = pd.DataFrame(topTable(fit, coef="group[T.heat]", number=np.inf))
top["gene"] = genes[top.index]
print(top[["gene", "log2FoldChange", "pvalue", "adj_pvalue"]].head(6)
      .to_string(float_format=lambda v: f"{v:.3g}"))
sig = (top.adj_pvalue < 0.05) & (top.log2FoldChange.abs() > 1)
print(sig.sum(), list(top.gene[sig]))

# ---- Section 16.11 Hands-on: peptides, proteins and metabolites in R and Python ----
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
col = np.where(~sig, "gray", np.where(top.log2FoldChange > 0, "red", "blue"))
fig, ax = plt.subplots(figsize=(6, 4.5))
ax.scatter(top.log2FoldChange, -np.log10(top.adj_pvalue), c=col, s=14)
for g, fc, q in zip(top.gene[sig], top.log2FoldChange[sig], top.adj_pvalue[sig]):
    ax.annotate(g, (fc, -np.log10(q)), fontsize=7, xytext=(2, 3), textcoords="offset points")
ax.axvline(-1, ls="--", c="k"); ax.axvline(1, ls="--", c="k")
ax.axhline(-np.log10(0.05), ls="--", c="k")
ax.set(xlabel="log2 fold change (heat / control)", ylabel="-log10 adjusted p-value")
fig.savefig("volcano_proteomics_py.png", dpi=150, bbox_inches="tight")

# ---- Section 16.11 Hands-on: peptides, proteins and metabolites in R and Python ----
import re
feat = pd.read_csv("metabolite_features.csv")
ref = pd.read_csv("metabolite_reference.csv")
mono = {"C": 12.0, "H": 1.00782503207, "N": 14.0030740048, "O": 15.99491461956, "S": 31.97207100}
def formula_mass(f):
    return sum(mono[el] * (int(n) if n else 1)
               for el, n in re.findall(r"([A-Z][a-z]?)(\d*)", f))
ref["mono_mass"] = ref.formula.map(formula_mass)
print(ref.head(4).to_string(index=False))
print(round(mass.calculate_mass(formula="C6H12O6"), 6))       # pyteomics agrees

# ---- Section 16.11 Hands-on: peptides, proteins and metabolites in R and Python ----
adducts = {"[M+H]+": 1.00727646677, "[M+Na]+": 22.98922070}
cand = ref.merge(pd.DataFrame({"adduct": list(adducts), "shift": list(adducts.values())}),
                 how="cross")
cand["theo_mz"] = cand.mono_mass + cand["shift"]
hits = feat[["feature_id", "mz", "rt_min"]].merge(cand[["name", "adduct", "theo_mz"]], how="cross")
hits["ppm"] = (hits.mz - hits.theo_mz) / hits.theo_mz * 1e6
hits = hits.loc[hits.ppm.abs() <= 5, ["feature_id", "mz", "rt_min", "name", "adduct", "ppm"]]
hits = hits.sort_values(["feature_id", "name"]).round({"ppm": 2})
print(hits.to_string(index=False))
print(sorted(set(feat.feature_id) - set(hits.feature_id)))

# ---- Section 16.11 Hands-on: peptides, proteins and metabolites in R and Python ----
from sklearn.decomposition import PCA
X = np.log2(feat.set_index("feature_id").iloc[:, 2:]).T      # samples as rows
Xs = (X - X.mean()) / X.std()                                # autoscaling (SD with n - 1)
pca = PCA().fit(Xs)
print((100 * pca.explained_variance_ratio_[:3]).round(1))
scores = pd.DataFrame(pca.transform(Xs)[:, :2], index=X.index, columns=["PC1", "PC2"])
print(scores.round(2).T.to_string())
load1 = pd.Series(pca.components_[0], index=X.columns)
print(list(load1.abs().sort_values(ascending=False).index[:5]))
fig, ax = plt.subplots(figsize=(4.5, 4))
for grp, c in [("wet", "tab:blue"), ("dry", "tab:orange")]:
    m = scores.index.str.startswith(grp)
    ax.scatter(scores.PC1[m], scores.PC2[m], c=c, label=grp, s=40)
ax.set(xlabel="PC1", ylabel="PC2"); ax.legend()
fig.savefig("pca_metabolites_py.png", dpi=150, bbox_inches="tight")
