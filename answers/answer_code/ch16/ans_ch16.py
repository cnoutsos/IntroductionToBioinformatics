# Chapter 16 answer code (Python). Run from the book's data directory:
#   cd book/data && python3 ../new/answer_code/ch16/ans_ch16.py
# Writes no files.
import re
import numpy as np
import pandas as pd
from Bio import SeqIO
from pyteomics import parser, mass
from scipy import stats
from statsmodels.stats.multitest import multipletests

PROTON = 1.00727646677

# Q2: m/z of a 3+ ion and isotope spacing
M = 1500.70
print("Q2 m/z (3+):", round((M + 3 * PROTON) / 3, 4), " isotope spacing:", round(1.003355 / 3, 4))

# Q5: target-decoy FDR
print("Q5 FDR:", 20 / 2000)

# Q11: HbC (Glu6Lys) and HbE (Glu26Lys) in-silico digests
hba = str(next(SeqIO.parse("hbb_protein.fasta", "fasta")).seq)[1:]
def variant(seq, pos, new):            # pos = mature-chain position (1-based)
    return seq[:pos - 1] + new + seq[pos:]
rule = r"[KR](?=[^P])"
dig = lambda s: [p for i, p in parser.icleave(s, rule)]
print("residue 6 and 26 in HbA:", hba[5], hba[25])
for name, s in [("HbS", variant(hba, 6, "V")), ("HbC", variant(hba, 6, "K")), ("HbE", variant(hba, 26, "K"))]:
    new = [p for p in dig(s) if p not in dig(hba)]
    lost = [p for p in dig(hba) if p not in dig(s)]
    print(f"Q11 {name}: lost {lost}; new:")
    for p in new:
        print(f"   {p:12s} M = {mass.calculate_mass(sequence=p):.4f}  [M+2H]2+ = {mass.calculate_mass(sequence=p, charge=2):.4f}")

# Q8 / Q12: proteomics
lfq = pd.read_csv("proteomics_lfq.csv", index_col=0)
genes = lfq.pop("gene")
print("Q8 raw intensities:"); print(lfq[genes.isin(["SERPINH1", "HSPA1A;HSPA1B", "HSPA6"])].assign(gene=genes).to_string())
x = np.log2(lfq.replace(0, np.nan))
ctrl, heat = x.columns[:3], x.columns[3:]
x = x[(x[ctrl].notna().sum(axis=1) >= 2) | (x[heat].notna().sum(axis=1) >= 2)]
x = x - x.median() + x.median().mean()

# Q12: no imputation (>= 2 values in each group). inmoose's limma port does not accept
# missing values (R limma does: see ans_ch16.R), so here an ordinary t-test on the observed values.
x2 = x[(x[ctrl].notna().sum(axis=1) >= 2) & (x[heat].notna().sum(axis=1) >= 2)]
t, p = stats.ttest_ind(x2[heat], x2[ctrl], axis=1, nan_policy="omit")
top = pd.DataFrame({"gene": genes[x2.index], "log2FC": x2[heat].mean(axis=1) - x2[ctrl].mean(axis=1),
                    "p": np.asarray(p)}, index=x2.index)
top["padj"] = multipletests(top.p, method="fdr_bh")[1]
top = top.sort_values("p")
sig = (top.padj < 0.05) & (top.log2FC.abs() > 1)
print("Q12 proteins tested:", len(x2), " t-test significant (padj<0.05, |log2FC|>1):", int(sig.sum()))
print(top.loc[sig].to_string(float_format=lambda v: f"{v:.3g}"))
print(top[top.gene.isin(["SERPINH1", "HSPA1A;HSPA1B"])].to_string(float_format=lambda v: f"{v:.3g}"))
print("dropped by the stricter filter:", sorted(genes[x.index.difference(x2.index)]))

# Q13: metabolite t-tests
feat = pd.read_csv("metabolite_features.csv").set_index("feature_id")
L = np.log2(feat.filter(regex="^(wet|dry)_"))
wet, dry = L.filter(like="wet_"), L.filter(like="dry_")
t, p = stats.ttest_ind(dry, wet, axis=1)
res = pd.DataFrame({"log2FC": dry.mean(axis=1) - wet.mean(axis=1), "p": p})
res["padj"] = multipletests(res.p, method="fdr_bh")[1]
print("Q13 significant features (FDR 5%):")
print(res[res.padj < 0.05].sort_values("p").to_string(float_format=lambda v: f"{v:.3g}"))

# In-text Try It: annotation at 10 ppm instead of 5 ppm
ref = pd.read_csv("metabolite_reference.csv")
mono = {"C": 12.0, "H": 1.00782503207, "N": 14.0030740048, "O": 15.99491461956, "S": 31.97207100}
fm = lambda f: sum(mono[e] * (int(n) if n else 1) for e, n in re.findall(r"([A-Z][a-z]?)(\d*)", f))
ref["M"] = ref.formula.map(fm)
add = {"[M+H]+": PROTON, "[M+Na]+": 22.98922070}
rows = []
for fid, mz in feat.mz.items():
    for _, r in ref.iterrows():
        for a, sh in add.items():
            ppm = (mz - (r.M + sh)) / (r.M + sh) * 1e6
            if abs(ppm) <= 10:
                rows.append((fid, r["name"], a, round(ppm, 2)))
h10 = pd.DataFrame(rows, columns=["feature", "name", "adduct", "ppm"])
print("Try It (10 ppm): matches with 5 < |ppm| <= 10:")
print(h10[h10.ppm.abs() > 5].to_string(index=False))
