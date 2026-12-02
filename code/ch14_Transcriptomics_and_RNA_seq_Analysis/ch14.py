# Chapter 14: Transcriptomics and RNA-seq Analysis
# Code from 'Introduction to Bioinformatics'. Run from inside the datasets/ folder:
#   cd datasets && python3 ../code/ch14_Transcriptomics_and_RNA_seq_Analysis/ch14.py

# ---- Section 14.4 From FASTQ to counts: the analysis pipeline ----
# (illustrative - needs extra data, software, a GPU or a slow remote service)
# fc = pd.read_csv("counts/gene_counts.txt", sep="\t", comment="#", index_col=0)
# counts = fc.iloc[:, 5:]          # drop Chr, Start, End, Strand, Length

# ---- Section 14.5 Normalization ----
import numpy as np
import pandas as pd
counts = pd.read_csv("rnaseq_counts.csv", index_col=0)
cpm = counts / counts.sum() * 1e6
print(cpm.loc[["GENE005", "GENE016"]].round(0).astype(int))
counts = counts[counts.sum(axis=1) >= 10]
logc = np.log(counts)
ref = logc.mean(axis=1)
ok = np.isfinite(ref)
sf = np.exp(logc[ok].sub(ref[ok], axis=0).median())
print(sf.round(3).to_dict())

# ---- Section 14.6 Statistical testing for differential expression ----
from scipy.stats import false_discovery_control
p = [0.001, 0.008, 0.039, 0.041, 0.042, 0.06, 0.074, 0.205, 0.212, 0.216]
print(np.round(false_discovery_control(p, method="bh"), 3))

# ---- Section 14.7 Differential expression in R and Python with DESeq2 ----
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats

counts = pd.read_csv("rnaseq_counts.csv", index_col=0)
counts = counts[counts.sum(axis=1) >= 10]
meta = pd.DataFrame({"condition": ["control"] * 3 + ["treated"] * 3},
                    index=counts.columns)
dds = DeseqDataSet(counts=counts.T, metadata=meta, design="~condition", quiet=True)
dds.deseq2()
print(dds.obs["size_factors"].round(3).to_dict())
stats = DeseqStats(dds, contrast=["condition", "treated", "control"], quiet=True)
stats.summary()
res_py = stats.results_df.sort_values("padj")
print(res_py[["baseMean", "log2FoldChange", "pvalue", "padj"]].head(6)
      .to_string(float_format=lambda x: f"{x:.3g}"))
res_py.to_csv("pydeseq2_results.csv")

# ---- Section 14.7 Differential expression in R and Python with DESeq2 ----
import matplotlib.pyplot as plt
df = res_py.dropna(subset=["padj"]).copy()
df["status"] = "NS"
df.loc[(df.padj < 0.05) & (df.log2FoldChange > 1), "status"] = "Up"
df.loc[(df.padj < 0.05) & (df.log2FoldChange < -1), "status"] = "Down"
colors = df.status.map({"Down": "blue", "NS": "gray", "Up": "red"})
fig, ax = plt.subplots()
ax.scatter(df.log2FoldChange, -np.log10(df.padj), c=colors)
ax.axvline(-1, ls="--", c="k"); ax.axvline(1, ls="--", c="k")
ax.axhline(-np.log10(0.05), ls="--", c="k")
ax.set(xlabel="log2 fold change", ylabel="-log10 adjusted p-value")
fig.savefig("volcano_py.png", dpi=150)
print(df.status.value_counts().to_dict())
