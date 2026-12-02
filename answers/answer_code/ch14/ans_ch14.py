# Chapter 14, Q11 in Python with PyDESeq2 (uses airway_counts.csv written by ans_ch14.R)
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats

counts = pd.read_csv("airway_counts.csv", index_col=0)
samples = pd.read_csv("airway_samples.csv", index_col=0)
counts = counts[counts.sum(axis=1) >= 10]
dds = DeseqDataSet(counts=counts.T, metadata=samples, design="~cell + dex", quiet=True)
dds.deseq2()
st = DeseqStats(dds, contrast=["dex", "trt", "untrt"], alpha=0.05, quiet=True)
st.summary()
res = st.results_df
sig = res.padj < 0.05
print("significant at padj < 0.05:", int(sig.sum()),
      " up:", int((sig & (res.log2FoldChange > 0)).sum()),
      " down:", int((sig & (res.log2FoldChange < 0)).sum()))
print(res.sort_values("padj").head(5)[["baseMean", "log2FoldChange", "padj"]])

df = res.dropna(subset=["padj"])
col = np.where((df.padj < 0.05) & (df.log2FoldChange > 1), "red",
      np.where((df.padj < 0.05) & (df.log2FoldChange < -1), "blue", "gray"))
fig, ax = plt.subplots(figsize=(6, 4.5))
ax.scatter(df.log2FoldChange, -np.log10(df.padj.clip(lower=1e-300)), c=col, s=3)
ax.axvline(-1, ls="--", c="k"); ax.axvline(1, ls="--", c="k"); ax.axhline(-np.log10(0.05), ls="--", c="k")
ax.set(xlabel="log2 fold change (dex / untreated)", ylabel="-log10 adjusted p-value")
fig.savefig("ch14_q11_volcano_py.png", dpi=150, bbox_inches="tight")

top20 = res.sort_values("padj").index[:20]
logc = np.log2(counts.loc[top20] / dds.obs["size_factors"].values + 1)
sns.clustermap(logc, z_score=0, cmap="RdBu_r", figsize=(6, 7)).savefig("ch14_q11_heatmap_py.png", dpi=150)
