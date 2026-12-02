# Chapter 8: Data Visualization
# Code from 'Introduction to Bioinformatics'. Run from inside the datasets/ folder:
#   cd datasets && python3 ../code/ch08_Data_Visualization/ch08.py

# ---- Section 8.4 Base R graphics ----
import numpy as np
import matplotlib.pyplot as plt
import pandas as pd

x = np.arange(1, 51)
fig, axes = plt.subplots(1, 3, figsize=(12, 3.5))
axes[0].plot(x, np.sin(x), color="blue", linewidth=3)
axes[0].set(xlabel="x = 1:50", ylabel="sin(x)")
axes[1].hist(np.random.default_rng(1).normal(size=1000), bins=30)
axes[1].set_title("1000 random normal values")
axes[2].bar(["A", "B", "C"], [3, 7, 5])
fig.tight_layout()
fig.savefig("base_plots.png", dpi=150)

# ---- Section 8.5 The grammar of graphics: ggplot2 ----
import seaborn as sns
cars = pd.read_csv("https://vincentarelbundock.github.io/Rdatasets/csv/datasets/cars.csv")
ax = sns.regplot(data=cars, x="speed", y="dist", ci=None, color="black",
                 line_kws={"color": "#3366FF"})
ax.set(title="Speed and Stopping Distances of Cars",
       xlabel="Speed (MPH)", ylabel="Stopping Distance (ft)")
plt.savefig("cars_seaborn.png", dpi=150)
plt.close()

# ---- Section 8.5 The grammar of graphics: ggplot2 ----
genes = pd.read_csv("https://bioboot.github.io/bimm143_S20/class-material/up_down_expression.txt", sep="\t")
print(genes.State.value_counts().to_dict())
ax = sns.scatterplot(data=genes, x="Condition1", y="Condition2", hue="State",
                     palette={"down": "blue", "unchanging": "gray", "up": "red"},
                     s=10, linewidth=0)
ax.set(title="Gene Expression Changes Upon Drug Treatment",
       xlabel="Control (no drug)", ylabel="Drug treatment")
plt.savefig("updown.png", dpi=150)
plt.close()

# ---- Section 8.5 The grammar of graphics: ggplot2 ----
gapminder = pd.read_csv("https://raw.githubusercontent.com/jennybc/gapminder/master/inst/extdata/gapminder.tsv", sep="\t")
gap = gapminder[gapminder.year.isin([1957, 2007])]
g = sns.relplot(data=gap, x="gdpPercap", y="lifeExp", hue="continent",
                size="pop", sizes=(10, 400), alpha=0.7, col="year")
g.savefig("gapminder.png", dpi=150)

# ---- Section 8.5 The grammar of graphics: ggplot2 ----
top5 = gapminder[gapminder.year == 2007].nlargest(5, "pop")
print(top5[["country", "pop"]].to_string(index=False))
ax = sns.barplot(data=top5, y="country", x=top5["pop"] / 1e6, hue="continent")
ax.set(xlabel="Population (millions)", ylabel=None)
plt.savefig("top5.png", dpi=150, bbox_inches="tight")
plt.close()

# ---- Section 8.5 The grammar of graphics: ggplot2 ----
counts = pd.read_csv("rnaseq_counts.csv", index_col=0)
g = sns.clustermap(np.log2(counts + 1), z_score=0, cmap="RdBu_r", figsize=(5, 7))
g.savefig("counts_heatmap.png", dpi=150)

# ---- Section 8.6 Saving figures ----
fig, ax = plt.subplots(figsize=(6, 4))
ax.scatter(cars.speed, cars.dist)
fig.savefig("cars_plot.png", dpi=300)
fig.savefig("cars_plot.pdf")

# ---- Section 8.7 Hands-on: exploring an RNA-seq count table visually ----
import numpy as np
import pandas as pd
import seaborn as sns
import matplotlib.pyplot as plt

counts = pd.read_csv("rnaseq_counts.csv", index_col=0)
long = counts.reset_index().melt(id_vars="gene_id", var_name="sample", value_name="count")
long["condition"] = np.where(long["sample"].str.startswith("ctrl"), "control", "treated")
print(long.head(3))

long["log_count"] = np.log2(long["count"] + 1)
ax = sns.boxplot(data=long, x="sample", y="log_count", hue="condition")
sns.stripplot(data=long, x="sample", y="log_count", color="black", size=3, ax=ax)
ax.set_ylabel("log2(count + 1)")
plt.savefig("count_boxplots_py.png", dpi=150)
plt.close()

means = pd.DataFrame({"ctrl": counts.iloc[:, :3].mean(axis=1),
                      "trt": counts.iloc[:, 3:].mean(axis=1)})
x, y = np.log2(means.ctrl + 1), np.log2(means.trt + 1)
fig, ax = plt.subplots(figsize=(5, 5))
ax.scatter(x, y, color="black")
ax.plot([0, 11], [0, 11], "--", color="gray")
for gene in means.index[np.abs(y - x) > 1]:
    ax.annotate(gene, (x[gene], y[gene]), color="red", fontsize=8)
ax.set(xlabel="Control, log2(mean + 1)", ylabel="Treated, log2(mean + 1)")
fig.savefig("ctrl_vs_trt_py.png", dpi=150)
