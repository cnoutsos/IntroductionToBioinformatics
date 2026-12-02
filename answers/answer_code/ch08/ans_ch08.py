# Chapter 8, Q8: life expectancy by continent in 2007
import pandas as pd
import seaborn as sns
import matplotlib.pyplot as plt
g = pd.read_csv("https://raw.githubusercontent.com/jennybc/gapminder/master/inst/extdata/gapminder.tsv", sep="\t")
g07 = g[g.year == 2007]
ax = sns.boxplot(data=g07, x="continent", y="lifeExp", showfliers=False, color="white")
sns.stripplot(data=g07, x="continent", y="lifeExp", color="black", alpha=0.6, ax=ax)
ax.set(ylabel="Life expectancy (years)", title="2007")
plt.savefig("ch08_q8_lifeexp_boxplot_py.png", dpi=150, bbox_inches="tight")
summary = g07.groupby("continent").lifeExp.agg(
    n="size", IQR=lambda v: v.quantile(0.75) - v.quantile(0.25), range=lambda v: v.max() - v.min())
print(summary.round(2))
