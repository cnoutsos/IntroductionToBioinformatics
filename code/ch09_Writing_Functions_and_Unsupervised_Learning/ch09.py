# Chapter 9: Writing Functions and Unsupervised Learning
# Code from 'Introduction to Bioinformatics'. Run from inside the datasets/ folder:
#   cd datasets && python3 ../code/ch09_Writing_Functions_and_Unsupervised_Learning/ch09.py

# ---- Section 9.1 Why write your own functions? ----
# (illustrative - needs extra data, software, a GPU or a slow remote service)
# def name(arg1, arg2=default):
#     # body
#     return result

# ---- Section 9.1 Why write your own functions? ----
def gc_content(seq):
    seq = seq.upper()
    return 100 * (seq.count("G") + seq.count("C")) / len(seq)

print(gc_content("ATGCGCAT"))

# ---- Section 9.1 Why write your own functions? ----
import numpy as np

def grade(x):
    x = np.nan_to_num(np.array(x, dtype=float), nan=0.0)   # NaN -> 0
    return np.delete(x, np.argmin(x)).mean()                # drop lowest

student1 = [100, 100, 100, 100, 100, 100, 100, 90]
student2 = [100, np.nan, 90, 90, 90, 90, 97, 80]
student3 = [90] + [np.nan] * 7
print(grade(student1), grade(student2), round(grade(student3), 5))

# ---- Section 9.1 Why write your own functions? ----
def classify_gc(seq, threshold=60):
    if gc_content(seq) >= threshold:
        return "GC-rich"
    else:
        return "not GC-rich"

# ---- Section 9.1 Why write your own functions? ----
seqs = ["GCGCGCGG", "ATATTATA", "ATGCATGC"]
for s in seqs:
    print(s, classify_gc(s))

# ---- Section 9.1 Why write your own functions? ----
print({s: gc_content(s) for s in seqs})

# ---- Section 9.3 K-means clustering ----
import numpy as np
from sklearn.cluster import KMeans

rng = np.random.default_rng(42)
tmp = np.concatenate([rng.normal(-3, 1, 30), rng.normal(3, 1, 30)])
x = np.column_stack([tmp, tmp[::-1]])
km = KMeans(n_clusters=2, n_init=20, random_state=0).fit(x)
print(np.bincount(km.labels_))
print(np.round(km.cluster_centers_, 2))

# ---- Section 9.3 K-means clustering ----
wss = [KMeans(n_clusters=k, n_init=10, random_state=0).fit(x).inertia_ for k in range(1, 7)]
print(np.round(wss, 1))

# ---- Section 9.4 Hierarchical clustering ----
from scipy.cluster.hierarchy import linkage, fcluster, dendrogram
import matplotlib.pyplot as plt
import pandas as pd

Z = linkage(x, method="complete")          # Euclidean distance by default
grps = fcluster(Z, t=2, criterion="maxclust")
print(pd.crosstab(grps, km.labels_))
dendrogram(Z, no_labels=True)
plt.savefig("dendrogram.png", dpi=150)
plt.close()

# ---- Section 9.5 Dimensionality reduction and PCA ----
import pandas as pd
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler

rng = np.random.default_rng(2)
data = np.array([np.concatenate([rng.poisson(rng.integers(10, 1001), 5),
                                 rng.poisson(rng.integers(10, 1001), 5)])
                 for _ in range(100)])                   # 100 genes x 10 samples
samples = [f"wt{i}" for i in range(1, 6)] + [f"ko{i}" for i in range(1, 6)]
X = StandardScaler().fit_transform(data.T)              # samples as rows, scaled
pca = PCA().fit(X)
scores = pca.transform(X)
print(np.round(pca.explained_variance_ratio_[:4] * 100, 1))
print(dict(zip(samples, np.round(scores[:, 0], 1).tolist())))

# ---- Section 9.5 Dimensionality reduction and PCA ----
loadings = pd.Series(pca.components_[0], index=[f"gene{i}" for i in range(1, 101)])
print(loadings.abs().sort_values(ascending=False).index[:5].tolist())

# ---- Section 9.6 Hands-on: clustering samples and genes of an RNA-seq experiment ----
import numpy as np
import pandas as pd
from sklearn.decomposition import PCA
from sklearn.cluster import KMeans
from scipy.cluster.hierarchy import linkage, fcluster

counts = pd.read_csv("rnaseq_counts.csv", index_col=0)
logc = np.log2(counts[counts.sum(axis=1) >= 10] + 1)
pca = PCA().fit(logc.T)
print(np.round(pca.explained_variance_ratio_[:3] * 100, 1))
print(pd.Series(pca.transform(logc.T)[:, 0], index=logc.columns).round(2).to_dict())
groups = fcluster(linkage(logc.T, "complete"), 2, "maxclust")
print(dict(zip(logc.columns, groups.tolist())))
z = logc.sub(logc.mean(axis=1), axis=0).div(logc.std(axis=1), axis=0)
km = KMeans(n_clusters=3, n_init=25, random_state=1).fit(z)
print({k: list(z.index[km.labels_ == k]) for k in range(3)})
