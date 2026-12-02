# Chapter 9 answers (Python)
import numpy as np
import pandas as pd
from sklearn.cluster import KMeans
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler

def rev_comp(seq):                                   # Q1
    comp = {"A": "T", "T": "A", "G": "C", "C": "G"}
    return "".join(comp[b] for b in reversed(seq.upper()))
print(rev_comp("ATGCCCGGGTTT"))

def grade(x, drop_lowest=True):                      # Q2
    x = np.nan_to_num(np.array(x, dtype=float), nan=0.0)
    if drop_lowest:
        x = np.delete(x, np.argmin(x))
    return x.mean()
student2 = [100, np.nan, 90, 90, 90, 90, 97, 80]
print(grade(student2), round(grade(student2, drop_lowest=False), 3))

# Q4: with n_init=1, results depend on the random start; compare inertia over seeds
rng = np.random.default_rng(0)
centers = [(0, 0), (3, 0), (0, 3), (3, 3), (8, 8), (8, 11)]
X = np.vstack([rng.normal(0, 0.6, (40, 2)) + c for c in centers])
inertias = [round(KMeans(6, n_init=1, init="random", random_state=s).fit(X).inertia_, 1) for s in range(10)]
print("n_init=1 inertia over 10 seeds:", inertias)
print("n_init=20 inertia:", round(KMeans(6, n_init=20, random_state=0).fit(X).inertia_, 1))

# Q10: PCA of USArrests
usa = pd.read_csv("https://vincentarelbundock.github.io/Rdatasets/csv/datasets/USArrests.csv", index_col=0)
pca = PCA().fit(StandardScaler().fit_transform(usa))
print(np.round(pca.explained_variance_ratio_, 3))
print(pd.DataFrame(pca.components_[:2].T, index=usa.columns, columns=["PC1", "PC2"]).round(3))
