# Chapter 17: Introduction to Artificial Intelligence for Biology
# Code from 'Introduction to Bioinformatics'. Run from inside the datasets/ folder:
#   cd datasets && python3 ../code/ch17_Introduction_to_Artificial_Intelligence_for_Biology/ch17.py

# ---- Section 17.3 Representing biological data ----
import numpy as np
def one_hot(s, alphabet="ACGT"):
    return np.array([[int(c == a) for a in alphabet] for c in s])
print(one_hot("TATA"))

# ---- Section 17.9 Hands-on: building a sequence classifier in R and Python ----
import itertools
import numpy as np
import pandas as pd
from sklearn.model_selection import train_test_split
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import confusion_matrix, accuracy_score, roc_auc_score

rng = np.random.default_rng(123)
BASES = np.array(list("ACGT"))

def random_dna(n):
    return "".join(rng.choice(BASES, n))

def mutate_motif(motif, p=0.15):                  # add noise to the site
    return "".join(rng.choice(BASES) if rng.random() < p else b for b in motif)

def make_seq(has_site, length=100, motif="TATAAT"):
    s = random_dna(length)
    if has_site:
        pos = rng.integers(0, length - len(motif))
        s = s[:pos] + mutate_motif(motif) + s[pos + len(motif):]
    return s

n = 1000
labels = np.array([1] * (n // 2) + [0] * (n // 2))   # 1 = has site, 0 = no site
seqs = [make_seq(y) for y in labels]

# ---- Section 17.9 Hands-on: building a sequence classifier in R and Python ----
KMERS = ["".join(k) for k in itertools.product("ACGT", repeat=3)]

def kmer_counts(s, k=3):
    counts = dict.fromkeys(KMERS, 0)
    for i in range(len(s) - k + 1):
        counts[s[i:i + k]] += 1
    return [counts[km] for km in KMERS]

X = np.array([kmer_counts(s) for s in seqs])
print(X.shape)

# ---- Section 17.9 Hands-on: building a sequence classifier in R and Python ----
X_train, X_test, y_train, y_test, s_train, s_test = train_test_split(
    X, labels, seqs, test_size=0.3, random_state=123, stratify=labels)

# ---- Section 17.9 Hands-on: building a sequence classifier in R and Python ----
logreg = LogisticRegression(max_iter=5000).fit(X_train, y_train)
prob = logreg.predict_proba(X_test)[:, 1]
print(confusion_matrix(y_test, prob > 0.5))       # rows = actual, columns = predicted
print(round(accuracy_score(y_test, prob > 0.5), 3), round(roc_auc_score(y_test, prob), 3))
print(round(logreg.score(X_train, y_train), 3))   # training accuracy

# ---- Section 17.9 Hands-on: building a sequence classifier in R and Python ----
shuffled = LogisticRegression(max_iter=5000).fit(X_train, rng.permutation(y_train))
print(round(shuffled.score(X_test, y_test), 3))

# ---- Section 17.9 Hands-on: building a sequence classifier in R and Python ----
from sklearn.neural_network import MLPClassifier
nn = MLPClassifier(hidden_layer_sizes=(50,), max_iter=2000, random_state=1)
nn.fit(X_train, y_train)
print(round(nn.score(X_train, y_train), 3), round(nn.score(X_test, y_test), 3))

# ---- Section 17.9 Hands-on: building a sequence classifier in R and Python ----
def best_match(s, motif="TATAAT"):
    k = len(motif)
    return max(sum(a == b for a, b in zip(s[i:i + k], motif))
               for i in range(len(s) - k + 1))

m_train = np.array([[best_match(s)] for s in s_train])
m_test = np.array([[best_match(s)] for s in s_test])
m2 = LogisticRegression().fit(m_train, y_train)
p2 = m2.predict_proba(m_test)[:, 1]
print(round(accuracy_score(y_test, p2 > 0.5), 3), round(roc_auc_score(y_test, p2), 3))

# ---- Section 17.9 Hands-on: building a sequence classifier in R and Python ----
from sklearn.ensemble import RandomForestClassifier
rf = RandomForestClassifier(n_estimators=500, random_state=1).fit(X_train, y_train)
rf_prob = rf.predict_proba(X_test)[:, 1]
print(round(rf.score(X_test, y_test), 3), round(roc_auc_score(y_test, rf_prob), 3))
imp = pd.Series(rf.feature_importances_, index=KMERS).sort_values(ascending=False)
print(imp.head(5).round(3).to_dict())
