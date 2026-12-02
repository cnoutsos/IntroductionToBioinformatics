# Chapter 17, Q11 and Q12 (Python)
# The simulation reproduces the code of Section 17.9 exactly (same random-number calls in the
# same order), so the baseline numbers match the book.
# Q11: effect of motif noise (p = 0.05) and sequence length (50 nt) on each model.
# Q12: random forest on k-mer counts + motif score, with n_estimators and max_features tuned
#      by 5-fold cross-validation on the training set only, compared with logistic regression
#      on the motif score alone.
import itertools
import numpy as np
from sklearn.model_selection import train_test_split, GridSearchCV, StratifiedKFold
from sklearn.linear_model import LogisticRegression
from sklearn.ensemble import RandomForestClassifier
from sklearn.neural_network import MLPClassifier
from sklearn.metrics import roc_auc_score

BASES = np.array(list("ACGT"))
KMERS = ["".join(k) for k in itertools.product("ACGT", repeat=3)]


def simulate(p=0.15, length=100, n=1000, seed=123):
    rng = np.random.default_rng(seed)

    def random_dna(m):
        return "".join(rng.choice(BASES, m))

    def mutate_motif(motif):
        return "".join(rng.choice(BASES) if rng.random() < p else b for b in motif)

    def make_seq(has_site, motif="TATAAT"):
        s = random_dna(length)
        if has_site:
            pos = rng.integers(0, length - len(motif))
            s = s[:pos] + mutate_motif(motif) + s[pos + len(motif):]
        return s

    labels = np.array([1] * (n // 2) + [0] * (n // 2))
    seqs = [make_seq(y) for y in labels]
    return labels, seqs


def kmer_counts(s, k=3):
    c = dict.fromkeys(KMERS, 0)
    for i in range(len(s) - k + 1):
        c[s[i:i + k]] += 1
    return [c[km] for km in KMERS]


def best_match(s, motif="TATAAT"):
    k = len(motif)
    return max(sum(a == b for a, b in zip(s[i:i + k], motif)) for i in range(len(s) - k + 1))


def split(p=0.15, length=100, seed=123):
    labels, seqs = simulate(p, length, seed=seed)
    X = np.array([kmer_counts(s) for s in seqs])
    Xtr, Xte, ytr, yte, s_tr, s_te = train_test_split(
        X, labels, seqs, test_size=0.3, random_state=seed, stratify=labels)
    Mtr = np.array([[best_match(s)] for s in s_tr])
    Mte = np.array([[best_match(s)] for s in s_te])
    return Xtr, Xte, Mtr, Mte, ytr, yte


def evaluate(model, tr, te, ytr, yte):
    model.fit(tr, ytr)
    prob = model.predict_proba(te)[:, 1]
    return round(model.score(te, yte), 3), round(roc_auc_score(yte, prob), 3)


# ---- Q11 ----
for label, kw in [("baseline (p=0.15, 100 nt)", {}), ("less noise (p=0.05)", {"p": 0.05}),
                  ("shorter sequences (50 nt)", {"length": 50})]:
    Xtr, Xte, Mtr, Mte, ytr, yte = split(**kw)
    print("Q11:", label)
    for name, model, tr, te in [
            ("logreg k-mers", LogisticRegression(max_iter=5000), Xtr, Xte),
            ("neural net k-mers", MLPClassifier(hidden_layer_sizes=(50,), max_iter=2000, random_state=1), Xtr, Xte),
            ("random forest k-mers", RandomForestClassifier(n_estimators=500, random_state=1), Xtr, Xte),
            ("logreg motif score", LogisticRegression(), Mtr, Mte)]:
        acc, auc = evaluate(model, tr, te, ytr, yte)
        print(f"   {name:24s} accuracy {acc:.3f}  AUC {auc:.3f}")

# ---- Q12 ----
Xtr, Xte, Mtr, Mte, ytr, yte = split()
XMtr, XMte = np.hstack([Xtr, Mtr]), np.hstack([Xte, Mte])
names = KMERS + ["motif_score"]
print("Q12: logreg, motif score alone       accuracy %.3f  AUC %.3f" %
      evaluate(LogisticRegression(), Mtr, Mte, ytr, yte))
print("Q12: RF k-mers + motif (default 500) accuracy %.3f  AUC %.3f" %
      evaluate(RandomForestClassifier(n_estimators=500, random_state=1), XMtr, XMte, ytr, yte))
grid = GridSearchCV(RandomForestClassifier(random_state=1),
                    {"n_estimators": [100, 500, 1000], "max_features": [2, 4, 8, 16, 32, 65]},
                    scoring="roc_auc", cv=StratifiedKFold(5, shuffle=True, random_state=1))
grid.fit(XMtr, ytr)
print("Q12: best by 5-fold CV on training set:", grid.best_params_, "CV AUC %.3f" % grid.best_score_)
for mf in [2, 4, 8, 16, 32, 65]:
    r = [grid.cv_results_["mean_test_score"][i] for i, prm in enumerate(grid.cv_results_["params"])
         if prm["max_features"] == mf]
    print(f"     max_features {mf:2d}: CV AUC " + " ".join(f"{v:.3f}" for v in r), "(ntree 100/500/1000)")
best = grid.best_estimator_
prob = best.predict_proba(XMte)[:, 1]
print("Q12: tuned RF k-mers + motif         accuracy %.3f  AUC %.3f" %
      (best.score(XMte, yte), roc_auc_score(yte, prob)))
imp = sorted(zip(best.feature_importances_, names), reverse=True)[:5]
print("Q12: top importances", [(n_, round(v, 3)) for v, n_ in imp])
