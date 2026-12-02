# Chapter 3: check hand alignments (Q4, Q5) and the database-size estimate (Q9)
def nw_all(a, b, match=2, mismatch=-1, gap=-2):
    """Needleman-Wunsch: return score matrix and ALL optimal global alignments."""
    n, m = len(a), len(b)
    S = [[0] * (m + 1) for _ in range(n + 1)]
    for i in range(1, n + 1): S[i][0] = i * gap
    for j in range(1, m + 1): S[0][j] = j * gap
    sc = lambda x, y: match if x == y else mismatch
    for i in range(1, n + 1):
        for j in range(1, m + 1):
            S[i][j] = max(S[i-1][j-1] + sc(a[i-1], b[j-1]), S[i-1][j] + gap, S[i][j-1] + gap)
    out = []
    def tb(i, j, x, y):
        if i == 0 and j == 0:
            out.append((x, y)); return
        if i > 0 and j > 0 and S[i][j] == S[i-1][j-1] + sc(a[i-1], b[j-1]):
            tb(i - 1, j - 1, a[i-1] + x, b[j-1] + y)
        if i > 0 and S[i][j] == S[i-1][j] + gap:
            tb(i - 1, j, a[i-1] + x, "-" + y)
        if j > 0 and S[i][j] == S[i][j-1] + gap:
            tb(i, j - 1, "-" + x, b[j-1] + y)
    tb(n, m, "", "")
    return S, out

def show(a, b):
    S, alns = nw_all(a, b)
    print("    " + "".join(f"{c:>4}" for c in "-" + b))
    for i, row in enumerate(S):
        print(f"{('-' + a)[i]:>4}" + "".join(f"{v:>4}" for v in row))
    print("optimal score:", S[-1][-1])
    for x, y in alns:
        print(" ", x); print(" ", y); print()

print("Q4: rows = GTTATC, columns = TATAGC"); show("GTTATC", "TATAGC")
print("Q5: rows = ATGC, columns = AGTTC");    show("ATGC", "AGTTC")
cells = 300 * 250_000_000 * 350
print(f"Q9: {cells:.2e} cells")
