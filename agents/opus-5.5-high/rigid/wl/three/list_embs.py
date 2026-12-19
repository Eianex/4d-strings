# ruff: noqa  (scratch)
"""Three-family embeddings (f, g) of every model in common.THREE."""
from collections import Counter
from common import *
for mi, (dyn, a) in enumerate(THREE):
    M, d = load(dyn, a)
    chains, embs = M.embeddings()
    out = []
    for (f, g), e in embs.items():
        basis, its = T.items(M, e)
        col = Counter()
        for rho, x, m in its:
            if rho[:2] != (0, 0): col[rho] += m
        n = col.get((1, 0, 1), 0)
        if abs(n) == 3 and dict(col) == {(1, 0, 1): n, (1, 0, 0): -2 * n}:
            out.append((f, g))
    print(mi, dyn, [len(c) for c in chains], out, flush=True)
