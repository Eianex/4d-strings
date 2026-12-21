# ruff: noqa  -- exploratory scratch script (notes/rigid-vi-nonabelian.md)
"""Structure of the generic stabiliser for the A5 hit: dimension, rank (centraliser of a random
element), centre, and simple ideals (connected components of the bracket graph after splitting)."""
import vi, na, vac, pickle, random, sys
import numpy as np
from fractions import Fraction as F
from embs import EMBS
e = vi.Emb(EMBS['A5']); D = len(e.H)
h = pickle.load(open('local/scratch/vithree/hit_A5.pkl', 'rb'))
s = h['sols'][0]; N = s['neutral']
rnd = random.Random(1)
vecs = [{q: x * F(rnd.randint(1, 97), rnd.randint(1, 89)) for q, x in e.eff[i][2].items()} for i in N]
gens = vi.gens()
rows = {}
for a, g in enumerate(gens):
    for v in vecs:
        for q, c in vi.act(g, v).items():
            rows.setdefault(q, [F(0)] * len(gens))[a] += c
K = vi.nullspace(list(rows.values()), len(gens))
print('dim', len(K))
st, ix = na.index(); n = len(st)
Qm = na.Qmat(); gi = np.array([[float(a) for a in r] for r in vi.gi()])
def mat(g):
    kind, x = g
    if kind == 'E': return na.Em(x).toarray()
    return np.diag(Qm @ (gi @ np.array([float(t) for t in x])))
G = [mat(g) for g in gens]
X = [sum(float(k[a]) * G[a] for a in range(len(gens)) if k[a]) for k in K]
flat = np.array([x.ravel() for x in X]).T
def coords(Mx):
    c, *_ = np.linalg.lstsq(flat, Mx.ravel(), rcond=None); return c
ad = lambda Y: np.array([coords(Y @ x - x @ Y) for x in X]).T
rng = np.random.default_rng(0)
Z = sum(rng.normal() * x for x in X)
sv = np.linalg.svd(ad(Z), compute_uv=False)
print('rank', int((sv < 1e-8 * sv[0]).sum()))
# centre: common kernel of ad(X_b)
A = np.vstack([ad(x) for x in X])
sv = np.linalg.svd(A, compute_uv=False)
print('centre', int((sv < 1e-8 * sv[0]).sum()) + max(0, len(X) - len(sv)))
# derived algebra dimension
br = np.array([coords(X[a] @ X[b] - X[b] @ X[a]) for a in range(len(X)) for b in range(a + 1, len(X))])
print('derived', np.linalg.matrix_rank(br, tol=1e-8))
# Killing form eigen-structure: number of simple ideals via the commutant of ad (Casimir-like) -> eigenvalues of the Killing form on a Cartan
Kf = np.array([[np.trace(ad(a) @ ad(b)) for b in X] for a in X])
ev = np.linalg.eigvalsh((Kf + Kf.T) / 2)
print('killing eig (rounded)', np.round(np.sort(ev), 3))
