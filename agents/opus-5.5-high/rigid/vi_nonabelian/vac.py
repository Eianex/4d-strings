# ruff: noqa  -- exploratory scratch script (notes/rigid-vi-nonabelian.md)
"""Given an embedding and a support S of effective fields: generic stabiliser of span(S) (exact),
and a numerical solution of the full (non-abelian) D-terms with FI on span(S)."""
import vi, na, sys, random
import numpy as np
from fractions import Fraction as F
from embs import EMBS

def generic_stab(e, S, seed=1):
    rnd = random.Random(seed)
    vecs = []
    for i in S:
        s = F(rnd.randint(1, 97), rnd.randint(1, 89)); vecs.append({q: c * s for q, c in e.eff[i][2].items()})
    return vi.group(e, vecs)

def dsolve(e, S, seed=0, tries=8, cplx=False):
    V = na.basis([e.eff[i][2] for i in S])
    ds = na.DSys(V)
    nr, x = na.solve(ds, seed=seed, tries=tries, cplx=cplx)
    return nr, x, ds

def num_stab(ds, x, tol=1e-7):
    """dimension of the complex stabiliser of phi = V z (all 130 generators), float SVD."""
    N = ds.V.shape[1]
    z = x if len(x) == N else x[:N] + 1j * x[N:]
    phi = ds.V @ z
    cols = [na.Em(r) @ phi for r in vi.all_roots()]
    st, _ = na.index()
    Qm = na.Qmat()
    gi = np.array([[float(a) for a in row] for row in vi.gi()])
    for k in range(22):
        h = np.zeros(22); h[k] = 1
        cols.append((Qm @ (gi @ h)) * phi)
    A = np.array(cols).T
    s = np.linalg.svd(A, compute_uv=False)
    return int((s < tol * s[0]).sum()) + max(0, A.shape[1] - len(s))

def graded_stab(e, vecs, Y):
    """Exact stabiliser of sum(vecs), graded by (a1, a2, 2T3, Y) of the generators (the point is
    invariant under H and Y, so the stabiliser is graded). Returns Counter{weight: dim} and the H-peel."""
    from collections import Counter, defaultdict
    import test_rigid_family_number as tf
    gens = vi.gens()
    W = defaultdict(list)
    for g in gens:
        kind, x = g
        if kind == 'H': W[(0, 0, 0, F(0))].append(g)
        else: W[(int(vi.ip(x, e.col[0])), int(vi.ip(x, e.col[1])), int(sum(vi.ip(x, r) for r in e.wk)), vi.ip(x, Y))].append(g)
    out = Counter()
    for w, gs in W.items():
        rows = {}
        for a, g in enumerate(gs):
            for v in vecs:
                for q, c in vi.act(g, v).items():
                    rows.setdefault(q, [F(0)] * len(gs))[a] += c
        k = len(vi.nullspace(list(rows.values()), len(gs))) if rows else len(gs)
        if k: out[w] = k
    ch = Counter()
    for w, k in out.items(): ch[w[:3]] += k
    return out, dict(tf._peel(ch))
