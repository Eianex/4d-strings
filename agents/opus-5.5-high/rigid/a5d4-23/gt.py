# ruff: noqa  (scratch)
"""Singlets of SU(3)_c x SU(3)_h x SU(2)_w in a tensor product of symmetric powers of
(c, h, w) multiplets (c, h in {1, 3, -3 = 3bar}, w in {1, 2}): explicit matrices + Casimir."""
import itertools
import numpy as np
from math import comb

def _gens(n):
    gs = []
    for i in range(n):
        for j in range(n):
            if i != j:
                m = np.zeros((n, n)); m[i, j] = 1; gs.append(m)
    for i in range(n - 1):
        m = np.zeros((n, n)); m[i, i] = 1; m[i + 1, i + 1] = -1; gs.append(m)
    return gs

def _fac(d, N):
    g = _gens(N)
    if d == 1: return [np.zeros((1, 1)) for _ in g]
    return [(-x.T if d < 0 else x) for x in g]

def rep(t):
    """generators (list per simple factor) of the multiplet t = (c, h, w)."""
    c, h, w = t
    dims = [abs(c), abs(h), w]
    D = int(np.prod(dims)); out = []
    for k, d in enumerate((c, h, w)):
        gens = _fac(d, (3, 3, 2)[k])
        fac = []
        for g in gens:
            mats = [g if j == k else np.eye(dims[j]) for j in range(3)]
            m = mats[0]
            for x in mats[1:]: m = np.kron(m, x)
            fac.append(m)
        out.append(fac)
    return D, out

def sym_power(D, gens, k):
    """generators on Sym^k of a D-dim rep (monomial basis)."""
    basis = list(itertools.combinations_with_replacement(range(D), k))
    index = {b: i for i, b in enumerate(basis)}
    out = []
    for fac in gens:
        nf = []
        for g in fac:
            m = np.zeros((len(basis), len(basis)))
            for col, b in enumerate(basis):
                for pos in range(k):
                    i = b[pos]
                    for j in np.nonzero(g[:, i])[0]:
                        nb = tuple(sorted(b[:pos] + (j,) + b[pos + 1:]))
                        m[index[nb], col] += g[j, i]
            nf.append(m)
        out.append(nf)
    return len(basis), out

def singlets(parts):
    """parts: [((c, h, w), power)]; number of invariant tensors (bosonic)."""
    blocks = []
    for t, p in parts:
        D, g = rep(t)
        if p > 1: D, g = sym_power(D, g, p)
        blocks.append((D, g))
    dims = [b[0] for b in blocks]; Dt = int(np.prod(dims))
    C = np.zeros((Dt, Dt))
    for f in range(3):
        ng = len(blocks[0][1][f])
        for a in range(ng):
            tot = np.zeros((Dt, Dt))
            for k, (D, g) in enumerate(blocks):
                mats = [g[a] if False else None]
                m = np.eye(1)
                for j, (Dj, gj) in enumerate(blocks):
                    m = np.kron(m, gj[f][a] if j == k else np.eye(Dj))
                tot = tot + m
            C = C + tot.T @ tot
    w = np.linalg.eigvalsh(C)
    return int((w < 1e-8).sum())
