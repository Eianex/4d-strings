# ruff: noqa  -- exploratory scratch script (notes/rigid-vi-nonabelian.md)
"""Adapter for weak SU(2)s with spin-1 blocks (S1-S4): float invariants (vif.EmbF, J+ = sum E for
doublet blocks + sqrt2 (E1 + E2) for triplet blocks), exact t'-weights, and a weak-root list with
the triplet roots counted twice so that sum_r <q, r> = 2 T3 (as vi.ysearch expects)."""
import functools
import numpy as np
import vi, vif, na
from spin1 import SP1

class SpEmb:
    def __init__(self, name):
        self.f = vif.EmbF(SP1[name])
        self.col = self.f.col
        self.H = self.f.H
        self.Lc = self.f.Lc
        wk = []
        for f, i, k in SP1[name]:
            rs = [vi.root(f, i + a, i + a + 1) for a in range(k - 1)]
            wk += rs if k == 2 else rs + rs
        self.wk = wk
        self.tc = self.f.tc
    def hw(self, q):
        return (vi.ip(q, self.col[0]), vi.ip(q, self.col[1]), sum(vi.ip(q, r) for r in self.wk))
    @functools.cached_property
    def eff(self):
        st, _ = vif.index()
        out = []
        for k, mu, v in self.f.eff:
            d = {st[j]: v[j] for j in np.nonzero(np.abs(v) > 1e-12)[0]}
            out.append((k, mu, d))
        return out

def centraliser_float(e, tol=1e-9):
    """t'-root multiplicities of the centraliser of H (float): X in span E_r (fixed t'-weight)
    commuting with colour E_{+-} and with J_{+-} of the weak SU(2)."""
    from collections import defaultdict
    by = defaultdict(list)
    for r in vi.all_roots():
        lam = e.tc(r)
        if any(lam): by[lam].append(r)
    JP = e.f.JP; JM = e.f.JM
    Hs = [vif.Em(c) for c0 in e.col for c in (c0, vi.neg(c0))] + [JP, JM]
    out = {}
    for lam, rs in by.items():
        cols = []
        for r in rs:
            X = vif.Em(r)
            cols.append(np.concatenate([(A @ X - X @ A).ravel() for A in Hs]))
        A = np.array(cols).T
        s = np.linalg.svd(A, compute_uv=False)
        k = len(rs) - int((s > tol * max(1, s[0])).sum())
        if k: out[lam] = k
    return out
