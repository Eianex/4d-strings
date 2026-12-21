# ruff: noqa  -- exploratory scratch script (notes/rigid-vi-nonabelian.md); run from the repo root with PYTHONPATH=src:tests:agents/opus-5.5-high/rigid/vi_three:agents/opus-5.5-high/rigid:agents/opus-5.5-high/rigid/vi_nonabelian
"""Non-abelian D-terms on the H-invariant subspace (float, numpy/scipy)."""
import functools
import numpy as np
import scipy.sparse as sp
from fractions import Fraction as F
import vi

@functools.lru_cache(1)
def index():
    st = sorted(vi.data()['states']); return st, {q: i for i, q in enumerate(st)}

@functools.lru_cache(None)
def Em(r):
    st, ix = index(); rows = []; cols = []; vals = []
    for q in st:
        for q2, c in vi.E(r, {q: F(1)}).items():
            rows.append(ix[q2]); cols.append(ix[q]); vals.append(float(c))
    return sp.csr_matrix((vals, (rows, cols)), shape=(len(st), len(st)))

@functools.lru_cache(1)
def Qmat():
    st, _ = index(); return np.array([[float(x) for x in q] for q in st])

@functools.lru_cache(1)
def Lvec():
    return np.array([float(x) for x in vi.L()])

def basis(eff_vecs):
    """eff_vecs: list of {q: c} (exact or float). Returns 436 x N with unit columns."""
    st, ix = index(); V = np.zeros((len(st), len(eff_vecs)))
    for a, v in enumerate(eff_vecs):
        for q, c in v.items(): V[ix[q], a] = float(c)
        V[:, a] /= np.linalg.norm(V[:, a])
    return V

class DSys:
    """D-terms of phi = V z (z complex). Root part: phi^dag E_r phi = 0 for all roots r with
    V^T E_r V != 0; Cartan part: sum_q |phi_q|^2 q + L = 0 (22 components)."""
    def __init__(self, V):
        self.V = V
        self.M = []
        self.roots = []
        for r in vi.all_roots():
            M = (Em(r) @ V); M = V.T @ M
            if np.abs(M).max() > 1e-12: self.M.append(M); self.roots.append(r)
        self.Q = V.T  # unused
        self.QV = [(V[:, a] ** 2) for a in range(V.shape[1])]
        self.Qm = Qmat(); self.L = Lvec()
    def resid(self, z):
        phi = self.V @ z
        out = [self.Qm.T @ (np.abs(phi) ** 2) + self.L]
        for M in self.M:
            c = np.conj(z) @ (M @ z)
            out.append(np.array([c.real, c.imag]))
        return np.concatenate(out)

def solve(ds, seed=0, cplx=False, tries=5, xtol=1e-15):
    """Least squares for the D-terms on phi = V z; returns (best residual norm, z)."""
    from scipy.optimize import least_squares
    V = ds.V; N = V.shape[1]; Qm = ds.Qm
    Ms = [(M + M.T) for M in ds.M]
    Ma = [(M - M.T) for M in ds.M]
    rng = np.random.default_rng(seed)
    best = (np.inf, None)
    for t in range(tries):
        if not cplx:
            def f(x):
                phi = V @ x
                out = [Qm.T @ (phi ** 2) + ds.L] + [np.array([x @ (M @ x)]) for M in ds.M]
                return np.concatenate(out)
            def jac(x):
                phi = V @ x
                J = [2 * Qm.T @ (phi[:, None] * V)] + [(Mx @ x)[None, :] for Mx in Ms]
                return np.vstack(J)
            x0 = rng.normal(size=N) * 3
        else:
            def f(x):
                z = x[:N] + 1j * x[N:]; phi = V @ z
                out = [Qm.T @ (np.abs(phi) ** 2) + ds.L]
                for M in ds.M:
                    c = np.conj(z) @ (M @ z); out.append(np.array([c.real, c.imag]))
                return np.concatenate(out)
            jac = '2-point'
            x0 = rng.normal(size=2 * N) * 3
        r = least_squares(f, x0, jac=jac, xtol=xtol, ftol=1e-15, gtol=1e-15, max_nfev=4000)
        nr = np.linalg.norm(r.fun)
        if nr < best[0]: best = (nr, r.x)
        if nr < 1e-10: break
    return best
