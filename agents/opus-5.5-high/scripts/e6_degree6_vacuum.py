"""W of the E6 transposition witness as a polynomial in the neutral components (used by R6014).

`Neutral` holds the 63 components neutral under SM x U(1)' (every SM-neutral one except W3, R6011),
W of degree 3 to 6 with random complex coefficients restricted to them, its F-terms and the
D-term generators (abelian and family SU(3)). `hessian` gives the masses of all components.
"""

import itertools

import e6_flat_directions  # noqa: F401  also sets the path of exotics
import exotics as ex
import numpy as np


def gellmann():
    """Hermitian generators of su(3), Tr(T T) = 1/2."""
    out = []
    for a, b in ((0, 1), (0, 2), (1, 2)):
        for v in (1, -1j):
            t = np.zeros((3, 3), dtype=complex)
            t[a, b], t[b, a] = v / 2, np.conj(v) / 2
            out.append(t)
    return [*out, np.diag([.5, -.5, 0]), np.diag([1, 1, -2]) / 12 ** .5]


class Neutral:
    """The neutral coordinates z, W as a sparse polynomial in the components, and the D-terms."""

    def __init__(self, model, names):
        self.model, self.names = model, list(names)
        fs, off = model.fs, model.off
        tl = gellmann()
        self.cols, self.gen = [], []          # embedding column, and (field, kind) of each z
        for n in self.names:
            i = model.name[n]
            if fs[i].dim == 1:
                mats = [np.ones(1)]
            elif fs[i].dim == 3:
                mats = list(np.eye(3))
            elif fs[i].rep[model.w] == 8:
                mats = [(2 ** .5 * tl[7]).ravel()]
            else:
                mats = [(2 ** .5 * t).ravel() for t in tl]
            for v in mats:
                c = np.zeros(model.n, dtype=complex)
                c[int(off[i]):int(off[i]) + fs[i].dim] = v
                self.cols.append(c)
                self.gen.append(i)
        self.emb = np.array(self.cols).T       # (n, N)
        self.size = self.emb.shape[1]
        self.dgen = self._gauge()

    def _gauge(self):
        """Generators (N x N) of u(1)^12 and family su(3) on z."""
        mo, out = self.model, []
        for k in range(len(mo.fs[0].q)):
            q = np.array([float(mo.fs[i].q[k]) for i in self.gen])
            if q.any():
                out.append(np.diag(q).astype(complex))
        for t in gellmann():
            big = np.zeros((mo.n, mo.n), dtype=complex)
            for i in set(self.gen):
                f = mo.fs[i]
                s = slice(int(mo.off[i]), int(mo.off[i]) + f.dim)
                if f.dim == 3:
                    big[s, s] = -t.conj()
                elif f.dim == 9 and f.rep[mo.f] == 8:
                    big[s, s] = np.kron(t, np.eye(3)) - np.kron(np.eye(3), t.T)
            out.append(self.emb.conj().T @ big @ self.emb)
        return np.array(out)

    def expand(self, seed):
        """W restricted to the neutral components, as {degree: (index array, coefficients)}."""
        mo, on = self.model, {self.model.name[n] for n in self.names}
        rng = np.random.default_rng(seed)
        nz = {i: [[tuple(p) for p in np.ndindex(*mo.fs[i].shape)
                   if abs(self.emb[int(mo.off[i]) + np.ravel_multi_index(p, mo.fs[i].shape)]
                          ).max() > 0] if mo.fs[i].shape else [()]][0] for i in on}
        self.coef, acc = {}, {}
        for d in (3, 4, 5, 6):
            for t in mo.terms[d]:
                cf = self.coef[id(t)] = complex(*rng.normal(size=2)) / 2 ** .5
                if not all(i in on for i in t.slots):
                    continue
                for pos in itertools.product(*(nz[i] for i in t.slots)):
                    let = {c: p for ls, ps in zip(t.letters, pos, strict=True)
                           for c, p in zip(ls, ps, strict=True)}
                    if any(let[u] != let[lo] for u, lo in t.pairs):
                        continue
                    s = 1
                    for tri in t.eps:
                        s *= int(ex.EPS[tuple(let[c] for c in tri)])
                    if s:
                        key = tuple(sorted(
                            int(mo.off[i]) + (int(np.ravel_multi_index(p, mo.fs[i].shape))
                                              if p else 0)
                            for i, p in zip(t.slots, pos, strict=True)))
                        acc[key] = acc.get(key, 0) + s * cf
        out = {}
        for k, v in acc.items():
            if abs(v) > 1e-12:
                out.setdefault(len(k), []).append((k, v))
        self.w = {d: (np.array([k for k, _ in x]), np.array([v for _, v in x]))
                  for d, x in out.items()}
        return {d: len(v) for d, (_, v) in self.w.items()}

    def f_terms(self, z):
        """(gradient, Hessian) of W in the coordinates z."""
        phi = self.emb @ z
        g, h = np.zeros(self.model.n, complex), np.zeros((self.model.n,) * 2, complex)
        for d, (idx, cf) in self.w.items():
            v = phi[idx]
            for a in range(d):
                np.add.at(g, idx[:, a], cf * np.delete(v, a, 1).prod(1))
                for b in range(d):
                    if a != b:
                        np.add.at(h, (idx[:, a], idx[:, b]), cf * np.delete(v, (a, b), 1).prod(1))
        return self.emb.T @ g, self.emb.T @ h @ self.emb

    def broken(self, z):
        """Rank of the broken gauge generators at z."""
        return np.linalg.matrix_rank(self.dgen @ z, tol=1e-6)


def hessian(neu, z, degs=(3, 4, 5, 6)):
    """Hessian of W over all 264 + trace components at the point z, with the same coefficients."""
    mo = neu.model
    phi = neu.emb @ z
    vev = {}
    for n in neu.names:
        i = mo.name[n]
        v = phi[int(mo.off[i]):int(mo.off[i]) + mo.fs[i].dim]
        if abs(v).max() > 0:
            vev[i] = v.reshape(mo.fs[i].shape)
    h = np.zeros((mo.n, mo.n), complex)
    for t in (t for d in degs for t in mo.terms[d]):
        dead = {s for s, i in enumerate(t.slots) if i not in vev}
        if len(dead) > 2:
            continue
        tens = [vev.get(k) for k in t.slots]
        for p, q in itertools.combinations(range(t.deg), 2):
            if not dead <= {p, q}:
                continue
            i, j = t.slots[p], t.slots[q]
            v = neu.coef[id(t)] * ex.evaluate(t, tens, (p, q))
            v = v.reshape(mo.fs[i].dim, mo.fs[j].dim)
            si = slice(int(mo.off[i]), int(mo.off[i]) + mo.fs[i].dim)
            sj = slice(int(mo.off[j]), int(mo.off[j]) + mo.fs[j].dim)
            h[si, sj] += v
            h[sj, si] += v.T
    return h
