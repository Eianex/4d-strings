# ruff: noqa: E501
"""The half turn with W -> -W on the multiplets, and the products of multiplets it forbids (task e62f-check). Own code.

S permutes the full multiplets (it exchanges colour SU(3) with weak SU(3)) with one phase each, S W = -W. The phases are fixed by the cubic terms
that S maps to themselves: with one twist state per sector every allowed cubic coupling with two twist fields is a single exponential, so it is not
zero. What the cubic terms leave free is tested against the charges: only gauge and sector phases are harmless.
"""

import itertools
from collections import defaultdict
from fractions import Fraction as Fr

import numpy as np
from e62f_check_spectrum import D


class HalfTurn:
    def __init__(self, m, path="/tmp/e62f-check/halfturn.npy", which=1):
        self.m = m
        gl = m.gl
        f = np.load(path)[which][:22, :22]
        # align: images of the simple roots of colour and weak SU(3) by Weyl reflections of these groups
        c, w = m.simple["c3"], m.simple["w3"]

        def refl(r):
            # level 2: the root r is the N-even part of a lattice root a that lives in one of two exchanged blocks; reflect in a and N a
            a = np.where((np.arange(22) >= 12) & (np.arange(22) < 16), 2 * r, 0)
            b = a @ m.o.nu
            assert (a + b == 2 * r).all() and int(a @ gl @ a) == 2 * 432**2 and int(a @ gl @ b) == 0
            x = np.eye(22)
            for v in (a, b):
                x = x @ (np.eye(22) - 2 * np.outer(gl @ v, v) / int(v @ gl @ v))
            return x

        group = [np.eye(22)]
        gens = [refl(x) for x in (*c, *w)]
        for x in group:
            for s in gens:
                y = x @ s
                if not any(np.allclose(y, z) for z in group):
                    group.append(y)
        assert len(group) == 36
        self.g = None
        for sg in (1, -1):
            for x in group:
                h = f @ x
                if np.allclose(c @ h, sg * w) and np.allclose(w @ h, sg * c):
                    self.g, self.conj = h, sg
                if np.allclose(c @ h, sg * w[::-1]) and np.allclose(w @ h, sg * c[::-1]) and self.g is None:
                    self.g, self.conj = h, sg * 2
        assert self.g is not None
        im = np.round(m.q @ self.g).astype(int)
        assert np.abs(im - m.q @ self.g).max() < 1e-6
        at = {(tuple(m.g[i]), tuple(m.R[i]), tuple(m.q[i])): i for i in range(m.n)}
        assert len(at) == m.n
        self.im = np.array([at[tuple(m.g[i]), tuple(m.R[i]), tuple(im[i])] for i in range(m.n)])
        self.mim = -np.ones(m.nm, dtype=int)
        for i in range(m.n):
            a, b = m.mult[i], m.mult[self.im[i]]
            assert self.mim[a] in (-1, b)
            self.mim[a] = b

    def cubic(self):
        """Rows: multiset of multiplets kept by S with one invariant, and the sign of the invariant under S."""
        m = self.m
        t = m.terms(range(m.n), 3)[()]
        by = defaultdict(list)
        for x in t:
            by[tuple(sorted(int(m.mult[i]) for i in x))].append(tuple(int(i) for i in x))
        rows = []
        for ms, xs in by.items():
            if tuple(sorted(self.mim[a] for a in ms)) != ms:
                continue
            x = xs[0]
            y = tuple(int(self.im[i]) for i in x)
            c = m.coefficients([x, y], np.random.default_rng(1), {})
            r = c[1] / c[0]
            assert abs(abs(r) - 1) < 1e-9 and abs(r.imag) < 1e-9
            rows.append((ms, round(r.real)))
        return rows, len(by)


def solve_mod1(rows, rhs, n):
    """Solutions of integer rows x = rhs mod 1: (one solution, generators of the free part as (order, vector)) through the Smith form."""
    a = [[int(x) for x in r] for r in rows]
    b = [Fr(x) for x in rhs]
    v = [[int(i == j) for j in range(n)] for i in range(n)]
    k = 0
    while k < min(len(a), n):
        p = [(abs(a[i][j]), i, j) for i in range(k, len(a)) for j in range(k, n) if a[i][j]]
        if not p:
            break
        _, i, j = min(p)
        a[k], a[i], b[k], b[i] = a[i], a[k], b[i], b[k]
        for mt in (a, v):
            for r in mt:
                r[k], r[j] = r[j], r[k]
        clean = True
        for i in range(k + 1, len(a)):
            q = a[i][k] // a[k][k]
            if q:
                a[i] = [x - q * y for x, y in zip(a[i], a[k], strict=True)]
                b[i] -= q * b[k]
            clean &= a[i][k] == 0
        for j in range(k + 1, n):
            q = a[k][j] // a[k][k]
            if q:
                for mt in (a, v):
                    for r in mt:
                        r[j] -= q * r[k]
            clean &= a[k][j] == 0
        if clean:
            k += 1
    assert all((x % 1) == 0 for x in b[k:]), "no solution"
    y = [b[i] / a[i][i] for i in range(k)] + [Fr(0)] * (n - k)
    x = [sum(v[i][j] * y[j] for j in range(n)) % 1 for i in range(n)]
    free = [(abs(a[j][j]) if j < k else 0, [v[i][j] for i in range(n)]) for j in range(n) if j >= k or abs(a[j][j]) > 1]
    return x, free


if __name__ == "__main__":
    from e62f_check_rules import Model

    m = Model()
    s = HalfTurn(m)
    print("orientation", s.conj, "multiplets kept", int((s.mim == np.arange(m.nm)).sum()), "of", m.nm, "square is one", (s.mim[s.mim] == np.arange(m.nm)).all())
    rows, tot = s.cubic()
    print("cubic products of multiplets", tot, "kept by S", len(rows), "signs", [r[1] for r in rows].count(1), [r[1] for r in rows].count(-1))
    # one phase per orbit of S (a pair A, SA enters a kept product as A.SA; the phase of the pair is what matters)
    orb = {a: min(a, int(s.mim[a])) for a in range(m.nm)}
    print(D)
    mat = np.zeros((len(rows), m.nm), dtype=int)
    for k, (ms, _) in enumerate(rows):
        for a in ms:
            mat[k, a] += 1
    rhs = [Fr(1, 2) + (Fr(1, 2) if sg == -1 else 0) for _, sg in rows]
    x, free = solve_mod1(mat, rhs, m.nm)
    print("solution exists; free", len(free), "orders", sorted(f[0] for f in free)[:10], orb and "")
    fixed = [i for i in range(m.nm) if s.mim[i] == i]
    inside = sorted({a for ms, _ in rows for a in ms})
    print("multiplets reached by kept cubic products", len(inside))
