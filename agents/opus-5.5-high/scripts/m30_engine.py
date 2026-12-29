# ruff: noqa: E501, E741
"""M30 as a pure lattice shift: independent engine (task m30-couplings).

The right turn (1/6, 1/6, 1/3) is an inner element of the Weyl group of E6.  It is conjugated to the
shift v = rho/6.  The string is then the Narain lattice (22, 6) plus the fermion lattice D4, divided
by one shift (V; v, phi).  A massless chiral superfield is a vector (P, q, H): 22 left numbers, 6
right numbers and the H momentum of its scalar.  Twist fields are exponentials of q, so a cubic term
exists if and only if P and q add up to zero and H adds up to (1, 1, 1).

From the old programs only the DEFINITION of the string is imported: the coordinates of the left
lattice, the glue words and the vector V of each label.
"""

import itertools
from functools import lru_cache

import numpy as np
from nosusy_e6_engine import Left, comp, lattice

M30 = (0, 23, 37, 3, 15)
M31 = (0, 18, 23, 8, 15)
PHI = np.array([1, 1, -2]) / 6
TOL = 1e-6


def e6_right():
    """(simple roots, coset representatives, rho) of E6, own Cartan matrix."""
    c = 2 * np.eye(6)
    for i, j in ((0, 1), (1, 2), (2, 3), (3, 4), (2, 5)):
        c[i, j] = c[j, i] = -1
    s = np.linalg.cholesky(c)
    w = np.linalg.inv(s).T
    return s, np.array([0 * w[0], w[0], w[4]]), w.sum(0)


def short(basis, x, cap):
    """All vectors n.basis + x with square <= cap (Fincke-Pohst)."""
    q, r = np.linalg.qr(basis.T)
    d = len(basis)
    y = q.T @ x
    rest = x @ x - y @ y
    out = []

    def go(i, n, left):
        if i < 0:
            out.append(np.array(n) @ basis + x)
            return
        off = y[i] + sum(r[i, j] * n[j - i - 1] for j in range(i + 1, d))
        w = np.sqrt(max(left, 0)) + 1e-7
        a, b = sorted(((-off - w) / r[i, i], (-off + w) / r[i, i]))
        for m in range(int(np.ceil(a)), int(np.floor(b)) + 1):
            z = off + r[i, i] * m
            if left - z * z > -1e-6:
                go(i - 1, [m, *n], left - z * z)

    go(d - 1, [], cap - rest)
    return np.array(out).reshape(-1, len(x))


S6, W6, RHO = e6_right()


@lru_cache(None)
def right(k, j, cap):
    """q in class j of E6* + k rho/6 with q^2 <= cap."""
    return short(S6, W6[j] + k * RHO / 6, cap)


def fermions(k):
    """H momenta r + k phi of chiral scalars (sum +1) with H^2 <= 1, vector class of D4."""
    rows = []
    for r in itertools.product(range(-2, 3), repeat=3):
        if sum(r) % 2:
            h = np.array(r) + k * PHI
            if h @ h < 1 + TOL and abs(h.sum() - 1) < TOL:
                rows.append(h)
    return rows


class String:
    def __init__(self, label=M30, v=None):
        self.L = Left("E6E6E6A2A2")
        self.V = np.concatenate([comp(t)[4][i][1] for t, i in zip(self.L.types, label, strict=True)]) if v is None else v
        self.vr = RHO / 6
        self.off = self.L.off
        lev = self.V @ self.V - self.vr @ self.vr - PHI @ PHI
        assert abs(3 * lev - round(3 * lev)) < TOL, "level matching"
        self.lev = lev
        self.roots = self.left(0, 0, 2.0, exact=True)
        f = self.roots @ self.V
        self.gauge = self.roots[np.abs(f - f.round()) < TOL]
        self.fields()

    def left(self, k, j, cap, exact=False):
        """P in the words of L* with right class j, shifted by k V, with P^2 <= cap (or equal to it)."""
        out = []
        for word, jj in self.L.star:
            if jj != j:
                continue
            x, n = np.zeros((1, 0)), np.zeros(1)
            for i, (t, g) in enumerate(zip(self.L.types, word, strict=True)):
                rep = lattice(t, g)
                rep = rep[(rep * rep).sum(1).argmin()]
                y = short(comp(t)[1], rep + k * self.V[self.off[i]:self.off[i + 1]], cap)
                m = (y * y).sum(1)
                a, b = np.nonzero(n[:, None] + m[None] < cap + TOL)
                x, n = np.hstack([x[a], y[b]]), n[a] + m[b]
            out.append(x[np.abs(n - cap) < TOL] if exact else x)
        return np.vstack(out)

    def fields(self):
        """Chiral superfields: arrays P, q, H, k."""
        rows = []
        for k in range(4):
            for h in fermions(k):
                qq = 1 - h @ h
                for j in range(3):
                    q = right(k, j, qq + 1e-7)
                    q = q[np.abs((q * q).sum(1) - qq) < TOL]
                    if not len(q):
                        continue
                    p = self.left(k, j, 2.0, exact=True)
                    f = (p @ self.V)[:, None] - (q @ self.vr)[None] - h @ PHI - k / 2 * self.lev
                    for a, b in zip(*np.nonzero(np.abs(f - f.round()) < TOL), strict=True):
                        rows.append((p[a], q[b], h, k))
        self.P = np.array([r[0] for r in rows])
        self.q = np.array([r[1] for r in rows])
        self.H = np.array([r[2] for r in rows])
        self.k = np.array([r[3] for r in rows])

    def cubics(self):
        """All unordered triples with P, q adding to zero and H to (1, 1, 1)."""
        full = np.round(np.hstack([self.P, self.q, self.H]), 4) + 0.0
        table = {tuple(x): i for i, x in enumerate(np.round(full * 1000).astype(int))}
        assert len(table) == len(full), "two fields with the same momenta"
        target = np.r_[np.zeros(full.shape[1] - 3), 1, 1, 1]
        real = np.hstack([self.P, self.q, self.H])
        out = []
        keys = np.array(list(table))
        for i in range(len(real)):
            for j in range(i, len(real)):
                x = target - real[i] - real[j]
                if x[:-3] @ x[:-3] > 3 + TOL or np.abs(x[-3:]).max() > 1 + TOL:
                    continue
                m = np.flatnonzero(np.abs(keys / 1000 - x).max(1) < 2e-3)
                out += [(i, j, int(a)) for a in m if a >= j]
        return out


def simple_factors(roots):
    """Connected components of a root set."""
    adj = np.abs(roots @ roots.T) > 0.1
    left, out = set(range(len(roots))), []
    while left:
        todo, seen = [left.pop()], []
        while todo:
            i = todo.pop()
            seen.append(i)
            new = [j for j in np.flatnonzero(adj[i]) if j in left]
            left -= set(new)
            todo += new
        out.append(roots[seen])
    return sorted(out, key=lambda r: (np.linalg.matrix_rank(r, tol=1e-6), len(r)))
