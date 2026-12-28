# ruff: noqa: E501, E741
r"""Strings of the classes of origin24_modular built on Niemeier lattices: L = orthogonal complement of a rank 4 root lattice T whose glue form is minus that of R  (task origin-24).

Every left lattice L of the class arises so (L + T glued is even unimodular of rank 24 with roots), so the list of (Niemeier lattice, T) is complete.
Left shifts: v (g) and d (h) in the dual of L; the physical content of every coset comes from Class.cont.
"""
import itertools

import numpy as np
from origin20_energy import coset
from origin21_quarter import GLUE, basis, niemeier
from origin22_half import components, solve_mod
from origin24_modular import Class

TOL = 1e-6
GLUE.update({"A8A8A8": ["114", "411", "141"], "A6A6A6A6": ["1216", "1621", "1162"], "A4" * 6: ["1" + "01441"[i:] + "01441"[:i] for i in range(5)], "A3" * 8: ["3" + "2001011"[i:] + "2001011"[:i] for i in range(7)],
             "A2" * 12: ["2" + "11211122212"[i:] + "11211122212"[:i] for i in range(11)]})
NAMES = list(GLUE)


def roots(B):
    z = coset(B @ B.T, np.zeros(len(B)), 2 + TOL) @ B
    return z[(z * z).sum(1) > 1]


class Left:
    def __init__(self, B, T):
        """B basis of N (rows), T simple roots of the removed lattice (rows)."""
        from origin20_room import pari
        self.T, m = T, len(T)
        c = np.round(B @ T.T).astype(int)
        K = np.array([[int(x) for x in col] for col in pari.matrix(len(B), m, [int(x) for x in c.ravel()]).mattranspose().matkerint()])
        self.L = basis(K @ B)
        self.G = self.L @ self.L.T
        self.det = round(np.linalg.det(self.G))
        self.prim = self.det == round(np.linalg.det(T @ T.T))
        self.P = np.eye(B.shape[1]) - T.T @ np.linalg.solve(T @ T.T, T)
        self.gl = []                                                   # L*/L
        if self.prim:
            new = [np.zeros(B.shape[1])]
            while new:
                x = new.pop()
                if any(self.inL(x - y) for y in self.gl):
                    continue
                self.gl.append(x)
                if len(self.gl) == self.det:
                    break
                new += [x + b @ self.P for b in B]
            self.gl = [self.short(x) for x in self.gl]

    def inL(self, x):
        c = np.linalg.solve(self.G, self.L @ x)
        return np.abs(c - np.round(c)).max() < 1e-5

    def short(self, x):
        for t in (.1, 1.5, 2.1, 4.):
            y = self.near(x, t)
            if len(y):
                return y[(y * y).sum(1).argmin()]
        return x

    def near(self, x, top):
        return coset(self.G, np.linalg.solve(self.G, self.L @ x), top + TOL) @ self.L

    def roots(self):
        r = self.near(np.zeros(self.L.shape[1]), 2.)
        return r[(r * r).sum(1) > 1]

    def match(self, cl):
        """All glue maps: right class i -> left class with equal scalar products mod 1 and norms mod 2; the first one found (as a list of left representatives)."""
        cl = np.array(cl)
        nr, nl = (cl * cl).sum(1), np.array([x @ x for x in self.gl])
        gl = np.array(self.gl)
        dl, dr = gl @ gl.T, cl @ cl.T
        same = lambda a, b, m: abs((a - b + m / 2) % m - m / 2) < 1e-4       # noqa: E731

        def rec(p):
            i = len(p)
            if i == len(cl):
                return p
            for j in range(len(gl)):
                if j not in p and same(nl[j], nr[i], 2) and all(same(dl[j, q], dr[i, k], 1) for k, q in enumerate(p)):
                    r = rec(p + [j])
                    if r:
                        return r
            return None
        p = rec([])
        return None if p is None else [self.gl[j] for j in p]


class Mod:
    """Random solutions of A x = b mod n, with the Smith form computed once."""

    def __init__(self, A, n):
        from origin20_room import pari
        U, V, D = pari.matrix(A.shape[0], A.shape[1], [int(t) for t in A.ravel()]).matsnf(1)
        self.U, self.V, D = (np.array([[int(z) for z in r] for r in M]).T for M in (U, V, D))
        self.n, self.k = n, A.shape[1]
        self.piv = {i: (int(j[0]), int(D[i, j[0]]) % n) for i in range(len(D)) for j in [np.flatnonzero(D[i])] if len(j)}
        assert (self.U @ A @ self.V == D).all()

    def __call__(self, b, rng):
        c, y = (self.U @ b) % self.n, rng.integers(0, self.n, self.k)
        for i, x in enumerate(c):
            if i not in self.piv:
                if x:
                    return None
                continue
            j, d = self.piv[i]
            s = [t for t in range(self.n) if (d * t - x) % self.n == 0]
            if not s:
                return None
            y[j] = rng.choice(s)
        return (self.V @ y) % self.n


def lefts(C, names=NAMES, tmpl=None, tries=400, seed=1):
    """Left lattices of the class, one per (N, invariants of the root system): T = random root subsystems of the type of R in N (the type covers the genus -R for the classes used)."""
    S = C.S if tmpl is None else tmpl
    G = np.round(S @ S.T).astype(int)
    rng = np.random.default_rng(seed)
    for name in names:
        B = niemeier(name)[0]
        R = roots(B)
        P = np.round(R @ R.T).astype(int)
        seen = set()
        for _ in range(tries):
            pick, ok = [], True
            for i in range(len(S)):
                c = np.ones(len(R), bool)
                for k, q in enumerate(pick):
                    c &= P[q] == G[i, k]
                c = np.flatnonzero(c)
                if not len(c):
                    ok = False
                    break
                pick.append(int(rng.choice(c)))
            if not ok:
                continue
            o = (P[pick] == 0).all(0)                                  # roots of L
            Q = np.abs(P[np.ix_(o, o)]).sum(1)
            key = int(o.sum()), tuple(np.unique(Q, return_counts=True)[1]), tuple(sorted(np.unique(np.abs(P[pick]).sum(1), return_counts=True)[1]))
            if key in seen:
                continue
            seen.add(key)
            L = Left(B, R[pick])
            if not L.prim:
                continue
            m = L.match(C.cl)
            if m is None:
                continue
            L.rep, L.name = m, name
            yield L


class String:
    """C: Class; L: Left; shifts: left shifts v (and d) with Lorentzian norms V^2 in (2/n) Z."""

    def __init__(self, C, L, shifts):
        self.C, self.L, self.sh = C, L, [np.asarray(x, float) for x in shifts]
        n = C.ord
        for x, o, a in zip(self.sh, n, range(9), strict=False):
            assert abs(o * (x @ x - C.g[a, a]) / 2 - round(o * (x @ x - C.g[a, a]) / 2)) < 1e-5, "level matching"
        self.g = np.array([[x @ y for y in self.sh] for x in self.sh]) - C.g

    def vectors(self, a, top=2.):
        """Left vectors of the sector a: list of (class c, w, Class coset index or -1)."""
        s = sum(x * y for x, y in zip(a, self.sh, strict=True))
        for ic, r in enumerate(self.L.rep):
            W = self.L.near(r + s, top)
            if not len(W):
                continue
            b = W @ np.array(self.sh).T - (self.g @ np.array(a) / 2)[None]    # equals u.u0 + r.s0 mod 1 on physical states
            for w, x in zip(W, b, strict=True):
                yield ic, w, self.C.ix.get(self.C.key(ic, a, x), -1)

    def light(self, a, top=2.):
        """Physical states with E_R <= 0 of the sector a: (w, norm of the right vector, kind, multiplicity)."""
        out = []
        for _, w, i in self.vectors(a, top):
            n = w @ w
            if i < 0 or n < 1e-6:
                continue
            c = {}
            for nr, k in self.C.cont[i]:
                if abs(nr + 1 - n) < 1e-4:
                    c[nr, k] = c.get((nr, k), 0) + 1
            out += [(w, nr, k, m) for (nr, k), m in c.items()]
        return out

    def spectrum(self):
        return {a: self.light(a) for a in itertools.product(*(range(o) for o in self.C.ord))}


def gravity(sp):
    """Net number of right-handed minus left-handed fermion states: gravitational anomaly of D = 6 without supersymmetry."""
    return sum(m * (1 if k == "F+" else -1) for s in sp.values() for _, _, k, m in s if k[0] == "F")


__all__ = ["Class", "Left", "Mod", "String", "components", "gravity", "lefts", "roots", "solve_mod"]
