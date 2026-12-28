# ruff: noqa: E501, E741
r"""D = 8, sixth turns on the supersymmetric lattices II_(18,2) = (C | A_2(-1)) with hexagonal right plane: search of the left shift that removes every tachyon  (task origin-21).

C (18 left directions) is the complement of an E_6 in a Niemeier lattice.  g = tau x (right turn by 1/6) x e(v.w), tau an automorphism of C that is -1 on C*/C (needed: the turn by 60 degrees is -1 there).
g^6 = (-1)^F e(6 v + beta): this is the element h.  So (tau, v) is the whole string;  v in (1/12) I, I = vectors of C kept by tau.
Right energies (bosonised, V class first):  g: -1/12;  g^5: -5/12, -1/4, -1/12;  g^2: -1/6;  g^4: -1/3;  g^3: -1/4;  g^6: -1/2 + p_R^2/2.
Left energies: -1 + neg/16 (odd powers) + P^2/2 + halves (odd powers with neg > 0);  P in I* + m v (m odd), C* + m v + (m/2) beta (m even), beta.w = w.tau w/2 mod 1.
g, g^5: every state on the right energies survives.  g^6 with p_R not 0: always survives.  g^2, g^4: a pair exchanged by tau, or phases of g that take all the allowed values, survives.
Run: python FILE starts [name ...]
"""
import itertools
import sys

import numpy as np
from origin20_energy import coset
from origin20_room import enum, pari
from origin21_quarter import basis, niemeier, split

SIXTH = ["D16E8", "E8E8E8", "D10E7E7", "A17E7", "A11D7E6", "E6E6E6E6"]


def both(w):
    return np.r_[w, -w]


def gram_basis(B):
    G = B @ B.T
    T = np.array([[int(x) for x in r] for r in pari.qflllgram(pari.matrix(len(G), len(G), [float(x) for x in ((G + G.T) / 2).ravel()]))])
    return T @ B


def e6(R):
    """Six simple roots of an E_6 among the roots R (its centre joined to three arms 1, 2, 2)."""
    ip = np.round(R @ R.T).astype(int)
    adj = [(0, 1), (1, 2), (2, 3), (3, 4), (2, 5)]
    C = 2 * np.eye(6, dtype=int)
    for i, j in adj:
        C[i, j] = C[j, i] = -1

    def go(s):
        if len(s) == 6:
            return s
        for x in np.flatnonzero((ip[:, s] == C[len(s), :len(s)]).all(1)) if s else range(len(R)):
            t = go([*s, int(x)])
            if t:
                return t
        return None
    return go([])


class Sixth:
    def __init__(self, name, X, perm, sign, base=None):
        """sign: for each component 1, -1 or 2 (reflection of one coordinate, type D), after the permutation of the components."""
        B, off, cs = niemeier(name)
        N = split(name)
        self.name = f"{name} X={N[X]} perm {perm} signs {sign}"
        if base is None:
            w = both(enum(B @ B.T, 2.1)) @ B
            R = w[(np.abs(w[:, off[X]:off[X + 1]]).max(1) > 1e-6)]
            six = R[e6(R)]
            K = pari.matkerint(pari.matrix(6, B.shape[0], [int(x) for x in np.round(six @ B.T).astype(int).ravel()]))
            C = gram_basis(np.array([[int(x) for x in r] for r in K]) @ B)
            r = both(enum(C @ C.T, 2.1)) @ C
            base = C, r
        self.base = base
        C, r = base
        big = np.zeros((off[-1], off[-1]))
        for i in range(len(N)):
            j, n = perm[i], off[i + 1] - off[i]
            M = np.eye(n) if sign[i] != -1 else -np.eye(n)
            if sign[i] == 2:
                M[-1, -1] = -1
            big[off[i]:off[i + 1], off[j]:off[j + 1]] = M
        P = np.linalg.pinv(C) @ C
        T = P @ big @ P
        c = np.linalg.lstsq(C.T, (C @ T).T, rcond=None)[0].T
        assert np.abs(C @ T - c @ C).max() < 1e-6 and np.abs(c - np.round(c)).max() < 1e-6, "tau"
        G = C @ C.T
        assert abs(np.linalg.det(G) - 3) < 1e-4
        dual = np.linalg.solve(G, C)
        x = np.linalg.solve(G, C @ (dual + dual @ T).T)
        assert np.abs(x - np.round(x)).max() < 1e-6, "tau"
        rho = np.random.default_rng(1).normal(size=off[-1]) @ P              # Weyl reflections until tau permutes the positive roots
        if len(r):
            pos = r[r @ rho > 0]
            while True:
                y = pos @ T
                bad = np.flatnonzero(y @ rho < 0)
                if not len(bad):
                    break
                s = pos @ rho                                          # reflect in a simple root made negative by the inverse map
                inv = pos @ T.T
                neg = np.flatnonzero(inv @ rho < 0)
                a = pos[neg[np.argmin(s[neg])]]
                T = T @ (np.eye(off[-1]) - np.outer(a, a))
        T = np.where(np.abs(T) < 1e-12, 0, T)
        assert np.abs(T @ T - P).max() < 1e-6, "order"
        self.T, self.C, self.dual = T, C, gram_basis(dual)
        F = (P + T) / 2
        self.neg = 18 - round(np.trace(F))
        self.Pd = basis(dual @ F) if self.neg < 18 else np.zeros((0, off[-1]))
        self.G = self.Pd @ self.Pd.T
        self.I = gram_basis(np.linalg.solve(self.G, self.Pd))
        self.G2 = self.dual @ self.dual.T
        t = np.round(np.einsum("ij,ij->i", C, C @ T)).astype(int) % 2 / 2
        self.beta = 3 * np.linalg.solve(G, t @ np.eye(18)) @ C          # in C/2
        n = np.einsum("ij,ij->i", dual, dual)
        self.cl = np.round(n * 3).astype(int) % 6 != 0
        w = both(enum(self.I @ self.I.T, 4.1)) @ self.I
        self.short = w / 12
        self.fixed_roots = int((np.abs(r @ T - r).max(1) < 1e-6).sum()) if len(r) else 0
        self.label = (self.neg, round(float(np.linalg.det(self.G)), 6), len(r), self.fixed_roots, tuple(np.unique(np.round(np.einsum('ij,ij->i', r, r @ T)).astype(int), return_counts=True)[1].tolist()))
        self.deg2 = 2**self.neg * np.linalg.det(self.G)                  # (degeneracy)^2 of g: |1 - rot(60)|^2 = 1

    def near(self, B, G, x, bound):
        c = np.linalg.solve(G, B @ x)
        u = coset(G, c, bound)
        return u @ B, np.einsum("ij,jk,ik->i", u, G, u)

    def odd(self, v, m, levels):
        """States of sector m odd on the levels: number, and vectors with their level."""
        top = 2 * (max(levels) + 1 - self.neg / 16) + 1e-6
        if top < 0:
            return 0
        _, n = self.near(self.Pd, self.G, m * v, top)
        E = -1 + self.neg / 16 + n / 2
        return int(sum((np.abs(E + o - l) < 1e-6).sum() for l in levels for o in ((0, .5, 1.) if self.neg else (0,))))

    def even(self, v, m, norm):
        y, n = self.near(self.dual, self.G2, m * v + m / 2 * self.beta, norm + 1e-6)
        return y[np.abs(n - norm) < 1e-6]

    def six(self, v):
        """Scalars of h with w_R^2 = 2/3 below the massless level (they always survive)."""
        y = self.even(v, 6, 5 / 3)
        x = np.round(3 * ((y - 6 * v - 3 * self.beta)**2).sum(1)).astype(int) % 6
        return int((x != 0).sum())

    def quantised(self, v):
        """Check of the shifts: in the sector of g^m the left and right energies differ by multiples of 1/(order of g^m)."""
        ok = []
        for m, er in ((1, -1 / 12), (5, -5 / 12), (3, -1 / 4)):
            _, n = self.near(self.Pd, self.G, m * v, 3.)
            x = (-1 + self.neg / 16 + n / 2 - er) * 12 / np.gcd(m, 12)
            ok.append(len(n) and np.abs(x - np.round(x)).max() < 1e-6)
        for m, er in ((2, -1 / 6), (4, -1 / 3), (6, -1 / 2)):
            y, n = self.near(self.dual, self.G2, m * v + m / 2 * self.beta, 2.4)
            r = 0
            if m == 6:                                                 # p_R^2/2 = 1/3 in the two other classes of A_2
                r = (np.round(3 * ((y - 6 * v - 3 * self.beta)**2).sum(1)).astype(int) % 6 != 0) / 3
            x = (n / 2 - 1 - er - r) * 12 / m
            ok.append(len(n) and np.abs(x - np.round(x)).max() < 1e-6)
        return ok

    def level(self, v):
        x = (-1 + self.neg / 16 + v @ v / 2) * 12
        return abs(x - round(x)) < 1e-6

    def phases(self, y, v, order):
        """'gone' cannot be read off: 'pair' (tau moves one), 'all' (the phases of g take every value allowed), else the number of different values."""
        if not len(y):
            return "none"
        moved = np.abs(y @ self.T - y).max(1) > 1e-6
        if moved.any() and order == 2:
            return "stays"
        f = np.unique(np.round(((y[~moved] @ v) - (y[~moved] @ v)[:1]) * order) % order) if (~moved).any() else []
        if moved.any():
            f = np.unique(np.r_[f, 0])
        return "stays" if len(f) == order else f"undecided {len(y)} states, {len(f)} phases, {int(moved.sum())} moved"

    def search(self, starts, seed=0, steps=60):
        rng, seen, good, top = np.random.default_rng(seed), {}, {}, 999

        def score(v):
            key = tuple(np.round(np.linalg.solve(self.I @ self.I.T, self.I @ v) * 12).astype(int) % 12)
            if key not in seen:
                s = 0 if self.level(v) else 1000
                if not s:
                    s = self.odd(v, 1, [-1 / 12]) + self.odd(v, 5, [-5 / 12, -1 / 4, -1 / 12])
                    s += self.six(v) if s < 12 else 12
                seen[key] = s
            return seen[key], key
        for _ in range(starts):
            v = rng.integers(0, 12, len(self.I)) @ self.I / 12
            s, key = score(v)
            for _ in range(steps):
                if s < top:
                    top = s
                if s == 0:
                    good[key] = v
                    break
                pick = self.short[rng.permutation(len(self.short))[:50]]
                c = [score(v + p)[0] for p in pick]
                i = int(np.argmin(c))
                if c[i] >= s and rng.random() < .7:
                    break
                v = v + pick[i]
                s, key = score(v)
        return top, list(good.values()), sum(x < 1000 for x in seen.values())


def cases(name):
    N = split(name)
    X = next(i for i in range(len(N) - 1, -1, -1) if N[i][0] == "E")
    n, got, base = len(N), set(), None
    perms = [p for p in itertools.permutations(range(n)) if p[X] == X and all(N[i] == N[p[i]] and p[p[i]] == i for i in range(n))]
    for p in perms:
        for s in itertools.product(*[(-1,) if i == X else (1, -1, 2) if N[i][0] == "D" else (1, -1) for i in range(n)]):
            if any(s[i] != s[p[i]] for i in range(n)):
                continue
            try:
                Q = Sixth(name, X, p, s, base)
            except AssertionError as e:
                if str(e) in ("tau", "order"):
                    continue
                raise
            base = Q.base
            key = Q.label, sum(p[i] != i for i in range(n))
            if key not in got:
                got.add(key)
                yield Q


if __name__ == "__main__":
    for nm in sys.argv[2:] or SIXTH:
        for Q in cases(nm):
            d = np.sqrt(Q.deg2)
            head = f"{Q.name} | neg {Q.neg} roots {Q.label[2]} kept {Q.fixed_roots} | degeneracy of g {d:.4f}"
            if abs(d - round(d)) > 1e-3:
                print(head, "not whole: no such string", flush=True)
                continue
            t, good, n = Q.search(int(sys.argv[1]))
            res = {}
            for v in good:
                one = Q.even(v, 6, 1.)
                k = int((np.round(3 * ((one - 6 * v - 3 * Q.beta)**2).sum(1)).astype(int) % 6 == 0).sum()) if len(one) else 0
                key = (k // 2, Q.phases(Q.even(v, 2, 5 / 3), v, 2), Q.phases(Q.even(v, 4, 4 / 3), v, 4), Q.odd(v, 3, [-1 / 4]))
                res[key] = res.get(key, 0) + 1
            print(head, "| shifts tried", n, "| least number of tachyons in g, g^5, h:", t, "| shifts with none:", len(good), "\n      {(k, g^2, g^4, states -1/4 in g^3): times}", res, flush=True)
