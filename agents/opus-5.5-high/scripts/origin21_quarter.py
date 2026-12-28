# ruff: noqa: E501, E741
r"""D = 8, quarter turns built on lattices with a rational right plane: search of the left shift that removes every tachyon  (task origin-21).

L (odd unimodular, (18, 2)) from a Niemeier lattice N:  four coordinates a of a D_4 in N carry the classes of SO(8) (whole numbers kept), two coordinates b become the right plane:
    L = {(y | z)} : y the other 18 coordinates, z = b mod D_2.   Right quarter turn z -> (-z2, z1) changes one sign, so the left must change one sign too: tau.
g = tau x (quarter turn) x e(v.w).   Twisted vacuum E = -1 + neg/16, momenta in (projection of L on the directions kept by tau) + v.
Conditions:  g, g^3: no E = -1/8, and no E = -3/8 with an odd vector;   h: every unit vector of L has v.lambda not integer;   g^2: no pair of states E = -1/4 exchanged by tau.
Run: python FILE [name ...]
"""
import itertools
import sys
from fractions import Fraction as Fr

import numpy as np
from origin20_energy import coset
from origin20_room import enum, pari

S2, S3 = np.sqrt(2), np.sqrt(3)


def comp(t):
    """(root basis, glue vectors, coordinates usable as a D-type axis)."""
    X, n = t[0], int(t[1:])
    if X == "A":
        r = np.eye(n + 1)[:-1] - np.eye(n + 1)[1:]
        g = [np.r_[np.full(i, 1 - i / (n + 1)), np.full(n + 1 - i, -i / (n + 1))] for i in range(n + 1)]
        return r, g, []
    if X == "D":
        r = np.eye(n)[:-1] - np.eye(n)[1:]
        r = np.r_[r, [np.eye(n)[-2] + np.eye(n)[-1]]]
        h = np.full(n, .5)
        k = h.copy()
        k[-1] = -.5
        return r, [0 * h, h, np.eye(n)[-1], k], list(range(n))
    if t == "E8":
        r = comp("D8")[0]
        r = np.r_[r[:-1], [np.full(8, .5)]]
        r = basis(np.r_[comp("D8")[0], [np.full(8, .5)]])
        return r, [np.zeros(8)], list(range(8))
    if t == "E7":
        d = np.c_[comp("D6")[0], np.zeros(6)]
        r = basis(np.r_[d, [np.r_[np.zeros(6), S2]], [np.r_[np.full(6, .5), 1 / S2]]])
        return r, [np.zeros(7), np.r_[1, np.zeros(5), 1 / S2]], list(range(6))
    if t == "E6":
        d = np.c_[comp("D5")[0], np.zeros(5)]
        r = basis(np.r_[d, [np.r_[np.full(5, .5), S3 / 2]]])
        u = np.r_[1, np.zeros(4), 1 / S3]
        return r, [np.zeros(6), u, -u], list(range(5))
    raise ValueError(t)


def basis(gen):
    """Basis (LLL reduced) of the lattice spanned by the rows."""
    q, r = [], np.asarray(gen, float)
    # rows as combinations of an independent subset
    B = []
    for x in r:
        if not len(B) or np.linalg.norm(x - np.linalg.lstsq(np.array(B).T, x, rcond=None)[0] @ np.array(B)) > 1e-7:
            B.append(x)
    B = np.array(B)
    c = np.linalg.lstsq(B.T, r.T, rcond=None)[0].T
    den = 1
    for x in np.unique(np.round(c, 9)):
        f = Fr(x).limit_denominator(400)
        assert abs(float(f) - x) < 1e-6
        den = np.lcm(den, f.denominator)
    m = np.round(c * den).astype(int)
    q = pari.mathnf(pari.matrix(len(m), len(B), [int(x) for x in m.ravel()]).mattranspose())
    H = np.array([[int(x) for x in row] for row in q])
    out = H @ B / den
    G = out @ out.T
    T = np.array([[int(x) for x in row] for row in pari.qflllgram(pari.matrix(len(G), len(G), [float(x) for x in ((G + G.T) / 2).ravel()]))])
    return T @ out


GLUE = {
    "D16E8": ["10"], "E8E8E8": [], "D12D12": ["12", "21"], "D10E7E7": ["110", "301"], "A17E7": ["31"], "D8D8D8": ["122", "212", "221"], "A11D7E6": ["111"], "A15D9": ["21"],
    "A9A9D6": ["240", "501", "053"], "D6D6D6D6": ["0123", "0231", "0312", "1032", "1203", "1320", "2013", "2130", "2301", "3021", "3102", "3210"], "E6E6E6E6": ["1012", "1120", "1201"],
    "A7A7D5D5": ["1112", "1721"], "A5A5A5A5D4": ["20240", "22400", "24020", "33001", "30302", "30033"], "D4D4D4D4D4D4": ["111111", "222222", "002332", "020233", "032023", "033202", "023320"]}


def split(name):
    out, i = [], 0
    while i < len(name):
        j = i + 1
        while j < len(name) and name[j].isdigit():
            j += 1
        out.append(name[i:j])
        i = j
    return out


def niemeier(name):
    cs = [comp(t) for t in split(name)]
    dims = [c[0].shape[1] for c in cs]
    off = np.r_[0, np.cumsum(dims)]
    gen = []
    for c, o in zip(cs, off, strict=False):
        z = np.zeros((len(c[0]), off[-1]))
        z[:, o:o + c[0].shape[1]] = c[0]
        gen.append(z)
    gen = np.concatenate(gen)
    for w in GLUE[name]:
        gen = np.r_[gen, [np.concatenate([c[1][int(d)] for c, d in zip(cs, w, strict=True)])]]
    B = basis(gen)
    G = B @ B.T
    assert len(B) == 24 and abs(np.linalg.det(G) - 1) < 1e-4 and np.abs(G - np.round(G)).max() < 1e-6 and (np.round(np.diag(G)) % 2 == 0).all(), name
    return B, off, cs


class Quarter:
    def __init__(self, name, Y, X, perm=None, outer=None):
        """Y, X: components of the D_4 and of the right plane (the same one: J = Z^2).  tau: permutation of the components, then the outer reflection of those in `outer`;
        for X: outer = one sign on the left besides the one of the quarter turn."""
        B, off, cs = niemeier(name)
        self.name = f"{name} Y={split(name)[Y]} X={split(name)[X]}{'' if X != Y else ' same'}{'' if perm is None else f' perm {perm}'} outer {[X] if outer is None else outer}"
        a = [off[Y] + i for i in cs[Y][2][:4]]
        ax = [off[X] + i for i in cs[X][2] if off[X] + i not in a]
        b = ax[:2]
        self.keep = [i for i in range(off[-1]) if i not in a + b]
        ev = np.round(2 * B[:, a[0]]).astype(int) % 2                  # half-odd on D_4
        j = np.flatnonzero(ev)
        Z = B.copy()
        if len(j):
            for i in j[1:]:
                Z[i] -= B[j[0]]
            Z[j[0]] *= 2
            self.s = B[j[0]][self.keep + b]
        gen = Z[:, self.keep + b]
        d2 = np.zeros((2, gen.shape[1]))
        d2[:, -2:] = [[1, 1], [1, -1]]
        self.L = basis(np.r_[gen, d2])
        n = gen.shape[1]
        self.eta = np.r_[np.ones(n - 2), -1, -1]
        G = (self.L * self.eta) @ self.L.T
        assert len(self.L) == 20 and abs(abs(np.linalg.det(G)) - 1) < 1e-4 and np.abs(G - np.round(G)).max() < 1e-6, (self.name, len(self.L), np.linalg.det(G))
        self.par = np.round(np.diag(G)).astype(int) % 2
        N, tot = split(name), off[-1]
        outer = [X] if outer is None else outer
        big = np.zeros((tot, tot))                                     # x -> x big
        for i in range(len(N)):
            j, w = i if perm is None else perm[i], off[i + 1] - off[i]
            R = np.eye(w)
            if j in outer and i != X:
                if N[i][0] == "A":
                    R = -R[::-1]
                elif N[i][0] == "D":
                    R[-1, -1] = -1
                elif N[i] == "E6":
                    R[4, 4] = R[5, 5] = -1
            elif j in outer:
                R[ax[2] - off[X], ax[2] - off[X]] = -1
                if N[i] == "E6":
                    R[5, 5] *= -1
            elif i == X and N[i] == "E6":
                R[5, 5] = -1
            big[off[i]:off[i + 1], off[j]:off[j + 1]] = R
        T = np.eye(n)
        T[:-2, :-2] = big[np.ix_(self.keep, self.keep)]
        T[-2:, -2:] = [[0, 1], [-1, 0]]                                # rows: w -> w T
        self.T = T
        c = np.linalg.solve(self.L @ self.L.T, self.L @ (self.L @ T).T).T
        assert np.abs(self.L @ T - c @ self.L).max() < 1e-6 and np.abs(c - np.round(c)).max() < 1e-6, "tau does not keep L"
        m = n - 2
        span = np.linalg.pinv(self.L[:, :m]) @ self.L[:, :m]           # the 18 left directions inside the coordinates
        F = (np.eye(m) + T[:m, :m]) / 2 @ span
        self.F, self.neg = F, 18 - round(np.trace(F))
        self.Pd = basis(self.L[:, :m] @ F)                             # projection of L
        G = self.Pd @ self.Pd.T
        self.I = np.linalg.solve(G, self.Pd)                           # its dual: vectors of L kept by g
        r = len(G)
        # parity on the projection
        cc = np.linalg.lstsq(self.Pd.T, (self.L[:, :m] @ F).T, rcond=None)[0].T.round().astype(int)
        M = np.c_[cc % 2, self.par].astype(int)
        row, piv = 0, []
        for col in range(r):
            p = next((i for i in range(row, 20) if M[i, col]), None)
            if p is None:
                continue
            M[[row, p]] = M[[p, row]]
            for i in range(20):
                if i != row and M[i, col]:
                    M[i] = (M[i] + M[row]) % 2
            piv.append(col)
            row += 1
        p = np.zeros(r, int)
        for i, col in enumerate(piv):
            p[col] = M[i, r]
        self.parity, self.free = p, bool(((cc @ p - self.par) % 2).any())
        # v0: v.b = -b^2/2 mod 1/4 on the projection
        t = -np.diag(G) / 2
        self.v0 = t @ self.I
        self.G = G
        gi = self.I @ self.I.T
        TT = np.array([[int(x) for x in rr] for rr in pari.qflllgram(pari.matrix(r, r, [float(x) for x in ((gi + gi.T) / 2).ravel()]))])
        self.I = TT @ self.I
        self.gi = self.I @ self.I.T
        w = enum(self.gi, 4.1)
        self.short = np.r_[w, -w] @ self.I / 4
        self.units = np.array([x for x in w @ self.I if abs(x @ x - 1) < 1e-6]).reshape(-1, m)
        self.k = len(self.units)
        self.det2 = 2 * 2**self.neg * np.linalg.det(G)                 # (degeneracy of the twisted ground state)^2

    def low(self, v):
        """Tachyons of g and g^3 (number, least E)."""
        x = np.linalg.solve(self.G, self.Pd @ v)
        u = coset(self.G, x, 2.26 - self.neg / 8)
        n = np.einsum("ij,jk,ik->i", u, self.G, u)
        E = -1 + self.neg / 16 + n / 2
        odd = np.ones(len(u), bool) if self.free else np.round((u - x) @ self.parity).astype(int) % 2 == 1
        best = None
        for fl in (False, True):
            t = 0
            for o in (0., .5, 1.) if self.neg else (0.,):
                e = E + o
                t += (np.abs(e + .125) < 1e-6).sum() + (np.abs(e + .375) < 1e-6)[odd ^ fl].sum() if not self.free else ((np.abs(e + .125) < 1e-6) | (np.abs(e + .375) < 1e-6)).sum()
            best = t if best is None else min(best, t)
        return int(best), E.min() if len(E) else 9.

    def level(self, v):
        x = (v @ v / 2 - 9 / 8 + self.neg / 16) * 4
        return abs(x - round(x)) < 1e-6

    def lam(self, v):
        x = self.units @ v
        return int((np.abs(x - np.round(x)) < 1e-6).sum())

    def functional(self, C, val):
        """x with C x = val mod 2, or None."""
        M, row, piv = np.c_[C % 2, val % 2].astype(int), 0, []
        r = C.shape[1]
        for col in range(r):
            p = next((i for i in range(row, len(M)) if M[i, col]), None)
            if p is None:
                continue
            M[[row, p]] = M[[p, row]]
            for i in range(len(M)):
                if i != row and M[i, col]:
                    M[i] = (M[i] + M[row]) % 2
            piv.append(col)
            row += 1
        if M[row:, r].any():
            return None
        x = np.zeros(r, int)
        for i, col in enumerate(piv):
            x[col] = M[i, r]
        return x

    def square(self, v):
        """Sector of g^2 (right half turn, left shift 2 v + beta, beta.w = (w.gw + w^2)/2 on the vectors of L without right momentum).
        (states with E = -1/4, those moved by tau, [numbers with v.u = f and f + 1/2 in each class of right momentum]):  a moved pair, or both signs in one class, leaves a tachyon."""
        m = len(self.F)
        if not hasattr(self, "P2"):
            self.P2 = basis(self.L[:, :m])
            self.G2 = self.P2 @ self.P2.T
            z = self.L[:, m:]
            K = pari.matkerint(pari.matrix(2, 20, [int(x) for x in np.round(2 * z).astype(int).T.ravel()]))
            c = np.array([[int(x) for x in r] for r in K])
            M0, pm = (c @ self.L)[:, :m], c @ self.par
            c2 = np.linalg.lstsq(self.P2.T, self.L[:, :m].T, rcond=None)[0].T.round().astype(int)
            t = (np.round(np.einsum("ij,ij->i", M0, M0 @ self.T[:m, :m])).astype(int) + pm) % 2 / 2
            self.beta = np.linalg.solve(M0 @ M0.T, t) @ M0
            f = [self.functional(c2, x) for x in (self.par, np.round(2 * z[:, 0]).astype(int), np.round(z.sum(1)).astype(int), self.par + np.round(z.sum(1)).astype(int))]
            self.lab = np.array([x for x in f if x is not None]).reshape(-1, len(self.G2))
        u0 = np.linalg.solve(self.G2, self.P2 @ (2 * v + self.beta))
        u = coset(self.G2, u0, 1.51)
        n = np.einsum("ij,jk,ik->i", u, self.G2, u)
        assert (np.abs((n - .5) - np.round(n - .5)) < 1e-6).all(), "levels of g^2"
        u = u[np.abs(n - 1.5) < 1e-6]
        y = u @ self.P2
        moved = np.abs(y @ self.T[:m, :m] - y).max(1) > 1e-6 if len(y) else np.zeros(0, bool)
        d = np.round(u - u0).astype(int) @ self.lab.T % 2
        f = np.round(y @ v, 4) % 1
        sp = []
        for q in np.unique(d[~moved], axis=0):
            x = f[~moved & (d == q).all(1)]
            e = np.abs((x - x[0] + .25) % 1 - .25) < 1e-3
            assert (e | (np.abs((x - x[0]) % 1 - .5) < 1e-3)).all(), "g^2 on the tachyons"
            sp.append((int(e.sum()), int((~e).sum())))
        return len(u), int(moved.sum()), sp

    def search(self, starts=6, seed=0, steps=60):
        """Least number of tachyons of g, g^3 and h found; list of the shifts with none."""
        rng = np.random.default_rng(seed)
        good, top, seen = [], 999, {}

        def score(v):
            key = tuple(np.round((np.linalg.solve(self.G, self.Pd @ v)) % 1, 4) % 1)
            if key not in seen:
                seen[key] = self.low(v)[0] + 2 * self.lam(v) + (0 if self.level(v) else 1000)
            return seen[key]
        for _ in range(starts):
            v = self.v0 + rng.integers(-3, 4, len(self.I)) @ self.I / 4
            s = score(v)
            for _ in range(steps):
                pick = self.short[rng.permutation(len(self.short))[:60]]
                c = [score(v + p) for p in pick]
                i = int(np.argmin(c))
                if c[i] >= s and rng.random() < .8:
                    break
                v, s = v + pick[i], c[i]
                if s < top:
                    top = s
                if s == 0:
                    good.append(v)
                    break
        return top, good


NAMES = ["D16E8", "E8E8E8", "D12D12", "D10E7E7", "A17E7", "D8D8D8", "A11D7E6", "A15D9", "A9A9D6", "D6D6D6D6", "E6E6E6E6", "A7A7D5D5", "A5A5A5A5D4", "D4D4D4D4D4D4"]


def cases(name, kmax=9):
    """Every (Y, X, perm of order <= 2, outer) that keeps L, up to equal components."""
    N, seen = split(name), set()
    for Y, X in itertools.product(range(len(N)), repeat=2):
        if N[Y][0] == "A" or N[X][0] == "A" or (X == Y and (N[X][0] != "D" or int(N[X][1:]) < 6)) or (N[Y], N[X], X == Y) in seen:
            continue
        seen.add((N[Y], N[X], X == Y))
        k = int(N[Y][1:]) - 4 if N[Y][0] == "D" else {"E6": 1, "E7": 2, "E8": 4}[N[Y]]
        if k - 2 * (X == Y) > kmax:
            continue
        free = [i for i in range(len(N)) if i not in (X, Y)]
        perms = {tuple(range(len(N)))}
        for i, j in itertools.combinations(free, 2):
            if N[i] == N[j]:
                p = list(range(len(N)))
                p[i], p[j] = j, i
                perms.add(tuple(p))
        if len(free) == 4 and len({N[i] for i in free}) == 1:
            i, j, k_, l = free
            for a, b in (((i, j), (k_, l)), ((i, k_), (j, l)), ((i, l), (j, k_))):
                p = list(range(len(N)))
                p[a[0]], p[a[1]], p[b[0]], p[b[1]] = a[1], a[0], b[1], b[0]
                perms.add(tuple(p))
        can = [i for i in free if N[i][0] in "AD" or N[i] == "E6"] + ([X] if X != Y else [])
        got = set()
        for p in sorted(perms):
            for r in range(len(can) + 1):
                for o in itertools.combinations(can, r):
                    if any((p[i] in o) != (i in o) for i in range(len(N))):
                        continue
                    try:
                        Q = Quarter(name, Y, X, p, list(o))
                    except AssertionError as e:
                        if "tau" in str(e):
                            continue
                        raise
                    key = tuple(sorted((N[i], N[p[i]], p[i] != i, i in o, i == X) for i in range(len(N))))
                    if key not in got:
                        got.add(key)
                        yield Q


if __name__ == "__main__":
    starts = int(sys.argv[1])
    for nm in sys.argv[2:] or NAMES:
        for Q in cases(nm):
            d = np.sqrt(max(Q.det2, 0))
            if abs(d - round(d)) > 1e-3:
                print(Q.name, "| k", Q.k, "neg", Q.neg, "| degeneracy not whole: no such string", flush=True)
                continue
            t, good = Q.search(starts=starts)
            res = {}
            for v in good:
                n, moved, sp = Q.square(v)
                key = tuple(np.round([np.sum(np.abs(np.abs((Q.units @ v + .5) % 1 - .5) - x) < 1e-6) for x in (.25, .5)]).astype(int).tolist()), n, moved, bool(moved or any(min(x) for x in sp))
                res[key] = res.get(key, 0) + 1
            print(Q.name, "| k", Q.k, "neg", Q.neg, "| least number of tachyons in g, g^3, h:", t, "| shifts with none:", len(good), "| also none in g^2:", sum(z for q, z in res.items() if not q[3]),
                  "\n      {(unit vectors with phase 1/4 and 1/2), states -1/4 in g^2, moved, tachyon: times}", res, flush=True)
