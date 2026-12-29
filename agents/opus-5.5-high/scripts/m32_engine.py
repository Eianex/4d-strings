# ruff: noqa: E501, E741
"""M32 (daughter "7/3" of M30) with the independent engine of m30-couplings (task m32-vacuum).

M32 = M30 divided by one more left shift d = l / 3, torsion k: the lattice L is replaced by the lattice of the vectors P + b d with
P.d whole, and V by V + k u with u in L, u.d = 1/3.  Everything else (right side as the shift rho / 6, exponentials, momentum
rule, signs) is m30_engine / m30_values.  From sixth-shifts only the definition (l, k), Y and the parity vectors are read.
Run: python m32_engine.py      (census, signs, comparison with the stored string field by field)
"""

import json

import m30_engine as eng
import numpy as np
from m30_values import DATA, Values
from nosusy_e6_engine import comp, lattice

KY = 7 / 3


def entry():
    d = json.loads((DATA / "sixth_shifts.json").read_text())
    return next(r for r in d["short"] if r["parent"] == "M30" and abs(r["kY"] - KY) < 1e-3)


def stored_parities():
    d = json.loads((DATA / "sixth_shifts.json").read_text())
    out = []
    for r in d["two hidden groups kept whole"]["every pair massive"]:
        if r["z"] not in [z for z, *_ in out]:
            out.append((r["z"], r["uude"], r["QQQL"]))
    return out


class M32(Values):
    def __init__(self, r=None):
        self.r = r = entry() if r is None else r
        self.L = eng.Left("E6E6E6A2A2")
        self.off = self.L.off
        V = np.concatenate([comp(t)[4][i][1] for t, i in zip(self.L.types, eng.M30, strict=True)])
        self.d = self.exact(np.array(r["l"])) / 3
        self.d, u = self.even(self.d)
        super().__init__(v=V + r["k"] * u, y=self.exact(np.array(r["Y"]) * 18) / 18)

    def label_sm(self, y):
        """Colour and weak factor = the pair under which the census has three net Q, u, d and e."""
        self.Y = np.array(y)
        assert np.abs(self.gauge @ self.Y).max() < 1e-6
        self.factors = eng.simple_factors(self.gauge)
        self.yy = 6 * self.P @ self.Y
        assert np.abs(self.yy - self.yy.round()).max() < 1e-6
        self.yy = self.yy.round().astype(int)
        good = []
        for c in [f for f in self.factors if len(f) == 6]:
            for w in [f for f in self.factors if len(f) == 2]:
                for sg in (1, -1):
                    self.set_sm(c * sg, w)
                    n = self.census()
                    net = [n.get(a, 0) - n.get(b, 0) for a, b in ((("3", 2, 1), ("3b", 2, -1)), (("3b", 1, -4), ("3", 1, 4)), (("3b", 1, 2), ("3", 1, -2)), (("1", 1, 6), ("1", 1, -6)))]
                    if net == [3, 3, 3, 3]:
                        good.append((c * sg, w))
        assert len(good) == 1, len(good)
        self.set_sm(*good[0])
        self.hidden = [f for f in self.factors if np.abs(f @ self.colour.T).max() < 1e-6 and np.abs(f @ self.weak.T).max() < 1e-6]

    def set_sm(self, c, w):
        self.colour, self.weak = c, w
        a = c[0]
        b = next(r for r in c if abs(r @ a + 1) < 1e-6)
        self.cw = np.stack([self.P @ a, self.P @ b], 1).round().astype(int)
        self.col = np.array([(np.abs(c @ p) > 0.5).any() for p in self.P])
        self.t3 = (self.P @ w[0]).round().astype(int)
        self.three = {(1, 0), (-1, 1), (0, -1)}
        self.kind = [self.name(i) for i in range(len(self.P))]

    @staticmethod
    def exact(x):
        y = np.round(x * 3) / 3                                         # stored with six decimals
        assert np.abs(x - y).max() < 1e-4, x
        return y

    def gens(self):
        out = []
        for c, t in enumerate(self.L.types):
            out += [np.pad(s, (self.off[c], self.off[-1] - self.off[c + 1])) for s in comp(t)[1]]
        for w in self.L.words:
            if any(w):
                p = [lattice(t, g) for t, g in zip(self.L.types, w, strict=True)]
                out.append(np.concatenate([x[(x * x).sum(1).argmin()] for x in p]))
        return np.array(out)

    def even(self, d):
        G = self.gens()
        G = np.vstack([G, -G])
        ok = lambda x: abs(x @ x / 2 - round(x @ x / 2)) < 1e-6          # noqa: E731
        if not ok(d):
            i = [d + g for g in G if ok(d + g)]
            i = i or [d + g + h for g in G for h in G if ok(d + g + h)]
            d = i[0]
        u = next(g for g in G if round(3 * (g @ d)) % 3 == 1)
        return d, u

    def left(self, k, j, cap, exact=False):
        """P in L* (class j) + k V + b d with (P - k V).d whole."""
        out = []
        for b in range(3):
            s = k * self.V + b * self.d
            for word, jj in self.L.star:
                if jj != j:
                    continue
                x, n = np.zeros((1, 0)), np.zeros(1)
                for i, (t, g) in enumerate(zip(self.L.types, word, strict=True)):
                    y = near(t, g, tuple(np.round(216 * s[self.off[i]:self.off[i + 1]]).astype(int).tolist()), cap)
                    m = (y * y).sum(1)
                    a, c = np.nonzero(n[:, None] + m[None] < cap + eng.TOL)
                    x, n = np.hstack([x[a], y[c]]), n[a] + m[c]
                x = x[np.abs(n - cap) < eng.TOL] if exact else x
                f = (x - k * self.V) @ self.d
                out.append(x[np.abs(f - f.round()) < 1e-6])
        return np.vstack(out)


CACHE = {}


def near(t, g, s, cap):
    if (t, g, s, cap) not in CACHE:
        rep = lattice(t, g)
        rep = rep[(rep * rep).sum(1).argmin()]
        CACHE[t, g, s, cap] = eng.short(comp(t)[1], rep + np.array(s) / 216, cap)
    return CACHE[t, g, s, cap]


def build(r=None):
    """Values.__init__ calls String.__init__(label); pass the shift through."""
    return M32(r)


def coordinates(s, r):
    """The stored parity vectors live in the basis of sixth_susy_parity.coordinates; returns (stored model, X mod 2, perm)."""
    from sixth_shifts_tests import model
    from sixth_susy_parity import coordinates as co

    M = model("S1", r, r)
    _, f = co(M.P, np.vstack([M.c, M.w]))
    return M, f(M.P) % 2


def match(s, M):
    """perm[stored index] = own index, comparing left momentum and H momentum; the isometry of the right E6 is fitted."""
    import itertools

    from sixth_susy_engine import ST

    r = ST.Lx.R[np.abs(6 * ST.Lx.R @ ST.x - 1) < 1e-6]
    g, want = np.round(r @ r.T).astype(int), np.round(eng.S6 @ eng.S6.T).astype(int)
    key = lambda p, q, h: tuple(np.round(np.r_[p, q, h] * 72).astype(int).tolist())   # noqa: E731
    good = []
    for p in itertools.permutations(range(6)):
        if (g[np.ix_(p, p)] == want).all():
            R = np.linalg.solve(eng.S6, r[list(p)])
            new = {key(s.P[i], s.q[i] @ R, s.H[i]): i for i in range(len(s.P))}
            good.append([new.get(key(M.P[i], M.k[i], M.h[i]), -1) for i in range(len(M.P))])
    good.sort(key=lambda x: -sum(v >= 0 for v in x))
    return np.array(good[0]), len(good)


if __name__ == "__main__":
    s = build()
    print("fields", len(s.P), "k_Y", 2 * s.Y @ s.Y, "gauge roots", len(s.gauge), [(np.linalg.matrix_rank(f, tol=1e-6), len(f)) for f in eng.simple_factors(s.gauge)])
    print("signs (violation, identities)", s.gauge_check(), "cubic terms", len(s.triples))
    for k, v in s.census().items():
        print(k, v)
    M, X = coordinates(s, s.r)
    perm, n = match(s, M)
    print("stored fields", len(M.P), "matched", (perm >= 0).sum(), "distinct", len(set(perm.tolist())))
