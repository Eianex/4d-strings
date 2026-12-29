# ruff: noqa: E501, E741
"""M34 (string B of sixth-lattices: supersymmetric 1/6 turn on N(A5^4 D4) minus A2) with the independent engine of m30-couplings (task m34-base).

Right side as the shift rho / 6, fields as pure exponentials (P, q, H), momentum rule, signs and quartic coefficients: m30_engine,
m30_values, m30_quartic.  From sixth-lattices only the definition is read: coordinates and glue of the lattice, V, Y and the parity vector.
Run: python m34_engine.py      (census, signs, comparison with the stored engine field by field and term by term)
"""

import itertools
import json
import pickle
from collections import defaultdict
from pathlib import Path

import m30_engine as eng
import m30_quartic
import numpy as np
import sixth_lattices_engine as SL
from m30_values import DATA, Values, integer_basis

LABEL = (34, 3, 419, 254, 12)
NL = 30                                                                # left coordinates: four A5 in six, K in six
m30_quartic.NP = NL
TMP = Path("/tmp/m34-base")


def entry(label=LABEL):
    d = json.loads((DATA / "sixth_lattices.json").read_text())
    return next(r for r in d["finalists"] if tuple(r["V"]) == tuple(label))


class M34(Values):
    def __init__(self, r=None):
        self.r = r = r or entry()
        self.L = SL.E.Left("A5^4")
        self.off = self.L.off
        self.V = np.concatenate([SL.E.comp(t)[4][i][1] for t, i in zip(self.L.types, r["V"], strict=True)])
        self.vr = eng.RHO / 6
        lev = self.V @ self.V - self.vr @ self.vr - eng.PHI @ eng.PHI
        assert abs(3 * lev - round(3 * lev)) < 1e-6, "level matching"
        self.lev, self.near = lev, {}
        self.roots = self.left(0, 0, 2.0, exact=True)
        f = self.roots @ self.V
        self.gauge = self.roots[np.abs(f - f.round()) < 1e-6]
        self.fields()
        self.algebra()
        y, k = [], 0
        for t in self.L.types:
            s = SL.E.comp(t)[1]
            y.append(np.array(r["y"][k:k + len(s)]) @ s)
            k += len(s)
        self.label_sm(np.concatenate(y))

    def left(self, k, j, cap, exact=False):
        """P in the words with right class j, shifted by k V.  The component vectors are kept, the words are glued one component at a time."""
        out = []
        for word, jj in self.L.star:
            if jj != j:
                continue
            x, n = np.zeros((1, 0)), np.zeros(1)
            for i, (t, g) in enumerate(zip(self.L.types, word, strict=True)):
                a = (i, g, k, cap)
                if a not in self.near:
                    rep = SL.E.lattice(t, g)
                    rep = rep[(rep * rep).sum(1).argmin()]
                    self.near[a] = eng.short(SL.E.comp(t)[1], rep + k * self.V[self.off[i]:self.off[i + 1]], cap)
                y = np.array(self.near[a]).reshape(-1, self.off[i + 1] - self.off[i])
                m = (y * y).sum(1)
                a, b = np.nonzero(n[:, None] + m[None] < cap + eng.TOL)
                x, n = np.hstack([x[a], y[b]]), n[a] + m[b]
            out.append(x[np.abs(n - cap) < eng.TOL] if exact else x)
        return np.vstack(out)

    def cubics(self):
        full = np.round(np.hstack([self.P, self.q, self.H]) * 72).astype(int)
        at = {tuple(x): i for i, x in enumerate(full.tolist())}
        assert len(at) == len(full), "two fields with the same momenta"
        target = np.r_[np.zeros(full.shape[1] - 3, int), 72, 72, 72]
        real, out = np.hstack([self.P, self.q, self.H]) * 72, set()
        for i, j in itertools.combinations_with_replacement(range(len(full)), 2):
            m = at.get(tuple(np.round(target - real[i] - real[j]).astype(int).tolist()), -1)
            if m >= 0:
                out.add(tuple(sorted((i, j, m))))
        return sorted(out)

    def algebra(self):
        """Cocycle, triples and their signs: Values.__init__ with 30 left numbers."""
        n = len(self.P)
        lam = np.hstack([self.P, self.q, self.H, np.ones((n, 1))])
        rt = np.hstack([self.gauge, np.zeros((len(self.gauge), 10))])
        met = np.diag(np.r_[np.ones(NL), -np.ones(9), 1.0])
        c, b = integer_basis(np.vstack([lam, rt]))
        g = b @ met @ b.T
        assert np.abs(g - g.round()).max() < 1e-5, "fields are not mutually local"
        g = g.round().astype(np.int64)
        assert (np.diag(g) % 2 == 0).all()
        self.form = np.tril(g, -1) + np.diag(np.diag(g) // 2)
        self.cf, self.cr = c[:n], c[n:]
        self.triples = self.cubics()
        self.sign = {t: self.triple_sign(*t) for t in self.triples}
        self.of = defaultdict(list)
        for t in self.triples:
            assert len(set(t)) == 3
            for a in range(3):
                self.of[t[a]].append((t[(a + 1) % 3], t[(a + 2) % 3], self.sign[t]))

    def label_sm(self, y):
        """Colour and weak factor = the pair under which the census has three net Q, u, d and e."""
        self.Y = np.array(y)
        assert np.abs(self.gauge @ self.Y).max() < 1e-6
        self.factors = eng.simple_factors(self.gauge)
        self.y6 = 6 * self.P @ self.Y                                   # here not whole: charges 1.2 / 6 of hidden states
        self.yy = np.where(np.abs(self.y6 - self.y6.round()) < 1e-3, self.y6.round(), 99).astype(int)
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
        self.col = (np.abs(self.P @ c.T) > 0.5).any(1)
        self.t3 = (self.P @ w[0]).round().astype(int)
        self.three = {(1, 0), (-1, 1), (0, -1)}
        self.kind = [self.name(i) for i in range(len(self.P))]


def stored(s):
    """(stored Model, parity, perm): perm[stored index] = own index, comparing left momentum and H momentum; the isometry of the right E6 is fitted."""
    from sixth_lattices_tests import model
    from sixth_susy_engine import ST
    from sixth_susy_parity import parities

    r = s.r
    M = model("a5", r | {"y": np.array(r["y"]), "V": tuple(r["V"])})
    _, X, Z = parities(M)
    odd = (X @ np.array(r["z"]) % 2).astype(bool)
    R0 = ST.Lx.R[np.abs(6 * ST.Lx.R @ ST.x - 1) < 1e-6]
    g, want = np.round(R0 @ R0.T).astype(int), np.round(eng.S6 @ eng.S6.T).astype(int)
    key = lambda p, q, h: tuple(np.round(np.r_[p, q, h] * 72).astype(int).tolist())   # noqa: E731
    good = []
    for p in itertools.permutations(range(6)):
        if (g[np.ix_(p, p)] == want).all():
            R = np.linalg.solve(eng.S6, R0[list(p)])
            new = {key(s.P[i], s.q[i] @ R, s.H[i]): i for i in range(len(s.P))}
            good.append([new.get(key(M.P[i], M.k[i], M.h[i]), -1) for i in range(len(M.P))])
    good.sort(key=lambda x: -sum(v >= 0 for v in x))
    return M, odd, np.array(good[0]), (X, Z)


def load():
    """(string, odd) with the parity of the report, in own numbering."""
    p = TMP / "s.pkl"
    if not p.exists():
        TMP.mkdir(exist_ok=True)
        s = M34()
        M, old, perm, _ = stored(s)
        assert (perm >= 0).all() and len(set(perm.tolist())) == len(s.P)
        odd = np.zeros(len(perm), bool)
        odd[perm] = old
        p.write_bytes(pickle.dumps((s, odd)))
    return pickle.loads(p.read_bytes())


if __name__ == "__main__":
    s = M34()
    print("fields", len(s.P), "k_Y", 2 * s.Y @ s.Y, "level", s.lev, "gauge", [(np.linalg.matrix_rank(f, tol=1e-6), len(f)) for f in s.factors])
    print("signs (violation, identities)", s.gauge_check(), "cubic terms", len(s.triples))
    for k, v in s.census().items():
        print("  ", k, v)
    print("   charges 6Y that are not whole", sorted({round(float(x), 3) for x in s.y6[s.yy == 99]}))
    M, odd, perm, _ = stored(s)
    print("stored fields", len(M.P), "matched", (perm >= 0).sum(), "distinct", len(set(perm.tolist())))
    from sixth_susy_engine import cubics

    c = {tuple(sorted(int(perm[i]) for i in t)) for t in cubics(M.ch)}
    print("cubic terms of the stored engine", len(c), "equal to own", c == set(s.triples))
    y = s.P @ s.Y
    print("anomalies of Y", y.sum(), (y**3).sum(), [round(float((y * ((s.P @ f.T)**2).sum(1)).sum()), 9) for f in s.factors])
