# ruff: noqa: E501, E741, E402, I001
"""M33 (string A) and M34 (string B) of sixth-lattices with the independent engine of m30-couplings (task m33-base).

M33 = right turn (1/6, 1/6, 1/3) on N(D4^6) minus A2, V = (18, 15, 22, 45, 56, 3), k_Y = 5/3.  M34 = the same on N(A5^4 D4) minus A2, V = (34, 3, 419, 254, 12).
From sixth-lattices only the definition is read: coordinates of the left lattice, glue words, V, Y and the parity vector.  Spectrum, signs and cubic terms are those of m30_engine / m30_values.
Run: python m33_engine.py [M33|M34]      (census, signs, gauge identities, comparison field by field and term by term with the stored engine)
"""
import itertools
import json
import pickle
import sys
from collections import Counter
from pathlib import Path

import sixth_lattices_engine as Q                                      # first: it adds the lattices D4, K, A5 to nosusy_e6_engine
import m30_engine as eng
import numpy as np
from m30_values import DATA, Values
from m32_engine import M32

SHIFT = {"M33": (18, 15, 22, 45, 56, 3), "M34": (34, 3, 419, 254, 12)}
NAME = {"M33": "D4^5", "M34": "A5^4"}
TAG = {"M33": "d4", "M34": "a5"}
CACHE = Path("/tmp/m33-base")
SM = {"Q": (("3", 2, 1), ("3b", 2, -1)), "u": (("3b", 1, -4), ("3", 1, 4)), "d": (("3b", 1, 2), ("3", 1, -2)), "e": (("1", 1, 6), ("1", 1, -6))}


def entry(name="M33"):
    d = json.loads((DATA / "sixth_lattices.json").read_text())
    return next(o for o in d["finalists"] if tuple(o["V"]) == SHIFT[name])


class New(Values):
    """Same string rules on another left lattice; colour and weak factor = the pair with three net Q, u, d, e."""
    set_sm = M32.set_sm

    def __init__(self, name="M33"):
        self.string = name
        self.r = entry(name)
        super().__init__(y=self.hyper())

    def _definition(self):
        self.L = Q.E.Left(NAME[self.string])
        self.off = self.L.off
        self.V = np.concatenate([Q.E.comp(t)[4][i][1] for t, i in zip(self.L.types, SHIFT[self.string], strict=True)])

    def hyper(self):
        L = Q.E.Left(NAME[self.string])
        Y, k = np.zeros(L.off[-1]), 0
        for i, t in enumerate(L.types):
            s = Q.E.comp(t)[1]
            y = np.round(np.array(self.r["y"][k:k + len(s)]) * 60) / 60
            assert np.abs(y - self.r["y"][k:k + len(s)]).max() < 1e-6
            Y[L.off[i]:L.off[i + 1]] = y @ s
            k += len(s)
        return Y

    def label_sm(self, y):
        self.Y = np.array(y)
        assert np.abs(self.gauge @ self.Y).max() < 1e-6
        self.factors = eng.simple_factors(self.gauge)
        self.yy = 30 * self.P @ self.Y
        assert np.abs(self.yy - self.yy.round()).max() < 1e-5
        self.yy = self.yy / 5
        good = []
        for c in [f for f in self.factors if len(f) == 6]:
            for w in [f for f in self.factors if len(f) == 2]:
                for sg in (1, -1):
                    self.set_sm(c * sg, w)
                    n = self.census()
                    if all(abs(n.get(a, 0) - n.get(b, 0) - 3) < 1e-6 for a, b in SM.values()):
                        good.append((c * sg, w))
        assert len(good) == 1, len(good)
        self.set_sm(*good[0])
        self.hidden = [f for f in self.factors if np.abs(f @ self.colour.T).max() < 1e-6 and np.abs(f @ self.weak.T).max() < 1e-6]

    def name(self, i):
        c = "1" if not self.col[i] else ("3" if tuple(self.cw[i]) in self.three else "3b")
        y = round(float(self.yy[i]), 3)
        return c, 2 if self.t3[i] else 1, int(y) if y == int(y) else y


def _init(self, label=None, v=None):
    """String.__init__ on the lattice of self.string (level rule unchanged)."""
    self._definition()
    self.vr = eng.RHO / 6
    lev = self.V @ self.V - self.vr @ self.vr - eng.PHI @ eng.PHI
    assert abs(3 * lev - round(3 * lev)) < eng.TOL, "level matching"
    self.lev = lev
    self.roots = self.left(0, 0, 2.0, exact=True)
    f = self.roots @ self.V
    self.gauge = self.roots[np.abs(f - f.round()) < eng.TOL]
    self.fields()


_old = eng.String.__init__
eng.String.__init__ = lambda self, label=eng.M30, v=None: _init(self) if hasattr(self, "string") else _old(self, label, v)


def coordinates(s):
    """Stored model, parity bits of its fields and perm[stored index] = own index (isometry of the right E6 fitted)."""
    from sixth_lattices_tests import model
    from sixth_susy_engine import ST
    from sixth_susy_parity import parities
    r = s.r
    M = model(TAG[s.string], r | {"y": np.array(r["y"]), "V": tuple(r["V"])})
    _, X, Z = parities(M)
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
    return M, X, Z, np.array(good[0])


def load(name="M33"):
    """(string, odd fields of the stored parity, perm)."""
    f = CACHE / f"{name}.pkl"
    if f.exists():
        return pickle.loads(f.read_bytes())
    s = New(name)
    M, X, _, perm = coordinates(s)
    assert (perm >= 0).all() and len(set(perm.tolist())) == len(s.P)
    odd = np.zeros(len(perm), bool)
    odd[perm] = (X @ np.array(s.r["z"]) % 2).astype(bool)
    f.parent.mkdir(exist_ok=True)
    f.write_bytes(pickle.dumps((s, odd, perm)))
    return s, odd, perm


if __name__ == "__main__":
    from sixth_susy_engine import cubics
    from m33_engine import coordinates, load                           # so that the cache is not tied to __main__
    nm = sys.argv[1] if len(sys.argv) > 1 else "M33"
    s, odd, perm = load(nm)
    print(nm, "fields", len(s.P), "k_Y", 2 * s.Y @ s.Y, "gauge roots", len(s.gauge), sorted((int(np.linalg.matrix_rank(f, tol=1e-6)), len(f)) for f in s.factors))
    print("signs (violation, identities)", s.gauge_check(), "cubic terms", len(s.triples))
    M = coordinates(s)[0]
    c = {tuple(sorted(int(perm[i]) for i in t)) for t in cubics(M.ch)}
    print("stored fields", len(M.P), "matched", int((perm >= 0).sum()), "cubic terms stored", len(c), "same list", c == set(s.triples))
    n = Counter((k, bool(o)) for k, o in zip(s.kind, odd, strict=True))
    for k in sorted({k for k, _ in n}, key=str):
        d = {"1": 1, "3": 3, "3b": 3}[k[0]] * k[1]
        print("  ", k, "odd", n[k, True] / d, "even", n[k, False] / d)
    for w in "ude":
        r, c, h, t = s.yukawa(w)
        print(w, t.shape, [(r[a], c[b], h[x], int(t[a, b, x])) for a, b, x in zip(*np.nonzero(t), strict=True)])
