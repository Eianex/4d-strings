"""A second order-2 shift on a model with one order-2 shift (task sixa-exchange).

Start: a row of the order-2 list of data/e6_sixa.json (default 193, the model with six families).
All d2 in I/2 modulo I with d2^2 even and d1.d2 integer after a change of representative, and all
discrete torsions (h + y, y in I*, y.d2 = 1/2; and d2 + v with v in I, v.d1 = 1/2), on the lattice
{n : n.d1, n.d2 integer} + Z d1 + Z d2, for the four right twists of e6_sixa_twists.py. Same filters
and index as there; each model with a reading passes the Green-Schwarz relation. `engine`: exact
engine on stored hits, KIND as in verify_sixa_frames.py.
Needs the files named in e6_sixa_shifts.py.
Run: python FILE scan LOG [ROW]   |   python FILE engine LOG KIND LINE [LINE ...]
"""

import itertools
import json
import sys
import time
from collections import Counter
from pathlib import Path

import e6_sixa_delta as sd
import e6_sixa_twists as tw
import e6_z6i_index as zi
import e6_z6i_scan as s
import numpy as np

DATA = Path(__file__).parents[1] / "data/e6_sixa.json"
G, EPS = s.G24, 1e-6


class Two(zi.Model):
    """zi.Model with two order-2 shifts; k = k1 + 2 k2 runs over the four sectors."""

    def __init__(self, case, h, d1, d2):
        super().__init__(case, h)
        self.ds, self.m = [np.reshape(d1, (4, 6)), np.reshape(d2, (4, 6))], 4

    def sector(self, a, k):
        base, k1, k2 = self.h, k % 2, k // 2
        t = k1 * self.ds[0] + k2 * self.ds[1]
        q, hh, fx = self.coset(a, a * base + t)
        x = np.zeros((len(q), 4, 6))
        x[:, 0] = x[:, 1] = q[:, :6] / 2
        x[:, 2], x[:, 3] = q[:, 6:12], q[:, 12:]
        x = x - a * base - t
        ok = np.ones(len(q), bool)
        for d in self.ds:
            v = np.einsum("nbi,ij,bj->n", x, zi.C, d)
            ok &= np.abs(v - np.round(v)) < EPS
        return q[ok], hh[ok], fx[ok]

    def coset(self, a, shift):
        """Massless points of the coset with this total shift, and their products with h. For a = 0
        the parent class projects with the shift itself, which both projections imply."""
        keep = self.h
        if a:
            self.h = shift / a                                 # zi.Model uses a h + k d with d = 0
        else:
            self.h, self.d = np.zeros((4, 6)), shift
        q, _, fx = super().sector(a, 0 if a else 1)
        self.h, self.d = keep, np.zeros((4, 6))
        hh = zi.dot(q[:, :6], keep[0]) + zi.dot(q[:, 6:12], keep[2]) + zi.dot(q[:, 12:], keep[3])
        return q, hh, fx


class Lattice2:
    """The attributes of e6_z6i_scan.Lattice that the filters use, for two shifts."""

    def __init__(self, sp, d1, d2):
        b = sp.b
        for d in (d1, d2):
            v = np.round(2 * b @ G @ d).astype(int) % 2
            if v.any():
                k = int(np.flatnonzero(v)[0])
                b = np.array([x - b[k] * o if i != k else 2 * x
                              for i, (x, o) in enumerate(zip(b, v, strict=True))])
        self.b = zi.hnf_basis(np.vstack([b, d1, d2]), 36)
        self.g = self.b @ G @ self.b.T
        self.dual = np.linalg.inv(self.g) @ self.b
        self.d1 = round(float(np.sqrt(768 / round(np.linalg.det(self.g)))), 6)
        self.model = Two(sp.case, np.zeros(24), d1, d2)
        q, _, fx = zip(*[self.model.sector(0, k) for k in range(4)], strict=True)
        self.qx, self.fixed = np.vstack(q), np.concatenate(fx)
        self.x = s.euclid(self.qx)

    f_vectors = s.Lattice.f_vectors

    def make(self, h):
        return Two(self.model.case, h, *self.model.ds)


def start(row):
    data = json.loads(DATA.read_text())["extra shift of order 2"]
    x = next(r for r in data["equal numbers of Q, u, d, L, e and nothing else"] if r["row"] == row)
    return s.space(x["case"]), np.array(x["216 h"]) / 216, np.array(x["216 delta"]) / 216


def scan(log, row=193):
    sp, h, d1 = start(int(row))
    g, ginv, t0 = np.round(sp.g).astype(int), np.linalg.inv(sp.g), time.time()
    e1 = np.round(2 * d1 @ sp.co).astype(int)
    stat, found = Counter(), Counter()
    one = np.eye(14, dtype=int)
    small = [np.zeros(14, int), *one, *(a + b for a, b in itertools.combinations(one, 2))]
    c6 = np.round(6 * h @ sp.co).astype(int)
    sym = [x for x in sd.stabiliser(sp, c6, g) if not ((e1 @ x - e1) % 2).any()]
    todo = sd.orbits(2, sym)
    print("symmetries", len(sym), "orbits of d2", len(todo), flush=True)
    for i, c in enumerate(todo):
        c = c.astype(int)
        if not c.any() or not ((c + e1) % 2).any():
            continue
        reps = {}
        for v in small:                                        # torsion: e.g / 2 = c.g / 2 + v.g
            e = c + 2 * v
            if e @ g @ e % 8 == 0 and e @ g @ e1 % 4 == 0:
                reps.setdefault(int(v @ g @ e1) % 2, e)
        for e in reps.values():
            stat["lattices"] += 1
            d2 = e / 2 @ sp.b
            lat = Lattice2(sp, d1, d2)
            if abs(np.linalg.det(lat.g) - 768 / lat.d1**2) > 1e-3:
                stat["skipped"] += 1
                continue
            for y in torsion(e1, e, ginv):
                hh = h + y @ sp.b
                if not sd.integral(6 * hh @ G @ lat.dual.T) or not sd.matched(lat, hh):
                    stat["not consistent"] += 1
                    continue
                stat["models"] += 1
                res = tw.both(sp, lat, hh, *lat.f_vectors())
                if isinstance(res, str):
                    stat[res] += 1
                    continue
                stat["with net index"] += 1
                for con in res[1]:
                    found[con] += 1
                    three = []
                    for kind, x in zip(tw.SIX if len(con) == 3 else ("Z3",), con, strict=True):
                        sm, only = s.is_exact(dict(x))
                        if only and len(set(sm)) == 1:
                            stat[f"{kind}: exactly {abs(sm[0]):g} families"] += 1
                            three += [kind] * (abs(sm[0]) == 3)
                    if found[con] == 1 or three:               # every model with three families
                        with open(log, "a") as f:
                            f.write(json.dumps({
                                "start": int(row), "three families": three,
                                "216 h": np.round(216 * hh).astype(int).tolist(),
                                "216 d1": np.round(216 * d1).astype(int).tolist(),
                                "216 d2": np.round(216 * d2).astype(int).tolist(),
                                "group": res[0], "D1": lat.d1, "case": sp.case,
                                "net": tw.encode(con)}) + "\n")
        if i % 100 < 1:
            print(i, dict(stat), round(time.time() - t0), "s", flush=True)
    print({k: dict(v) for k, v in tw.STAT.items()})
    print(dict(stat), "distinct contents", len(found), round(time.time() - t0), "s", flush=True)


def torsion(e1, e2, ginv):
    """y in I* (coefficients) for each value of (y.d1, y.d2) mod 1."""
    out = {(0, 0): np.zeros(14)}
    for i in range(14):
        for k, y in list(out.items()):
            out.setdefault(((k[0] + e1[i]) % 2, (k[1] + e2[i]) % 2), y + ginv[i])
    return out.values()


def engine(log, kind, *lines):
    import e6_next_class as nc
    import sympy as sy
    import verify_sixa_frames as vf

    from strings4d import front_a3 as fa
    from strings4d.front_b25 import green_schwarz
    vf.register(kind)
    rows = [json.loads(x) for x in open(log)]
    for i in map(int, lines):
        x, t = rows[i], time.time()
        m = nc.model(x["case"], kind)
        one = nc.Quotient(m, np.array(x["216 d1"]) / 216)
        one.action = m.action
        q = nc.Quotient(one, np.array(x["216 d2"]) / 216)
        o = nc.orbifold(q, [sy.Rational(y, 216) for y in x["216 h"]], kind)
        spec = fa.spectrum(o)
        rd = nc.Reading(o, spec)
        lat = Lattice2(s.space(x["case"]), np.array(x["216 d1"]) / 216, np.array(x["216 d2"]) / 216)
        _, rs = nc.readings(rd, lat.f_vectors()[0], np.array(x["216 h"]) / 216, G)
        want = tuple(sorted((tuple(k), float(v)) for k, v in x["net"][kind]))
        got = {s.canon({a: float(b) for a, b in k[1]}): v[1] for k, v in rs.items()}
        print(json.dumps({"line": i, "right": kind, "group": nc.summary(rd),
                          "stored group": x["group"],
                          "stored content found": want in got, "pairs": got.get(want),
                          "N": str(fa.supersymmetries(o, spec)), "tachyons": fa.tachyons(o),
                          "net": sum(rd.net.values()), "cubic anomaly": bool(nc.cubic(rd) > 1e-6),
                          "Weyl": sum(rd.all.values()), "adjoints": str(nc.adjoints(rd)),
                          "Green-Schwarz": [str(y) for y in green_schwarz(o, spec)]}),
              round(time.time() - t), "s", flush=True)


if __name__ == "__main__":
    {"scan": scan, "engine": engine}[sys.argv[1]](*sys.argv[2:])
