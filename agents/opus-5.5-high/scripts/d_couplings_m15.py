# ruff: noqa: E501
r"""M15 = 3D9BBDB6B447: exact couplings of the heavy d pairs with one vev, equal textures, and the exchange of those pairs at the stored points with the exact sizes put in (task d-couplings).

quartics   LABELS.pkl CACHE HIDDEN OUT.json     every Yukawa or triplet coupling of the light classes with exactly one vev of class 0: W4 = g_st^2 Lambda r phi^4, r read from data/relations4_3D9BBDB6B447_quartic.json
points     LABELS.pkl EXACT.json OUT.json DRAWS     the seven stored points again, programs of m15_physics_sixth.py, in three ways:
           stored    as published: a coupling of three charged fields with k vevs has the size 2.5^(k-1); its docstring says 2.5^k (m13_point.largest was written for masses, two charged fields)
           power     2.5^k
           exact     2.5^k, and the entries with no vev or one vev at their exact size and without a draw, with g_st Lambda = 2.5 as in the rest (g_st = 1.118)
           What is above one vev stays a draw: orders of magnitude.
"""

import json
import sys
from collections import defaultdict
from pathlib import Path

import m15_physics_sixth as sx
import numpy as np
from generic_count_lib import Model
from m15_physics_sizes import Point, points

DATA = Path(__file__).resolve().parents[1] / "data"
KEY, LAM = "3D9BBDB6B447", 2.235260532105804
G = 2.5 / LAM


def exact4(m):
    """{sorted components of the four fields: |lambda| / Lambda}."""
    d = json.load(open(DATA / f"relations4_{KEY}_quartic.json"))
    f = json.load(open(DATA / f"a2cubed_{KEY}_fields.json"))["fields"]
    g, sm = np.rint(m.d["gram"]).astype(np.int64), np.array(m.d["sm"], dtype=np.int64)
    at = {(tuple(p), tuple(r)): j for j, (p, r) in enumerate(zip(m.c.p.tolist(), m.c.r.tolist(), strict=True))}
    assert len(at) == len(m.type)
    own = []
    for x in f:
        q = np.array(x["charge"], dtype=np.int64)
        a, b, c = (2 * int(q @ g @ s) // int(s @ g @ s) for s in sm)
        p = tuple((6 * q - 2 * (2 * a + b) * sm[0] - 2 * (a + 2 * b) * sm[1] - 3 * c * sm[2]).tolist())
        own.append(at[p, tuple(-v for v in x["r"])] if (p, tuple(-v for v in x["r"])) in at else at[p, tuple(x["r"])])
    out = defaultdict(float)
    for s, v in d["lambda"]:
        k = tuple(sorted(own[i] for i in s))
        out[k] = max(out[k], abs(v) / d["Lambda"])
    return out


def names(m):
    return [f"{t}{n}" if t != "1" else n for t, n in zip(m.type, m.c.name, strict=True)]


def quartics(labels, cache, hidden, out):
    from d_couplings import characters

    m = Model(labels)
    nm, lam = names(m), exact4(m)
    ch = characters(KEY, m, cache, hidden)
    zero = sorted(set().union(*(c[7] for c in ch)))
    ph = ch[0][1]
    of = lambda k, v: [j for j, t in enumerate(m.type) if t == k and ph[j] == v]  # noqa: E731
    F = {k: of(k, 1) for k in "QudLe"}
    H, D, T, Tb = of("H", 0), of("L", 0), of("d", 0), of("db", 0)
    res = {}
    for k, (a, b, c) in {"up": (F["Q"], F["u"], H), "down": (F["Q"], F["d"], D), "lepton": (F["L"], F["e"], D), "T Q L": (F["Q"], F["L"], T), "T u d": (F["u"], F["d"], T), "Tb Q Q": (F["Q"], F["Q"], Tb), "Tb u e": (F["u"], F["e"], Tb)}.items():
        res[k] = []
        for i in a:
            for j in b:
                for z in c:
                    if k == "Tb Q Q" and j < i:
                        continue
                    for v in zero:
                        if ph[v] == 0 and m.c.allowed([i, j, z, v]):
                            res[k].append([nm[i], nm[j], nm[z], nm[v], round(lam[tuple(sorted((i, j, z, v)))], 6)])
        for r in res[k]:
            print(k, *r)
    json.dump(res, open(out, "w"), indent=0)


class Exact(Point):
    """Point with the right power of 2.5 (mode power) and the exact sizes of low degree (mode exact)."""

    def __init__(self, labels, on, logs, mode, low):
        super().__init__(labels, on, logs)
        self.mode, nm = mode, names(self.m)
        self.cubic = {tuple(sorted(r[:3])): 2 ** (-r[3] / 6) for r in low["cubics"]}
        val = dict(zip(on, np.exp(logs), strict=True))
        self.one = defaultdict(float)
        for r in low["quartics"]:
            if r[3] in val:
                k = tuple(sorted(r[:3]))
                self.one[k] = max(self.one[k], r[4] * val[r[3]])
        self.nm = nm

    def tensor(self, kinds, rng, kah=False):
        import itertools
        sh = [self.g[k] for k in kinds]
        out = np.zeros([len(s) for s in sh], complex)
        for ix in itertools.product(*(range(len(s)) for s in sh)):
            f = [s[i] for s, i in zip(sh, ix, strict=True)]
            v = self.size(f, kah)
            if v:
                n = tuple(sorted(self.nm[j] for j in f))
                a = min(np.exp(v[0]) * 2.5 ** (len(f) - 2), 1.0) * rng.uniform(0.5, 2)
                if self.mode == "exact" and (n in self.cubic or n in self.one):
                    a = G * self.cubic[n] if n in self.cubic else max(G * 2.5 * self.one[n], 0)
                out[ix] = a * np.exp(2j * np.pi * rng.random())
        return out


def run(labels, low, out, draws):
    d = json.load(open(low))
    low = {"cubics": [r for v in d["cubics"].values() for r in v], "quartics": [r for v in d["quartics"].values() for r in v]}
    res = []
    for i, on, logs, x, _ in points():
        big = 5.27e17 * np.sqrt(4 * np.pi / x)
        o = {"point": i}
        for mode in ("stored", "power", "exact"):
            p = Point(labels, on, logs) if mode == "stored" else Exact(labels, on, logs, mode, low)
            rows = [sx.one(p, s, big) for s in range(int(draws))]
            o[mode] = {f"{k}: {c}": float(f"{np.median([r[k]['years'][c] for r in rows]):.1e}") for k in rows[0] if "years" in rows[0][k] for c in rows[0][k]["years"]}
        res.append(o)
        print(json.dumps(o), flush=True)
        json.dump(res, open(out, "w"), indent=0)


if __name__ == "__main__":
    {"quartics": quartics, "points": run}[sys.argv[1]](*sys.argv[2:])
