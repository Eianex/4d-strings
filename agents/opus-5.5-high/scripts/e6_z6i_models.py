"""Three-family Z6-I models of e6_z6i_scan: exact engine, extras and breaking test.

`engine`     the model of a scan row in the exact modular engine (any order of delta); compares the
             left-handed fermions with the lattice count of e6_z6i_index.Model.chiral.
`table`      multiplets of SU(3) x SU(2) x U(1)_Y: net numbers and pairs, by sector.
`breaking`   (in e6_z6i_scan) roots with SM charge that survive when every SM singlet scalar that is
             charged takes a vev (necessary condition only: D and F terms not imposed).
`stored`     the 31 models of data/e6_next_class.json (exact engine) against the lattice count, with
             the roots of all the sectors of delta, as in the scan.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE LOG [row numbers ...] | FILE stored
"""

import ast
import json
import sys
import time
from collections import Counter
from math import gcd
from pathlib import Path

import e6_next_class as nc
import e6_z6i_index as zi
import e6_z6i_scan as sc
import numpy as np
import sympy as sp
from verify_z6i_hamiltonian import check

from strings4d.leech import _int_row_reduce

EPS = 1e-6


class Quotient:
    """Gamma' = {n.delta integer} + Z delta for a delta of order p; same interface as the model."""

    def __init__(self, m, delta, p):
        amb = sp.Matrix([[sp.Rational(int(x), 216) for x in delta] + [0] * 6])
        v = [int(p * x) % p for x in amb * m.form * m.coords.T]
        rows = [m.coords.row(i) for i in range(28)]
        if any(v):
            while sum(x != 0 for x in v) > 1:                  # Euclid: any p, not only primes
                k = min((i for i, x in enumerate(v) if x), key=lambda i: v[i])
                for i, x in enumerate(v):
                    if x and i != k:
                        rows[i], v[i] = rows[i] - rows[k] * (x // v[k]), x % v[k]
            k = next(i for i, x in enumerate(v) if x)
            rows[k] = rows[k] * (p // gcd(v[k], p))
        big = sp.Matrix.vstack(*rows, amb)
        den = int(sp.ilcm(*[x.q for x in big]))
        h, _, r = _int_row_reduce(np.array((big * den).tolist(), dtype=object))
        assert r == 28
        self.coords = sp.Matrix([[sp.Rational(int(x), den) for x in row] for row in h[:r]])
        self.m, self.form, self.ku, self.kw = m, m.form, m.ku, m.kw
        self.gram = self.coords * self.form * self.coords.T
        assert abs(self.gram.det()) == 1 and all(x.q == 1 for x in self.gram)
        assert all(self.gram[i, i] % 2 == 0 for i in range(28))
        g3 = self.coords * m.action(3) * self.form * self.coords.T
        assert all(g3[i, i] % 2 == 0 for i in range(28))

    def action_in_basis(self, k):
        out = self.coords * self.m.action(k) * self.form * self.coords.T * self.gram.inv()
        assert all(x.q == 1 for x in out)
        return out


def lattice_model(row):
    d = np.array(row["216 delta"]) / 216
    m = zi.Model(row["case"], np.array(row["216 h"]) / 216, d, row["p"] if d.any() else 1)
    return m


def orbifold(row):
    m = nc.model(row["case"])
    if any(row["216 delta"]):
        m = Quotient(m, row["216 delta"], row["p"])
    return nc.orbifold(m, [sp.Rational(x, 216) for x in row["216 h"]])


def engine(row):
    orb = orbifold(row)
    spec = check(orb, row["group"])
    base = np.array(orb.base.tolist(), float)[:, :24]
    gi = np.linalg.inv(np.array(orb.I.G.tolist(), float))
    ref = {}
    for name, ks in (("U", (0,)), ("T1", (1, 5)), ("T2", (2, 4)), ("T3", (3,))):
        c = Counter()
        for k in ks:
            for (ch, r, _), n in spec[k].items():
                if r[0] == -nc.HALF and any(ch):
                    x = np.array([float(t) for t in ch]) @ gi @ base
                    c[tuple(np.round(sc.euclid(sc.proj(x))[0], 5) + 0.)] += n
        ref[name] = c
    mine = sc.left_handed(lattice_model(row))
    keys = list(ref["U"])
    for x in sc.unbroken_all(row):                             # gauginos: nearest charge, because
        d = np.abs(np.array(keys) - x).max(1)                  # rounding to 5 digits can split one
        assert d.min() < 2e-5
        ref["U"][keys[d.argmin()]] -= 1
    ref["U"] = +ref["U"]
    return {s: sum(abs(ref[s][k] - mine[s][k]) for k in {*ref[s], *mine[s]}) for s in ref}


def frame_of(row):
    """(roots, frame) that gives the stored reading."""
    s = sc.space(row["case"])
    d = np.array(row["216 delta"]) / 216
    p = row["p"]
    lat = sc.Lattice(s, np.round(p * d @ s.co).astype(int), p)
    h = np.array(row["216 h"]) / 216
    amb, eu = lat.f_vectors()
    t = amb @ sc.G24 @ h
    r = sc.unbroken(lat, h)
    m = lattice_model(row)
    q, n = sc.net_index(m)
    want = tuple((tuple(k), v) for k, v in row["net"])
    return r, m, [f for f in sc.frames(r, eu[np.abs(t - np.round(t)) < EPS])
                  if sc.canon(sc.reading(q, n, f)) == want]


def table(lh, fr):
    """{multiplet: number of left-handed copies} over all sectors, and by sector."""
    by = {}
    for s, c in lh.items():
        if not c:
            continue
        q, n = np.array(list(c)), np.array(list(c.values()), float)
        a, b, r, f = fr
        lab = np.round(np.stack([2 * q @ a, 2 * q @ b, 2 * q @ r], 1)).astype(int)
        y = np.round(6 * q @ f - 4 * lab[:, 0] - 2 * lab[:, 1] - 3 * lab[:, 2], 3)
        by[s] = nc.multiplets(lab, y, np.round(n).astype(int))
    tot = Counter()
    for t in by.values():
        tot.update(t)
    return tot, by


def stored():
    d = json.loads((Path(__file__).parents[1] / "data/e6_next_class.json").read_text())
    for r in d["direct"] + d["order-2 quotients"]:
        if r["twist"] != "Z6-I":
            continue
        s, h = sc.space(r["case"]), np.array(r["18 h"]) / 18
        d2 = np.array(r.get("18 delta", [0] * 24)) / 18
        lat = sc.Lattice(s, np.round(2 * d2 @ s.co).astype(int), 2)
        m = zi.Model(r["case"], h, d2, 2 if d2.any() else 1)
        q, n = sc.net_index(m)
        amb, eu = lat.f_vectors()
        t = amb @ sc.G24 @ h
        roots = sc.unbroken(lat, h)
        mine = {sc.canon(sc.reading(q, n, f)) for f in
                sc.frames(roots, eu[np.abs(t - np.round(t)) < EPS])}
        ref = {sc.canon({ast.literal_eval(k): v for k, v in x["net"].items()})
               for x in r["readings"]}
        group = " x ".join(f"{nc.name(*t[:2])}_{t[2]}" for t in sc.components(roots))
        print(r["case"], r["group"], "same group" if group == r["group"] else group,
              len(ref), "stored readings,", len(ref - mine), "not reproduced, Green-Schwarz defect",
              f"{sc.gs_defect(q, n, s.b):.0e}", flush=True)


def main(log, todo):
    rows = [json.loads(x) for x in open(log)]
    rows = [r for r in rows if r["3 families"]]
    for i, row in enumerate(rows):
        if todo and i not in todo:
            continue
        t0 = time.time()
        r, m, frs = frame_of(row)
        lh = sc.left_handed(m)
        print(i, row["case"], row["p"], row["delta"], row["group"], row["kind"], len(frs), "frames")
        tot, _ = table(lh, frs[0])
        print("   total", dict(sorted(tot.items())))
        print("   breaking (singlets, surviving roots of all, rank left)",
              sc.breaking(lh, r, frs[0]))
        if todo:
            print("   engine minus lattice count", engine(row), round(time.time() - t0), "s",
                  flush=True)


if __name__ == "__main__":
    if sys.argv[1] == "stored":
        stored()
    else:
        main(sys.argv[1], [int(x) for x in sys.argv[2:]])
