"""Families of the models of e6_sixa_delta.py under other right twists (task sixa-exchange).

The lattice index splits per charge as A + B: B = 3/2 per vector of U and theta^2, A = the terms
+-1/2 of the fixed vectors plus theta and theta^3. The exact engine gives, charge by charge,
    Z6-I: A + B    Z6-II: 2 A    Z3: 3 A - B    Z6-I times (-1)^F: B - A    (up to a total sign)
(`relation`, exact on every model run). The scans repeat e6_sixa_delta.py for the other twists.
With Z3 the right side of theta^3 is at rest, so theta^3 has gauge bosons (phase 6/12, charge norm
1, level 2). scan3 adds them to the roots; without them SU(5) or SU(7) goes unseen and false
three-family models appear. The Green-Schwarz relation is asserted for A and for B.
Run: python FILE scan  SHIFTS.json P LOG [A | B]         (Z6-I, Z6-II, Z6-I with (-1)^F)
     python FILE scan3 SHIFTS.json P LOG [A | B]         (Z3)      p = 2: minutes; p = 3: hours
     python FILE both  SHIFTS.json P LOG [A | B]         (the two scans in one pass)
     python FILE relation LOG KIND[,KIND] ROW [ROW ...]  (exact engine, p = 2; 1 minute each)
"""

import json
import sys
from collections import Counter

import e6_next_class as nc
import e6_sixa_delta as sd
import e6_z6i_index as zi
import e6_z6i_scan as s
import numpy as np
import sympy as sy
import verify_sixa_frames as vf

from strings4d import front_a3 as fa
from strings4d.front_b25 import green_schwarz

MIX = {"Z6-I": (1, 1), "Z6-II": (2, 0), "Z3": (3, -1), "Z6-I F": (-1, 1)}
SIX = ("Z6-I", "Z6-II", "Z6-I F")


def split(m):
    """Charges (euclidean), A and B; both signs of a charge still apart."""
    ch, a, b = [], [], []

    def add(q, x, y):
        ch.append(q)
        a.append(np.broadcast_to(x, len(q)).astype(float))
        b.append(np.full(len(q), float(y)))

    for k in range(m.m):
        q, hh, fx = m.sector(0, k)
        g = np.abs(zi.frac(2 * hh) - 1 / 3) < 1e-4
        sg = np.where(np.abs(zi.frac(hh) - 1 / 6) < 1e-4, .5, -.5)
        add(q[g], np.where(fx, sg, 0)[g], 1.5)
        q, hh, fx = m.sector(2, k)
        add(q, np.where(fx, zi.C2 * np.cos(6 * np.pi * hh) / 2, 0), 1.5)
        add(m.sector(1, k)[0], 1, 0)
    q, hh, k2 = m.theta3()
    add(q, np.array([zi.C3.get(int(t), 0) for t in m.phase3(hh, k2)], float) / 2, 0)
    return np.vstack(ch), np.concatenate(a), np.concatenate(b)


def theta3_vectors(m):
    """Charges of the gauge bosons of theta^3 for the right twist Z3."""
    q, hh, k2 = m.theta3()
    return np.round(s.euclid(q[m.phase3(hh, k2) == 6]), 7) + 0.


def contents(q, a, b, fr, kinds):
    """Canonical net content of a reading for each twist of MIX."""
    u, v, r, f = fr
    lab = np.stack([2 * q @ u, 2 * q @ v, 2 * q @ r], 1)
    y = 6 * q @ f - 4 * lab[:, 0] - 2 * lab[:, 1] - 3 * lab[:, 2]
    rows, inv = np.unique(np.round(np.column_stack([lab, y]), 3) + 0., axis=0, return_inverse=True)
    n = np.zeros((2, len(rows)))
    np.add.at(n[0], inv.ravel(), a)
    np.add.at(n[1], inv.ravel(), b)
    lab = np.round(rows[:, :3]).astype(int)
    return tuple(s.canon(zi.content(lab, rows[:, 3], x * n[0] + z * n[1]))
                 for x, z in map(MIX.get, kinds))


def study(sp, lat, h, famb, feu, kinds=SIX):
    r = s.unbroken(lat, h)
    m = lat.make(h) if hasattr(lat, "make") else zi.Model(sp.case, h, lat.delta, lat.m)
    m.dd = lat.d1
    if kinds == ("Z3",):
        r = np.unique(np.vstack([r, theta3_vectors(m)]), axis=0)
    ok = np.abs((t := famb @ s.G24 @ h) - np.round(t)) < sd.EPS
    fr = s.frames(r, feu[ok]) if ok.any() else []
    if not fr:
        return "no colour x weak x F"
    fr = [w for w, n in zip(fr, s.roots_in_span(r, fr), strict=True) if n == 8]
    if not fr:
        return "SU(5) forced"
    q, a, b = split(m)
    q = s.euclid(q)
    for n in (a, b):
        assert s.gs_defect(q, n, sp.b) < 1e-6 * max(1, np.abs(n).sum()), "Green-Schwarz"
    comp = s.components(r[np.abs(r).max(1) > 1e-9])
    name = " x ".join(f"{s.label(*t[:2])}_{t[2]}" for t in comp)
    return name, {contents(q, a, b, w, kinds) for w in fr}


def study3(*args):
    return study(*args, kinds=("Z3",))


STAT = {"scan": Counter(), "scan3": Counter()}


def both(*args):
    res = {"scan": study(*args), "scan3": study3(*args)}
    for k, v in res.items():
        STAT[k][v if isinstance(v, str) else "with net index"] += 1
    ok = {k: v for k, v in res.items() if not isinstance(v, str)}
    if not ok:
        return res["scan"]
    name = " | ".join(f"{k}: {v[0]}" for k, v in ok.items())
    return name, set().union(*(v[1] for v in ok.values()))


def encode(con):
    kinds = SIX if len(con) == 3 else ("Z3",)
    return {k: [[list(a), b] for a, b in c] for k, c in zip(kinds, con, strict=True)}


def relation(path, kinds, *rows):
    data = [json.loads(x) for x in open(path)]
    for i in map(int, rows):
        r = data[i]
        lat = s.Lattice(s.space(r["case"]), np.round(2 * np.array(r["216 delta"]) / 216
                                                     @ s.space(r["case"]).co).astype(int), 2)
        m = zi.Model(r["case"], np.array(r["216 h"]) / 216, lat.delta, 2)
        m.dd = lat.d1
        net = {}
        q, a, b = split(m)
        for x, y, z in zip(np.round(s.euclid(q), 4) + 0., a, b, strict=True):
            for sg in (1, -1):
                net.setdefault(tuple(sg * x + 0.), np.zeros(2))[:] += sg * y, sg * z
        keys = {k: j for j, k in enumerate(net)}
        ab = np.array(list(net.values()))
        for kind in kinds.split(","):
            vf.register(kind)
            quo = nc.Quotient(nc.model(r["case"], kind), np.array(r["216 delta"]) / 216)
            o = nc.orbifold(quo, [sy.Rational(y, 216) for y in r["216 h"]], kind)
            spec = fa.spectrum(o)
            rd = nc.Reading(o, spec)
            e, base = np.zeros(len(keys)), np.array(rd.base)
            for c, n in rd.net.items():
                x = np.array([float(t) for t in c]) @ rd.gi @ base
                x = np.round(s.euclid(s.proj(x)), 4)[0] + 0.
                e[keys[tuple(x)]] += n
                e[keys[tuple(-x + 0.)]] -= n
            want = ab @ np.array(MIX[kind])
            print(json.dumps({"row": i, "class": r["class"], "group": r["group"], "right": kind,
                              "relation exact": bool(min(np.abs(e - want).max(),
                                                         np.abs(e + want).max()) < 1e-6),
                              "N": str(fa.supersymmetries(o, spec)), "tachyons": fa.tachyons(o),
                              "net": sum(rd.net.values()), "Weyl": sum(rd.all.values()),
                              "cubic anomaly": bool(nc.cubic(rd) > 1e-6),
                              "adjoints": str(nc.adjoints(rd)),
                              "Green-Schwarz": [str(x) for x in green_schwarz(o, spec)]}),
                  flush=True)


if __name__ == "__main__":
    if sys.argv[1].startswith("scan"):
        sd.main(*sys.argv[2:], study=study3 if sys.argv[1] == "scan3" else study, encode=encode)
    elif sys.argv[1] == "both":
        sd.main(*sys.argv[2:], study=both, encode=encode)
        print({k: dict(v) for k, v in STAT.items()})
    else:
        relation(*sys.argv[2:])
