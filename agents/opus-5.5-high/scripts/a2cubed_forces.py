"""One-loop couplings of the engine-checked models of a2cubed.json with their real light content.

Formulas and data of e6_dot_three_forces.py: 1/alpha_i(M_s) against k_i x, x = 1/alpha_st, k = (2,
2,
10/3), M_s = 5.27e17 GeV sqrt(4 pi/x), no string thresholds. Miss = largest |difference| of 1/alpha.
(a) nothing extra below M_s; (b) all extra pairs at one mass; superpartners at 2 TeV in both;
(c) one free mass per type and one for the superpartners: A masses from 1 TeV, B coloured ones
from 2.5
TeV, C also colour triplets above 1e16 GeV. Vectors beyond the Standard Model are taken at M_s.
Run: PYTHONPATH=src;agents/opus-5.5-high/scripts python FILE
"""

import json
from ast import literal_eval
from fractions import Fraction as Fr
from math import log, pi

import e6_dot_three_forces as f
import numpy as np
from a2cubed_hit import DATA

T3 = {(0, 0): 0, (1, 0): Fr(1, 2), (0, 1): Fr(1, 2), (1, 1): 3, (2, 0): Fr(5, 2), (0, 2): Fr(5, 2)}
D3 = {(0, 0): 1, (1, 0): 3, (0, 1): 3, (1, 1): 8, (2, 0): 6, (0, 2): 6}


def index(t):
    """(db3, db2, dbY) of one chiral multiplet (l1, l2, 2T, 6Y)."""
    c, w = t[:2], t[2] + 1
    return T3[c] * w, Fr(D3[c] * w * (w * w - 1), 12), Fr(D3[c] * w * t[3] ** 2, 36)


def case(rec):
    types = {}
    for s, (a, b) in rec["multiplets (l1, l2, 2T, 6Y): [left, conjugate]"].items():
        t = literal_eval(s)
        self_conj = t[0] == t[1] and t[3] == 0
        n = a if self_conj else b - (t == (0, 0, 1, -3))  # one (L, L bar) pair is the Higgs pair
        if n:
            d = tuple(x * (1 if self_conj else 2) for x in index(t))
            types[s] = (n, d, "c" if t[0] or t[1] else "n")
    b = tuple(sum(n * d[i] for n, d, _ in types.values()) + (-3, 1, 11)[i] for i in range(3))
    return (2, 2, Fr(10, 3)), types, b


def one_mass(name, susy=2e3):
    k, ex, _ = f.CASES[name]
    s = np.array([float(sum(d[i] for d in f.SPART.values())) for i in range(3)])
    e = np.array([float(sum(n * d[i] for n, d, _ in ex.values())) for i in range(3)])
    best = {}
    for x in np.arange(1, 60, 0.05):
        m = f.ms(x)
        r = f.INV - f.SM * log(m / f.MZ) / 2 / pi - s * log(m / susy) / 2 / pi
        r = r - np.array(k, float) * x
        for tag, us in (("nothing extra", [0.0]), ("one mass", np.linspace(0, log(m / 1e3), 600))):
            for u in us:
                miss = abs(r - e * u / 2 / pi).max()
                if miss < best.get(tag, (9e9,))[0]:
                    best[tag] = float(miss), round(float(x), 2), float(m * np.exp(-u))
    return best


def main():
    data = json.loads(DATA.read_text())
    for j, rec in enumerate(data["three families"]):
        name = f"a2cubed {j}"
        f.CASES[name] = case(rec)
        _, types, b = f.CASES[name]
        res = {"extra": {a: v[0] for a, v in types.items()}, "b, all light": [str(u) for u in b]}
        for t, v in one_mass(name).items():
            res[t] = dict(zip(("miss", "1/alpha_st", "mass GeV"), v, strict=True))
        for level in "ABC":
            xs, v = f.scan(name, level, xs=np.arange(1, 60, 0.05), one_susy=True)
            ok = xs[v <= 0]
            x = float(ok[len(ok) // 2]) if len(ok) else float(xs[int(v.argmin())])
            names, g, lo, hi, r = f.setup(name, x, level, one_susy=True)
            s, t = f.lp(g, lo, hi, r)
            sx = max(f.facet(g, lo, hi, r, f.normals(g), exact=True)[0], 0)
            assert abs(s - sx) < 1e-6, (s, sx)
            res["free masses " + level] = {
                "miss": round(s, 4),
                "exact for 1/alpha_st": [float(ok.min()), float(ok.max())] if len(ok) else None,
                "one solution, 1/alpha_st": round(x, 2),
                "masses GeV": {
                    a: f"{f.ms(x) * np.exp(-2 * pi * u):.1e}" for a, u in zip(names, t, strict=True)
                },
            }
        rec["forces, one loop"] = res
        print(json.dumps(res), flush=True)
    DATA.write_text(json.dumps(data, indent=1) + "\n", encoding="utf8", newline="\n")


if __name__ == "__main__":
    main()
