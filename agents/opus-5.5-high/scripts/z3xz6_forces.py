"""One-loop couplings of the three-family models of z3xz6.json with their real light content (task
z3xz6).

Same formulas and data as e6_dot_three_forces.py (whose scan, linear programme and facet formula are
used):
1/alpha_i(M_s) against k_i x, x = 1/alpha_st, M_s = 5.27e17 GeV sqrt(4 pi/x), Y(e^c) = 1, no string
thresholds.
The miss is the largest of the three |differences| of 1/alpha. Extra matter: every pair (multiplet +
conjugate)
beyond three families and one Higgs pair, and the real weak triplets.
(a) nothing extra below M_s; (b) all extra matter at ONE mass; (c) one free mass per type.
Run: python FILE
"""

import json
from ast import literal_eval
from fractions import Fraction as Fr
from math import log, pi

import e6_dot_three_forces as f
import numpy as np
from z3xz6_engine import DATA

NET = {(1, 0, 1, 1): 3, (1, 0, 0, -4): 3, (1, 0, 0, 2): 3, (0, 0, 1, -3): 3, (0, 0, 0, 6): 3}


def extras(table):
    """{(colour, weak, |6Y|): pairs} beyond three families and one Higgs pair; weak triplets."""
    out, trip, net = {}, 0, {}
    for t, (a, b) in table.items():
        l1, l2, w, y = literal_eval(t)
        if w == 2:
            assert l1 == l2 == y == 0 and a == b  # self-conjugate: a states of one multiplet
            trip = a
            continue
        assert (l1, l2) in ((0, 0), (1, 0), (0, 1)) and w < 2
        real = not (l1 or l2 or y)
        key = 3 if l1 or l2 else 1, w + 1, abs(y)
        out[key] = out.get(key, 0) + (a // 2 if real else min(a, b))
        if not real and a != b:
            net[l1, l2, w, y] = a - b
    out[1, 2, 3] -= 1
    return {k: v for k, v in out.items() if v}, trip, net


def case(row):
    ex, trip, net = extras(row["multiplets (l1, l2, 2T, 6Y): [left, conjugate]"])
    assert sorted(map(abs, net.values())) == [3] * 5, net
    types = {
        f"({c},{w}) 6Y={y}": (
            n,
            f.pair(c, w, y),
            "c"
            if (c, w, y) in ((3, 1, 2), (3, 1, 4), (3, 2, 1))
            else "n"
            if (c, y) in ((1, 6),) or (w, y) == (2, 3)
            else "f",
        )
        for (c, w, y), n in sorted(ex.items())
    }
    if trip:
        types["weak triplet"] = (trip, f.TRI, "n")
    k = (*row["row"]["levels"], Fr(row["row"]["kY"]).limit_denominator(12))
    b = tuple(sum(n * d[i] for n, d, _ in types.values()) + (-3, 1, 11)[i] for i in range(3))
    return k, types, b


def one_mass(name, susy=2e3):
    """Least miss (a) without extra matter, (b) with it at one mass; superpartners at 2 TeV."""
    k, ex, _ = f.CASES[name]
    s = np.array([float(sum(d[i] for d in f.SPART.values())) for i in range(3)])
    e = np.array([float(sum(n * d[i] for n, d, _ in ex.values())) for i in range(3)])
    best = {}
    for x in np.arange(1, 60, 0.05):
        m = f.ms(x)
        r = (
            f.INV
            - f.SM * log(m / f.MZ) / 2 / pi
            - s * log(m / susy) / 2 / pi
            - np.array(k, float) * x
        )
        for tag, us in (("nothing extra", [0.0]), ("one mass", np.linspace(0, log(m / 1e3), 600))):
            for u in us:
                miss = abs(r - e * u / 2 / pi).max()
                if miss < best.get(tag, (9e9,))[0]:
                    best[tag] = (float(miss), round(float(x), 2), float(m * np.exp(-u)))
    return best


if __name__ == "__main__":
    data = json.loads(DATA.read_text())
    for j, row in enumerate(data["three families"]):
        name = f"z3xz6 hit {j}"
        f.CASES[name] = case(row)
        k, types, b = f.CASES[name]
        print(
            "==",
            name,
            "levels",
            *map(str, k),
            "extra",
            {a: v[0] for a, v in types.items()},
            "b(all light)",
            *map(str, b),
        )
        res = {
            "extra pairs": {a: v[0] for a, v in types.items()},
            "b, all light": [str(u) for u in b],
            **{
                t: dict(zip(("miss", "1/alpha_st", "mass GeV"), v, strict=True))
                for t, v in one_mass(name).items()
            },
        }
        for level in "ABC":
            xs, v = f.scan(name, level, xs=np.arange(1, 60, 0.05), one_susy=True)
            i = int(v.argmin())
            ok = xs[v <= 0]
            x = float(ok[len(ok) // 2]) if len(ok) else float(xs[i])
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
        row["forces, one loop"] = res
        print(json.dumps(res, indent=1))
    DATA.write_text(json.dumps(data, indent=1) + "\n", encoding="utf8")
