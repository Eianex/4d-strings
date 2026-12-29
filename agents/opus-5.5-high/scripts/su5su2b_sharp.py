"""The points of su5su2b_point.py again with 60 digits: F, D, light doublet and triplet.

Run: python su5su2b_sharp.py POINTS.json
"""

import json
import sys

import mpmath as mp
import su5su2b_model as sm
from su5su2_vacuum import Y5
from su5su2b_point import EVERY, SIZE, SLOPES

mp.mp.dps = 60


def value(m, outer, x, legs=()):
    c, e = m.poly(outer, legs)
    return mp.fsum(
        mp.mpf(float(a)) * mp.fprod(v ** int(k) for v, k in zip(x, r, strict=True) if k)
        for a, r in zip(c, e, strict=True)
    )


def fields(m, u):
    a, ta, tw, w, n = u
    e, b, one = (mp.mpf(str(SIZE[k])) for k in ("E", "E7", "N1"))
    d = (e * e - b * b) / 3
    v = {"E1": mp.sqrt(6 * d), "E4": e, "E6": e, "E7": b, "E9": -b, "N1": one}
    v |= {"N2": mp.sqrt(one**2 + d), "N3": mp.sqrt(one**2 + 2 * d), "N5": mp.mpf(str(SIZE["N5"]))}
    v |= {"A1-": a, "A2": ta, "W2": tw, "W1-": w, "N4-": n}
    return [v[x] for x in m.on]


def main(path):
    for row in json.load(open(path)):
        if row["doublets"][1] < 1e-6 or row["doublets"][0] > 1e-9:
            continue
        m = sm.Model(row["seed"], 5)
        big, bar = m.components("PD"), m.components("pd")
        q5 = [
            r for r in big if (r[0] == "P" and r[1] in "456789") or (r[0] == "D" and r[-1] == "d")
        ]
        b5 = [c for c in bar if (c[0] == "d" and c[-1] == "u") or c in ("p2", "p3", "p4")]

        def mass(x, part, m=m, q5=q5, b5=b5):
            y = Y5[part]
            return mp.matrix([[value(m, (r, c), x, (y, -y)) for c in b5] for r in q5])

        def conditions(*u, m=m, mass=mass):
            x = fields(m, u)
            return [value(m, (s,), x) for s in SLOPES] + [
                mp.det(mass(x, "weak")) * mp.mpf(10) ** 12
            ]

        start = [row["vevs"][k] for k in ("A1-", "A2", "W2", "W1-", "N4-")]
        u = mp.findroot(conditions, start, tol=mp.mpf(10) ** -80, maxsteps=40, verify=False)
        x = fields(m, u)
        f = mp.fsum(value(m, (s,), x) ** 2 for s in EVERY)
        d = [mp.mpf(0)] * 4
        for n, v in zip(m.on, x, strict=True):
            q = [int(z) for z in m.v[n][11:]]
            q[0] = {"u": 1, "d": -1}.get(m.comp[n][-1], 0) if n[0] == "E" else 0
            d = [a + b * v * v for a, b in zip(d, q, strict=True)]
        total = f + mp.fsum(z * z for z in d)
        weak, col = (
            sorted(abs(z) for z in mp.svd_r(mass(x, p), compute_uv=False))
            for p in ("weak", "colour")
        )
        moved = max(abs(float(a) - b) for a, b in zip(u, start, strict=True))
        print(
            row["seed"],
            "sum |F|^2 + D^2",
            mp.nstr(total, 3),
            "moved",
            f"{moved:.0e}",
            "doublets",
            [mp.nstr(z, 3) for z in weak[:2]],
            "triplets",
            [mp.nstr(z, 3) for z in col[:2]],
            flush=True,
        )


if __name__ == "__main__":
    main(sys.argv[1])
