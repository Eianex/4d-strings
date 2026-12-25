# ruff: noqa: E501
"""Two loops with every chosen mass below its own bound (task lean-fine, point 4, added after the first count).

A selection rule gives the least order k of a mass, so the mass is at most about U eps^k. alist_forces.py lets a chosen copy go anywhere below M_s, also above that bound.
Here a chosen copy lies between its floor and COEF U eps^k. A pair without mass up to eight vevs has k >= 9: its mass is at most COEF U eps^9.
Run: python FILE ORDERS_DIR OUT.json KEY CLASS TOP [COEF] [MOST]
"""

import itertools
import json
import sys
from math import log
from pathlib import Path

import alist_forces as af
import b8_forces as bf
import lean_forces as lf
import numpy as np


class Below(bf.Fit):
    def f(self, x, ms, e, m):
        end = self.t.end(x)[:, None]
        nat = np.minimum(end, end + bf.LU + e[:, None] * self.k)
        top = np.minimum(end, end + bf.LU + self.coef + e[:, None] * self.kc)
        return self.t.at(x, ms, np.hstack([nat, self.lo + m * np.maximum(top - self.lo, 0)]))


def fit(od, cs, delta, ms, coef, loops):
    q = Below(od, cs, loops, delta)
    q.kc, q.coef = np.array([k for _, k in cs], float), coef
    v, x, e, _ = q.best(ms, (0.03, 0.6), starts=3)
    return v, x, e


def main(folder, out, key, cls, top, coef="1", most="2"):
    af.guard(119)
    lf.BV[0] = np.array(lf.VB[key])
    o = af.deeper(lf.orders(folder, key, cls, int(top)), folder, key, cls, int(top))
    o = {t: tuple(9 if k == af.NONE else k for k in v) for t, v in o.items()}
    od, copies = o | {"V": (1,) * af.VEC[key]}, [(t, k) for t, v in o.items() for k in v]
    r = {"orders (9: none up to eight vevs, its bound)": o, "coefficient of the bound": float(coef)}
    for ms in bf.GRID:
        row = []
        for n in range(int(most) + 1):
            c = sorted({*itertools.combinations(copies, n)})
            g = sorted((fit(od, q, af.DELTA[key], ms, log(float(coef)), 1), q) for q in c)
            v, q = min((fit(od, q, af.DELTA[key], ms, log(float(coef)), 2), q) for _, q in g[:6])
            row.append({"n": n, "miss": round(v[0], 3), "x": round(v[1], 2), "eps": round(v[2], 3), "chosen": [f"{t} (k={k})" for t, k in q]})
            if v[0] < 1e-3:
                break
        r[f"m_S {ms:.0e}"] = row
        print(key, cls, top, f"{ms:.0e}", *(f"n={v['n']} {v['miss']} x {v['x']} eps {v['eps']} {v['chosen']}" for v in row), sep=" | ", flush=True)
    p = Path(out)
    res = json.loads(p.read_text(encoding="utf8")) if p.exists() else {}
    res[f"{key} {cls} {top} {coef}"] = r
    p.write_text(json.dumps(res, indent=1) + "\n", encoding="utf8", newline="\n")


if __name__ == "__main__":
    af.orders = lf.orders
    main(*sys.argv[1:])
