# ruff: noqa: E501
r"""The stored zero of data/m1_exact_vacuum.json when the terms of degree 9 and 10 of its first equations are switched on (task m1-exact): Newton from the stored point with the new terms raised in steps.
Run: python FILE LABELS.pkl FIELDS.pkl CACHE.json HIGH.json KEY OUT.json TOP
"""

import json
import sys
import time

import m1_exact_full as fu
import m1_exact_robust as ro
import m1_exact_zeros as ez
import m1_m4_vacuum as mv
import mpmath as mp
import numpy as np


def main(labels, fields, cache, high, key, out, top):
    z, late, res, t0 = json.loads((mv.DATA / "m1_exact_vacuum.json").read_text()), json.load(open(high))[key]["late equations"], [], time.time()
    v = np.array(z["vevs"])
    y0 = np.r_[v[:, 0], v[:, 1]]
    for t in range(9, int(top) + 1):
        p = ez.problem(labels, fields, cache, z["names"], z["draw"], t)
        fu.full(p, late, z["draw"], t)
        old = {p.t.c.name.index(z["check"]["fields of the equations"][r]) for r, *_ in z["check"]["terms of F (equation, exponents, coefficient)"]}
        assert set(p.rows) == old
        p.w = np.where((p.k > 8) & np.isin(np.array(p.f), [f for f in p.rows if min(p.k[np.array(p.f) == f]) < 9]), 0.0, 1.0)
        new = int((p.w == 0).sum())
        start = p.newton(y0)
        y, w = mv.grow(p, start if start is not None else y0, False)
        r = {"degree": t, "new terms": new, "weight reached": w}
        if y is not None:
            V, y = p.sharp(y)
            r |= {"V": mp.nstr(V, 3), "largest change of |vev|": float(np.abs(np.exp(y[: p.t.n]) - np.exp(y0[: p.t.n])).max()), "sum of |terms of F| by degree": ez.co.facts(p, V, y)["sum of |terms of F| by degree"]}
        r["from random starts"] = ro.run(p, 8)
        res.append(r)
        print(r, f"{time.time() - t0:.0f} s", flush=True)
        json.dump(res, open(out, "w"))


if __name__ == "__main__":
    main(*sys.argv[1:])
