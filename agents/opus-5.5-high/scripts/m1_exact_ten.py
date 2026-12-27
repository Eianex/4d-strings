# ruff: noqa: E501
r"""The walk of m1_exact_full.py with every term of W to degree TOP in the first equations (task m1-exact): how large the top Yukawa gets for each limit on the high terms, and their sum by degree.
Run: python FILE LABELS.pkl FIELDS.pkl CACHE.json HIGH.json KEY OUT.json DRAWS STARTS CUTS TOP      TOP: 9 or 10
"""

import json
import sys
import time

import m1_exact_full as fu
import m1_exact_zeros as ez
import m1_m4_physics as ph
import m1_m4_vacuum as mv
import mpmath as mp
import numpy as np
from m1_exact_physics import Point


def main(labels, fields, cache, high, key, out, draws, starts, cuts, top):
    hi, t0, res = json.load(open(high))[key], time.time(), []
    for s in range(1, int(draws) + 1):
        p = ez.problem(labels, fields, cache, hi["names"], s, int(top))
        fu.full(p, hi["late equations"], s)
        fu.drop(p, "4.2")                                               # implied by 59.1, 115.2 and 121.1 (hidden doublets 4, 59, 115, 121)
        # random starts with the terms to degree 9, then those of degree 10 in steps
        first, z, pool = {f: min(p.k[np.array(p.f) == f]) for f in p.rows}, [], []
        deg = np.array([k if first[f] < 9 else 0 for k, f in zip(p.k, p.f, strict=True)])
        p.w = np.where(deg > 9, 0.0, 1.0)
        z = p.solve(int(starts), 7, log=False, up=1.0)
        for _, y in z[:10]:
            p.w = np.where(deg > 9, 0.0, 1.0)
            y = fu.calm(p, p.small(y, steps=150))
            if int(top) > 9:
                y = mv.grow(p, y, False)[0]
            p.w = np.ones(len(p.k))
            if y is not None:
                pool.append(fu.calm(p, y))
        p.w = np.ones(len(p.k))
        print("draw", s, "zeros to degree 9:", len(z), "of", starts, "| followed to degree", top, ":", len(pool), "of", len(z[:10]), "| new terms", int((deg > 8).sum()), "| least ratio", min((round(float(fu.ratio(p, y)[0]), 4) for y in pool), default=None), f"{time.time() - t0:.0f} s", flush=True)
        if not pool:
            continue
        low = min(pool, key=lambda y: fu.ratio(p, y)[0])
        q = Point(labels, p, low, 100, 6, 0)
        w = max((abs(q.li["H"][i, k]), q.c.name[j]) for k in range(q.li["H"].shape[1]) for i, j in enumerate(q.st["H"]))[1]
        x = ph.Physics(labels, None, 0, 100, True, p)
        mon, held = fu.poly(x, w, 5), fu.poly(x, "128.0", 5, ("Q", "d", "L"))
        for cut in map(float, cuts.split(",")):
            best = max((fu.lift(p, y, mon, cut, held=held) for y in [low, *pool]), key=lambda b: b[1] if fu.ratio(p, b[0])[0] < 1.2 * cut else -1)[0]
            V, y = p.sharp(best)
            f = ez.co.facts(p, V, y)
            m, _ = ez.matter(labels, p, y, 7, 5)
            Y = m["Yukawas"]
            r = {"draw": s, "zeros": len(z), "of": int(starts), "followed": len(pool), "limit": cut, "V": mp.nstr(V, 3), "largest vev": round(f["largest vev"], 3), "ratio": round(float(fu.ratio(p, y)[0]), 3), "by degree": f["sum of |terms of F| by degree"],
                 "up": Y["up"], "down": Y["down"], "leptons": Y["leptons"], "H_u": Y["H_u"], "least masses": {k: min((a for a in v if a > 1e-15), default=0) for k, v in m["masses"].items()}, "vevs": np.c_[y[: p.t.n], y[p.t.n :]].tolist()}
            res.append(r)
            print({k: v for k, v in r.items() if k != "vevs"}, f"{time.time() - t0:.0f} s", flush=True)
            json.dump(res, open(out, "w"))


if __name__ == "__main__":
    main(*sys.argv[1:])
