# ruff: noqa: E501
r"""Zeros of F = D = 0 with ALL class-0 fields on, then m16_fit.py from each of them (task m16).  A bounded comparison of contents, not a search for one: the same number of starts for each.
Run: M13_SIZES=KEY python FILE LABELS.pkl HIDDEN.jsonl ORBIT DEGREE SEED STARTS STEPS OUT.json [BOUND] [VEVS_IN_MASSES] [VEVS_IN_COUPLINGS]
"""

import json
import os
import sys
import time

import numpy as np
from generic_count_sets import Count
from m16_fit import Fit
from scipy.optimize import least_squares


def orbits(ct, hidden, key):
    neu, seen = [int(j) for j in ct.neu], {}
    for h in map(json.loads, open(hidden)):
        if h["key"] == key:
            for x in h["kept"]:
                if x["from K"] == {"Q": 1} and x["D"] == "every charge broken" and x["mu from K"]:
                    seen.setdefault(ct.canon([neu.index(j) for j in x["zero"]]), []).append(x)
    return [v[0] for v in sorted(seen.values(), key=lambda v: len(v[0]["class t"]) - v[0]["free"])]


def solve(p, y, bound, nfev=400, low=-20):
    n = p.t.n
    r = least_squares(lambda z: p.every(z)[0], np.r_[np.clip(y[:n], low + 0.1, np.log(bound) - 1e-6), np.clip(y[n:], -59, 59)], lambda z: p.every(z)[1], xtol=1e-14, ftol=1e-14, gtol=1e-14, max_nfev=nfev, bounds=(np.r_[np.full(n, low), np.full(n, -60)], np.r_[np.full(n, np.log(bound)), np.full(n, 60)]))
    return 2 * r.cost, r.x


def main(labels, hidden, orbit, degree, seed, starts, steps, out, bound="0.35", nm="6", ny="4"):
    from generic_count_lib import Model

    key, t0 = os.environ["M13_SIZES"], time.time()
    ct = Count(Model(labels))
    x = orbits(ct, hidden, key)[int(orbit)]
    q = {"key": key, "orbit": int(orbit), "on": [ct.m.c.name[j] for j in x["zero"]], "degree": int(degree), "seed": int(seed), "class t": len(x["class t"])}
    f = Fit(labels, q, int(nm), int(ny), 0.45)
    p, n, res = f.p, f.n, q | {"points": []}
    arrays = [a for v in f.a.mass.values() for *_, a in v] + [a for _, a in f.a.tensors]
    base = [(a.i, a.c, a.e) for a in arrays]
    print(key, orbit, "vevs", n, "equations", p.ne, "of", len(x["class t"]), "terms", len(p.k), f"{time.time() - t0:.0f} s", flush=True)
    for s in range(int(starts)):
        rng = np.random.default_rng(1000 * int(seed) + s)
        c, y = solve(p, np.r_[np.log(rng.uniform(0.1, 0.9, n) * float(bound)), rng.uniform(-np.pi, np.pi, n)], float(bound))
        if c > 1e-18:
            print(s, f"no zero {c:.0e}", f"{time.time() - t0:.0f} s", flush=True)
            res["points"].append({"start": s, "cost": c})
            continue
        for a, b in zip(arrays, base, strict=True):                          # later terms belong to the point
            a.i, a.c, a.e = b
        z = y[:n] + 1j * y[n:]
        late = f.a.late(z)
        first = f.a.report(z)
        i0 = f.residual(y)[1]
        y1, c1, i1 = f.run(y, int(steps), False)
        r = f.a.report(y1[:n] + 1j * y1[n:])
        res["points"].append({"start": s, "cost": c, "y": y.tolist(), "free real directions": len(f.tangent(y)), "later masses": late, "report": first, "first": i0, "fitted y": y1.tolist(), "fitted": i1, "fitted cost": c1, "fitted report": r})
        w = lambda i: f"miss {i[0]:.2f} x {i[1]:.1f} m_S {i[2]:.0e} life {i[3]:.1f} top {i[4]:.2g}"  # noqa: E731
        print(s, "free", len(f.tangent(y)), "|", w(i0), "|", w(i1), "| vev", f"{r['largest vev']:.2f}", json.dumps(r["masses"]), json.dumps(r["yukawas"]), f"{time.time() - t0:.0f} s", flush=True)
        json.dump(res, open(out, "w"))
    json.dump(res, open(out, "w"))


if __name__ == "__main__":
    main(*sys.argv[1:])
