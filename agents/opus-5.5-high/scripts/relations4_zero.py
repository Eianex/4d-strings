# ruff: noqa: E402, E501, I001
r"""Zero of F and D of the 42-vev set of M15 with its exact coefficients to degree 6 (task relations-4, part 4).

W to degree TOP: cubic and quartic terms exact, those of degree 5 and 6 of data/relations4_3D9BBDB6B447_coefficients.json, zeros of coefficient_rule to degree 8; the rest drawn, or left out with 'none'.  Equations that start later are not in it (relations4_count.py: 17 of the 28).
Run: python FILE LABELS.pkl FIELDS.pkl CACHE.json ZERO.json TOP SEEDS STARTS OUT.json ['none']
"""

import json
import sys

import m1_m4_vacuum as mv
import m4_exact_zero as ez  # before controlled_sets_zero, which puts a table without coefficients in the place of mv.Exact

EXACT = mv.Exact
import controlled_sets_zero as cz  # noqa: E402
import mpmath as mp
import numpy as np
import relations4_exact as rx

rx.register()


def problem(labels, on, top, seed, fields, cache):
    mv.Exact = EXACT
    p = ez.problem(labels, on, seed, fields, cache, top)
    p.__class__ = type("Z", (cz.Zero,), {})
    p.known = np.array(p.known, bool)
    return p


def find(labels, fields, cache, zero, top, seeds, starts, out, none=""):
    z = json.load(open(zero))
    log0 = np.array(z["draws"][0]["then"][-1]["vevs"])[:, 0]
    res = {"key": z["key"], "on": z["on"], "unknown terms": none or "drawn", "points": []}
    for seed in range(int(seeds)):
        p = problem(labels, z["on"], int(top), 1 + seed, fields, cache)
        if none:
            p.w = p.known.astype(float)
        n, rng, cost, got = p.t.n, np.random.default_rng(seed), [], None
        for s in range(int(starts)):
            ok, c, y = cz.start(p, 0.45, 0, 400, np.r_[log0 + 0.3 * (s % 4) * rng.normal(size=n), rng.uniform(-np.pi, np.pi, n)])
            cost.append(float(f"{c:.0e}"))
            if ok:
                y = p.small(y, 60)
                V, y = p.sharp(y) if len(set(p.r[p.w > 0].tolist())) == p.ne else (mp.mpf(c), y)      # an equation without a known term: sum of squares of the others, double precision
                if got is None or y[:n].max() < got[0]:
                    got = y[:n].max(), y, V
        o = {"seed": seed, "costs": cost, "equations": p.ne, "terms known, unknown": [int(p.known.sum()), int((~p.known).sum())], "misfit": float(p.worst), "terms by degree": {f"{a} {b}": int(v) for (a, b), v in sorted(p.stat.items())}}
        if got:
            _, y, V = got
            o |= {"V": mp.nstr(V, 4), "largest": float(np.exp(y[:n].max())), "median": float(np.median(np.exp(y[:n]))), "series": cz.series(p, y), "flat": p.flat(y), "vevs": [[float(y[i]), float(y[n + i])] for i in range(n)]}
        res["points"].append(o)
        print({k: v for k, v in o.items() if k != "vevs"}, flush=True)
        json.dump(res, open(out, "w"))


if __name__ == "__main__":
    find(*sys.argv[1:])
