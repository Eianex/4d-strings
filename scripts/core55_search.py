"""core-55 (R903): F- and D-flat vacua of P50a / P50b by cancellation between terms.

Supports = the FI singlet S0 plus the union of 1-4 random catalogue terms (p = 0). Screens
(core-51 R863): Cartan D-flatness with the FI term, no Gale coloop, no non-vev singlet X with a
single linear term, the count rank(N) + #X <= dim of the invariant torus, and no accidental
R-symmetry on the support. Survivors go to core_fiftyfive.solve (4 starts, fixed seeds).

    python scripts/core55_search.py P50a 6 3000 local/core55/union_P50a_d6.json H 0 [seed]

args: model, catalogue degree, number of draws, output json, rules (H or R), pmax of the
Phi Phibar dressings in W (0: singlet sector only; A, B then flat), seed.
"""

import json
import sys
import time
from collections import Counter

import numpy as np

from strings4d import core_fiftyfive as m
from strings4d import core_fiftyone as c51


def main(name, dmax, n, out, rules, pmax, seed=55):
    cx = m.ctx(name)
    cat = m.catalogue(cx, dmax, rules=rules)
    var = cat["var"]
    s0 = next(i for i, (f, _) in enumerate(var) if f in {x.idx for x in cx.vf["S0"]})
    terms = [t for t, ps in cat["terms"] if 0 in ps]
    rng = np.random.default_rng(seed)
    stats, res, seen = Counter(), [], set()
    t0 = time.time()
    for _ in range(n):
        k = int(rng.integers(1, 5))
        sup = {s0}
        for j in rng.choice(len(terms), k, replace=False):
            sup |= {int(x) for x in terms[j]}
        sup = tuple(sorted(sup))
        if sup in seen:
            continue
        seen.add(sup)
        if not m.d_flat(cx, sup, var)["feasible"]:
            stats["dflat_fail"] += 1
            continue
        g = c51.gale_screen(sup, cat, dmax)
        if g["coloops"]:
            stats["coloop"] += 1
            continue
        if g["single_linear"]:
            stats["single_linear"] += 1
            continue
        wt = np.array([[float(x) for x in var[v][1]] for v in sup])
        torus = len(sup) - int(np.linalg.matrix_rank(wt))
        nx = len(g["lin_counts"])
        if g["rank"] + nx > torus:
            stats["count"] += 1
            continue
        if c51.r_symmetry(sup, cat, dmax)["exists"]:
            stats["rsym"] += 1
            continue
        stats["pass"] += 1
        W = m.superpotential(sup, cat, seed=0, pmax=pmax)
        runs = m.solve(W, eps_fi=0.2, seed=len(res), tries=4)
        if not runs:
            stats["overflow"] += 1
            continue
        best = min(runs, key=lambda v: v["resid"])
        tv = m.term_values(best, W)
        rec = {"support": sup, "fields": [var[v][0] for v in sup], "resid": best["resid"],
               "converged": bool(best["converged"]), "max_s": best["max_abs_s"],
               "min_s": best["min_abs_s"], "max_term": float(tv.max()) if tv.size else 0.0,
               "n_terms": g["n_terms"], "nx": nx, "rank": g["rank"], "torus": torus,
               "A": [best["A"].real, best["A"].imag], "B": [best["B"].real, best["B"].imag],
               "s": {str(k): [v.real, v.imag] for k, v in best["s"].items()}}
        res.append(rec)
        if rec["converged"]:
            stats["converged"] += 1
        print(len(res), sup, f"{best['resid']:.2e} maxs {best['max_abs_s']:.3f} "
              f"mins {best['min_abs_s']:.2e} maxterm {rec['max_term']:.2e} nt {g['n_terms']} "
              f"nx {nx} rk {g['rank']} torus {torus}", flush=True)
        if len(res) % 10 == 0:
            json.dump({"stats": dict(stats), "res": res}, open(out, "w"))
    json.dump({"stats": dict(stats), "res": res, "seconds": time.time() - t0}, open(out, "w"))
    print(dict(stats), time.time() - t0)


if __name__ == "__main__":
    a = sys.argv
    main(a[1], int(a[2]), int(a[3]), a[4], a[5], int(a[6]), int(a[7]) if len(a) > 7 else 55)
