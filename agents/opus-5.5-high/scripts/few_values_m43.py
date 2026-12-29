# ruff: noqa: E501, E741
r"""M43: sets with few free scales that keep D = 0 (roots too) and no lonely F term, tried against the forces and the proton  (task m42-few-values, step 3)

Sets: few_values_ilp.Few with the asked hidden groups whole and a fixed number of values n = R + FREE; the cost of every field is drawn anew (seeds), so that different sets of the same size come out; every pair must have a mass by charges.
Sizes: m43_proton.ascend (masses free by a factor 3, gauginos and higgsinos at 3 TeV through M43_GAUGINO, M43_HIGGSINO), the same aim and bounds as m43-proton.
Run: M43_GAUGINO=3000 M43_HIGGSINO=3000 python FILE OUT.json WINDOW.json log10_m_S WHOLE(4 | 1,4 | -) DEG FREE_MIN FREE_MAX SEEDS SECONDS
"""
import json
import sys
import time

import numpy as np
from few_values_ilp import Few
from guarded_build_sets import Fields, recentre
from m43_proton import Bound, Couplings, String, ascend, record


def rank_of(F, S):
    """Largest rank of the fields allowed to be on."""
    return int(np.linalg.matrix_rank(S.M.P[F.C], tol=1e-6))


if __name__ == "__main__":
    a, t0, res, seen = sys.argv, time.time(), [], set()
    S, ms = String(a[2]), 10**float(a[3])
    whole = [] if a[4] == "-" else [int(i) for i in a[4].split(",")]
    M, base = S.M, None
    F = Few(M, Fields(M, S.odd), S.odd, whole, deg=int(a[5]), off=S.kill)
    first = F.least(limit=60)
    print("least", {k: v for k, v in first.items() if k != "X"}, round(time.time() - t0), flush=True)
    R, rows = rank_of(F, S), len(F.rows)
    for free in range(int(a[6]), int(a[7]) + 1):
        del F.rows[rows:], F.lo[rows:], F.hi[rows:]
        F.add(dict.fromkeys(range(F.n), 1), -np.inf, R + free)
        for seed in range(int(a[8])):
            if time.time() - t0 > float(a[9]):
                break
            rng = np.random.default_rng([free, seed])
            z = F.least(cost=dict(enumerate(rng.uniform(-1., 1., F.n))), limit=15)
            if z["X"] is None:
                print(free, seed, "no set", z["status"], flush=True)
                if z["status"] == 2:
                    break
                continue
            on = sorted(z["X"])
            if tuple(on) in seen:
                continue
            seen.add(tuple(on))
            X = recentre(M, on)
            if X is None:
                continue
            K = Bound(S, on, 5)
            bare_ = sum(s[3] is None for s in K.at(np.clip(np.array([X[f] for f in on]), 1e-8, 6)))
            o = {"seed": seed, "values": len(on), "free scales": len(on) - int(np.linalg.matrix_rank(M.P[on], tol=1e-6)), "on": on, "pairs without a mass by charges": bare_,
                 "F equations with two terms or more": sum(any(set(m) <= set(on) for m in l) for l in F.F.values())}
            if not bare_:
                b = ascend(M, on, K, Couplings(S, on, 5), S.kY, ms, 3., steps=60, weight=.3)
                o |= {"top share": K.share(b[3])[0]} | record(S, on, b, ms, 5)
            res.append(o)
            print(free, seed, o["values"], "free", o["free scales"], "massless", bare_, "F", o["F equations with two terms or more"], o.get("values above 1e-6, free scales"), o.get("error (free 1, 3, 10)"), o.get("violations, factors (M_d floor, exchange QQQL, exchange uude, direct)"), round(time.time() - t0), flush=True)
            json.dump({"least": first | {"X": None}, "sets": res}, open(a[1], "w"), separators=(",", ":"), default=float)
