"""One-loop forces of readings 5 and 12 (task rank12-order2): how many copies have to be light?

Content after the breaking at the D-flat point that keeps the u^c of the cubic top coupling
(rank12-check, 0f6abb10; the breaking always eats the same 54 fields, whatever the point): extra
pairs 2 Q, 1 u, 6 d, 21 L (one more L pair is the Higgs), 1 e, one octet, two weak triplets.
Same formulas as rank12_forces.py. A copy is `tuned` if its mass is below M_s / 30; the other copies
are at M_s (strict) or anywhere in [M_s / 30, M_s] (loose), each with its own mass. For every number
of tuned copies the least miss over the choices of copies, x = 1/alpha_st and the superpartner
mass; `miss` is the largest difference of 1/alpha at M_s (0: exact fit).
Run: python FILE OUT.json
"""

import itertools
import json
import sys
from math import log, pi
from pathlib import Path

import e6_dot_three_forces as f
import numpy as np
from scipy.optimize import linprog

KINDS = {"Q": (2, f.pair(3, 2, 1), 2.5e3), "u": (1, f.U, 2.5e3), "d": (6, f.D, 2.5e3),
         "L": (21, f.L, 1e3), "e": (1, f.E, 1e3), "octet": (1, f.OCT, 2.5e3),
         "triplet": (2, f.TRI, 1e3)}
B = np.array([[float(u) for u in d] for _, d, _ in KINDS.values()])
N = np.array([n for n, *_ in KINDS.values()])
FLOOR = np.array([m for *_, m in KINDS.values()])
SUSY = np.array([float(sum(d[i] for d in f.SPART.values())) for i in range(3)])
K = np.array([2, 2, 10 / 3])
XS = np.arange(2, 36, .25)


def fit(tuned, loose, top):
    """(miss, x, superpartner mass, sum of logs by kind) for a number of tuned copies per kind."""
    best, tuned = (9.,), np.array(tuned)
    for x in XS:
        m = f.ms(x)
        r = f.INV - f.SM * log(m / f.MZ) / 2 / pi - K * x
        win = log(30) / 2 / pi
        lo = tuned * win * (tuned > 0)
        hi = tuned * np.log(m / FLOOR) / 2 / pi + (N - tuned) * win * loose
        a = np.vstack([SUSY, B]).T
        s = linprog([0] * 8 + [1], np.block([[a, -np.ones((3, 1))], [-a, -np.ones((3, 1))]]),
                    np.concatenate([r, -r]), bounds=[(log(m / top) / 2 / pi,
                                                      log(m / 2.5e3) / 2 / pi),
                                                     *zip(lo, hi, strict=True), (0, None)])
        if s.status == 0 and s.x[8] < best[0] - 1e-9:
            best = s.x[8], x, m * np.exp(-2 * pi * s.x[0]), s.x[1:8]
    return best


def main(path):
    out = {}
    for loose, top in itertools.product((0, 1), (1e4, 1e12)):
        rows = []
        for n in range(5):
            res = []
            for c in itertools.product(*[range(min(n, k) + 1) for k in N]):
                if sum(c) == n:
                    res.append((*fit(c, loose, top), c))
            res.sort(key=lambda t: (t[0], t[-1]))
            miss, x, susy, t, c = res[0]
            m = f.ms(x)
            rows.append({"tuned copies": n, "least miss": round(float(miss), 3),
                         "which": {k: j for k, j in zip(KINDS, c, strict=True) if j},
                         "1/alpha_st": float(x), "superpartners GeV": f"{susy:.1e}",
                         "geometric mean mass GeV": {k: f"{m * np.exp(-2 * pi * u / j):.1e}"
                                                     for k, j, u in zip(KINDS, c, t, strict=True)
                                                     if j},
                         "choices with miss < 0.01": int(sum(q[0] < .01 for q in res)),
                         "choices with miss < 0.5": int(sum(q[0] < .5 for q in res)),
                         "choices": len(res)})
            print("loose" if loose else "strict", f"{top:.0e}", rows[-1], flush=True)
            if miss < 1e-6:
                break
        out[f"{'loose' if loose else 'strict'}, superpartners below {top:.0e} GeV"] = rows
    rng, draws = np.random.default_rng(6490), []
    for _ in range(20000):                                      # no tuning: random natural masses
        u = [rng.uniform(0, log(30), n).sum() / 2 / pi for n in N]
        su, val = np.exp(rng.uniform(log(2.5e3), log(1e4))), 9.
        for x in XS[XS > 5]:
            m = f.ms(x)
            r = f.INV - f.SM * log(m / f.MZ) / 2 / pi - K * x - SUSY * log(m / su) / 2 / pi - u @ B
            val = min(val, np.abs(r).max())
        draws.append(val)
    out["20000 random draws, all copies in [M_s / 30, M_s], superpartners 2.5-10 TeV"] = {
        "miss, percentiles 1, 10, 50, 90": [round(float(q), 2) for q in np.percentile(
            draws, [1, 10, 50, 90])],
        "share with miss < 0.5 and < 1": [round(float(np.mean(np.array(draws) < c)), 4)
                                          for c in (.5, 1)]}
    print(list(out.values())[-1])
    Path(path).write_text(json.dumps(out, indent=1) + "\n", encoding="utf8", newline="\n")


if __name__ == "__main__":
    main(sys.argv[1])
