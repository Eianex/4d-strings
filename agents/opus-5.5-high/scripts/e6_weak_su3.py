"""Can neutral vevs break the weak SU(3) of the valleys of P, P2 and P3, in every reading?

For each reading of the Standard Model (e6_fi_readings.readings) with three net families: neutral
chiral scalars, those that break the simple factor that contains the weak SU(2), and the largest
D-flat set with the Fayet-Iliopoulos term, sum w q = -Tr q, w >= 0 (linear programs on the charges
only). A field outside it cannot have a vev without a cost of order g^2 in the D-terms. The U(1)
charges that all the D-flat neutral vevs leave unbroken are counted, Y included.
    python e6_weak_su3.py DIR        needs DIR/TAG/{child,soft}.pkl and result.json
"""

import json
import sys
from collections import Counter
from pathlib import Path

import e6_fi_331 as f3
import e6_fi_readings as fr
import e6_models_p23 as p23
import numpy as np
from scipy.optimize import linprog

OUT = Path(__file__).resolve().parents[1] / "data" / "e6_weak_su3.json"


def flat(q, t):
    """Mask of the fields that are on in some solution of sum w q = -t, w >= 0."""
    on = np.zeros(len(q), bool)
    while not on.all():
        r = linprog(-(~on).astype(float), A_eq=np.r_[q.T, [np.zeros(len(q))]],
                    b_eq=np.r_[-t, 0], bounds=(0, 99), method="highs")
        if r.status or not (new := (r.x > 1e-7) & ~on).any():
            break
        on |= new
    return on


def main():
    folder, out = sys.argv[1], {}
    for tag in ("P", "P2", "P3"):
        name = p23.TAGS[tag]
        c, mod, x = fr.load(folder, name)
        s, roots = x.s, fr.gauge_roots(c, mod)
        found, _ = fr.readings(c, mod, s, roots)
        idx = [i for t in x.terms for i in t]
        # bulk chiral fields of (0, 0), plus the brane scalars
        q = np.array([s.S[i]["q"] for i in idx] + [z["q"] for z in s.S if z["a"] % 2 == 0
                                                   and np.abs(z["q"]).max() > 1e-9])
        brane, rows = np.arange(len(q)) < len(idx), Counter()
        for _, _, size, _, e in found:
            col, iso, y = f3.charges(q, e)
            n = ~(col | iso | y)
            weak = np.linalg.solve(c.gi, e[3]) / 2
            fac = next(z for z in fr.factors(roots, c.gi) if any(np.allclose(weak, r) for r in z))
            for what, use in (("brane", n & brane), ("brane and bulk", n)):
                qq = q[use]
                on = flat(qq, s.trace)
                brk = np.abs(qq @ c.gi @ fac.T).max(1) > 1e-6
                left = 14 - 3 - np.linalg.matrix_rank(qq[on], 1e-6) if on.any() else 11
                rows["SU(3)" if size == 6 else "SU(2)", what, int(use.sum()), int(on.sum()),
                     int(brk.sum()), int((brk & on).sum()), int(left)] += 1
        out[tag] = [dict(zip(("weak factor", "fields", "neutral", "D-flat", "break the factor",
                              "both", "U(1) left with Y", "readings"), (*k, v), strict=True))
                    for k, v in sorted(rows.items())]
        print(tag)
        for z in out[tag]:
            print("  ", z, flush=True)
    OUT.write_text(json.dumps(out, indent=1) + "\n")


if __name__ == "__main__":
    main()
