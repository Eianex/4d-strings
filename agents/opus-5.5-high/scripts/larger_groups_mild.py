"""How far below M_s must two types of pairs lie? (local-larger-groups; not part of the criterion)

For each pair of tuned types: least t such that both masses are >= M_s e^-(2 pi t), the three forces
meet within 0.5 in 1/alpha, superpartners at 1-10 TeV, everything else (also the types whose mass
matrix is not full at k <= 4) at M_s. Printed: M_s / least mass.
Run: PYTHONPATH=CHECK_SCRIPTS python FILE FORCES SIBLINGS_TABLE
"""

import itertools
import json
import sys
from fractions import Fraction as Fr
from math import exp, log, pi

import e6_dot_three_forces as f
import numpy as np
import z3xz6_sib_forces as fo
from scipy.optimize import linprog


def ratio(r):
    ty = fo.setup(r)
    lev = [float(a) for a in (*r["levels"], Fr(r["kY"]).limit_denominator(36))]
    susy = [float(sum(d[i] for d in f.SPART.values())) for i in range(3)]
    out = []
    for c in itertools.combinations(ty, 2):
        a = np.array([susy, *([float(z) for z in ty[t]["db"]] for t in c)]).T
        best = (9e9,)
        for x in fo.XS[::2]:
            m = f.ms(x)
            b = f.INV - f.SM * log(m / f.MZ) / 2 / pi - np.array(lev) * x
            z = np.zeros((3, 1))
            s = linprog(
                [0, 0, 0, 1],
                np.vstack([np.hstack([a, z]), np.hstack([-a, z]), [0, 1, 0, -1], [0, 0, 1, -1]]),
                np.r_[b + 0.5, 0.5 - b, 0, 0],
                bounds=[(log(m / 1e4) / 2 / pi, log(m / 1e3) / 2 / pi),
                        *((0, log(m / ty[t]["floor"]) / 2 / pi) for t in c), (0, None)],
            )  # fmt: skip
            if s.status == 0 and s.x[3] < best[0]:
                best = (
                    float(s.x[3]),
                    round(float(x), 1),
                    [f"{m * exp(-2 * pi * u):.1e}" for u in s.x[1:3]],
                )
        if best[0] < 1e9:
            out.append((round(exp(2 * pi * best[0]), 1), c, *best[1:]))
    return sorted(out)


def main(forces, table):
    rows = [json.loads(t) for t in open(forces, encoding="utf8")]
    good = [(r["row"], r) for r in rows if not r["fails"]]
    good += [
        ("clean", r) for r in json.load(open(table, encoding="utf8"))["rows"] if not r.get("fails")
    ]
    for n, r in good:
        print(n, r["model"], round(r["kY"], 3), r["extras"], ratio(r)[:4], flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
