"""What a light weak triplet does to the one-loop couplings of the best two models of
z3xz6-siblings: least miss (as in z3xz6_sib_forces.py) with the triplet at a FIXED mass and zero,
one or two other types with a free mass, everything else at M_s.
Run: python FILE TABLE
"""

import itertools
import json
import sys
from fractions import Fraction as Fr
from math import log, pi

import e6_dot_three_forces as f
import numpy as np
import z3xz6_sib_forces as sf

T = "(0, 0, 2, 0)"
MASS = [1e3, 1e4, 1e6, 1e8, 1e10, 1e11, 1e12, 1e13, 1e14, 1e15, 1e16, 1e17]


def main(table):
    rows = json.load(open(table, encoding="utf8"))
    rows = rows["rows"] if isinstance(rows, dict) else rows  # the table stored in data/
    for model in (["A6", 0, 0], ["A6", 1, 2]):
        r = next(r for r in rows if r["model"] == model and r["kY"] == 3.33333)
        ty = sf.setup(r)
        lev = 2, 2, Fr(10, 3)
        free = [t for t in ty if t != T]
        for n in range(3):
            line = []
            for mt in MASS:
                best = (9e9,)
                for c in itertools.combinations(free, n):
                    k = {t: {**ty[t], "light k": None} for t in c}
                    for x in np.arange(5, 16, 0.5 if n == 2 else 0.25):
                        inv = f.INV
                        # the triplet alone: b2 rises by 2 between its mass and M_s
                        f.INV = inv - np.array([0, 2, 0]) * log(f.ms(x) / mt) / 2 / pi
                        try:
                            m = sf.miss(lev, k, c, [x])
                        finally:
                            f.INV = inv
                        if m[0] < best[0] - 1e-6:
                            best = (*m, c)
                line.append((f"{mt:.0e}", round(best[0], 2), best[3]))
                if n == 2 and mt in (1e3, 1e14):
                    print("    example, triplet at", f"{mt:.0e}", best[1:3])
            print(
                model,
                "free types besides the triplet:",
                n,
                "| (triplet mass, miss, types)",
                line,
                flush=True,
            )


if __name__ == "__main__":
    main(*sys.argv[1:])
