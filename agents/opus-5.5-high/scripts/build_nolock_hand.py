# ruff: noqa: E501, E731, E741
"""build-nolock, part by hand (report build-nolock.md, section A)

doors   : right energy of the only dangerous class in every sector of s x turn, for the turns (1,1,2)/6 and (1,2,3)/6
forces  : one loop, no superpartners: known particles below MR; SU(4) x SU(2)L x SU(2)R above; content = extra Weyl (6,1,1), extra (4,1,2) pairs, ...; where the three meet and the miss at the string
"""
import itertools
import math
import sys
from fractions import Fraction as Fr

W = 2 * math.pi
A = (59.01, 29.59, 8.45)                                                   # 1/alpha of hypercharge (5/3), weak, colour at 91.19 GeV
SM = (41 / 10, -19 / 6, -7.)
MS = 5e17


def doors():
    from build_notachyon import energy
    for nm, t in (("(1,1,2)/6", (1, 1, -2)), ("(1,2,3)/6", (1, 2, -3))):
        for a in range(4):
            e = energy(tuple(Fr(a * x, 6) for x in t))
            print(f"turn {nm} sector {a}: class of s needs p^2 = {2 + 2 * e['O']}", "open" if e["O"] < 0 else "closed")


def above(n6=0, n4=0, dl=0, dr=0, s4=1):
    """b of SU(4), SU(2)L, SU(2)R; n6 Weyl (6,1,1), n4 Weyl pairs (4,1,2) + mirror, dl / dr Weyl doublets of either force, s4 scalars (4,1,2)"""
    return (-44 / 3 + 4 + s4 / 3 + n6 * 2 / 3 + n4 * 4 / 3, -22 / 3 + 4 + 1 / 3 + dl / 3, -22 / 3 + 4 + 1 / 3 + s4 * 2 / 3 + n4 * 8 / 3 + dr / 3)


def run(MR, M, b):
    a = [x - s / W * math.log(MR / 91.19) for x, s in zip(A, SM, strict=True)]
    r = 5 / 3 * a[0] - 2 / 3 * a[2]                                         # 1/alpha_Y = 1/alpha_R + (2/3) / alpha_4
    return [x - y / W * math.log(M / MR) for x, y in zip((a[2], a[1], r), b, strict=True)]


def forces():
    grid = [10**(x / 50) for x in range(200, 885)]
    for nm, c in (("least", {}), ("two eights (2R,8) light above MR", {"dr": 16}), ("one eight pair of doublets, half of them", {"dr": 8}),
                  *((f"{n} Weyl (6,1,1)", {"n6": n}) for n in (2, 3, 4, 6, 8, 10)), *((f"{n} (6,1,1) and the eights", {"n6": n, "dr": 16}) for n in (0, 2, 4, 6, 8)),
                  *((f"{n} (6,1,1), {k} pairs (4,1,2)", {"n6": n, "n4": k}) for n in (0, 4) for k in (1, 2))):
        b = above(**c)
        g = min(((max(r) - min(r)) / 2, MR, r) for MR in grid if MR < MS for r in [run(MR, MS, b)])
        m = min(((max(r) - min(r)) / 2, M, MR) for MR in grid[::3] for M in grid[::3] if M > MR for r in [run(MR, M, b)])
        print(f"{nm:44s} b {b[0]:.1f} {b[1]:.1f} {b[2]:.1f} | at the string: half spread {g[0]:.2f}, MR {g[1]:.1e}, 1/alpha {[round(x, 1) for x in g[2]]} | meet by themselves at {m[1]:.0e} (spread {m[0]:.2f}, MR {m[2]:.0e})")


if __name__ == "__main__":
    {"doors": doors, "forces": forces}[sys.argv[1]]()
