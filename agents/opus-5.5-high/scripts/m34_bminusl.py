# ruff: noqa: E501, E741
"""Check while integrating m34-base: is every way of breaking baryon number closed in M34 while B + L is exact?  (integration 55, R10421 and R10430)

u d d L H_u has B = -1 and L = +1, so B + L = 0: that symmetry does not see it.  Least number of even neutral values, with 85 and 198 off, that selection rules ask for.
Control: uude and QQQL under the same conditions must never appear.   Run: python m34_bminusl.py OUT.json       (about one minute)
"""
import itertools
import json
import sys
from collections import Counter

from m34_bl import PAIR, charge
from m34_engine import load
from m34_light import other
from m34_orders import Terms, fields, neutral


def main(path, top=6):
    s, odd = load()
    on = [i for i in neutral(s, odd) if i not in PAIR]
    T = Terms(s, on, 3, [s.colour, s.weak])
    b, _ = charge(s, odd)
    f = lambda n, p=1: fields(s, n, odd, p)                               # noqa: E731
    Q, Qd, u, d, e, L, H = f("Q"), f("Qd"), f("u"), f("d"), f("e"), f("L"), f("Hu+", 0)
    d2, d3, u2 = other(s, d, ("3b", 1, 2), (1, -1), 0), other(s, d, ("3b", 1, 2), (0, 1), 0), other(s, u, ("3b", 1, -4), (1, -1), 0)
    Q2, Q3 = other(s, Q, ("3", 2, 1), (-1, 1), 1), other(s, Qd, ("3", 2, 1), (0, -1), -1)
    sets = {"u d d L H_u": [(i, d2[j], d3[k], l, h) for i in u for j, k in itertools.product(d, d) if j != k for l in L for h in H],
            "u u d e": [(i, u2[j], d3[k], l) for i, j in itertools.permutations(u, 2) for k in d for l in e],
            "Q Q Q L": [(i, Q2[j], Q3[k], l) for i in Q for j in Q for k in Qd for l in L]}
    res = {"values allowed": len(on), "largest number of values": top}
    for n, F in sets.items():
        o = Counter(T.order(x, top) for x in F)
        best = min(F, key=lambda x: T.order(x, 3))
        res[n] = {"B + L": sorted({round(float(sum(b[i] for i in x)), 3) for x in F}), "field choices by least order (99 = none)": {str(k): v for k, v in sorted(o.items())}}
        if min(o) < 99:
            res[n]["example"] = {"fields": [int(i) for i in best], "values": [int(i) for i in min(T.coupled(best, top, first=True).items())[1][0]]}
    json.dump(res, open(path, "w"), indent=1)
    print(json.dumps(res, indent=1))


if __name__ == "__main__":
    main(sys.argv[1])
