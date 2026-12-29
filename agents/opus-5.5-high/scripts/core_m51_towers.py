# ruff: noqa: E501, E741
r"""CORE-23, point 4: the left states of M51 class by class, counted level by level as in core_invariant (free towers)  (R11140-R11159).

Class (a, b) = everything that E8 x E8 joins to the momenta of the sector g^a h^b.  In one E8: number of states with charge in E8 + a V + b U, times eight free vibrations.
If the numbers are c x product of free towers of steps D / 6, the exponents depend only on gcd(level, 6).      python core_m51_towers.py
"""
import json
from collections import Counter, defaultdict
from fractions import Fraction as F

import numpy as np
from core_families import E8, ROOT8, whole
from core_invariant import product_form, towers
from core_level2_best import reading
from core_level2_orders import load, rep
from core_level2_scan import components


def series(v):
    """{energy p^2 / 2: states} of one E8 + v with eight free vibrations, complete up to the energy returned."""
    while True:
        x = ROOT8 @ v
        if x.max() <= 1 + 1e-9:
            break
        v = v - ROOT8[int(x.argmax())]
    top = (np.sqrt(10) - np.sqrt(v @ v))**2 / 2 - 1e-6                    # E8 is listed up to norm 8; the next shell is norm 10
    n = ((E8 + v)**2).sum(1) / 2
    c = Counter(round(float(y) * 72) for y in n[n < top])
    assert max(abs(float(y) * 72 - round(float(y) * 72)) for y in n[n < top]) < 1e-6
    osc = [1, 8, 44, 192, 726]
    out = Counter()
    for y, m in c.items():
        for k, o in enumerate(osc):
            if y / 72 + k < top:
                out[F(y, 72) + k] += m * o
    return dict(sorted(out.items())), top


def main():
    S, ch, M = load(json.load(open("../data/core_families_h.json"))[271])
    A, B, W, g, lab = reading(S, M)
    c = components(lab, g)
    where = defaultdict(list)
    for f in "Qud":
        for i in c[f]:
            for b in range(3):
                d = (M.P[i] - M.a[i] * S.v - b * S.U.ravel()).reshape(3, 8)
                if all(whole(ROOT8 @ d[k]).all() for k in (0, 1)):
                    where[int(M.a[i]), b].append(f"{f}{i}")
                    break
            else:
                raise AssertionError
    print("quarks (not mirrors) by class (a, b):", dict(where))
    for a in range(4):
        for b in range(3):
            res = []
            for k in (0, 1):
                s, top = series(a * S.V[k] + b * S.U[k])
                e0 = min(s)
                n = int((top - float(e0)) * 6)
                num = [s.get(e0 + F(j, 6), 0) for j in range(n + 1)]
                assert sum(num) == sum(s.values()), "levels are not in sixths"
                _, _, x = product_form(s, F(1, 6), n)
                try:
                    t = {str(q): y for q, y in towers(x).items()} if n > 5 and all(y.denominator == 1 for y in x) else None
                except AssertionError:
                    t = None
                res.append((str(e0 - F(1, 3)), num[:7], "towers by step" if t else "no towers", t or [str(y) for y in x[:6]]))
            print((a, b), "quarks" if (a, b) in where else "", "| lowest energy of each block", *res, sep="\n      ")
    print("example of representations:", {i: rep(S, M.P[i]) for i in c["Q"]})


if __name__ == "__main__":
    main()
