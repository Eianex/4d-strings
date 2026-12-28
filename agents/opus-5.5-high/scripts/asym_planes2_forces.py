# ruff: noqa: E501, E741
r"""The plane triangle and the one-loop test of the forces in all strings with exactly three families  (task asym-planes-2, part 8)

1. Colour, weak and "the rest" of the first A_n: the plane states are Q (3,2), (1,2) and (3b,1), one of each for every extra index, and Q (3b,1) (1,2) couples with eps.  Which hypercharges?
2. With one extra kind pair the running of 1/a_Y - 1/a_2 - (2/3)/a_3 is changed by c = -b_Y + b_2 + (2/3) b_3 per pair:  d and L pairs 0, u and e pairs -2, half-charged singlets -1/2, Q pairs +4, (1,2)_0 pairs +1, (3b,1)_(-1/6) pairs +1/2.
   (c of a pair is the sum over its two multiplets.)  At the string scale it must be (k_Y - 5/3) / a.  With the supersymmetric content it is 63.2 - 12 t, t = ln(M / M_Z) / 2 pi: zero at 2e16 GeV and negative above.  So a string without a pair of positive c fails (one loop, no string thresholds, superpartners near M_Z).
The program also solves the three equations with every extra multiplet at a free mass (linear program, error 0.3 in 1/a).
Run: python FILE SCAN2.json OUT.json
"""
import json
import re
import sys
from collections import Counter

import numpy as np
from asym_planes2_strings import String
from scipy.optimize import linprog

ALPHA = (98.36, 29.57, 8.45)                                           # 1/a_Y, 1/a_2, 1/a_3 at M_Z
B = (11., 1., -3.)
NAMES = {"Q": ("(3,2)", 1), "u": ("(3b,1)", -4), "d": ("(3b,1)", 2), "e": ("(1,1)", 6), "L or H_d": ("(1,2)", -3), "H_u": ("(1,2)", 3)}


def gain(name):
    """c of one multiplet."""
    return float(np.array([-1, 1, 2 / 3]) @ shifts(name))


def shifts(name):
    """(b_Y, b_2, b_3) of ONE multiplet."""
    rep, y = NAMES.get(name.strip("~"), (None, None))
    if rep is None:
        rep, y = name.strip("~").split(" ")
    d3, d2 = (3 if "3" in rep else 1), (2 if ",2" in rep else 1)
    return np.array([d3 * d2 * (float(y) / 6)**2, d3 / 2 * (d2 == 2), d2 / 2 * (d3 == 3)])


def joined(kY, extra):
    """Some 1/a = x at M = 5.27e17 g GeV (g^2 = 4 pi / x) with every extra multiplet at any mass between M_Z and M?  extra = {name: number of multiplets beyond the families and one Higgs pair}.
    Returns the largest x >= 1 (perturbative) or None."""
    B0 = np.array(B)
    S = np.array([shifts(a) for a in extra]).reshape(-1, 3)
    for x in (40, 30, 25, 20, 16, 13, 10, 8, 6, 5, 4, 3, 2.5, 2, 1.5, 1):
        t = np.log(5.27e17 * (4 * np.pi / x)**.5 / 91.19) / 2 / np.pi
        rhs = np.array(ALPHA) - t * B0 - x * np.array([kY, 1, 1])
        if not len(S):
            if np.abs(rhs).max() < .3:
                return float(x)
            continue
        r = linprog(np.zeros(len(S)), A_ub=np.vstack([S.T, -S.T]), b_ub=np.r_[rhs + .3, -rhs + .3], bounds=[(0, n * t) for n in extra.values()])
        if r.status == 0:
            return float(x)
    return None


if __name__ == "__main__":
    scan = json.loads(open(sys.argv[1]).read())
    tri, res = Counter(), []
    for case, kinds in scan.items():
        for j, s in enumerate(kinds):
            for z in s["sol"]:
                if z["miss"]:
                    continue
                S = String(case, s["x"], z["w"])
                U = {a: sum(v[2] < 0 for v in t) for a, t in S.st.items()}
                pl = tuple(sorted(a for a, n in U.items() if n and a != "N" and a.strip("~") != "e" and not re.match(r"~?\(1,1\)", a)))
                tri[case.split()[0], pl] += 1
                n = {a: len(v) for a, v in S.st.items() if a != "N"}
                fam = {"Q": 3, "u": 3, "d": 3, "e": 3, "L or H_d": 4, "H_u": 1}
                extra = {a: 3 * k - fam.get(a, 0) for a, k in n.items() if 3 * k > fam.get(a, 0) and np.abs(shifts(a)).max() > 0}
                helps = {a: k for a, k in extra.items() if gain(a) > 1e-6}
                res.append({"case": case, "kind": j, "kY": z["kY"], "w": z["w"], "confining": S.confine, "mirror Q": n.get("~Q", 0), "extra": extra, "helps": helps, "joined at 1/a": joined(z["kY"], extra)})
    print("plane states with colour or weak charge:")
    for k, v in sorted(tri.items()):
        print(" ", k, v)
    ok = [r for r in res if r["confining"] != "none"]
    print("exact hypercharges", len(res), " with a mirror Q", sum(r["mirror Q"] > 0 for r in res), " without helping multiplet", sum(not r["helps"] for r in res), " of these the forces join in", sum(not r["helps"] and r["joined at 1/a"] is not None for r in res))
    print("whole or confinable charges", len(ok), " without helping multiplet", sum(not r["helps"] for r in ok), " forces can join in", sum(r["joined at 1/a"] is not None for r in ok))
    for k, v in sorted(Counter((r["case"], r["kind"], r["kY"], r["joined at 1/a"], r["confining"]) for r in ok if r["joined at 1/a"] is not None).items()):
        print("  joined", k, v)
    print("  not joined", sorted(Counter((r["case"], r["kind"], r["kY"]) for r in ok if r["joined at 1/a"] is None and r["kY"] < 4).items()))
    with open(sys.argv[2], "w") as fh:
        json.dump({"triangle": {f"{a} {b}": n for (a, b), n in tri.items()}, "strings": res}, fh)
