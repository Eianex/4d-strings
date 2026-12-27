# ruff: noqa: E501
"""Best imaginable miss of the forces in content 28 (a2cubed-28-joint): every pair has the mass v^n of its lowest order n with
ANY of the 67 even fields, coefficient 1, and sextet, weak triplet, d and L pairs may be made lighter at will. One loop plus
the two-loop shift of a2cubed_28_joint.Forces. Heuristic: no coefficients, no F or D condition.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE TABLE.pkl
"""

import itertools
import sys

import a2cubed_28_joint as jt
import numpy as np
from scipy.optimize import linear_sum_assignment


def least(a):
    """Orders of the pairs in the cheapest complete pairing."""
    i, k = linear_sum_assignment(a)
    return sorted(int(x) for x in a[i, k])


def main(table):
    J = jt.Joint(table)
    o = J.orders(np.arange(len(J.pos)))
    order = {"d": least(o["M"]) + least(o["mo"][1:]), "e": least(o["mE"]), "L": least(o["mL"]) + least(np.delete(o["mH"], J.d["top"], 0)), "6": [3], "T": [5]}
    print("orders", order, "sums", {k: sum(x) for k, x in order.items()})
    for v, ms in itertools.product((0.2, 0.25, 0.3, 0.35), (3e3, 1e8, 1e9, 1e10)):
        m = int(np.argmin(np.abs(np.log(jt.FMS / ms))))
        base = {k: np.array([jt.MS * min(1, v**n) for n in x]) for k, x in order.items()}
        best = min((J.forces({"6": np.maximum(base["6"] * np.exp(-s6), 1e3), "T": np.maximum(base["T"] * np.exp(-st), 1e3), "d": base["d"] * np.exp(-sd / 9), "L": base["L"] * np.exp(-sl / 8), "e": base["e"]})[m], s6, st, sl, sd)
                   for s6, st in itertools.product(np.arange(0, 31, 2.0), repeat=2) for sl, sd in itertools.product((0, 5, 10, 20, 40), repeat=2))
        print(f"|v| {v} m_S {jt.FMS[m]:.0e} miss {best[0]:.2f}; lowered by e^-x: sextet, weak triplet, L (sum), d (sum)", best[1:], flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
