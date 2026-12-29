# ruff: noqa: E501, E741
r"""What one more ingredient would buy: three mirror pairs Q + ~Q (gain + 4 each) added to a string without exotic help  (task flavor-forces, step 4)

One loop, superpartners at M_Z or 3 TeV; free masses for d pairs and Q pairs only; everything else at M_s.  For each k_Y: is there a solution, how light must the d and Q pairs be, and how much room (2 tau_e + tau_H + ...) is left for the rest.
Run: python flavor_forces_mirror.py
"""
import numpy as np
from asym_planes2_forces import ALPHA, B, shifts
from flavor_forces_confine import MS
from scipy.optimize import linprog


def solve(kY, x, nQ, nd, susy=3000., err=.3):
    g = (4 * np.pi / x)**.5
    t, s = np.log(MS * g / 91.19) / 2 / np.pi, np.log(susy / 91.19) / 2 / np.pi
    rhs = np.array(ALPHA) - (t - s) * np.array(B) - s * np.array([41 / 6, -19 / 6, -7.]) - x * np.array([kY, 1, 1])
    cols = np.array([2 * shifts("Q"), 2 * shifts("d"), 2 * shifts("e")]).T
    M = np.vstack([cols, -cols])
    r = linprog([0, 1, 0], A_ub=M, b_ub=np.r_[rhs + err, -rhs + err], bounds=[(0, nQ * (t - s)), (0, nd * (t - s)), (0, None)])
    if r.status:
        return None
    top = linprog([0, 0, -1], A_ub=M, b_ub=np.r_[rhs + err, -rhs + err], bounds=[(0, nQ * (t - s)), (0, nd * (t - s)), (0, None)])
    m = lambda y, n: float(f"{MS * g * np.exp(-2 * np.pi * y / n):.1e}")  # noqa: E731
    return {"Q pairs at GeV": m(r.x[0], nQ), "d pairs at most GeV": m(r.x[1], nd), "room for the e pairs, sum tau": round(float(top.x[2]), 2)}


if __name__ == "__main__":
    for kY in (5 / 3, 8 / 3, 11 / 3, 14 / 3):
        for x in (1, 2, 3, 5, 8, 12, 20):
            r = solve(kY, x, 3, 6)
            if r:
                print(f"k_Y {kY:.3f}  1/alpha {x}", r)
