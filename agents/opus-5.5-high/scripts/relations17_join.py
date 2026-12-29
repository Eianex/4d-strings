# ruff: noqa: E501
r"""The usable hypercharges whose forces can meet at one loop with every extra pair at a free common mass, 1/alpha scanned in steps of 0.1  (task relations-17; R9551 as corrected in R9896)

Run: python relations17_join.py FORCES.json OUT.json
"""
import json
import sys

import numpy as np
from asym_planes2_forces import ALPHA, B, shifts
from scipy.optimize import linprog

GRID = np.round(np.arange(1, 40.05, .1), 1)


def window(kY, extra, err=.3):
    """1/alpha values where the three forces meet; members of a pair are counted one by one, each with its own mass (weaker than one mass per pair)."""
    S = np.array([shifts(a) for a in extra]).reshape(-1, 3)
    n = np.array(list(extra.values()), float)
    out = []
    for x in GRID:
        t = np.log(5.27e17 * (4 * np.pi / x)**.5 / 91.19) / 2 / np.pi
        rhs = np.array(ALPHA) - t * np.array(B) - x * np.array([kY, 1, 1])
        if len(S) and linprog(np.zeros(len(S)), A_ub=np.vstack([S.T, -S.T]), b_ub=np.r_[rhs + err, -rhs + err], bounds=[(0, k * t) for k in n]).status == 0:
            out.append(float(x))
    return out


if __name__ == "__main__":
    F = json.loads(open(sys.argv[1]).read())["strings"]
    out = []
    for i, r in enumerate(F):
        if r["confining"] != "none" and r["helps"]:
            w = window(r["kY"], r["extra"])
            if w:
                out.append([i, r["case"], r["kind"], r["kY"], r["confining"], w[0], w[-1]])
    json.dump(out, open(sys.argv[2], "w"))
    print(len(out), len({(r[1], r[2]) for r in out}))
