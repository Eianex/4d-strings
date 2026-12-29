"""Integration 48: the forces of R9551 again with 1/alpha in steps of 0.1 (correction R9896).

Extra multiplets at any mass between M_Z and the string scale: can the three forces meet?
Optional scale for the superpartners (R9551 puts them at M_Z).
Run: python FILE FORCES.json     FORCES: output of asym_planes2_forces.py
"""

import json
import sys

import numpy as np
from asym_planes2_forces import ALPHA, B, shifts
from scipy.optimize import linprog

GRID = np.round(np.arange(1, 40.05, 0.1), 1)
SM = (41 / 6, -19 / 6, -7.0)  # running of the Standard Model alone, hypercharge not rescaled


def window(kY, extra, partners=None, error=0.3):
    """Least and largest 1/alpha at which the forces meet, or None."""
    S, good = np.array([shifts(a) for a in extra]).reshape(-1, 3), []
    for x in GRID:
        t = np.log(5.27e17 * (4 * np.pi / x) ** 0.5 / 91.19) / 2 / np.pi
        rhs = np.array(ALPHA) - t * np.array(B) - x * np.array([kY, 1, 1])
        if partners:
            rhs = rhs + np.log(partners / 91.19) / 2 / np.pi * (np.array(B) - np.array(SM))
        if not len(S):
            meet = np.abs(rhs).max() < error
        else:
            r = linprog(
                np.zeros(len(S)),
                A_ub=np.vstack([S.T, -S.T]),
                b_ub=np.r_[rhs + error, -rhs + error],
                bounds=[(0, n * t) for n in extra.values()],
            )
            meet = r.status == 0
        if meet:
            good.append(float(x))
    return (good[0], good[-1]) if good else None


if __name__ == "__main__":
    rows = [r for r in json.load(open(sys.argv[1]))["strings"] if r["confining"] != "none"]
    seen, joined = {}, []
    for r in rows:
        key = r["kY"], str(sorted(r["extra"].items()))
        if key not in seen:
            seen[key] = window(r["kY"], r["extra"])
        if seen[key]:
            joined.append(r)
            if r["joined at 1/a"] is None:
                late = {m: window(r["kY"], r["extra"], m) for m in (300, 1000, 3000)}
                print(r["case"], r["kind"], r["kY"], seen[key], "superpartners at", late)
    names = {(r["case"], r["kind"]) for r in joined}
    print(len(rows), "hypercharges;", len(joined), "can meet, in", len(names), "strings")
