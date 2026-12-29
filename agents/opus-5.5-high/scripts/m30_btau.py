# ruff: noqa: E501, E741
"""The one row of the Higgs mass matrix that links the b doublets (154, 155) and the tau doublets (324, 325) (task m30-couplings).

Row 129 of H_u: A.h_b + B.h_tau = 0 for the light H_d.  Checks that the four-field coefficients of A and B are the same number
times unitary 2 x 2 matrices for several choices of the copies, and which ratios |v136|^2 / sum |v372..375|^2 the D terms allow.
No F term is checked: this is a direction, not a vacuum.  Run: python m30_btau.py
"""

import json

import numpy as np
from m30_masses import Masses
from m30_values import DATA
from scipy.optimize import linprog

PAIRS = {"b: 129-155": (129, 155, (302, 303), (372, 373)), "tau: 129-(324,325), v136": (129, (324, 325), 136, (302, 303)), "103-154": (103, 154, (174, 175), (302, 303)), "u (316,317)-348, v19": ((316, 317), 348, 19, (176, 177))}


def block(ms, w):
    ax = [x if isinstance(x, tuple) else (x,) for x in w]
    t = np.array([[[[ms.Q.lam(i, j, k, m)[0] for m in ax[3]] for k in ax[2]] for j in ax[1]] for i in ax[0]])
    return t.reshape([n for n in t.shape if n > 1])


def main():
    out = {}
    for seed in (0, 1, 2):
        ms = Masses(seed)
        for k, w in PAIRS.items():
            sv = np.linalg.svd(block(ms, w), compute_uv=False)
            print(seed, k, sv.round(6))
            out.setdefault(k, []).append(sv.round(6).tolist())
    s = ms.s
    off = {172, 173, 174, 175, 181, 182, 183, 184, 365, 263, 264}      # would give other masses to 154, 155, 324, 325
    on = [i for i in s.comp(("1", 1, 0), (0, 0), 0) if not ms.odd[i] and i not in off]
    q = s.P[on] @ np.linalg.svd(s.P[on], full_matrices=False)[2].T
    f = lambda g: np.array([1.0 if i in g else 0.0 for i in on])       # noqa: E731
    b, t, c = f({372, 373, 374, 375}), f({136}), f({302, 303})
    rng = {}
    for sg in (1, -1):
        r = linprog(sg * t, A_eq=np.vstack([q.T, b]), b_eq=np.r_[np.zeros(q.shape[1]), 1], A_ub=-c[None], b_ub=[-1e-3], bounds=(0, None), method="highs")
        rng["least" if sg == 1 else "largest"] = float(sg * r.fun) if r.status == 0 else ("no solution" if r.status == 2 else "unbounded")
    print("|v136|^2 / sum |v372..375|^2 allowed by D = 0:", rng)
    out["ratio X136 / X372..375 allowed by D = 0"] = rng
    (DATA / "m30_btau.json").write_text(json.dumps(out) + "\n")


if __name__ == "__main__":
    main()
