# ruff: noqa: E501, E741
r"""Least number of neutral values in front of an operator, with the fine picture-changing rule of sixth_shifts_right.py  (task sixth-shifts, step 2)

One integer programme for an operator: one field of every species is chosen by the programme itself, every neutral field of the list can enter any number of times, 17 roots for the picture changes.  Necessary rule: the size of the coefficient is not computed.
Run: python FILE OUT.json TESTS.json ...      (all strings with a symmetry t and ranks (3, 3, 3))
"""
import json
import sys
import time

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp
from sixth_shifts_right import PLANE, R
from sixth_susy_yukawa import pick

C3 = ((-1, 0), (1, -1), (0, 1))                                        # colour weights of an antitriplet
Q3 = (((1, 0), 1), ((-1, 1), -1), ((0, -1), 1))


def lists(M):
    p = lambda c, w, y: pick(M.P, M.c, M.w, M.Y, (c, w, y))              # noqa: E731
    u, d = [p(c, 0, -4) for c in C3], [p(c, 0, 2) for c in C3]
    Q = [p(c, w, 1) for c, w in Q3]
    a = M.at
    return {"udd": (u[0], d[1], d[2]), "QLd": (Q[0], a["L-"], d[0]), "LLe": (a["L+"], a["L-"], a["e"]), "uude": (u[0], u[1], d[2], a["e"]), "QQQL": (*Q, a["L-"])}


def least(M, groups, on, top=12, limit=60):
    """(least number of values, status): None if there is none up to `top`."""
    F = np.concatenate(groups)
    n, m, w = len(F), len(on), M.P.shape[1]
    r = np.concatenate([R[p] for p in PLANE])
    U = np.linalg.svd(M.P, full_matrices=False)
    U = U[2][U[1] > 1e-6]
    rows = [np.c_[U @ M.P[F].T, U @ M.P[on].T, np.zeros((len(U), 17))], np.c_[M.k[F].T, M.k[on].T, r.T]]
    rhs = [np.zeros(len(U)), np.zeros(8)]
    o = 0
    for a, p in enumerate(PLANE):                                        # sum h_a = 1 + number of picture changes in plane a
        v = np.zeros(17)
        v[o:o + len(p)] = -1
        o += len(p)
        rows.append(np.r_[M.h[F, a], M.h[on, a], v][None])
        rhs.append(np.ones(1))
    o = 0
    for g in groups:
        v = np.zeros(n + m + 17)
        v[o:o + len(g)] = 1
        o += len(g)
        rows.append(v[None])
        rhs.append(np.ones(1))
    A, b = np.vstack(rows), np.concatenate(rhs)
    c = np.r_[np.zeros(n), np.ones(m), np.zeros(17)]
    e = 1e-5
    z = milp(c, constraints=[LinearConstraint(A, b - e, b + e), LinearConstraint(c[None], 0, top)], integrality=np.ones(len(c)), bounds=Bounds(0, np.r_[np.ones(n), np.full(m + 17, top)]), options={"time_limit": limit})
    assert w == 33
    if z.x is None:
        return None, "none" if z.status == 2 else "time"
    return int(round(z.fun)), "ok" if z.status == 0 else "bound only"


if __name__ == "__main__":
    from sixth_shifts_tests import model
    out, t0 = [], time.time()
    for path in sys.argv[2:]:
        for o in json.load(open(path))["rows"]:
            if not o.get("full"):
                continue
            M = model(o["parent"], o, o)
            r = {k: least(M, g, M.at["N"]) for k, g in lists(M).items()}
            out.append({x: o[x] for x in ("parent", "l", "n", "k", "kY", "algebra")} | {"least values": r})
            print(o["parent"], o["n"], o["k"], o["kY"], o["algebra"], [o[x] for x in ("mirror Q", "extra u", "extra d", "extra e", "Higgs")], r, round(time.time() - t0), flush=True)
            json.dump(out, open(sys.argv[1], "w"))
