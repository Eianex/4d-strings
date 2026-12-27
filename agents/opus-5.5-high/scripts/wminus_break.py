# ruff: noqa: E501, E741
r"""Can D = 0 break the larger group of each three-family model to the Standard Model?  (task w-minus)

Necessary condition, on the Cartan generators: sum p_k P_k = -c t with p >= 0, c > 0 (t = sum of all charges; c = 1 fixes the scale), over fields P neutral under colour, weak force and hypercharge.
The set of solutions is convex, so there is one support that contains all others; a root beta with Standard Model charge is broken only if beta.P is not 0 for some P in it.
Charges are written as whole numbers (3 P.r over the simple roots of E8 + E8).  A negative answer comes with a whole-number covector y: y.P >= 0 on every neutral field and y.t > 0, or y.P = 0 on the support.
Run: python FILE   (reads data/wminus_types.json)
"""

import json
from fractions import Fraction
from math import lcm
from pathlib import Path

import numpy as np
import origin3_quarks as qk
import wminus_charges as C
import wminus_types as T
from scipy.optimize import Bounds, LinearConstraint, linprog, milp

DATA = Path(__file__).parent.parent / "data" / "wminus_types.json"
S16 = np.block([[C.SIMPLE, np.zeros((8, 8))], [np.zeros((8, 8)), C.SIMPLE]])


def setting(e):
    w = np.concatenate(T.w_of((e["v,a,b"], e["second"])), 1)
    p, m, tw, f = C.raw(w)
    m = m * np.where(tw > 0, 3, 1)
    sm = np.array([np.r_[x, np.zeros(8)] for x in (C.A1, C.A2, C.B0, C.Y)])
    r = qk.fam.e8_roots()
    r = r[(np.rint(r @ w.T).astype(int) % 3 == 0).all(1)]
    ch = np.abs(r @ sm.T).max(1) > 1e-9
    own = np.array([np.linalg.matrix_rank(np.r_[sm[:3], x[None]]) == 3 for x in r])
    neutral = np.abs(p @ sm.T).max(1) < 1e-9
    P = np.rint(3 * p @ S16.T).astype(int)
    return P, m, tw, f, neutral, np.rint(r @ S16.T).astype(int), r, ch & ~own, p


def whole(y):
    """Small whole numbers proportional to y, or None."""
    y = np.asarray(y) / np.abs(y).max()
    fr = [Fraction(float(v)).limit_denominator(60) for v in y]
    k = lcm(*[f.denominator for f in fr])
    return np.array([int(f * k) for f in fr])


def solve(N, t):
    """Fields of N (rows, whole numbers) that can have p > 0 in sum p N = -t; [] and a certificate if there is none."""
    U = np.unique(N, axis=0)
    on, todo = set(), set(range(len(U)))
    r = linprog(np.zeros(len(U)), A_eq=U.T, b_eq=-t, bounds=(0, None), method="highs")
    if r.status == 2:
        q = linprog(-t.astype(float), A_ub=-U, b_ub=np.zeros(len(U)), bounds=(-1, 1), method="highs")
        return U, [], whole(q.x)
    while todo:
        k = todo.pop()
        c = np.zeros(len(U))
        c[[k, *todo]] = -1
        r = linprog(c, A_eq=np.c_[U.T], b_eq=-t, bounds=(0, None), method="highs")
        if r.status == 3 or (r.status == 0 and -r.fun > 1e-9):
            if r.status == 0:
                new = {int(i) for i in np.flatnonzero(r.x > 1e-9)}
            else:                                                       # unbounded: bound the total
                r = linprog(c, A_eq=U.T, b_eq=-t, bounds=(0, 100), method="highs")
                if r.status:
                    r = linprog(c, A_eq=U.T, b_eq=-t, bounds=(0, 1e4), method="highs")
                new = {int(i) for i in np.flatnonzero(r.x > 1e-7)}
            on |= new
            todo -= new
            if not new & ({k} | todo) and k not in on and not new:
                break
        else:
            break
    return U, sorted(on), None


def blocked(U, off, t):
    """Whole covector y: y.t = 0, y.P >= 0 on all neutral fields and y.P > 0 on every field that could break the extra bosons left, so these stay off whatever the sign of the anomalous term."""
    if not len(off):
        return None
    w = np.zeros(len(U))
    w[off] = 1
    r = milp(np.abs(U).sum(0) * 0.0, constraints=[LinearConstraint(U, w, np.inf), LinearConstraint(t[None].astype(float), 0, 0)], integrality=np.ones(U.shape[1]), bounds=Bounds(-90, 90), options={"time_limit": 60})
    if r.x is None:
        return None
    y = np.rint(r.x).astype(int)
    assert (U @ y >= 0).all() and (U[off] @ y > 0).all() and t @ y == 0
    return y.tolist()


def study(e):
    P, m, tw, f, neutral, R, r, extra, p = setting(e)
    t = (m[:, None] * P).sum(0)
    U, on, cert = solve(P[neutral], t)
    if cert is not None:
        assert (U @ cert >= 0).all() and t @ cert > 0, "certificate"
        return {"D = 0": False, "y": cert.tolist(), "neutral weights": len(U), "extra charged roots": int(extra.sum()), "t": bool(t.any())}
    x = U[on] if len(on) else np.zeros((1, 16), int)
    gi = np.linalg.inv(S16 @ S16.T)
    pair = np.rint(R @ gi @ x.T).astype(int) if len(on) else np.zeros((len(R), 1), int)
    left = extra & ~pair.any(1)
    off = np.flatnonzero(np.rint(R[left] @ gi @ U.T).astype(int).any(0))
    return {"D = 0": True, "neutral weights": len(U), "support": len(on), "extra charged roots": int(extra.sum()), "left unbroken": int(left.sum()), "y": blocked(U, off, t), "t": bool(t.any())}


if __name__ == "__main__":
    L = json.load(DATA.open())
    for e in L:
        e["break"] = study(e)
        print(e["type"], " ".join(e["group"]), e["break"], flush=True)
    json.dump(L, DATA.open("w"))
