# ruff: noqa: E501, E741
r"""Forces with the masses that the least orders give, for strings with k_Y < 5/3 and for M33 as control  (task low-ky, step 4)

Every even neutral field that D = 0 lets on is on with one common size s (F = 0 and the size of each value ignored); mass of a pair = unit x s^n, n = least number of values (fine rule, orders to 3; 4 taken when there is none), best assignment, unit 1.94e17 g^2 GeV (m33_masses.py).
s = 0.56 is the upper bound of m33_half.py (X = 6), s = 0.32 is X = 2.  Pairs that no term makes massive (by charges, to all orders) are left free from m_S up.  Every mass may move by a factor FREE.
The lightest even H pair is the light one.  miss = largest error in 1/alpha, best over 1/alpha; the limit used before is 0.5.
Run: python low_ky_orders.py OUT.json TAG PAR.json INDEX [TAG PAR.json INDEX ...]     (INDEX: string number in the parity file; every different set of pairs by order is kept once)
"""
import json
import sys

import numpy as np
from m32_forces import bare, top
from m33_orders import Terms, ints
from scipy.optimize import linear_sum_assignment, linprog
from sixth_lattices_tests import model
from sixth_susy_flat import mirrors
from sixth_susy_parity import Even, parities

FREE, SIZES, SCALES = 10., (.56, .32), (3e3, 1e5, 1e7, 1e9, 1e10, 1e11)


class Light:
    """The part of m33_orders.Setting that Terms uses."""

    def __init__(self, M):
        S = np.vstack([M.c, M.w])
        out = np.eye(M.P.shape[1]) - np.linalg.pinv(S) @ S
        kh, self.w = ints(np.c_[M.k, M.h]), M.P.shape[1]
        self.X, self.Xs = np.c_[ints(5 * M.P), kh], np.c_[ints(5 * M.P @ out), kh]   # left momenta in units 1/360 (fifths of A4), the rest in 1/72
        assert np.abs(np.c_[360 * M.P, 72 * M.k, 72 * M.h] - self.X).max() < 1e-4


def shift(nm, y6):
    """(y, w, c) of a pair."""
    c, w = {"(3,2)": (3, 2), "(3,1)": (3, 1), "(1,2)": (1, 2), "(1,1)": (1, 1)}[nm]
    return np.array([2 * c * w * (y6 / 6)**2, c if w == 2 else 0, w if c == 3 else 0])


def orders(M, odd, on):
    T, out = Terms(Light(M), on, 3), {}
    v = Even(M, odd, []).prepare()
    for nm, y, I, J in mirrors(M):
        n = []
        for q in (True, False):
            A, B = I[odd[I] == q], J[odd[J] == q]
            if not len(A) or not len(B):
                continue
            L = np.array([[(T.least((a, b)) or 4) if v.ok(M.P[a] + M.P[b]) else 99 for b in B] for a in A])
            i, j = linear_sum_assignment(L)
            m = sorted(L[i, j].tolist())
            if nm == "(1,2)" and y == 3 and not q:
                m = m[:-1]                                             # the light Higgs pair
            n += m
        if nm == "(1,2)" and y == 0:
            n = sorted(n)[::2]
        out[f"{nm} {y:g}"] = (nm, y, sorted(n))
    return out


def miss(kY, O, s, ms, free=FREE):
    best = (9e9, 0)
    for x in np.arange(4, 42, .5):
        t = lambda m, x=x: max(0., np.log(top(x) / min(max(m, ms), top(x))) / 2 / np.pi)       # noqa: E731
        unit, K, b = 1.94e17 * 4 * np.pi / x, [], []
        for nm, y, n in O.values():
            if n:
                K.append(shift(nm, y))
                b.append((sum(t(unit * s**k * free) if k < 99 else 0. for k in n), sum(t(unit * s**k / free) if k < 99 else t(ms) for k in n)))
        K = np.array(K)
        r = bare(x, ms) - x * np.array([kY, 1, 1])
        z = linprog(np.r_[np.zeros(len(b)), 1], A_ub=np.c_[np.vstack([K.T, -K.T]), -np.ones(6)], b_ub=np.r_[r, -r], bounds=[*b, (0, None)])
        best = min(best, (round(float(z.fun), 2), float(x)))
    return best


if __name__ == "__main__":
    res, a = [], sys.argv[2:]
    for tag, path, i in zip(a[::3], a[1::3], map(int, a[2::3]), strict=True):
        o = json.load(open(path))[i]
        M = model(tag, o | {"y": np.array(o["y"]), "V": tuple(o["V"])})
        _, X, _ = parities(M)
        seen = set()
        for m in o["models"]:
            if not m["D = 0"]:
                continue
            odd = (X @ np.array(m["z"]) % 2).astype(bool)
            v = Even(M, odd, []).prepare()
            on = [f for k in v.i for f in v.kinds[k]]
            O = orders(M, odd, on)
            k = json.dumps(O)
            if k in seen:
                continue
            seen.add(k)
            r = {"V": o["V"], "kY": o["kY"], "z": m["z"], "on": len(on), "orders": {q: {str(j): n.count(j) for j in sorted(set(n))} for q, (_, _, n) in O.items() if n}, "U(1) left": m["U(1) left"]}
            r["miss"] = {f"s = {s}": {f"{ms:.0e}": miss(o["kY"], O, s, ms) for ms in SCALES} for s in SIZES}
            r["miss, masses exact"] = {f"s = {s}": {f"{ms:.0e}": miss(o["kY"], O, s, ms, 1.) for ms in SCALES} for s in SIZES}
            res.append(r)
            print(json.dumps(r), flush=True)
            json.dump(res, open(sys.argv[1], "w"), separators=(",", ":"))
