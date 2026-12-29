# ruff: noqa: E501, E741
r"""Forces of the k_Y = 7/5 strings with the pairs that W never makes massive put AT the superpartner mass  (task low-ky, step 4)

In V = (32, 2, 55, 44, 3) the three pairs (1,2) of 6Y = +-1 have no mass term at any order in W, but the conjugate term is allowed in K: their mass is of the size of m_S or below, by symmetry (low_ky_confined.py).
Three variants: those pairs free from m_S up / fixed at m_S / fixed at 0.1 m_S.  All other masses: s^n of low_ky_orders.py, free by a factor 10, 3 or 1.
Run: python low_ky_pinned.py ORDERS.json OUT.json
"""
import json
import sys

import numpy as np
from low_ky_orders import shift
from m32_forces import bare, top
from scipy.optimize import linprog

SCALES = (3e3, 1e5, 1e6, 1e7, 1e8, 1e9, 1e10, 1e11, 1e12)


def miss(kY, O, s, ms, free, pin):
    best = (9e9, 0)
    for x in np.arange(6, 42, .25):
        t = lambda m, lo=ms, x=x: max(0., np.log(top(x) / min(max(m, lo), top(x))) / 2 / np.pi)       # noqa: E731
        unit, K, b = 1.94e17 * 4 * np.pi / x, [], []
        for k, n in O.items():
            nm, y = k.split(" ")
            l = [q for q, c in n.items() for _ in range(c) if q != "99"]
            z = n.get("99", 0)
            K.append(shift(nm, float(y)))
            lo, hi = (sum(t(unit * s**int(q) * f) for q in l) for f in (free, 1 / free))
            if z and pin:
                e = z * np.log(top(x) / (pin * ms)) / 2 / np.pi
                lo, hi = lo + e, hi + e
            elif z:
                hi += z * t(ms)
            b.append((lo, hi))
        K = np.array(K)
        r = bare(x, ms) - x * np.array([kY, 1, 1])
        z = linprog(np.r_[np.zeros(len(b)), 1], A_ub=np.c_[np.vstack([K.T, -K.T]), -np.ones(6)], b_ub=np.r_[r, -r], bounds=[*b, (0, None)])
        best = min(best, (round(float(z.fun), 2), float(x)))
    return best


def best_ky(O, s, ms, pin):
    """k_Y for which the exact masses s^n give no error in the hypercharge, with x = the mean of what the weak and the strong force give."""
    out = None
    for x in np.arange(6, 42, .05):
        t = lambda m, x=x: max(0., np.log(top(x) / min(max(m, ms), top(x))) / 2 / np.pi)       # noqa: E731
        r = bare(x, ms)
        for k, n in O.items():
            nm, y = k.split(" ")
            r = r - shift(nm, float(y)) * sum(c * (t(1.94e17 * 4 * np.pi / x * s**int(q)) if q != "99" else np.log(top(x) / (pin * ms)) / 2 / np.pi) for q, c in n.items())
        if r[1:].mean() < x:
            out = (round(float(r[0] / x), 3), round(float(x), 2), round(float(r[1] - r[2]), 2))
            break
    return out


if __name__ == "__main__":
    res = []
    for o in json.load(open(sys.argv[1])):
        e = {"V": o["V"], "kY": o["kY"], "orders": o["orders"]}
        has = any("99" in n for n in o["orders"].values())
        for pin in (0, 1., .1) if has else (0,):
            for free in (10., 3., 1.):
                e[f"pinned {pin}, factor {free:g}"] = {f"{ms:.0e}": miss(o["kY"], o["orders"], .56, ms, free, pin) for ms in SCALES}
        e["k_Y that fits these masses, 1/alpha, A2 - A3"] = {f"{ms:.0e}": best_ky(o["orders"], .56, ms, 1.) for ms in SCALES}
        res.append(e)
        print(e["V"], round(e["kY"], 3))
        for k, v in e.items():
            if k not in ("V", "kY", "orders"):
                print("    ", k, list(v.values()))
    json.dump(res, open(sys.argv[2], "w"), separators=(",", ":"))
