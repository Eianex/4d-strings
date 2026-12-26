# ruff: noqa: E501
"""lr-check, point 4: forces with an SU(2)_R x U(1)_X broken at v_R. Own code, one loop and two loops; nothing imported from other force programs.

1/alpha_a = k_a x at M_s = 5.27e17 g_st GeV, x = 1/alpha_st, g_st^2 = 4 pi / x, k = (10/3, 2, 2) for (Y, weak, colour); k_R + k_X = 10/3.
Orders: effective ones of lr_check_vacuum.py (differences of the least total order of the r x r minors), not the step at which the rank grows.
A pair of order k weighs min(M_s, 1.22e18 g_st eps^k) GeV. Miss = largest |difference| in 1/alpha at M_s.
alpha_R(v_R) is followed too: a solution with 1/alpha_R(v_R) below 1 is not perturbative.
"""



from math import exp, log, pi

import numpy as np
from scipy.optimize import linprog

MZ = 91.1876
AEM, S2, A3 = 1 / 127.951, 0.23122, 0.1180  # MS-bar at M_Z (PDG values, from memory: `literature`, not opened here)
INV = np.array([(1 - S2) / AEM, S2 / AEM, 1 / A3])  # Y in the normalisation Q = T3 + Y
K = np.array([10 / 3, 2, 2])
SM = np.array([41 / 6, -19 / 6, -7])
MSSM = np.array([11.0, 1, -3])
B = {"d": (2 / 3, 0, 1), "u": (8 / 3, 0, 1), "L": (1, 1, 0), "e": (2, 0, 0), "Q": (1 / 3, 3, 2), "6": (8 / 3, 0, 5), "W": (0, 4 / 2, 0), "8": (0, 0, 3)}
WR = np.array([-4.0, 0, 0])  # W_R (-6) and chi, chi' (+2)
# doublets of SU(2)_R: number of doublet pairs (each +1 in b_R) inside every pair, given per model below
MODELS = {
    "847A0ABC2637": {"kR": 1, "light doublets": 2, "pairs": [("d", 1, 0), ("d", 1, 0), ("d", 2, 0), ("d", 5, 0), ("d", 5, 0), ("e", 1, 1), ("e", 1, 1), ("e", 1, 1), ("e", 2, 1), ("e", 3, 1), ("e", 3, 0), ("L", 1, 0), ("L", 3, 0), ("L", 5, 1)], "low": []},
    # light: 3 q^c (9 doublets), 3 l^c, chi, chi', one bidoublet (2)
    "0:2:1": {"kR": 2, "light doublets": 16, "pairs": [("ud", 3, 3), ("d", 1, 0), ("d", 1, 0), ("d", 2, 0), ("d", 3, 0), ("d", 4, 0), ("e", 1, 1), ("e", 1, 1), ("L", 1, 0), ("L", 2, 0), ("L", 4, 0), ("L", 4, 1), ("L", 4, 1)], "low": [("d", 4)]},
}
B["ud"] = tuple(a + b for a, b in zip(B["d"], B["u"], strict=True))


def scale(x):
    g = (4 * pi / x) ** 0.5
    return 5.27e17 * g, 1.22e18 * g


def fit(m, x, eps, vr=None, susy=(1e3, 1e4), alpha=None, masses=None, shift=0.0):
    """Least miss at fixed x, eps over m_S and v_R (or fixed v_R): (miss, m_S, v_R, 1/alpha_R(v_R)). alpha: least allowed 1/alpha_R(v_R)."""
    ms, st = scale(x)
    r = INV - SM / 2 / pi * log(ms / MZ) - K * x + shift  # what the rest has to cancel; shift: two-loop correction
    ar0, ar = m["kR"] * x, -6 + m["light doublets"] / 2
    for i, (t, k, nd) in enumerate(m["pairs"]):
        mass = min(ms, st * eps**k) if masses is None else min(ms, masses[i])
        ln = log(ms / mass)
        r = r - np.array(B[t]) * ln / 2 / pi
        ar0 += nd * ln / 2 / pi
    a = np.zeros((3, 3))
    a[:, 0] = (MSSM - SM) / 2 / pi
    a[:, 1] = WR / 2 / pi
    deep = 0.0
    for t, k in m["low"]:
        a[:, 1] += np.array(B[t]) / 2 / pi
        r = r - np.array(B[t]) * k * log(1 / eps) / 2 / pi
        deep = max(deep, k * log(1 / eps))
    up, dn = a.copy(), -a
    up[:, 2] = dn[:, 2] = -1
    rows, rhs = [*up, *dn], [*r, *(-r)]
    if alpha is not None:  # kR x + ... + b_R L_R / 2 pi >= alpha (heavy doublets counted from their mass up)
        rows.append([0, -ar / 2 / pi, 0])
        rhs.append(ar0 - alpha)
    top = log(ms / susy[0])
    bd = [(log(ms / susy[1]), top), (0, top - deep) if vr is None else (log(ms / vr),) * 2, (0, None)]
    s = linprog([0, 0, 1], A_ub=np.array(rows), b_ub=rhs, bounds=bd, method="highs")
    if s.status:
        return None
    v = ms * exp(-s.x[1])
    return float(s.fun), ms * exp(-s.x[0]), v, ar0 + ar * s.x[1] / 2 / pi


XS = np.arange(6, 20.01, 0.25)


def best(m, eps, **kw):
    out = [(f[0], float(x), *f[1:]) for x in XS if (f := fit(m, x, eps, **kw))]
    return min(out) if out else None


def show(b):
    return "none" if b is None else f"miss {b[0]:.2f}  1/a_st {b[1]:.2f}  m_S {b[2]:.1e}  v_R {b[3]:.1e}  1/alpha_R(v_R) {b[4]:.1f}"


def main():
    for name, m in MODELS.items():
        print("==", name, "k_R", m["kR"], "b_R light", -6 + m["light doublets"] / 2)
        for eps in (0.03, 0.05, 0.07, 0.1, 0.14, 0.2, 0.3, 0.4, 0.5, 0.7):
            print(f"eps {eps:<5}", show(best(m, eps)), "|| 1/alpha_R >= 1:", show(best(m, eps, alpha=1.0)), flush=True)


if __name__ == "__main__":
    main()

