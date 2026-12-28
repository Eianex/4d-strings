# ruff: noqa: E501, E741
r"""How low must the extra pairs weigh for the three forces to meet at the string scale?  (task origin-16)

One loop; superpartners at m_S; M_s = 5.27e17 GeV g_s, x = 1/alpha_string between 4 and 26; every extra charged pair has a free mass between M_s exp(-L) and M_s.  Returned: the least L (0 = no light pair needed), or None.
A necessary filter, not a fit: nothing here says that the pairs get such masses.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE CLASSES.json MASSES.json
"""

import json
import sys
from collections import Counter
from fractions import Fraction

import numpy as np
import origin16_rules as R
import origin16_whole as Wh
import wminus_charges as C
from scipy.optimize import linprog

A_Z = np.array([98.36, 29.59, 8.475])                                 # 1/alpha of Y, weak, colour at M_Z
B_SM, B_S = np.array([41 / 6, -19 / 6, -7.0]), np.array([11.0, 1.0, -3.0])
MZ = 91.19


def charged(e, y):
    """{highest weight (a1, a2, b, 6Y): copies} of all massless charged matter."""
    p, m, tw, _ = C.raw(R.model(e))
    lab = np.rint(p[:, :8] @ np.array([C.A1, C.A2, C.B0]).T).astype(int)
    hw = (lab >= 0).all(1)
    out = Counter()
    for l, c, k in zip(lab[hw].tolist(), (6 * p[hw] @ y).round(6).tolist(), np.where(tw > 0, 3 * m, 3)[hw].tolist(), strict=True):
        if any(l) or c:
            out[*l, c + 0.0] += k
    return out


def pairs(tab):
    """Extra pairs with b = (Y, weak, colour) per pair, after three families and one Higgs pair."""
    t = Counter({k: v for k, v in tab.items()})
    for w in Wh.FAM:
        t[*w[:3], float(w[3])] -= 3
    t[0, 0, 1, 3.0] -= 1
    t[0, 0, 1, -3.0] -= 1
    out = {}
    for k, v in t.items():
        c = (k[1], k[0], k[2], -k[3] + 0.0)
        if v < 0:
            return None                                              # no Higgs pair at all
        assert t[c] == v, ("the rest must be pairs", k, v, t[c])
        if v and k >= c:
            dim = (3 if k[0] or k[1] else 1) * (2 if k[2] else 1)
            y2 = (k[3] / 6) ** 2
            out[k] = v, np.array([2 * dim * y2, (3 if k[0] or k[1] else 1) * bool(k[2]), (2 if k[2] else 1) * bool(k[0] or k[1])], float)
    return out


def least(ky, prs, ms, grid=45):
    best = None
    k = np.array([ky, 1.0, 1.0])
    B = np.array([n * b for n, b in prs.values()]).T if prs else np.zeros((3, 0))
    for x in np.linspace(4, 26, grid):
        M = 5.27e17 * np.sqrt(4 * np.pi / x)
        a = A_Z - B_SM * np.log(ms / MZ) / 2 / np.pi - B_S * np.log(M / ms) / 2 / np.pi
        need = 2 * np.pi * (a - k * x)                                # sum n b l = need, 0 <= l <= L
        n = B.shape[1]
        r = linprog(np.r_[np.zeros(n), 1], A_ub=np.c_[np.eye(n), -np.ones(n)], b_ub=np.zeros(n), A_eq=np.c_[B, np.zeros(3)], b_eq=need, method="highs") if n else None
        if r is not None and r.status == 0 and (best is None or r.fun < best[0]):
            best = r.fun, x
    return best


if __name__ == "__main__":
    L = json.load(open(sys.argv[1]))
    M = json.load(open(sys.argv[2]))
    for s in M:
        y = np.array([float(Fraction(v)) for v in s["Y"]])
        pr = pairs(charged(L[s["class"]], y))
        if pr is None:
            s["pairs"] = s["forces"] = None
            continue
        s["pairs"] = {str(k): v[0] for k, v in pr.items()}
        s["forces"] = {str(ms): least(float(Fraction(s["k_Y"])), pr, ms) for ms in (3e3,)}
    json.dump(M, open(sys.argv[2], "w"))
