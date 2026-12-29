# ruff: noqa: E501, E741
r"""Forces and hidden pair with the SAME masses of the extra matter  (task forces-filter, step 4)

Fractional pairs carry colour or weak charge and hidden charge at once.  A load l = ln(M / mass) / 2 pi moves the visible forces by (y, w, c) and the hidden group a by its index T_a:
   visible, as in forces_filter_rule.py;   hidden:  x + sum T_a l = C_a (3.1 - 0.159 ln(m_S / 1e9))  for both groups (condensates of equal size; formula fitted to the table of dilaton-target, heuristic, slack HID).
Hidden-charged matter stays above the scale where the groups get strong, (m_S M^2)^(1/3).  Linear programme in the loads of every multiplet kind; one unknown x.
Run: python FILE OUT.json COLUMNS.json
"""
import json
import sys

import numpy as np
from forces_filter_parity import load
from forces_filter_rule import bare, top
from scipy.optimize import linprog


def kinds(M, names):
    """[(name, y, w, c, T1, T2, number of loads)]: every extra component pair; light families and one Higgs pair taken out of the hidden-neutral ones."""
    P = M.P
    a, b, y = np.round(P @ M.c.T).astype(int), np.round(P @ M.w[0]).astype(int), P @ M.Y
    S = [M.al[int(z.split(":")[1])][1] for z in names]
    q = [((P @ np.linalg.pinv(s) @ s)**2).sum(1) / (2 * len(s)) for s in S]
    rep = np.where((a == 0).all(1), 0, 1)
    out = {}
    colour = ((P @ np.linalg.pinv(M.c) @ M.c)**2).sum(1) / 4
    weak = (b / 2)**2 * 2 / 2
    for i in range(len(P)):
        k = (int(rep[i]), int(b[i] != 0), round(abs(6 * float(y[i])), 2), round(float(q[0][i]), 4), round(float(q[1][i]), 4))
        v = out.setdefault(k, np.zeros(6))
        v += [2 * y[i]**2 / 2, weak[i], colour[i], q[0][i], q[1][i], 1]
    V, n, tags = [], [], []
    fam = {(1, 1, 1.0): 3 * 6, (1, 0, 4.0): 9, (1, 0, 2.0): 9, (0, 1, 3.0): 6 + 4, (0, 0, 6.0): 3}   # components of three families and of one Higgs pair
    for k, v in out.items():
        m = v[5] - (fam.get(k[:3], 0) if k[3] == k[4] == 0 else 0)
        if m > .5:
            tags.append(k)
            V.append(v[:5] * m / v[5])                                   # effect of one unit of load on the whole kind
            n.append(m)
    return tags, np.array(V)


def solve(V, kY, C, ms, err=.5, hid=.5, both=True, below=1.):
    """x range and least error allowed; load of every kind at most run (visible only) or up to the strong scale (hidden-charged)."""
    ok = []
    for x in np.arange(1, 30, .25):
        a = bare(x, ms)
        M = top(x)
        big, small = np.log(M / ms) / 2 / np.pi, np.log(M / ((ms * M * M)**(1 / 3) / below)) / 2 / np.pi
        r = np.r_[a - x * np.array([kY, 1, 1]), [c * (3.1 - .159 * np.log(ms / 1e9)) - x for c in C]]
        e = np.r_[[err] * 3, [hid * c for c in C]]
        m = 5 if both else 3
        hi = [small if both and (v[3] or v[4]) else big for v in V]
        z = linprog(np.zeros(len(V)), A_ub=np.vstack([V.T[:m], -V.T[:m]]), b_ub=np.r_[(r + e)[:m], (e - r)[:m]], bounds=[(0, h) for h in hi])
        if z.status == 0:
            ok.append(float(x))
    return [min(ok), max(ok)] if ok else None


if __name__ == "__main__":
    out = []
    for r in json.load(open(sys.argv[2])):
        for f in {json.dumps(h["pair"]) for m in r["models"] for h in m["hidden pairs"] if h.get("never massive") == 0 and not h["U(1) left"]}:
            A, B = json.loads(f)
            tags, V = kinds(load(r), (A[0], B[0]))
            print(r["V"], r["kY"], A, B)
            print("   totals (y, w, c, T1, T2)", V.sum(0).round(2), "hidden-neutral part", V[(V[:, 3:] == 0).all(1)].sum(0).round(2))
            o = {"V": r["V"], "y": r["y"], "c": r["c"], "w": r["w"], "pair": [A, B], "kinds": [[t, v.round(3).tolist()] for t, v in zip(tags, V, strict=True)]}
            for ms in (1e6, 1e7, 1e8, 1e9, 1e10, 1e11, 5e11):
                o[f"{ms:.0e}"] = {"forces": solve(V, r["kY"], (A[1], B[1]), ms, both=False), "both": solve(V, r["kY"], (A[1], B[1]), ms), "both, hidden matter down to 1/10 (1/30, 1/100) of the strong scale": [solve(V, r["kY"], (A[1], B[1]), ms, below=b) for b in (10., 30., 100.)]}
                print("  ", f"{ms:.0e}", o[f"{ms:.0e}"])
            for t, v in zip(tags, V, strict=True):
                print("     ", t, v.round(2))
            out.append(o)
    json.dump(out, open(sys.argv[1], "w"))
