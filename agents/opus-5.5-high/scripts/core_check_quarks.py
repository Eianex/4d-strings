# ruff: noqa: E501, E741
"""CORE-16: where the three quark doublets come from in every three-family reading of M48 (level 1) and M49 (level 2).

Columns: doublets by twist; number of different hidden charges; pairs joined by a hidden root (3 = one triplet);
(u, ub, d, db, L, Lb, e, eb); real or exotic fields; for M49, whether a neutral light field joins the two copies of
colour and of the weak force.      core_check_quarks.py > ../data/core_check_quarks.txt
"""

from collections import Counter

import numpy as np
from core_check import (
    DUAL6,
    SM,
    families,
    marks6,
    net_reps,
    readings,
    string,
    su6_diag,
    turn_shift,
    w_list,
)


def main():
    u = turn_shift((1, 1, 2), 6)[0][0][0]
    _, m = marks6()
    ones = [i for i in range(6) if m[i] == 1]
    d1, d2 = su6_diag((0, 1, 1, 1, 1, 2)), su6_diag((1, 1, 1, 2, 2, 2))
    m48 = (d1, d2, (DUAL6[ones[0]] + DUAL6[ones[1]]) / 3)
    for name, H, n, lv in (("M48", m48, 1, (1, 1)), ("M49", (d2, d2, DUAL6[list(m).index(3)] / 3), 0, (2, 2))):
        st = string((1, 1, 2), 6, u, H=H, n=n)
        R = st["roots"]
        F = [(np.array(p), k) for (p, k, _), c in st["fields"].items() for _ in range(c)]
        P, K = np.array([p for p, _ in F]), np.array([k for _, k in F])
        out = Counter()
        for w in w_list(H, R):
            if abs(P @ w - np.round(P @ w)).max() > 1e-6:
                continue
            for _, _, _, mul, dat in readings((P, np.ones(len(P))), R, w, (lv,)):
                if families(net_reps(mul)) == 3:
                    out[one(P, K, R, w, mul, dat, lv)] += 1
        print(name, "readings with three families:", sum(out.values()))
        for k, c in sorted(out.items(), key=lambda x: (x[0][4], sum(x[0][3]))):
            print("  ", c, *k)


def one(P, K, R, w, mul, dat, lv):
    _, t1, t2, b, Y = dat
    L = np.round(np.stack([P @ t1, P @ t2, P @ b, 6 * P @ Y], 1)).astype(int)
    s = mul.get((0, 1, 1, 1), 0) > mul.get((1, 0, 1, -1), 0)
    q = (L == ((0, 1, 1, 1) if s else (1, 0, 1, -1))).all(1)
    Q, T = P[q], np.array([t1, t2, b, Y])
    hid = Q - Q @ np.linalg.pinv(T) @ T
    hr = R[(abs(R @ T.T) < 1e-6).all(1)]
    join = sum(any(abs(hid[i] - hid[j] - r).max() < 1e-4 for r in hr) for i in range(len(Q)) for j in range(i))
    f = [(1, 0, 0, -4), (1, 0, 0, 2), (0, 0, 1, -3), (0, 0, 0, 6)]
    cont = []
    for r in f:
        x = mul.get(r, 0), mul.get((r[1], r[0], r[2], -r[3]), 0)
        cont += x if s else x[::-1]
    ex = sum(c for r, c in mul.items() if r not in SM and (r[1], r[0], r[2], -r[3]) not in SM and r != (0, 0, 0, 0))
    lock = ()
    if lv == (2, 2):
        neu = P[(L == 0).all(1)]
        G = R[(abs(R @ Y) < 1e-6) & (abs(R @ w - 1) < 1e-6)]
        lock = tuple(bool(len(neu)) and any(abs(neu @ x).max() > .1 for x in G if (abs(G + x - t).max(1) < 1e-5).any()) for t in (t1, b))
    twist = " ".join(f"{k}:{c}" for k, c in sorted(Counter(K[q].tolist()).items()))
    return twist, len({tuple(np.round(x + 1.23e-6, 4)) for x in hid}), join, tuple(cont), ex, lock


if __name__ == "__main__":
    main()
