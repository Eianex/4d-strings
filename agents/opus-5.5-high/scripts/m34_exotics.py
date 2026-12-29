# ruff: noqa: E501, E741
"""Exotic pairs of M34 for a set of fields that are on: orders of their masses with B + L unbroken, and how many need the pair 85, 198 (task m34-base).

One component of every multiplet of colour and weak; the components of the hidden groups are all kept (the kept groups make the orders come in equal copies).
Run: python m34_exotics.py i,j,k,...
"""

import sys

import numpy as np
from m34_bl import PAIR, charge
from m34_engine import load
from m34_orders import Terms, fields, neutral
from m34_score import assign


def groups(s, odd, b):
    """(name, weight, rows, columns): weight = pairs of Standard Model multiplets per matched entry."""
    y = np.round(s.y6, 1)
    one = [i for i in range(len(s.P)) if s.kind[i][0] == "1" and s.kind[i][1] == 1]
    w0 = [i for i in range(len(s.P)) if s.kind[i][0] == "1" and s.kind[i][1] == 2 and abs(y[i]) < .1]
    out = [("(1,2) 0", .5, [i for i in w0 if s.t3[i] == 1], [i for i in w0 if s.t3[i] == -1])]
    for v in (1.2, 3.):
        out.append((f"(1,1) {v}/6", 1, [i for i in one if abs(y[i] - v) < .1], [i for i in one if abs(y[i] + v) < .1]))
    return out


def orders(s, odd, on, top=8, half=4):
    T = Terms(s, on, half, [s.colour, s.weak])
    b, _ = charge(s, odd)
    out = {}
    for nm, w, A, B in groups(s, odd, b):
        M = np.array([[T.order((i, j), top) if odd[i] == odd[j] and abs(b[i] + b[j]) < 1e-6 else 99 for j in B] for i in A])
        a = assign(M)
        out[nm] = {n: w * a.count(n) for n in sorted(set(a))}
        q = np.array([[abs(abs(b[i] + b[j]) - 2) < 1e-6 or abs(b[i] + b[j]) < 1e-6 for j in B] for i in A])
        T2 = np.where(q, 0, 99)
        out[nm + ", pairs without a mass even with 85 and 198 on (charges of B + L only)"] = w * assign(T2).count(99)
        c0 = np.array([[abs(b[i] + b[j]) < 1e-6 for j in B] for i in A])
        out[nm + ", pairs that need B + L broken (by its charges)"] = w * assign(np.where(c0, 0, 99)).count(99)
    return out


if __name__ == "__main__":
    s, odd = load()
    for a in sys.argv[1:]:
        on = neutral(s, odd) if a == "all" else [int(x) for x in a.split(",")]
        for k, v in orders(s, odd, [i for i in on if i not in PAIR], 3 if a == "all" else 8, 3 if a == "all" else 4).items():
            print("  ", k, v)
    assert fields(s, "Q")
