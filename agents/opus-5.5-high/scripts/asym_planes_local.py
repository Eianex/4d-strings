# ruff: noqa: E501, E731, E741
r"""Which root systems hold colour and weak SU(2) as separate simple factors and one triplet of plane Q  (task asym-planes, part 1)

Strings whose left side does not turn: gauge group at level 1, plane matter = roots r of the left lattice with r.V = 1/3 (three copies, one for each right plane).
A Q joins the roots of colour and of weak SU(2), so all three live in ONE simple component G of the root system.  V acts on G as an inner automorphism of order 3: Kac labels s_i >= 0 with sum m_i s_i = 3.
Part A: every G, every V: net number of kinds of (3,2) among the plane states when SU(3) and SU(2) are SIMPLE factors (nothing larger).
Part B: the same with a second element h = (-1)^F e(p.delta) without supersymmetry: V6 of order 6, twist 4 V6, delta 3 V6, plane fermions r.v = 1/3 and r.delta = 1/2.
Run: python FILE OUT.json
"""
import itertools
import json
import sys
from collections import Counter

import numpy as np


def cartan(t):
    n = int(t[1:])
    a = 2 * np.eye(n, dtype=int)
    ed = [(i, i + 1) for i in range(n - 1)] if t[0] == "A" else [(i, i + 1) for i in range(n - 2)] + [(n - 3, n - 1)] if t[0] == "D" else [(i, i + 1) for i in range(n - 2)] + [(2, n - 1)]
    for i, j in ed:
        a[i, j] = a[j, i] = -1
    return a


def positive(C):
    n = len(C)
    S = {tuple(r) for r in np.eye(n, dtype=int)}
    front = list(S)
    while front:
        x = np.array(front.pop())
        d = x @ C
        for i in np.flatnonzero(d < 0):
            y = x.copy()
            y[i] -= d[i]
            t = tuple(y.tolist())
            if t not in S:
                S.add(t)
                front.append(t)
    return np.array(sorted(S, key=sum))


def kac(m, order):
    """All s_1..s_n >= 0 with sum m s <= order."""
    out = [()]
    for k in m:
        out = [(*s, a) for s in out for a in range((order - sum(x * y for x, y in zip(s, m, strict=False))) // k + 1)]
    return np.array(out)


def factors(r0, C):
    """Simple factors of a closed set of positive roots: [simple roots]."""
    if not len(r0):
        return []
    g = r0 @ C @ r0.T
    simple = [i for i in range(len(r0)) if not any(g[i, j] == 1 and ((r0[i] - r0[j]) >= 0).all() for j in range(len(r0)) if j != i)]
    left, out = set(simple), []
    while left:
        c, new = set(), {left.pop()}
        while new:
            c |= new
            new = {j for i in new for j in simple if g[i, j]} - c
        left -= c
        out.append(r0[sorted(c)])
    return out


def nets(t, order):
    """Counter {net kinds of plane Q} over all V and all choices of simple SU(3) and SU(2) with at least one plane (3,2)."""
    C = cartan(t)
    P = positive(C)
    m = P[-1]
    out, ex = Counter(), {}
    for s in kac(m, order):
        x = P @ s
        r0 = P[x % order == 0]
        f = factors(r0, C)
        two, one = [y for y in f if len(y) == 2], [y for y in f if len(y) == 1]
        if not two or not one:
            continue
        R, X = np.r_[P, -P], np.r_[x, -x] % order
        g1 = R[X == 1] if order == 3 else R[(4 * X % 6 == 2) & (X % 2 == 1)]
        g2 = R[X == 2] if order == 3 else R[(4 * X % 6 == 4) & (X % 2 == 1)]
        for c, w in itertools.product(two, one):
            n = 0
            tot = 0
            for g, sign in ((g1, 1), (g2, -1)):
                k = int((((g @ C @ c.T) == (1, 0)).all(1) & (g @ C @ w[0] == 1)).sum())
                n += sign * k
                tot += k
            if tot:
                out[abs(n)] += 1
                ex.setdefault(abs(n), [s.tolist(), sorted(len(y) for y in f)])
    return out, ex


if __name__ == "__main__":
    out = {}
    for order in (3, 6):
        for t in [f"A{n}" for n in range(4, 13 if order == 3 else 9)] + [f"D{n}" for n in range(4, 10 if order == 3 else 9)] + ["E6", "E7", "E8"]:
            c, ex = nets(t, order)
            out[f"{order} {t}"] = {"net kinds of plane Q": {str(k): v for k, v in sorted(c.items())}, "examples": {str(k): v for k, v in ex.items()}}
            print(order, t, dict(c), ex, flush=True)
    with open(sys.argv[1], "w") as f:
        json.dump(out, f, indent=1)
