# ruff: noqa: E501, E741
"""Light quarks, proton operators, neutrinos and mixing in M34 for the two sets of the report, by orders (task m34-base).

85 and 198 (one common size v) are the only values that break B + L.  Every operator that breaks B carries B + L = +-2, so it has at least one of them; orders below are the number of the OTHER values in front of one 85 or 198.
Q, u, L, e of parity - are exactly the three families (no mirrors); only d_R mixes with extra pairs.
Run: python m34_light.py
"""

import itertools

import numpy as np
from m34_bl import PAIR, charge
from m34_engine import load
from m34_orders import Terms, fields, neutral
from m34_score import assign, cheapest, ladder, study

SETS = {"A": [23, 87, 102, 105, 114, 115, 133, 160, 180, 242, 253, 260, 269, 271, 278, 314, 323, 324],
        "X": [23, 42, 56, 87, 105, 114, 115, 133, 160, 180, 183, 204, 242, 253, 260, 271, 278, 323]}
HU, HD = 49, 165


def other(s, lst, kind, cw, t3):
    """The same multiplets with another colour or weak component."""
    K = np.vstack([s.colour, s.weak])
    c = np.linalg.pinv(K) @ K
    key = lambda i: tuple(np.round(np.r_[s.q[i], s.H[i], s.P[i] - s.P[i] @ c] * 1000).astype(int) + 0)   # noqa: E731
    m = {key(j): j for j in s.comp(kind, cw, t3)}
    return {i: m[key(i)] for i in lst}


def weights(Md, cols):
    """Order with which every d field enters the light space (rows of Md: mirrors)."""
    m = cheapest(Md, len(Md))
    return {i: (cheapest(np.delete(Md, n, 1), len(Md)) or 99) - m for n, i in enumerate(cols)}


def light(s, odd, on, name):
    f = lambda n, p: fields(s, n, odd, p)                                 # noqa: E731
    T = Terms(s, on, 4, [s.colour, s.weak])
    tab = lambda A, B, x=(), top=8: np.array([[T.order((a, b, *x), top) for b in B] for a in A])   # noqa: E731
    Q, Qd, u, d, e, L = f("Q", 1), f("Qd", 1), f("u", 1), f("d", 1), f("e", 1), f("L", 1)
    Md = tab(f("~d", 1), d)
    wd = weights(Md, d)
    print("set", name, len(on), "fields; weight of every d field in the light space", wd)
    Yu, Yd, Ye = tab(Q, u, (HU,)), tab(Qd, d, (HD,)), tab(L, e, (HD,))
    print("   up (rows Q, columns", u, ")", Yu.tolist(), "down", Yd.tolist(), "columns", d, "lepton", Ye.tolist())
    print("   orders of the masses: up", ladder(Yu), "down", ladder(Yd, Md), "lepton", ladder(Ye))
    # proton
    W1 = {}
    d3 = other(s, d, ("3b", 1, 2), (0, 1), 0)
    u2 = other(s, u, ("3b", 1, -4), (1, -1), 0)
    for i, j in itertools.permutations(u, 2):
        for k, l in itertools.product(d, e):
            z = T.order((i, u2[j], d3[k], l, 198), 6)
            if z < 99 and wd[k] < 90:
                a = tuple(sorted((i, j)))
                W1[a] = min(W1.get(a, (99,)), (z + wd[k], z, k, l))
    print("   uude with one 198, by pair of u fields (order with d mixing, order, d, e):", W1)
    Q2, Qd3 = other(s, Q, ("3", 2, 1), (-1, 1), 1), other(s, Qd, ("3", 2, 1), (0, -1), -1)
    W2 = min((T.order((i, Q2[j], Qd3[k], l, 85), 6), i, j, k, l) for i in Q for j in Q for k in Qd for l in L)
    print("   QQQL with one 85, least:", W2)
    d0, b0 = f("d", 0), f("~d", 0)
    b3 = other(s, b0, ("3", 1, -2), (0, -1), 0)
    Qd2 = other(s, Qd, ("3", 2, 1), (-1, 1), -1)
    d2, d03 = other(s, d, ("3b", 1, 2), (1, -1), 0), other(s, d0, ("3b", 1, 2), (0, 1), 0)
    m0 = tab(d0, b0, (), 8)
    for b, x in itertools.product(b0, d0):
        lq = {"u e ~d": min(T.order((i, l, b), 5) for i in u for l in e), "u e ~d with 198 or 85": min(T.order((i, l, b, z), 4) for i in u for l in e for z in PAIR),
              "u d d with one": min(T.order((i, d2[j], d03[x], z), 4) + wd[j] for i in u for j in d for z in PAIR), "u d d without": min(T.order((i, d2[j], d03[x]), 5) + wd[j] for i in u for j in d),
              "Q Q ~d": min(T.order((i, Qd2[j], b3[b]), 5) for i in Q for j in Qd), "Q Q ~d with one": min(T.order((i, Qd2[j], b3[b], z), 4) for i in Q for j in Qd for z in PAIR),
              "Q L d": min(T.order((i, l, x), 5) for i in Q for l in L), "Q L d with one": min(T.order((i, l, x, z), 4) for i in Q for l in L for z in PAIR)}
        if m0[d0.index(x), b0.index(b)] < 99:
            print("   exchange of the pair", x, b, "mass order", m0[d0.index(x), b0.index(b)], lq)
    # neutrinos
    b, _ = charge(s, odd)
    N = neutral(s, odd, 1)
    Nm, Np = [i for i in N if b[i] < 0], [i for i in N if b[i] > 0]
    MN = tab(Np, Nm)
    a = assign(MN)
    k = sum(x < 99 for x in a)
    use = [i for i in range(len(Np)) if (MN[i] < 99).any()]
    print("   N: charge -1", len(Nm), "charge +1", len(Np), "pairs with a mass to order 8:", k, a)
    wn = {}
    if k == len(Np):
        wn = weights(MN[use], Nm)
        lN = [i for i in Nm if wn[i] < 5]
        print("   light N fields (order of their weight)", {i: wn[i] for i in lN})
        YN = tab(L, Nm, (HU + 1 if s.t3[HU + 1] == 1 and s.kind[HU + 1] == s.kind[HU] else HU - 1,), 6)
        print("   Dirac L N H_u: orders of the three", ladder(YN, MN))
        R = np.array([[T.order((i, j, 198), 5) for j in Nm] for i in Nm])
        print("   Majorana N N 198: least order", R.min(), "largest matching among the light N", sum(x < 99 for x in assign(np.array([[R[Nm.index(i), Nm.index(j)] for j in lN] for i in lN]))) if lN else None)


if __name__ == "__main__":
    s, odd = load()
    for n, on in SETS.items():
        light(s, odd, on, n)
        study(s, odd, on, 5, 10)
