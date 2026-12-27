# ruff: noqa: E501
"""One turn acting on space and on charge: n planes left alone in space, n + 4 in charge (task origin).

The right side has 4 planes and one E8 has 8. A turn of 4 - n internal planes, copied on the same number of planes of E8, leaves n planes in space (D = 2n + 2) and m = n + 4 in charge.
(1) modular: exchanging the classes O <-> V and changing the sign of S, C turns the S and T matrices of SO(2n)_1 into those of SO(2m)_1, only for m = n + 4 mod 8 (T up to the phase of the vacuum).
(2) states: the invariant products (right fermion) x (E8 spinor of the m planes) of the untwisted sector, by handedness in space and in charge, for one order-3 turn in each D.
Run: python FILE
"""

import itertools
from collections import Counter
from fractions import Fraction as F

import numpy as np

TURN = {10: (), 8: (F(2, 3),), 6: (F(1, 3), F(-1, 3)), 4: (F(1, 3), F(1, 3), F(-2, 3))}


def data(n):
    """S and h (mod 1) of SO(2n) level 1, classes O, V, S, C."""
    i = 1j ** (-n)
    s = np.array([[1, 1, 1, 1], [1, 1, -1, -1], [1, -1, i, -i], [1, -1, -i, i]]) / 2
    return s, [F(0), F(1, 2), F(n, 8), F(n, 8)]


def shifts(n):
    """Values of m = 1..16 for which the map O <-> V, S -> -S, C -> -C intertwines the modular data."""
    p = np.zeros((4, 4))
    p[0, 1] = p[1, 0] = 1
    p[2, 2] = p[3, 3] = -1
    s, h = data(n)
    good = []
    for m in range(1, 17):
        t, g = data(m)
        order = [g[1], g[0], g[2], g[3]]
        phase = {(a - b) % 1 for a, b in zip(order, h, strict=True)}
        if np.allclose(p @ s @ p, t) and len(phase) == 1:
            good.append(m)
    return good


def spin(k):
    return list(itertools.product((F(1, 2), F(-1, 2)), repeat=k))


def hand(x):
    return -1 if sum(v < 0 for v in x) % 2 else 1


def states(D):
    """{(hand in space, hand in the m charge planes): number of (E8 spinor, multiplicity) products invariant under the turn}, one state of each spinor of SO(D - 2) and SO(2m)."""
    v = TURN[D]
    k, n = len(v), 4 - len(v)
    out = Counter()
    for a in spin(k):                       # right: spinor class, total sign +; n space planes carry the rest
        for b in spin(k):                   # left: E8 spinor weights, total sign +; m = 8 - k planes carry the rest
            if sum((x - y) * w for x, y, w in zip(a, b, v, strict=True)) % 1 == 0:
                out[hand(a), hand(b)] += 1
    assert n + 4 == 8 - k
    return dict(out)


if __name__ == "__main__":
    for n in range(5):
        print(f"space planes n = {n}, D = {2 * n + 2}: charge planes m allowed by the modular map: {shifts(n)}")
    for D in TURN:
        print(f"D = {D}, spinor of {8 - len(TURN[D])} charge planes, invariant products by (hand in space, hand in charge): {states(D)}")
