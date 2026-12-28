# ruff: noqa: E501, E741
r"""Slope of every h type on the left lattice with roots A2^11 (N(A2^12) minus an A2), by counting  (task nosusy-htypes).

L* = words of the ternary Golay code, last letter dropped (= right class j).  2 delta can be chosen a root in each A2 of a subset S, |S| even, so an A2 is seen entire (outside S) or cut to U(2).
Only the entire ones have three charges with sum zero inside one simple factor.   Run: python FILE
"""
import itertools
from collections import Counter

import numpy as np
from nosusy_htypes_classes import C0, CM, CN, CT, CU, CW

G = np.array([[1, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 1], [0, 1, 0, 0, 0, 0, 1, 0, 1, 2, 2, 1], [0, 0, 1, 0, 0, 0, 1, 1, 0, 1, 2, 2], [0, 0, 0, 1, 0, 0, 1, 2, 1, 0, 1, 2], [0, 0, 0, 0, 1, 0, 1, 2, 2, 1, 0, 1], [0, 0, 0, 0, 0, 1, 1, 1, 2, 2, 1, 0]])
CODE = np.array(list(itertools.product(range(3), repeat=6))) @ G % 3
assert Counter((CODE > 0).sum(1).tolist()) == {0: 1, 6: 264, 9: 440, 12: 24}

# vectors (norm x 6, |x|^2 x 6 again, sign (-1)^(2 p.delta)) of one A2: class c, shifted (cut and a = 1) or not
R = np.array([[1., -1, 0], [0, 1, -1]])
W = (2 * R[0] + R[1]) / 3
N = np.array(list(itertools.product(range(-4, 5), repeat=2))) @ R


def poly(c, cut, a):
    """{6 p^2: signed number} up to norm 2."""
    d = R[0] / 2
    x = N + c * W + a * cut * d
    n = np.round(6 * (x * x).sum(1)).astype(int)
    s = np.where(np.round(2 * cut * (1 - a) * (x @ d)).astype(int) % 2, -1, 1)
    o = Counter()
    for u, v in zip(n.tolist(), s.tolist(), strict=True):
        if u <= 12:
            o[u] += v
    return o


P = {(c, k, a): poly(c, k, a) for c in range(3) for k in (0, 1) for a in (0, 1)}


def count(S, a, mark=None):
    """{(class j, 6 p^2): [number, number weighted with |z|^2 = |p_mark|^2]}."""
    out = Counter(), Counter()
    kinds = Counter()
    for w in CODE:
        key = tuple(sorted((min(int(w[i]), 1), int(i in S)) for i in range(11) if i != mark)), (min(int(w[mark]), 1), int(mark in S)) if mark is not None else None, int(w[11] > 0)
        kinds[key] += 1
    for (rest, m, j), mult in kinds.items():
        acc = {0: 1}
        for c, k in rest:
            new = Counter()
            for u, v in acc.items():
                for x, y in P[c, k, a].items():
                    if u + x <= 12:
                        new[u + x] += v * y
            acc = new
        for u, v in acc.items():
            for x, y in (P[(*m, a)].items() if m else ((0, 1),)):
                if u + x <= 12:
                    out[0][j, u + x] += mult * v * y
                    out[1][j, u + x] += mult * v * y * x / 6
    return out


def row(S, mark):
    (n0, z0), (n1, z1) = count(S, 0, mark), count(S, 1, mark)
    t, m, s, k = n1[0, 6], n1[1, 2] / 2, n0[1, 8] / 2, n1[1, 8] / 2
    NN = 8 * (24 + n0[0, 12] - n1[0, 12])
    assert abs(NN - (-240 - 48 * s + 48 * k + 192 * t + 1152 * m)) < 1e-6
    w01, F, sz, kz = z0[0, 12], z1[0, 12], z0[1, 8] / 2, z1[1, 8] / 2
    assert abs(F - (6 + 2 * s + 4 * k - 3 * sz - 6 * kz - w01 / 2)) < 1e-6
    return t, NN, round(C0 + CN * NN + CW * (w01 - F) + CU * (sz - kz) + CT * t + CM * m, 3), w01, F, z1[0, 6]


if __name__ == "__main__":
    print("|S| | tachyons | N of the parent | entire A2: slope, index untwisted, index of the h fermions | number of A2 of this kind")
    for n in range(2, 11, 2):
        seen = {}
        for S in itertools.combinations(range(11), n):
            sig = tuple(sorted(Counter((int((w[list(S)] > 0).sum()), int((w[:11] > 0).sum())) for w in CODE).items()))
            seen.setdefault(sig, S)
        for S in seen.values():
            print(n, dict(Counter(row(set(S), i) for i in range(11) if i not in S)), flush=True)
