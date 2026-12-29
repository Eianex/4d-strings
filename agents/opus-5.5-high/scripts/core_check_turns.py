# ruff: noqa: E501, E741
"""CORE-16, items 1 to 3: exact fractions, and three descriptions of the string with exp(2 pi i Y) in both E8.

    core_check_turns.py > ../data/core_check_turns.txt
"""

import itertools
from collections import Counter
from fractions import Fraction as Fr

import numpy as np
from core_check import S8, V8, describe, right_theta, string, turn_shift


def quarks():
    """Room and energy of a quark doublet on a side with world-sheet partners, D = 4: c <= 9, h <= 1/2."""
    print("1. levels (colour, weak) without the fermions; c with their fermions, with hypercharge; h of the doublet")
    for a, b in itertools.product(range(1, 4), repeat=2):
        c = Fr(8 * a, a + 3) + 4 + Fr(3 * b, b + 2) + Fr(3, 2)
        h = Fr(4, 3) / (a + 3) + Fr(3, 4) / (b + 2)
        print("  ", (a, b), "c =", c, "/", c + Fr(3, 2), " h =", h, " fits without U(1):", c <= 9 and h <= Fr(1, 2))


def still():
    """Turns that keep one supercharge of each kind: number of still directions."""
    out, n = Counter(), 24
    sig = [s for s in itertools.product((1, -1), repeat=4)]
    for t in itertools.product(range(n), repeat=4):
        if list(t) != sorted(t):
            continue
        for lift in (0, n):  # the two lifts to the spin group
            f = [sum(a * b for a, b in zip(s, t, strict=False)) + lift for s in sig]
            S = any(x % (2 * n) == 0 for x, s in zip(f, sig, strict=False) if s.count(-1) % 2 == 0)
            Q = any(x % (2 * n) == 0 for x, s in zip(f, sig, strict=False) if s.count(-1) % 2 == 1)
            if S and Q:
                out[2 * sum(a % n == 0 for a in t)] += 1
    print("2. still transverse directions of the turns (steps of 1/24) that keep one S and one Q:", dict(out))


def classes(t):
    d = {}
    for (k, c, b, lev, kind, r0), m in t.items():
        d.setdefault((k % 2, b // 2 % 2, k % 3, b // 2 % 3, c), {})[(lev, kind, r0)] = m
    return {k: tuple(sorted(v.items())) for k, v in d.items()}


def key(p):
    return tuple(np.round(np.array(p) + 1.23e-5, 3) + 0.0)


def main():
    quarks()
    still()
    print("3. exp(2 pi i Y) in both E8, right lattice E6")
    theta = {}
    for turn, n in (((1, 1, 2), 6), ((1, 2, 3), 6), ((1, 4, 5), 12)):
        good, _ = turn_shift(turn, n)
        u = good[0][0]
        d = describe(string(turn, n, u))
        theta[turn] = classes(right_theta(turn, n, u))
        print("  ", turn, "/", n, "vacuum of sector 1 =", Fr(max(turn), 2 * n) * 2 / 2 - Fr(1, 2) + Fr(sum(turn) - max(turn), 2 * n),
              d["group"], "fields", d["chiral"], "net", d["net"], "by sector", d["sectors"], "classes", len(theta[turn]))
    d = describe(string((2, 2, 4), 6, turn_shift((1, 1, 2), 3)[0][0][0]))
    print("   (1, 1, 2) / 3, order 6 on the left:", d["group"], d["chiral"])
    base, names = theta[(1, 1, 2)], {}
    idx = np.array(list(itertools.product(range(2), range(2), range(3), range(3), range(3))))
    two = [np.array(m).reshape(2, 2) for m in itertools.product(range(2), repeat=4) if (m[0] * m[3] - m[1] * m[2]) % 2]
    three = [np.array(m).reshape(3, 3) for m in itertools.product(range(3), repeat=9)]
    three = [m for m in three if round(np.linalg.det(m)) % 3]
    tab = {t: np.array([names.setdefault(theta[t].get(tuple(i.tolist())), len(names)) for i in idx]) for t in theta}
    look = np.zeros((2, 2, 3, 3, 3), int)
    look[tuple(idx.T)] = tab[(1, 1, 2)]
    for t in theta:
        ok = [(x.tolist(), y.tolist()) for x in two for y in three
              if (look[tuple(np.concatenate([idx[:, :2] @ x % 2, idx[:, 2:] @ y % 3], 1).T)] == tab[t]).all()]
        print("  ", t, "linear maps of the 108 classes onto (1, 1, 2)/6 that keep every state with P_R^2 + r^2 <= 3:",
              len(ok), ok[:1])
    # the same maps on the left: exchange of the two SU(2), alone or with a change of all signs
    left = {}
    for t, n in (((1, 1, 2), 6), ((1, 2, 3), 6), ((1, 4, 5), 12)):
        st = string(t, n, turn_shift(t, n)[0][0][0])
        c = Counter()
        for (p, _, _), m in st["fields"].items():
            c[key(p)] += m
        left[t] = c
    a = [np.concatenate([S8[1], np.zeros(16)]), np.concatenate([np.zeros(8), S8[1], np.zeros(8)])]
    for t in left:
        for swap, sign in itertools.product((0, 1), (1, -1)):
            c = Counter()
            for p, m in left[t].items():
                x = np.array(p) - 1.23e-5
                if swap:
                    x = x + (x @ a[1] - x @ a[0]) / 2 * (a[0] - a[1])
                c[key(sign * x)] += m
            if c == left[(1, 1, 2)]:
                print("  ", t, "same massless charges as (1, 1, 2)/6 with", ["", "SU(2) exchanged"][swap], "sign", sign)
    # what the exchange of the two SU(2) does to the classes (k, b = 6 V.P) of prime 2
    seen, vv = Counter(), np.concatenate([V8, V8, np.zeros(8)])

    def cls(x):
        c = 3 * x[:8] @ S8.T  # integer on E8, so k even, exactly when 3P is in the lattice
        return int(abs(c - np.round(c)).max() > 1e-6), int(round(6 * x @ vv)) % 2

    for p, _, _ in string((1, 1, 2), 6, turn_shift((1, 1, 2), 6)[0][0][0])["fields"]:
        x = np.array(p)
        seen[cls(x), cls(x + (x @ a[1] - x @ a[0]) / 2 * (a[0] - a[1]))] += 1
    print("   (k, b) mod 2 before and after the exchange:", sorted(seen))
    assert len(base) == 108
    print("   |6V|^2 per block =", round(36 * float(V8 @ V8)))


if __name__ == "__main__":
    main()
