# ruff: noqa: E501, E731, E741
"""Random walk over left sides with a fixed right side (task origin-9): looks for closed strings (no pair or triangle in any scalar class) without tachyons.

Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE KIND SEED SECONDS
KIND: 4 (two order 3 turns, N = 1), 4b (three separate turns lifted to order 3 on fermions, no supersymmetry), 2, 6, 8 (order 3), 8b (order 6).  The step size and the
acceptance rule only guide the search; every printed number is an exact count.
"""
import itertools
import sys
import time
from collections import Counter

import numpy as np
from origin9_frozen import G_E6, G_E8, cls_of, shifts
from origin9_gamma import basis, grades, neighbour, spectrum

T3 = 1 / 3
KIND = {"4": (3, [(T3, 0, -T3), (0, T3, -T3)]), "4b": (3, [(4 * T3, 0, 0), (0, 4 * T3, 0), (0, 0, 4 * T3)]), "2": (4, [(T3, -T3, 0, 0), (0, 0, T3, -T3)]), "6": (2, [(T3, T3)]), "8": (1, [(4 * T3,)]), "8b": (1, [(T3,)])}


def start(kind, rng):
    k, phis = KIND[kind]
    order = 6 if kind == "8b" else 3
    left = ["E8", "E8", "A2"] if kind == "8b" else ["E6"] * 3 + ["A2"] * (k - 1)
    glue = G_E8 if kind == "8b" else [((*a, *x), (*b, *x)) for a, b in G_E6 for x in itertools.product(range(3), repeat=k - 1)]
    s = {n: [v for v in shifts(n, order) if cls_of(n, order * v) == 0] for n in set(left)}
    while True:
        try:
            return basis(left, k, glue, [([s[n][rng.integers(len(s[n]))] for n in left], p, order) for p in phis])
        except (ValueError, AssertionError):
            continue


def score(b, sig, nl):
    s = spectrum(b, sig, nl, False)
    g = grades(s["sc"], nl)
    return sum(m for (_, p, t), m in g.items() if p or t), len(s["tach"]), len(s["roots"]), len(s["sc"]), sum(g.values())


if __name__ == "__main__":
    kind, seed, T = sys.argv[1], int(sys.argv[2]), float(sys.argv[3])
    rng = np.random.default_rng(seed)
    b, sig, nl = start(kind, rng)
    t0, cur, best, n, free, both = time.time(), 1e9, 1e9, 0, 0, Counter()
    while time.time() - t0 < T and best > 0:
        nb = neighbour(b, sig, nl, rng)
        q = score(nb, sig, nl)
        n, free = n + 1, free + (q[1] == 0)
        both[q[0] == 0, q[1] == 0] += 1
        e = q[0] + q[1] / 6
        if e <= cur or rng.random() < np.exp((cur - e) / 0.7):
            b, cur = nb, e
        if e < best:
            best = e
            print(round(time.time() - t0), n, "(open classes, tachyons, roots, scalars, classes)", q, flush=True)
    print("sampled", n, "without tachyon", free, "(closed, no tachyon):", dict(both))
