"""M26. Integer shell counts and independent right current filter, conditional on lift."""

import json
from collections import Counter
from itertools import product
from pathlib import Path

import numpy as np

E = 2 * np.eye(6, dtype=int)
for i, j in [(0, 2), (2, 3), (3, 4), (4, 5), (1, 3)]:
    E[i, j] = E[j, i] = -1
L = np.array([4, 3, 5, 6, 4, 2])

R = np.array([2, 3, 4, 6, 5, 4])


def shell(G, w, d, cap):
    # Integer quadratic form in units 1/d. Cauchy bound on each coordinate.
    from math import isqrt

    bounds = [isqrt(round(cap * t)) for t in np.linalg.inv(G).diagonal()]

    def walk(v):
        j = len(v)
        if j == len(w):
            yield tuple(v), int(v @ G @ v)
            return
        for x in range(-bounds[j] + (w[j] + bounds[j]) % d, bounds[j] + 1, d):
            u = np.array(v + [int(x)])
            if u @ partial[j] @ u <= cap + 1e-7:
                yield from walk(v + [int(x)])

    partial = [np.linalg.inv(np.linalg.inv(G)[: j + 1, : j + 1]) for j in range(len(w))]
    yield from walk([])


A = np.array([[2, -1], [-1, 2]])


def small(s, rest=False):
    for m in [0] if rest else [-1, 0, 1]:
        for v, k in shell(A, np.array([s + 2 * m, m]), 3, 18):
            yield v, k, m


def cyclic(i, a):
    out = Counter()
    # phases in units 1/72
    for K, n in shell(E, 2 * i * L + a * R, 3, 18):
        for (x, k, _), (y, j, _) in product(
            small(0, (i + a) % 3 == 0), small(i + a, (a - i) % 3 == 0)
        ):
            if n + 3 * (k + j) not in (0, 18):
                continue
            phase = (
                ((-24 if i == 1 else 24) if not a else (30 if i == 1 else -30))
                + 36
                + (24 if i == a else -12)
                - 24 * (i + a)
            )
            phase += 8 * (K[5] + 2 * y[0] - y[1])
            phase += 4 * (
                (i + a) % 3 * k
                + (a - i) % 3 * (j - 2 * (i + a) * (2 * y[0] - y[1]) + 2 * (i + a) ** 2)
            )
            phase %= 72
            if a:
                mult = {6: 2, 66: 2, 18: 1, 54: 1, 30: 0, 42: 0}[phase]
            else:
                mult = int(phase == 0)
            if mult:
                out[K[5], x, y] += mult * (6 if n + k + j == 0 else 1)
    return out


def common():
    out = Counter()
    blocks = [
        (p, k, c) for c in (-1, 0, 1) for p, k in shell(E, 2 * R + 3 * c * L, 9, 162) if k <= 144
    ]
    for t in product(blocks, repeat=3):
        n = sum(s[1] for s in t)
        if n > 144 or sum(s[2] for s in t) % 3:
            continue
        for (x, k, _), (y, j, _) in product(small(0), small(2)):
            if n + 9 * (k + j) != 162:
                continue
            if t[0] == t[1] == t[2]:
                phase = (
                    16 * t[0][0][0]
                    + 8 * (2 * y[0] - y[1])
                    + 4 * (2 * k + (j - 4 * (2 * y[0] - y[1]) + 8))
                )
                if phase % 72:
                    continue
            elif t != min(t, t[1:] + t[:1], t[2:] + t[:2]):
                continue
            out[sum(w[0][5] for w in t) // 3, x, y, tuple(sorted(v[2] for v in t))] += 1
    return out


def untwisted():
    # Nontrivial root orbits supply one copy per plane. A2 at shift 1/3 only on plane two.
    out = Counter()
    for p, n in shell(E, np.zeros(6, dtype=int), 1, 2):
        if n == 2 and (p[5] + 1) % 3 == 0:
            out[3 * p[5], (0, 0), (0, 0)] += 3
    for (x, y), n in shell(A, np.zeros(2, dtype=int), 1, 2):
        if n == 2 and (2 * x - y + 1) % 3 == 0:
            out[0, (0, 0), (3 * x, 3 * y)] += 1
    return out


d = json.loads((Path(__file__).resolve().parents[1] / "m26_reference.json").read_text())


def labels(f):
    i, a = f["sector"]
    n = f["copies"]
    p, q = [round(3 * t) for t in f["charges"][-2:]]
    assert (p - i - a - 2 * q) % 3 == 0
    for c in [1, -1] if n == 2 else [0]:
        yield (c, 0, q % 3)


def charge(t, r):
    return (
        ((1, 0), (0, 1), (-1, -1))[r % 3]
        if t == 1
        else tuple(-v for v in charge(1, -r))
        if t == 2
        else (0, 0)
    )


def vectors(f):
    for v in labels(f):
        yield tuple(charge(t, z) for t, z in zip(f["H thirds"], v, strict=False))


V = {f["name"]: list(vectors(f)) for f in d["fields"]}


def passes(t):
    return [
        idx
        for idx in product(*(range(len(V[k])) for k in t))
        if all(
            all(
                sum(c) == 0
                for c in zip(*[V[k][j][p] for k, j in zip(t, idx, strict=False)], strict=False)
            )
            for p in range(3)
        )
    ]
