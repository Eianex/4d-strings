# ruff: noqa: B007, B023, E501, E741
r"""D = 6, turn (1/3, 1/3) with h: search of the shifts v (order 3) and d (order 2) without tachyons and without untwisted scalars, by descent on the number of tachyons  (task origin-24).

v in the dual of L is excluded: there g would act on the right side only, and w = 0 in its sectors brings back neutral scalars.
Conditions: no left vector of norm 5/3 in L* + d and L* + v + d, none of norm 1 with whole v.w in L + d, v whole on every root with whole d.alpha.
Run: python FILE LEFTS.pkl OUT.pkl [SECONDS PER LATTICE] [strict | any] [NUMBERS OF ROOTS] [WANTED] [SEED]      (any: charged untwisted scalars allowed)
"""
import pickle
import sys
import time

import numpy as np
from origin22_half import highest
from origin24_string import Class, Mod, String, components, gravity


def n53(L, x, limit=np.inf):
    """Left vectors of norm 5/3 in L* + x; stops when the count is over the limit."""
    n = 0
    for r in L.rep:
        w = L.near(r + x, 5 / 3 + 1e-4)
        if len(w):
            n += int(((w * w).sum(1) > 1.5).sum())
            if n > limit:
                break
    return n


def descend(cost, move, x, steps, rng):
    c = cost(x)
    for _ in range(steps):
        if c == 0:
            break
        y = move(x)
        if y is None:
            continue
        q = cost(y, c)
        if q <= c:
            c, x = q, y
    return c, x


def patterns(L, R, rng, free=2):
    """Random order 2 shifts d by their products with the simple roots: every simple component gets nothing, a node of mark 1 (leaves a U(1)) or a node of mark 2; at least two nodes of mark 1."""
    S = components(R)
    marks = [highest(x, R) for x in S]
    A = np.concatenate(S)
    D = np.round(L.L @ A.T).astype(int).T
    sol = Mod(D, 2)
    off = np.r_[0, np.cumsum([len(x) for x in S])]
    while True:
        t, n1 = np.zeros(len(A), int), 0
        for m, o in zip(marks, off, strict=False):
            k = rng.choice([0, 1, 2], p=[.2, .6, .2])
            c = np.flatnonzero(m == k) if k else []
            if len(c):
                t[o + rng.choice(c)] = 1
                n1 += k == 1
        if n1 + L.L.shape[0] - len(A) < free:
            continue
        x = sol(t, rng)
        if x is not None and x.any():
            yield x, sol


def search(L, limit, rng, steps=60, want=3, strict=True):
    R, t0, found, stat = L.roots(), time.time(), [], {"d": 0, "v": 0, "best": 999, "best d": 999}
    whole = lambda x: abs(x - round(x)) < 1e-5                         # noqa: E731
    n = len(L.L)
    gen = patterns(L, R, rng, 2 if strict else 0)
    while time.time() - t0 < limit and len(found) < want:
        x, DS = next(gen)
        d = x @ L.L / 2

        def half(x):
            y = x + DS(np.zeros(len(DS.U), int), rng) @ L.L / 2
            c = np.linalg.solve(L.G, L.L @ y)
            y = (c - np.round(c - 1e-6 * rng.random(n))) @ L.L           # small representative
            return y if whole(y @ y) and np.abs(y).max() > 1e-6 else None
        if not whole(d @ d):
            continue
        c, d = descend(lambda x, m=np.inf: n53(L, x, m), half, d, 5, rng)
        stat["best d"] = min(c, stat["best d"])
        x = np.round(2 * np.linalg.solve(L.G, L.L @ d)).astype(int) % 2
        if c or not x.any():
            continue
        stat["d"] += 1
        d = 3 * (x @ L.L) / 2                                           # so that v.d is a multiple of 1/2, and 4 v.d whole
        E = R[np.abs(R @ d - np.round(R @ d)) < 1e-5]
        S = np.concatenate(components(E)) if len(E) else np.zeros((0, R.shape[1]))
        if not strict:
            S = S[:0]
        one = L.near(d, 1.)
        D = np.round(L.L @ S.T).astype(int)

        third = Mod(D.T, 3) if len(S) else None

        def draw():
            y = third(np.zeros(len(S), int), rng) if len(S) else rng.integers(0, 3, n)
            return None if y is None or not (y % 3).any() else 4 * (y @ L.L) / 3

        def ok(v):
            return v is not None and whole(1.5 * (v @ v)) and not any(L.inL(v - r) for r in L.rep) and not (len(one) and (np.abs(one @ v - np.round(one @ v)) < 1e-5).any())

        def move(v):
            y = draw()
            return None if y is None else (lambda z: z if ok(z) else None)(v + y)
        for _ in range(3):
            v = next((v for v in (draw() for _ in range(100)) if ok(v)), None)
            if v is None:
                break
            c, v = descend(lambda x, m=np.inf: n53(L, x + d, m), move, v, steps, rng)
            stat["v"] += 1
            stat["best"] = min(stat["best"], c)
            if c == 0:
                found.append((v, d))
                break
    return found, stat


if __name__ == "__main__":
    C, rng, out = Class("1/3,1/3 A2^2"), np.random.default_rng(int(sys.argv[7]) if len(sys.argv) > 7 else 0), []
    with open(sys.argv[1], "rb") as f:
        Ls = sorted(pickle.load(f), key=lambda L: abs(len(L.roots()) - 240))
    for L in Ls:
        if len(sys.argv) > 5 and str(len(L.roots())) not in sys.argv[5].split(","):
            continue
        found, stat = search(L, float(sys.argv[3]) if len(sys.argv) > 3 else 20, rng, strict=len(sys.argv) < 5 or sys.argv[4] == "strict", want=3 if len(sys.argv) < 7 else int(sys.argv[6]))
        print(L.name, len(L.roots()), stat, "found", len(found), flush=True)
        for v, d in found:
            s = String(C, L, [v, d]).spectrum()
            cnt = {}
            for a, x in s.items():
                for w, nr, k, m in x:
                    cnt[a, k if nr > .99 else "tachyon"] = cnt.get((a, k if nr > .99 else "tachyon"), 0) + m
            print("    ", {f"{a}{k}": z for (a, k), z in cnt.items()}, "gravitational anomaly", gravity(s), flush=True)
            out.append((L, v, d, cnt))
            with open(sys.argv[2], "wb") as f:
                pickle.dump(out, f)
