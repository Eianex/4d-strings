# ruff: noqa: E501, E741
r"""CORE-76: which inner directions keep a size after the turn  (report core-sizes.md, R12200 to R12219)

count   : neutral size scalars = left vibrations x right inner vibrations unchanged by the whole group = (1/|G|) sum tr(g left) tr(g right), exact; no turn, turn on both sides, turn on the right only; third and two half turns
rule    : the same number from the angles common to both sides; the strings with a turned left side that have none
six     : control: right turn (1,1)/6 with the left torus turned by (1,1)/3 (Hurwitz quaternions, D4), order 2 x 3, no free size in the unturned class, D = 6: glue, levels, and the sectors by modular transformations (H - V = 244)
strings : M30, M43, M44, M56, M51: lightest left charge of every massless field in every class; c = number of independent flat directions that move each plane, charged ones included; the same for fields neutral under our forces
c is exact: dim g_1 - (largest orbit of G_0 on g_1), over a prime field with random values (g_1 = left currents whose phase compensates the right one).  c = 0 <=> nothing in the unturned class moves that plane.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts CORE_DATA=<folder with the stored data> python core_sizes.py count | rule | six | strings
"""
import itertools
import sys
from collections import Counter
from fractions import Fraction as Q

import numpy as np


# ---------------------------------------------------------------- neutral sizes
def cyc(angles, k):
    """real trace of the turn with these angles (in turns, one per plane), k times"""
    return sum(2 * np.cos(2 * np.pi * float(a) * k) for a in angles)


def common(left, right):
    """left, right: {angle in [0, 1/2]: number of real directions}.  Real parameters: a x b for angles 0 and 1/2, a x b / 2 for the others."""
    return sum(Q(n * right.get(a, 0), 1 if a in (0, Q(1, 2)) else 2) for a, n in left.items())


def angles(t):
    c = Counter()
    for a in t:
        a = Q(a) % 1
        c[min(a, 1 - a)] += 2
    return c


def count():
    third, h1, h2 = (Q(1, 3),) * 3, (Q(1, 2), Q(1, 2), 0), (0, Q(1, 2), Q(1, 2))
    none = (0, 0, 0)
    add = lambda *v: tuple(sum(x) for x in zip(*v, strict=True))   # noqa: E731
    groups = {
        "no turn": [none],
        "third": [tuple(k * a for a in third) for k in range(3)],
        "sixth (1,1,2)/6": [(Q(k, 6), Q(k, 6), Q(k, 3)) for k in range(6)],
        "one half turn": [none, h1],
        "two half turns": [none, h1, h2, add(h1, h2)],
    }
    print("real neutral sizes: 6 x 6 (shape of the inner space, both halves) + 16 x 6 (left charges without partner x right inner)")
    for n, G in groups.items():
        for side in ("both", "right only"):
            if n == "no turn" and side != "both":
                continue
            a = sum(cyc(g, 1) * cyc(g if side == "both" else none, 1) for g in G) / len(G)
            b = sum(cyc(g, 1) * 16 for g in G) / len(G)
            still = sum(cyc(g, 1) for g in G) / len(G)
            print(f"  {n:16} {side:10}: shape {a:5.1f}, charges {b:5.1f}, right inner directions that stay {still:.1f}")
    print("  two space directions, always: 2 x 2 = 4 (graviton 2, dilaton, axion), 22 x 2 = 44 photon states")


def rule():
    r6, r3 = angles((Q(1, 6), Q(1, 6), Q(1, 3))), angles((Q(1, 3),) * 3)
    r62 = angles((Q(1, 6), Q(1, 3), Q(1, 2)))
    left = {"still, 22": {0: 22}, "same (1,1,2)/6 + 16 still": angles((Q(1, 6), Q(1, 6), Q(1, 3))) + Counter({0: 16}),
            "same (1,1,1)/3 + 16 still": angles((Q(1, 3),) * 3) + Counter({0: 16}),
            "two blocks exchanged, rank 8 each": {0: 14, Q(1, 2): 8}, "two pairs of planes exchanged (M1)": {0: 18, Q(1, 2): 4},
            "three blocks in a cycle, rank 6 each (M26)": {0: 10, Q(1, 3): 12}, "cycles 1, 2, 3, 6 twice": {0: 6, Q(1, 2): 4, Q(1, 3): 8, Q(1, 6): 4}}
    print("left side | right (1,1,2)/6 | right (1,1,1)/3 | right (1,2,3)/6")
    for n, L in left.items():
        assert sum(L.values()) == 22, (n, sum(L.values()))
        print(f"  {n:44} {str(common(L, r6)):>4} {str(common(L, r3)):>4} {str(common(L, r62)):>4}")


# ---------------------------------------------------------------- control in D = 6
def six():
    import cmath
    i4 = np.eye(4)
    def mul(a):   # left multiplication by the quaternion a  # noqa: E306
        w, x, y, z = a
        return np.array([[w, -x, -y, -z], [x, w, -z, y], [y, z, w, -x], [z, -y, x, w]])
    om = mul((-.5, .5, .5, .5))
    B = np.sqrt(2) * np.array([(1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (.5, .5, .5, .5)])       # rows: basis of the Hurwitz order, norm x 2
    D = np.linalg.inv(B).T
    assert round(np.linalg.det(B @ B.T)) == 4 and all(round(v) % 2 == 0 for v in np.diag(B @ B.T))
    gl, gr = om, -om
    whole = lambda M: np.abs(M - np.round(M)).max() < 1e-9   # noqa: E731
    assert whole(B @ gl.T @ D.T) and whole(B @ gr.T @ D.T)                    # both keep the lattice
    assert whole(D @ (gl - gr).T @ D.T)                                       # and act alike on its classes: (dual)(gl - gr) in the lattice
    ang = lambda M: sorted(round(abs(cmath.phase(x)) / 2 / np.pi, 4) for x in np.linalg.eigvals(M))   # noqa: E731
    print("lattice D4, left turn", ang(gl), "right turn", ang(gr), " det(1 - right) =", round(np.linalg.det(i4 - gr), 6))
    print("neutral sizes, torus:", sum(np.trace(np.linalg.matrix_power(gl, k)) * np.trace(np.linalg.matrix_power(gr, k)) for k in range(6)) / 6,
          " charges:", sum(16 * np.trace(np.linalg.matrix_power(gr, k)) for k in range(6)) / 6)
    # g also shifts one E8 by V (order 3) and the other by W (order 2); phases of all left currents
    V, W = np.array([1, 1, 0, 0, 0, 0, 0, 0]) / 3, np.array([1., 0, 0, 0, 0, 0, 0, 0])
    R = [s for a, b in itertools.combinations(range(8), 2) for s in (np.eye(8)[a] + np.eye(8)[b], np.eye(8)[a] - np.eye(8)[b], -np.eye(8)[a] + np.eye(8)[b], -np.eye(8)[a] - np.eye(8)[b])]
    R += [np.array(s) / 2 for s in itertools.product((1, -1), repeat=8) if np.prod(s) == 1]
    R = np.array(R)
    assert len(R) == 240
    p1, p2 = Counter((np.round(6 * R @ V) % 6).astype(int).tolist()), Counter((np.round(6 * R @ W) % 6).astype(int).tolist())
    print("phases (sixths) of the currents: E8", dict(p1), " E8'", dict(p2), " SO(8) {0: 8, 2: 10, 4: 10}  -> right scalars need 1 or 5: none, charged ones included")
    low = {"g": Q(-1) + 2 * Q(1, 9) + Q(1, 9) + Q(1, 2), "g2": Q(-1) + 2 * Q(1, 9) + Q(1, 9), "g3": Q(-1) + Q(1, 2)}
    print("lowest left energy:", {k: str(v) for k, v in low.items()}, " (must be a whole number of 1/6, 1/3, 1/2)")
    # one-loop count: F(0, l) = (2 - 2 cos 2 pi l / 6) x left trace; other sectors by modular transformations, weight -2
    N = 500
    def eta(t):  # noqa: E306
        return np.exp(2j * np.pi * t / 24) * np.prod(1 - np.exp(2j * np.pi * t * np.arange(1, N)))
    def e8(t, x):  # noqa: E306
        n = np.arange(-60, 61)
        out = 0
        for h, s in itertools.product((0, .5), (0, 1)):
            f = [np.sum(np.exp(1j * np.pi * t * (n + h)**2 + 2j * np.pi * y * (n + h)) * (-1.)**(s * n)) for y in x]
            out += np.prod(f) / 2
        return out
    def d4(t):  # noqa: E306
        n = np.arange(-60, 61)
        return (np.sum(np.exp(1j * np.pi * t * n**2))**4 + np.sum(np.exp(1j * np.pi * t * n**2) * (-1.)**n)**4) / 2
    def base(l, t):  # noqa: E306
        if l % 6 == 0:
            return 0
        tor = d4(t) / eta(t)**4 if l % 3 == 0 else (eta(t) / eta(3 * t))**2
        return (2 - 2 * np.cos(2 * np.pi * l / 6)) * e8(t, l * V) * e8(t, l * W) * tor / eta(t)**20
    def F(k, l, t, skip=0):  # noqa: E306
        if (k % 6, l % 6) == (0, 0):
            return 0
        d = np.gcd.reduce([k % 6, l % 6, 6])
        found = 0
        for c, e in itertools.product(range(0, 8), range(-7, 8)):
            if (c, e) != (0, 0) and np.gcd(c, e) == 1 and (d * c - k) % 6 == 0 and (d * e - l) % 6 == 0:
                if found == skip:
                    a = next(a for a in range(-60, 60) if (e == 0 or (a * e - 1) % c == 0 if c else a * e == 1))
                    if e == 0:
                        a, b = 0, -c
                    else:
                        b = (a * e - 1) // c if c else 0
                    assert a * e - b * c == 1
                    return (c * t + e)**2 * base(d, (a * t + b) / (c * t + e))
                found += 1
        return None
    t = .13 + .9j
    worst = max(abs(F(k, l, t) - F(k, l, t, s)) for k in range(6) for l in range(6) for s in (1, 2) if F(k, l, t, s) is not None)
    shift = max(abs(F(k, l, t + 1) - F(k, l + k, t)) for k in range(6) for l in range(6))
    print(f"sectors: two or three ways to reach each one agree to {worst:.0e}; t -> t + 1 to {shift:.0e} (values of size {abs(F(1, 0, t)):.0f})")
    M, y = 64, 1.
    tot = 0
    for k in range(6):
        f = np.array([sum(F(k, l, x + 1j * y) for l in range(6)) / 6 for x in np.arange(M) / M])
        co = [(f * np.exp(-2j * np.pi * n * (np.arange(M) / M + 1j * y))).mean().real for n in (-1, 0)]
        tot += np.array(co)
        print(f"   class g^{k}: level -1: {co[0]:.6f}, massless 2 (V - H) + gravity: {co[1]:.6f}")
    print(f"   sum {tot.round(6)}; gravity 8, so H - V = {(8 - tot[1]) / 2:.6f}")


# ---------------------------------------------------------------- charged flat directions
PR = 2147483629


def rank_mod(A):
    A = A.copy() % PR
    r = 0
    for c in range(A.shape[1]):
        k = np.flatnonzero(A[r:, c])
        if not len(k):
            continue
        A[[r, r + k[0]]] = A[[r + k[0], r]]
        A[r] = A[r] * pow(int(A[r, c]), -1, PR) % PR
        o = np.flatnonzero(A[:, c])
        o = o[o != r]
        A[o] = (A[o] - A[o, c][:, None] * A[r] % PR) % PR
        r += 1
        if r == len(A):
            break
    return r


def simple(roots):
    """simple roots of the closed root system made by these vectors"""
    key = lambda x: tuple(np.round(720 * x).astype(int))   # noqa: E731
    have = {key(x): x for x in roots}
    new = list(have.values())
    while new:
        A = np.array(list(have.values()))
        nxt = []
        for x in new:
            for y in A[np.round(A @ x).astype(int) == -1]:
                if key(x + y) not in have:
                    have[key(x + y)] = x + y
                    nxt.append(x + y)
        new = nxt
    A = np.array(list(have.values()))
    A = np.vstack([A, -A])
    f = A @ np.random.default_rng(3).normal(size=A.shape[1])
    pos = A[f > 0][np.argsort(f[f > 0])]
    s = []
    for x in pos:
        if all(round(float(x @ y)) <= 0 for y in s):
            s.append(x)
    s = np.array(s)
    assert np.linalg.matrix_rank(s, 1e-6) == len(s)
    return s


def flat(g0, s, cartan=None, tries=3):
    """c = dim g_1 - dim of the largest orbit of G_0.  g0: unbroken roots, s: charges of the fields of one plane"""
    if not len(s):
        return 0
    sim = simple(np.vstack([g0, s]) if len(g0) else s)
    crd = lambda x: np.round(x @ np.linalg.pinv(sim)).astype(int)   # noqa: E731
    c0, c1, gram = crd(g0) if len(g0) else np.zeros((0, len(sim)), int), crd(s), np.round(sim @ sim.T).astype(int)
    assert np.abs(c1 @ sim - s).max() < 1e-6
    low = np.tril(gram, -1) + np.diag(np.diag(gram) // 2)                      # sign(a, b) = (-1)^(a low b)
    at = {tuple(x): i for i, x in enumerate(c1.tolist())}
    best = 0
    for seed in range(tries):
        v = np.random.default_rng(seed).integers(1, PR, len(s))
        A = np.zeros((len(c0) + len(sim), len(s)), np.int64)
        for i, b in enumerate(c0):
            for j, a in enumerate(c1):
                k = at.get(tuple((a + b).tolist()))
                if k is not None:
                    A[i, k] = (1 - 2 * int(b @ low @ a % 2)) * int(v[j]) % PR
        for i in range(len(sim)):
            A[len(c0) + i] = c1[:, i] * v % PR
        best = max(best, rank_mod(A))
    return len(s) - best


def strings():
    import random

    import core_forces as F
    from core_level2_best import reading
    from core_level2_orders import load
    from core_two import affine, triples
    from one_heavy_children_screen import build
    S = {n: M for n, M, _ in itertools.islice(F.strings(), 7) if n in ("M30", "M43", "M44")}
    d = F.load("m43_shift.json")
    p, r = d["parent"], next(r for r in d["daughters"] if str(r["content"]) == "51")
    M = S["M43"]
    S["M56"] = build(M.L, tuple(p["V"]), np.array(r["l"]), r["k"], M.c, M.w, np.array(r["Y"]))
    T, ch, M = load(F.load("core_families_h.json")[271])
    M.g, M.K = T.roots(), M.a
    A, B, w, _, lab = reading(T, M)
    S["M51"] = M
    for n, M in S.items():
        P, K, h, g0 = M.P, np.asarray(M.K), np.round(M.h).astype(int), M.g
        print(f"{n}: {len(g0)} unbroken roots, {len(P)} chiral fields; classes {dict(sorted(Counter(K.tolist()).items()))}; smallest left charge squared by class", {k: round(float((P[K == k]**2).sum(1).min()), 3) for k in sorted(set(K.tolist()))})
        ours = np.vstack([M.c, M.w, M.Y]) if hasattr(M, "c") else np.vstack([np.reshape(x, (-1, P.shape[1])) for x in (*A, *B, w)])
        for j in range(3):
            i = np.flatnonzero((K == 0) & (h[:, j] == 1))
            s = P[i]
            c = flat(g0, s)
            hit = affine(s, 3000, random.Random(1)) if c else None
            neu = s[np.abs(s @ ours.T).max(1) < 1e-6] if n != "M51" else s[[lab[x] == (0, 0, 0, 0) for x in i]]
            g1 = g0[np.abs(g0 @ ours.T).max(1) < 1e-6]
            c1 = flat(g1, neu)
            print(f"   plane {j + 1}: {len(s)} fields, c = {c}" + (f" (example of closed set {hit}, commuting triples {triples(s)})" if hit else "") + f"; neutral under our forces: {len(neu)} fields, c = {c1}" + (f" (closed set {affine(neu, 3000, random.Random(1))})" if c1 else ""), flush=True)


if __name__ == "__main__":
    globals()[sys.argv[1]]()
