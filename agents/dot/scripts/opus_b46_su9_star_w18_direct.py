"""Leading neutral twelve-F W18 contact: one twice-dressed leg."""

from collections import defaultdict
from itertools import combinations as cmb
from itertools import combinations_with_replacement as cwr
from itertools import product
from math import lcm

import numpy as np
import sympy as sp
from opus_b46_su9_flavor_monoid import GRID
from opus_b46_su9_star_asymmetric import unequal_hessian
from opus_b46_su9_star_f10_d2 import K, matrix_map, ring
from opus_b46_su9_star_quadratic import certificate, dm, simp
from opus_b46_su9_star_s3 import PERMS
from opus_b46_su9_star_series import Series

TS = list(cmb(range(9), 3))
BARE = [(c, t, -1, ()) for c, t in product(range(2), TS)]
# Only the two undressed slots must have distinct flavours. Move the
# twice-dressed leg to slot 0 by wedge antisymmetry, keeping its flavour
# independent of the two bare legs.
MARK = [
    (c, (f, *tail), 0, w)
    for c, f, tail, w in product(range(2), range(9), cmb(range(9), 2), product((0, 1), repeat=2))
]
KEYS = BARE + MARK
IDX = {x: i for i, x in enumerate(KEYS)}


def factorjets():
    data = unequal_hessian()
    d, *_, Q, J = certificate(*data)
    R, *us = ring(",".join(f"x{i}" for i in range(16)), K)
    L = simp(dm(J.T).nullspace().to_Matrix() * Q.T)
    u = matrix_map(L.T, R)(us)
    S = Series(*data[:3], [u], 1, parameters=R)
    vectors = {w: [S.mv(S.word(w), f) for f in S.fs] for w in product((0, 1), repeat=2)}
    V = []
    G = []
    for c, t, j, w in KEYS:
        F = [S.fs[i] if k != j else vectors[w][i] for k, i in enumerate(t)]
        x = S.dot((S.Cs, S.C)[c], S.wedge(*F))
        m0 = x.get((0,), R.zero)
        m1 = x.get((1,), R.zero)
        assert all(not sum(m) for m in m0)
        assert all(sum(m) == 1 for m in m1)
        V.append(realvec(m0.const()))
        G.append(
            [realvec(m1.get(tuple(int(j == i) for j in range(16)), K.zero)) for i in range(16)]
        )
    V = np.array(V, dtype=object)
    G = np.array(G, dtype=object)
    return V, G


def realvec(a):
    coords = [sp.Rational(x) for x in reversed(a.to_list())]
    return (coords + [sp.S.Zero] * 2)[:2]


def scale(x):
    d = lcm(*(int(a.q) for a in x.flat))
    return np.array([int(a * d) for a in x.flat], dtype=object).reshape(x.shape)


def setup(V):
    q = [[0] * 4 for _ in range(9)]
    for j, (x, y) in enumerate(product((1, 2), repeat=2)):
        for f, s in ((GRID[0][0], 1), (GRID[0][y], -1), (GRID[x][0], -1), (GRID[x][y], 1)):
            q[f][j] = s
    charge = [
        tuple(sum(q[i][k] for i in t) for k in range(4)) + ((c + w.count(0)) % 2,)
        for c, t, j, w in KEYS
    ]
    valid = np.any(V != 0, axis=1)
    lb = [
        (i, j)
        for i in range(len(BARE), len(KEYS))
        for j in range(len(BARE))
        if valid[i] or valid[j]
    ]
    rb = [p for p in cwr(range(len(BARE)), 2) if any(valid[list(p)])]

    def compose(a, b):
        return tuple(a[b[i]] for i in range(9))

    ident = tuple(range(9))
    p, q = PERMS
    group = (ident, p, q, compose(p, q), compose(q, p), compose(p, compose(q, p)))
    signs = (1, -1, -1, 1, 1, -1)
    f_orb = np.zeros((len(KEYS), 6), dtype=int)
    f_sgn = np.zeros((len(KEYS), 6), dtype=np.int8)
    for i, (c, t, j, w) in enumerate(KEYS):
        for g, perm in enumerate(group):
            v = [perm[f] for f in t]
            if j < 0:
                vs = tuple(sorted(v))
                signs_here = sum(v[k] > v[jj] for k, jj in cmb(range(3), 2))
            else:
                assert j == 0
                vs = (v[0], *sorted(v[1:]))
                signs_here = int(v[1] > v[2])
            f_orb[i, g] = IDX[c, vs, j, w]
            f_sgn[i, g] = (-1) ** signs_here
    buckets = []
    both = []
    for pairs in (lb, rb):
        B = defaultdict(list)
        for n, (i, j) in enumerate(pairs):
            a, b = charge[i], charge[j]
            key = tuple(a[k] + b[k] for k in range(4)) + (
                (a[-1] + b[-1]) % 2,
                int(valid[i]) + int(valid[j]),
            )
            B[key].append(n)
        indices = np.array(pairs, dtype=int)
        both.append(
            (
                f_orb[indices[:, 0]],
                f_orb[indices[:, 1]],
                f_sgn[indices[:, 0]] * f_sgn[indices[:, 1]],
            )
        )
        buckets.append(B)
    cases = []
    for k, a in sorted(buckets[0].items()):
        for n in range(3 - k[-1], 3):
            inv = tuple(-i for i in k[:4]) + (k[4], n)
            if inv in buckets[1]:
                cases.append((np.array(a), np.array(buckets[1][inv])))
    return lb, rb, both, cases, np.array(signs)


def modular(V, G, both, cases, signs, p):
    r = sp.sqrt_mod(-3, p)
    assert r is not None
    v = (V % p).astype("int64")
    g = (G % p).astype("int64")
    for z in (int(r), int(-r)):
        w = np.array([1, z], dtype=np.int64)
        F = v @ w % p
        D = g @ w % p
        arrays = []
        for k, (a, b, orient) in enumerate(both):
            xs = (F[a] * F[b]) % p
            gs = (D[a] * F[b, None] + D[b] * F[a, None]) % p
            sign = orient * (signs if k == 0 else 1)
            arrays.append((xs * sign, (gs * sign[:, :, None]).transpose(0, 2, 1)))
        V0, G0 = arrays[0]
        V1, G1 = arrays[1]
        for a, b in cases:
            C = (G0[a].transpose(1, 0, 2) @ V1[b].T + V0[a] @ G1[b].transpose(1, 2, 0)) % p
            if np.any(C):
                i, j, k = np.argwhere(C != 0)[0]
                return int(i), int(a[j]), int(b[k]), z, int(C[i, j, k])
    return None


def check_indexing():
    """Only the identity image of the marked factor supplies a derivative."""
    V = np.array([[0, 0], [1, 0], [1, 0], [1, 0], [0, 0]], dtype=object)
    G = np.zeros((5, 16, 2), dtype=object)
    G[0, 0, 1] = 1
    left = (np.array([[0, 4, 4, 4, 4, 4]]), np.array([[1] * 6]), np.ones((1, 6), int))
    right = (np.array([[2] * 6]), np.array([[3] * 6]), np.ones((1, 6), int))
    t = np.array([0])
    p = 10000141
    got = modular(V, G, (left, right), [(t, t)], np.array([1, -1, -1, 1, 1, -1]), p)
    assert got is not None
    i, a, b, z, value = got
    assert (i, a, b) == (0, 0, 0) and value == z % p


def main():
    check_indexing()
    V, G = factorjets()
    L, R, both, cases, signs = setup(V)
    V, G = scale(V), scale(G)
    bound = 6 * 4 * 16 * 9 * max(map(abs, G.flat)) * max(map(abs, V.flat)) ** 3
    assert (len(L), len(R), len(cases)) == (361584, 7641, 304)
    assert sum(len(a) * len(b) for a, b in cases) == 5325264
    print(
        "Pair sets",
        len(L),
        len(R),
        "buckets",
        len(cases),
        "labels",
        sum(len(a) * len(b) for a, b in cases),
        "bound bits",
        bound.bit_length(),
        flush=True,
    )
    M = 1
    p = 10**7
    while M <= 2 * bound:
        p = int(sp.nextprime(p))
        if p % 3 != 1:
            continue
        assert 12 * p * p < 2**63
        ans = modular(V, G, both, cases, signs, p)
        if ans:
            i, a, b, z, v = ans
            print("nonzero", p, ans, [KEYS[j] for j in (*L[a], *R[b])], flush=True)
            raise AssertionError("nonzero projected gradient")
        M *= p
        print("prime passed", p, M.bit_length(), flush=True)
    else:
        print("ALL EXACTLY ZERO at neutral W18 direct leading jet", flush=True)


if __name__ == "__main__":
    main()
