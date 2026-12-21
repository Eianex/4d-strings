"""Exact modular span check of the neutral W16 contact."""

import json
from collections import defaultdict
from itertools import combinations as cmb
from itertools import combinations_with_replacement as cwr
from itertools import product
from math import lcm
from pathlib import Path

import numpy as np
import sympy as sp
from opus_b46_su9_flavor_monoid import GRID
from opus_b46_su9_star_asymmetric import unequal_hessian
from opus_b46_su9_star_f10_d2 import K, matrix_map, ring
from opus_b46_su9_star_quadratic import certificate, dm, simp
from opus_b46_su9_star_s3 import PERMS
from opus_b46_su9_star_series import Series


def setup_values():
    data = unequal_hessian()
    d, *_, Q, J = certificate(*data)
    R0, q0 = ring("q", K)
    P = simp(dm(J.T).nullspace().to_Matrix() * Q.T)
    assert P.shape == (16, 72)
    file = Path(__file__).resolve().parents[1] / "data" / "opus_b46_su9_f14_seed.json"
    seed = json.loads(file.read_text())

    def dec(v):
        return R0.from_dict(
            {(int(j),): K([sp.QQ.convert(sp.Rational(a)) for a in b]) for j, b in v.items()}
        )

    D2 = [dec(v) for v in seed["d2"]]
    R, Qv, *us = ring(",".join(["q", *(f"x{i}" for i in range(16))]), K)

    def emb(a):
        return R.from_dict({(k[0], *(0,) * 16): c for k, c in a.items()})

    m = emb(dec(seed["modulus"]))
    U = matrix_map(P.T, R)(us)
    S = Series(
        *data[:3],
        [[R(K.from_sympy(x)) for x in d], [emb(x) for x in D2], U],
        5,
        parameters=R,
        modulus=m,
    )
    vv = []
    gg = []
    for C in (S.Cs, S.C):
        for t in cmb(range(9), 3):
            invariant = S.dot(C, S.wedge(*(S.fs[f] for f in t)))
            v = [[sp.S.Zero] * 4 for _ in range(3)]
            g = [[[sp.S.Zero] * 4 for _ in range(3)] for i in range(16)]
            for (k,), y in invariant.items():
                if k <= 2:
                    for e, p in y.items():
                        assert e[0] <= 1 and not sum(e[1:])
                        zz = list(p.to_list())
                        for il, z in enumerate(reversed(zz)):
                            v[k][2 * e[0] + il] += sp.Rational(z)
                elif k <= 5:
                    for e, p in y.items():
                        if not sum(e[1:]):
                            continue
                        assert sum(e[1:]) == 1 and e[0] <= 1
                        j = e[1:].index(1)
                        for il, z in enumerate(reversed(list(p.to_list()))):
                            g[j][k - 3][2 * e[0] + il] += sp.Rational(z)
            # q only appears at the second time jet, so no q² term can
            # survive in the products at the requested order.
            assert not any(x for a in v[:2] for x in a[2:])
            assert not any(x for r in g for a in r[:2] for x in a[2:])
            vv.append(v)
            gg.append(g)
    return np.array(vv, dtype=object), np.array(gg, dtype=object)


def integer_scale(a):
    den = lcm(*(int(x.q) for x in a.flat))
    b = np.array([int(x * den) for x in a.flat], dtype=object).reshape(a.shape)
    return b, den


def setup_pairs():
    ts = list(cmb(range(9), 3))
    ids = {t: k for k, t in enumerate(ts)}
    charge = [[0] * 4 for _ in range(9)]
    for j, (x, y) in enumerate(product((1, 2), repeat=2)):
        for f, d in ((GRID[0][0], 1), (GRID[0][y], -1), (GRID[x][0], -1), (GRID[x][y], 1)):
            charge[f][j] = d
    c = [tuple(sum(charge[f][k] for f in t) for k in range(4)) + (a,) for a in range(2) for t in ts]

    def compose(a, b):
        return tuple(a[b[i]] for i in range(9))

    ident = tuple(range(9))
    p, q = PERMS
    group = (ident, p, q, compose(p, q), compose(q, p), compose(p, compose(q, p)))
    parity = (1, -1, -1, 1, 1, -1)
    pairs = np.array(list(cwr(range(168), 2)))
    pid = {(i, j): k for k, (i, j) in enumerate(pairs)}
    group_idx = []
    group_sign = []
    for perm in group:
        ii = []
        ss = []
        for a, t in product(range(2), ts):
            v = [perm[f] for f in t]
            s = (-1) ** sum(v[i] > v[j] for i, j in cmb(range(3), 2))
            ii.append(a * 84 + ids[tuple(sorted(v))])
            ss.append(s)
        group_idx.append([pid[tuple(sorted((ii[i], ii[j])))] for i, j in pairs])
        group_sign.append([ss[i] * ss[j] for i, j in pairs])
    groups = np.array(group_idx).T
    signs = np.array(group_sign).T
    buckets = defaultdict(list)
    for r, (i, j) in enumerate(pairs):
        buckets[tuple(a + b for a, b in zip(c[i], c[j], strict=True))].append(r)
    cases = []
    for k, a in sorted(buckets.items()):
        for n in (k[-1] % 2, k[-1] % 2 + 2):
            dual = tuple(-x for x in k[:4]) + (n,)
            if k <= dual and dual in buckets:
                cases.append((np.array(a), np.array(buckets[dual])))
    return ts, pairs, groups, signs, np.array(parity), cases


def run(v, g, pairs, groups, signs, parity, cases, prime):
    sq = sp.sqrt_mod(-3, prime)
    assert sq is not None
    for sqrt in (int(sq), int(-sq)):
        for qv in (0, 1):
            w = np.array([1, sqrt, qv, qv * sqrt], dtype=np.int64)
            vals = ((v % prime).astype("int64") @ w) % prime
            grads = ((g % prime).astype("int64") @ w) % prime
            i, j = pairs.T
            V = np.zeros((len(pairs), 3), dtype=np.int64)
            D = np.zeros((len(pairs), 16, 3), dtype=np.int64)
            for n in range(3):
                for k in range(n + 1):
                    V[:, n] = (V[:, n] + vals[i, k] * vals[j, n - k]) % prime
                    D[:, :, n] = (
                        D[:, :, n]
                        + grads[i, :, k] * vals[j, n - k, None]
                        + vals[i, k, None] * grads[j, :, n - k]
                    ) % prime
            # Collect all six images and their orientation signs. The first
            # pair carries the extra parity projecting the full product to sign.
            Xr = (V[groups][:, :, ::-1] * signs[:, :, None]).reshape((-1, 18))
            Xl = (V[groups] * signs[:, :, None] * parity[None, :, None]).reshape((-1, 18))
            Dg = D[groups].transpose(0, 2, 1, 3)
            L = (Dg * signs[:, None, :, None] * parity[None, None, :, None]).reshape((-1, 16, 18))
            U = (Dg[:, :, :, ::-1] * signs[:, None, :, None]).reshape((-1, 16, 18))
            for a, b in cases:
                M = (L[a].transpose(1, 0, 2) @ Xr[b].T + Xl[a] @ U[b].transpose(1, 2, 0)) % prime
                if np.any(M):
                    c, i, j = np.argwhere(M != 0)[0]
                    return (int(a[i]), int(b[j]), int(c), sqrt, qv, int(M[c, i, j]))
    return None


def check_indexing():
    """A monomial and its marked q sqrt(-3) derivative in one orbit."""
    ts, pairs, images, signs, parity, _ = setup_pairs()
    idx = ts.index((0, 3, 6))
    row = int(np.flatnonzero(np.all(pairs == idx, axis=1))[0])
    V = np.zeros((168, 3, 4), dtype=object)
    G = np.zeros((168, 16, 3, 4), dtype=object)
    V[idx, 0, 0] = 1
    G[idx, 0, 2, 3] = 1
    p = 10000141
    t = np.array([row])
    got = run(V, G, pairs, images, signs, parity, [(t, t)], p)
    assert got is not None
    a, b, j, sqrt, q, z = got
    assert (a, b, j, q) == (row, row, 0, 1)
    assert z == 4 * sqrt % p


if __name__ == "__main__":
    check_indexing()
    print("Building exact factor jets", flush=True)
    V, G = setup_values()
    V, dv = integer_scale(V)
    G, dg = integer_scale(G)
    bound = 6 * 4 * 10 * 256 * 27 * max(map(abs, G.flat)) * max(map(abs, V.flat)) ** 3
    print("Integer numerator bound bits", bound.bit_length(), flush=True)
    ts, pairs, images, signs, parity, cases = setup_pairs()
    count = sum(len(a) * len(b) for a, b in cases)
    assert (len(cases), count) == (904, 392571)
    assert dv > 0 and dg > 0
    print("Meet-in-middle buckets, labels", len(cases), count, flush=True)
    M = 1
    p = 10**7
    while M <= 2 * bound:
        p = int(sp.nextprime(p))
        if p % 3 != 1:
            continue
        # Maximum inner product is at most 18*p² (<2^63).
        assert 36 * p * p < 2**63
        r = run(V, G, pairs, images, signs, parity, cases, p)
        if r is not None:
            a, b, j, s, q, m = r
            print(
                "Nonzero residues:",
                p,
                r,
                "label",
                [(x // 84, ts[x % 84]) for x in (*pairs[a], *pairs[b])],
                flush=True,
            )
            raise AssertionError("nonzero projected gradient")
        M *= p
        print("Pass prime", p, "CRT bits", M.bit_length(), flush=True)
    else:
        print("ALL EXACTLY ZERO (CRT bound surpassed)", flush=True)
