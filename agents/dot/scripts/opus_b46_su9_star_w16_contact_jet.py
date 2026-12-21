"""Exact third-jet image of neutral W16 direct contacts, with F18 repair."""

import argparse
import json
from itertools import product
from math import prod
from multiprocessing import get_context

import numpy as np
import sympy as sp
from opus_b46_su9_star_f10_d2 import K, extend, matrix_map, ring
from opus_b46_su9_star_f12_channels import model
from opus_b46_su9_star_f15_higher import fast_wedge
from opus_b46_su9_star_quadratic import dm
from opus_b46_su9_star_series import Series
from opus_b46_su9_star_w16_direct import setup_pairs
from opus_b46_su9_star_w18_contact_rank import alljets as higher_jets
from opus_b46_su9_star_w18_contact_rank import exact as higher_exact
from opus_b46_su9_star_w18_contact_rank import (
    geometry,
    label_of,
    pair_basis,
    parms,
    project,
    rat,
)
from opus_b46_su9_star_w18_direct import realvec
from opus_b46_su9_star_w18_transfer import SEED, transfer


def factors(data, args, T, W9):
    seed = json.loads(SEED.read_text())
    R0, _ = ring("q", K)

    def decode(v):
        return R0.from_dict(
            {(int(i),): K([sp.QQ.convert(sp.Rational(a)) for a in b]) for i, b in v.items()}
        )

    m0 = decode(seed["modulus"])
    ds = [[R0(K.from_sympy(x)) for x in args[0]], [decode(x) for x in seed["d2"]]]
    extend(data, args, R0, ds, 4, W9, modulus=m0)
    R, q, *xs = ring(",".join(["q", *(f"x{i}" for i in range(16))]), K)

    def lift(x):
        return R.from_dict({(k[0], *(0,) * 16): c for k, c in x.items()})

    P, C, B = T
    U = matrix_map(P.T, R)(xs)
    V = [a + q * b for a, b in zip(matrix_map(C.T, R)(xs), matrix_map(B.T, R)(xs), strict=True)]
    m = lift(m0)
    S = Series(
        *data[:3], [[lift(x) for x in d] for d in ds[:3]] + [U, V], 7, parameters=R, modulus=m
    )
    ts = setup_pairs()[0]
    fw = fast_wedge(S)
    values = []
    grads = []
    eye = [tuple(int(i == j) for j in range(16)) for i in range(16)]

    def parts(v, e):
        return [r for qj in (0, 1) for r in realvec(v.get((qj, *e), K.zero))]

    for c, t in product(range(2), ts):
        p = S.dot((S.Cs, S.C)[c], fw(((), (), ()), t))
        v = [p.get((i,), R.zero).rem(m) for i in range(4)]
        h = [p.get((4 + i,), R.zero).rem(m) for i in range(4)]
        assert all(not sum(key[1:]) for vv in v for key in vv)
        values.append([parts(vv, (0,) * 16) for vv in v])
        grads.append([[parts(hh, e) for e in eye] for hh in h])
    return np.array(values, dtype=object), np.array(grads, dtype=object), m0


def eval_field(V, p, r, q):
    # Reduce q*r before the four-coordinate inner product to avoid overflow.
    w = np.array([1, r, q, q * r % p], dtype=np.int64)
    return ((V % p).astype("int64") @ w) % p


def pair_arrays(V, D, p, pairs, groups, signs, parity):
    i, j = pairs.T
    z = []
    u = []
    for n in range(4):
        z.append(sum(V[i, k] * V[j, n - k] for k in range(n + 1)) % p)
        u.append(
            sum(D[i, k] * V[j, n - k, None] + D[j, k] * V[i, n - k, None] for k in range(n + 1)) % p
        )
    Vp = np.stack(z, axis=1)
    Dp = np.stack(u, axis=2)
    Xr = (Vp[groups][:, :, ::-1] * signs[:, :, None]).reshape((-1, 24))
    Xl = (Vp[groups] * signs[:, :, None] * parity[None, :, None]).reshape((-1, 24))
    Dg = Dp[groups].transpose(0, 2, 1, 3)
    L = (Dg * signs[:, None, :, None] * parity[None, None, :, None]).reshape((-1, D.shape[2], 24))
    R = (Dg[:, :, :, ::-1] * signs[:, None, :, None]).reshape((-1, D.shape[2], 24))
    return Xr, Xl, L, R


def exact(F, G, ids, sg, pairs, labels, R, m):
    def pof(z):
        return R.from_dict(
            {(i,): K([sp.QQ.convert(z[2 * i + 1]), sp.QQ.convert(z[2 * i])]) for i in (0, 1)}
        )

    left, right = labels
    out = []
    for h in range(G.shape[2]):
        w = R.zero
        for g in range(6):
            ix = (*pairs[ids[left, g]], *pairs[ids[right, g]])
            s = int(sg[left, g] * sg[right, g]) * (-1 if g in (1, 2, 5) else 1)
            fs = [[pof(F[i, k]) for k in range(4)] for i in ix]
            gs = [[pof(G[i, k, h]) for k in range(4)] for i in ix]
            for i in range(4):
                t = [fs[j] if j != i else gs[i] for j in range(4)]
                for a in range(4):
                    for b in range(4 - a):
                        for c in range(4 - a - b):
                            w += s * t[0][a] * t[1][b] * t[2][c] * t[3][3 - a - b - c]
        out.append(w.rem(m))
    return out


def norm(A):
    return max(abs(a) + 2 * abs(b) + abs(c) + 2 * abs(d) for a, b, c, d in A.reshape(-1, 4))


def calc(F, G, p, r, q, tables):
    return pair_arrays(eval_field(F, p, r, q), eval_field(G, p, r, q), p, *tables)


def test(blocks, p, difference, cases):
    memo = {}
    n = 0

    def select(index, ori):
        k = (id(index), ori)
        if k not in memo:
            V = [
                (Xl[index], L[index].transpose(1, 0, 2))
                if ori == 0
                else (Xr[index], R[index].transpose(1, 0, 2))
                for Xr, Xl, L, R in blocks
            ]
            R = np.hstack(
                [np.hstack((X, Z.transpose(1, 0, 2).reshape(len(index), -1))) for X, Z in V]
            )
            ii = pair_basis(R % p, p)
            memo[k] = [(X[ii], Z[:, ii]) for X, Z in V]
        return memo[k]

    for a, b in cases:
        L = select(a, 0)
        R = select(b, 1)
        n += len(L[0][0]) * len(R[0][0])
        last = 0
        for sign, (x, u), (X, U) in zip(([1, -1] if difference else [1]), L, R, strict=True):
            last = last + sign * (u @ X.T + x @ U.transpose(0, 2, 1))
        assert not np.any(last % p)
    return n


def witnesses(F, G, setup, m):
    ts, pairs, ids, sg, _, _ = setup
    rows = [
        ((0, (2, 3, 5)), (0, (5, 6, 7)), (1, (0, 1, 4)), (1, (0, 7, 8))),
        ((0, (2, 3, 5)), (1, (5, 6, 7)), (0, (0, 1, 4)), (1, (0, 7, 8))),
        ((0, (2, 3, 5)), (1, (5, 6, 7)), (0, (0, 1, 8)), (1, (0, 1, 6))),
    ]
    out = []
    for z in rows:
        a, b, c, d = sorted(84 * s + ts.index(t) for s, t in z)
        i = int(np.flatnonzero(np.all(pairs == (a, b), axis=1))[0])
        j = int(np.flatnonzero(np.all(pairs == (c, d), axis=1))[0])
        v = exact(F, G, ids, sg, pairs, (i, j), m.ring, m)
        assert all(not x or set(x) == {(0,)} for x in v)
        out.append([K.to_sympy(x.const()) for x in v])
        print("Independent W16 representative", z, out[-1][:3], flush=True)
    T = dm(sp.Matrix(out))
    assert T.rank() == 3
    return T


def w18_rows(ctx):
    t = (0, 3, 6)
    bare = tuple((i, ()) for i in t)
    mark = ((0, (0, 0)), (3, ()), (6, ()))
    refs = (
        ((0, mark), (0, bare), (0, bare), (0, bare)),
        ((0, mark), (0, bare), (1, bare), (1, bare)),
        (
            (0, ((2, ()), (3, (1,)), (7, ()))),
            (1, ((2, ()), (4, (0,)), (5, ()))),
            (1, ((0, ()), (4, ()), (7, ()))),
            (1, ((0, ()), (6, ()), (7, ()))),
        ),
    )
    keys = sorted(
        {(c, tuple(sorted((p[i], w) for i, w in t))) for z in refs for c, t in z for p in parms()}
    )
    idx, _, ids, sg = geometry([keys])
    V0, V1, G0, G1, Gq = higher_jets(*ctx, [keys])
    rows = []
    for z in refs:
        lb = label_of([idx[k] for k in z], ids, sg)
        rows.append(higher_exact((V0, V1), (G0, G1), lb))
        assert not any(higher_exact((V0, V1), (np.zeros_like(G0), Gq), lb, qpart=True))
    out = sp.Matrix(rows)
    assert dm(out).rank() == 3
    return out


def worker(p):
    F, G, Gp, tables, cases = _CERT
    r = int(sp.sqrt_mod(-3, p))
    n = 0
    for s in (r, -r):
        base = calc(F, G, p, s, 0, tables)
        hi = calc(F, G, p, s, 1, tables)
        n += test((base, hi), p, True, cases)
        n += test((calc(F, Gp, p, s, 0, tables),), p, False, cases)
    return p, n


def run(workers=1):
    global _CERT
    ctx = transfer()
    _, _, W9 = model()
    V, G, m = factors(*ctx, W9)
    assert not np.any(V[:, :2, 2:]) and not np.any(G[:, :2, :, 2:])
    setup = setup_pairs()
    T = witnesses(V, G, setup, m)
    W = w18_rows(ctx)
    assert dm(W[:2, :].col_join(T.to_Matrix())).rank() == 3
    joint = dm(W.col_join(T.to_Matrix()))
    assert joint.rank() == 4 and joint.rref()[1] == (0, 1, 2, 9)
    cols = list(joint.rref()[1])
    rho = sp.sqrt(-3)
    a = sp.Matrix(
        [
            -sp.Rational(253, 26) + sp.Rational(83, 78) * rho,
            sp.Rational(30, 91) * (1 - rho),
            -sp.Rational(9, 7) - sp.Rational(135, 91) * rho,
            1,
        ]
    )
    b = sp.Matrix(
        [
            sp.Rational(7705, 3798) - sp.Rational(7811, 11394) * rho,
            (80 + 70 * rho) / 633,
            1,
            0,
        ]
    )
    assert not any((dm(T.to_Matrix()[:, cols]) * dm(a)).to_Matrix())
    assert not any((dm(W[:, cols]) * dm(b)).to_Matrix())

    D = project(
        T.nullspace().to_Matrix(),
        (G[:, :, :, :2].reshape(-1, G.shape[2], 2), G[:, :, :, 2:].reshape(-1, G.shape[2], 2)),
    )
    Gp = np.concatenate(D, axis=2).reshape((*G.shape[:2], 13, 4))
    (V,), _ = rat((V,))
    (G,), _ = rat((G,))
    (Gp,), _ = rat((Gp,))
    b = 480 * norm(V) ** 3 * max(norm(G), norm(Gp))
    _CERT = V, G, Gp, setup[1:5], setup[5]
    ps = []
    p = 10**8
    while prod(ps) <= 2 * b:
        p = int(sp.nextprime(p))
        if p % 3 == 1:
            assert 96 * p * p < 2**63
            ps.append(p)
    print(
        "W16 CRT bound bits",
        b.bit_length(),
        "primes",
        len(ps),
        "CRT bits",
        prod(ps).bit_length(),
        flush=True,
    )
    if workers == 1:
        for p, n in map(worker, ps):
            print("Passed prime", p, n, flush=True)
    else:
        with get_context("fork").Pool(workers) as pool:
            for p, n in pool.imap_unordered(worker, ps):
                print("Passed prime", p, n, flush=True)
    print("Exact W16 contact rank 3, independent of q, combined W16/W18 rank 4", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=1)
    run(parser.parse_args().workers)
