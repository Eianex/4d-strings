"""Exact rank of the direct neutral W18 to F19 compatibility map."""

import argparse
from collections import defaultdict
from itertools import combinations as cmb
from itertools import combinations_with_replacement as cwr
from itertools import product
from math import lcm, prod
from multiprocessing import get_context

import numpy as np
import sympy as sp
from flint import nmod_mat
from opus_b46_su9_flavor_monoid import GRID
from opus_b46_su9_star_f10_d2 import K
from opus_b46_su9_star_f15_higher import fast_wedge
from opus_b46_su9_star_quadratic import dm
from opus_b46_su9_star_s3 import PERMS
from opus_b46_su9_star_w18_direct import realvec
from opus_b46_su9_star_w18_transfer import series, transfer
from sympy.polys.matrices import DomainMatrix

BASE = [(i, ()) for i in range(9)]
ONCE = [(i, (w,)) for i, w in product(range(9), range(2))]
TWICE = [(i, w) for i, w in product(range(9), product(range(2), repeat=2))]


def factors():
    groups = [
        [t for t in cmb(BASE, 3)],
        [tuple(sorted([f, *t])) for f, t in product(ONCE, cmb(BASE, 2))],
        [tuple(sorted([f, *t])) for f, t in product(TWICE, cmb(BASE, 2))],
        [tuple(sorted([f, *t])) for f, t in product(BASE, cmb(ONCE, 2))],
    ]
    blocks = [[(c, t) for c, t in product(range(2), tup)] for tup in groups]
    assert list(map(len, blocks)) == [168, 1296, 2592, 2754]
    return blocks


def parms():
    p, r = PERMS

    def comp(a, b):
        return tuple(a[b[i]] for i in range(9))

    return (tuple(range(9)), p, r, comp(p, r), comp(r, p), comp(p, comp(r, p)))


def alljets(data, args, T, blocks):
    S, R, q = series(data, args, T)
    wedge = fast_wedge(S)
    eye = [tuple(int(i == j) for j in range(16)) for i in range(16)]
    V0, V1, G0, G1, Gq = [], [], [], [], []
    for block in blocks:
        for c, t in block:
            z = S.dot((S.Cs, S.C)[c], wedge(tuple(w for i, w in t), tuple(i for i, w in t)))
            f0 = z.get((0,), R.zero)
            f1 = z.get((1,), R.zero)
            f2 = z.get((2,), R.zero)
            V0.append(realvec(f0.const()))
            V1.append(realvec(f1.const()))
            G0.append([realvec(f1.get((0, *e), K.zero)) for e in eye])
            G1.append([realvec(f2.get((0, *e), K.zero)) for e in eye])
            Gq.append([realvec(f2.get((1, *e), K.zero)) for e in eye])
        print("factor block done", len(block), len(V0), flush=True)
    return tuple(np.array(x, dtype=object) for x in (V0, V1, G0, G1, Gq))


def field_pair(a):
    return K([sp.QQ.convert(a[1]), sp.QQ.convert(a[0])])


def exact(F, G, label, qpart=False):
    """The first jet projected response of a single sign orbit."""
    out = []
    for h in range(G[0].shape[1]):
        val = K.zero
        for g in range(6):
            inds = [j for j, s in label[g]]
            sign = (-1 if g in (1, 2, 5) else 1) * np.prod([s for j, s in label[g]])
            p0, p1 = [[field_pair(P[j]) for j in inds] for P in F]
            d0, d1 = [[field_pair(D[j, h]) for j in inds] for D in G]
            for i in range(4):
                z = d1[i]
                for j in range(4):
                    if i != j:
                        z *= p0[j]
                val += int(sign) * z
                if qpart:
                    continue
                for j in range(4):
                    if i == j:
                        continue
                    w = d0[i] * p1[j]
                    for k in range(4):
                        if k not in (i, j):
                            w *= p0[k]
                    val += int(sign) * w
        out.append(K.to_sympy(val))
    return out


def geometry(blocks):
    idx = {x: i for i, x in enumerate(sum(blocks, []))}
    q = [[0] * 4 for _ in range(9)]
    for j, (x, y) in enumerate(product((1, 2), repeat=2)):
        for f, s in ((GRID[0][0], 1), (GRID[0][y], -1), (GRID[x][0], -1), (GRID[x][y], 1)):
            q[f][j] = s
    ch = [
        tuple(sum(q[i][k] for i, w in t) for k in range(4))
        + ((c + sum(w.count(0) for i, w in t)) % 2,)
        for c, t in idx
    ]
    ids = np.zeros((len(idx), 6), dtype=int)
    sg = np.zeros((len(idx), 6), dtype=np.int8)
    for k, (c, t) in enumerate(idx):
        for g, p in enumerate(parms()):
            ts = tuple((p[f], w) for f, w in t)
            ids[k, g] = idx[c, tuple(sorted(ts))]
            sg[k, g] = (-1) ** sum(ts[i] > ts[j] for i, j in cmb(range(3), 2))
    return idx, ch, ids, sg


def pairing(blocks, ch, ids, V, mode):
    starts = np.cumsum([0, *map(len, blocks)])
    ranges = [range(starts[j], starts[j + 1]) for j in range(4)]
    support = np.any(V[ids] != 0, axis=(1, 2))
    # A product with <2 possible zeroth factors has zero gradient through the first jet.
    rb = [p for p in cwr(ranges[0], 2)]
    if mode == "w16":
        lb = rb
    elif mode == "leg":
        lb = [(i, j) for i, j in product(ranges[2], ranges[0])]
    elif mode == "double":
        lb = [(i, j) for i, j in product(ranges[3], ranges[0])]
    elif mode == "split":
        lb = list(cwr(ranges[1], 2))
    else:
        raise ValueError(mode)
    grouped = []
    for pairs in (lb, rb):
        freq = defaultdict(list)
        for n, (i, j) in enumerate(pairs):
            k1, k2 = ch[i], ch[j]
            k = tuple(k1[z] + k2[z] for z in range(4)) + (
                (k1[4] + k2[4]) % 2,
                int(support[i]) + int(support[j]),
            )
            freq[k].append(n)
        grouped.append({k: np.array(v) for k, v in freq.items()})
    cases = []
    for k, v in sorted(grouped[0].items()):
        # For a trace, compare both allowed C_t parities. The trace supplies the difference.
        for parity in [0, 1] if mode == "w16" else [0]:
            for n in range(2 - k[-1], 3):
                kk = (*(-i for i in k[:4]), (k[4] + parity) % 2, n)
                if kk in grouped[1]:
                    cases.append((v, grouped[1][kk]))
    print(
        "census",
        mode,
        "pairs",
        len(lb),
        len(rb),
        "buckets",
        len(cases),
        "products",
        sum(len(a) * len(b) for a, b in cases),
        flush=True,
    )
    return (np.array(lb), np.array(rb)), cases


def rat(a):
    d = lcm(*(int(x.q) for z in a for x in z.flat))
    return tuple(
        np.array([int(x * d) for x in z.flat], dtype=object).reshape(z.shape) for z in a
    ), d


def vec(a, p, r):
    return (np.array(a % p, dtype=np.int64) @ np.array([1, r], dtype=np.int64)) % p


def label_of(pair, ids, sg):
    return [[(ids[i, g], sg[i, g]) for i in pair] for g in range(6)]


def project(N, G):
    X = dm(N)
    res = []
    for z in G:
        assert z.ndim == 3 and z.shape[1] == N.cols
        v = [list(map(field_pair, row)) for row in z]
        M = DomainMatrix(v, (len(v), N.cols), K)
        U = (M * X.transpose()).to_list()
        res.append(np.array([[realvec(x) for x in row] for row in U], dtype=object))
    return tuple(res)


def batches(V, G, pairs, ids, sg, idxs, signed):
    i, j = pairs[idxs].T
    a, b = ids[i], ids[j]
    # shape: rows, 6, d
    s = sg[i] * sg[j] * ((-1) ** np.array([0, 1, 1, 0, 0, 1]) if signed else 1)
    v0, v1 = V
    g0, g1 = G
    x = v0[a] * v0[b]
    y = v0[a] * v1[b] + v1[a] * v0[b]
    u = g0[a] * v0[b, None] + v0[a, None] * g0[b]
    w = g1[a] * v0[b, None] + v0[a, None] * g1[b] + g0[a] * v1[b, None] + v1[a, None] * g0[b]
    return (
        x * s,
        y * s,
        (u * s[:, :, None]).transpose(2, 0, 1),
        (w * s[:, :, None]).transpose(2, 0, 1),
    )


def pair_basis(rows, p):
    active = np.flatnonzero(np.any(rows, axis=1))
    if len(active) <= 1:
        return active
    a = rows[active]
    ix = np.any(a, axis=0)
    # Optional dedup is valuable for thousands of repeated spectator shapes.
    a, orig = np.unique(a[:, ix], axis=0, return_index=True)
    active = active[orig]
    if len(active) <= 1:
        return active
    R, rank = nmod_mat(a.T.tolist(), p).rref()
    j = 0
    piv = []
    for i in range(rank):
        while int(R[i, j]) == 0:
            j += 1
        piv.append(active[j])
        j += 1
    return np.array(piv, dtype=int)


def span_screen(F, D, p, r, pairs, cases, ids, sg):
    V = tuple(vec(f, p, r) for f in F)
    G = tuple(vec(f, p, r) for f in D)
    cache = {}
    total = 0

    def block(indices, side):
        k = (id(indices), side)
        if k not in cache:
            x, y, u, w = batches(V, G, pairs[side], ids, sg, indices, not side)
            x, y, u, w = (z % p for z in (x, y, u, w))
            d, s, n = u.shape
            R = np.hstack(
                (
                    x,
                    y,
                    u.transpose(1, 0, 2).reshape((s, d * n)),
                    w.transpose(1, 0, 2).reshape((s, d * n)),
                )
            )
            ix = pair_basis(R, p)
            cache[k] = (indices[ix], x[ix], y[ix], u[:, ix], w[:, ix])
        return cache[k]

    for a, b in cases:
        ia, x, y, u, w = block(a, 0)
        ib, X, Y, U, W = block(b, 1)
        if not len(ia) or not len(ib):
            continue
        total += len(ia) * len(ib)
        C = (w @ X.T + u @ Y.T + y @ U.transpose(0, 2, 1) + x @ W.transpose(0, 2, 1)) % p
        if np.any(C):
            k, il, ir = np.argwhere(C != 0)[0]
            return (int(k), (*pairs[0][ia[il]], *pairs[1][ib[ir]]), int(C[k, il, ir])), total
    return None, total


def test():
    M = np.array([[1, 2, 3], [2, 4, 6], [1, 1, 1], [0, 0, 0], [1, 2, 3], [1, 3, 5]])
    q = pair_basis(M, 101)
    assert len(q) == 2 and nmod_mat(M[q].tolist(), 101).rank() == 2


def bound(F, D):
    v = max(abs(a) + 2 * abs(b) for z in F for (a, b) in z.reshape(-1, 2))
    g = max(abs(a) + 2 * abs(b) for z in D for (a, b) in z.reshape(-1, 2))
    return 96 * v**3 * g


def references(F, G, Q, idx, ids, sg):
    t = (0, 3, 6)
    bare = tuple((i, ()) for i in t)
    mark = tuple(sorted([(t[0], (0, 0)), *((i, ()) for i in t[1:])]))
    labels = [(idx[0, mark], idx[0, bare], idx[c, bare], idx[c, bare]) for c in range(2)]
    split = (
        (0, ((2, ()), (3, (1,)), (7, ()))),
        (1, ((2, ()), (4, (0,)), (5, ()))),
        (1, ((0, ()), (4, ()), (7, ()))),
        (1, ((0, ()), (6, ()), (7, ()))),
    )
    labels.append(tuple(idx[z] for z in split))
    rows = []
    for row in labels:
        z = label_of(row, ids, sg)
        v = exact(F, G, z)
        assert not any(exact(F, Q, z, qpart=True))
        print("Exact independent representative", v[:3], flush=True)
        rows.append(v)
    m = dm(sp.Matrix(rows))
    rho = sp.sqrt(-3)
    v0 = (-3831017031878400 + 550777442342400 * rho) / sp.Integer(271818611107)
    assert rows[0][0] == rows[1][0] == v0
    assert (m.rank(), m.transpose().rref()[1]) == (3, (0, 1, 2))
    return m.nullspace().to_Matrix(), dm(sp.Matrix(rows[:2])).nullspace().to_Matrix()


def prime_worker(p):
    F, studies, ids, sg = _CERT
    r = int(sp.sqrt_mod(-3, p))
    n = 0
    for s in (r, -r):
        for name, D, modes in studies:
            for mode, (pairs, cases) in modes.items():
                fail, m = span_screen(F, D, p, s, pairs, cases, ids, sg)
                assert fail is None, (p, s, name, mode, fail)
                n += m
    return p, n


def run(workers=1):
    global _CERT
    test()
    blocks = factors()
    V0, V1, G0, G1, Gq = alljets(*transfer(), blocks)
    idx, ch, ids, sg = geometry(blocks)
    N3, N2 = references((V0, V1), (G0, G1), (np.zeros_like(G0), Gq), idx, ids, sg)
    D3, _ = rat(project(N3, (G0, G1)))
    D2, _ = rat(project(N2, (G0, G1)))
    (Q,), _ = rat((Gq,))
    F, _ = rat((V0, V1))
    pairs_by_mode = {
        mode: pairing(blocks, ch, ids, V0, mode) for mode in ("leg", "double", "split", "w16")
    }
    counts = [sum(len(a) * len(b) for a, b in cases) for _, cases in pairs_by_mode.values()]
    assert counts == [13676688, 6903792, 5659776, 809802], counts
    nonsplit = {mode: pairs for mode, pairs in pairs_by_mode.items() if mode != "split"}
    studies = [
        ("direct rank three", D3, pairs_by_mode),
        ("rank two without split insertions", D2, nonsplit),
        ("no q coefficient", (np.zeros_like(Q), Q), pairs_by_mode),
    ]
    _CERT = F, studies, ids, sg
    p, b, pr = 10**8, max(bound(F, D) for _, D, _ in studies), []
    while prod(pr) <= 2 * b:
        p = int(sp.nextprime(p))
        if p % 3 == 1:
            assert 24 * p * p < 2**63
            pr.append(p)
    print(
        "CRT bound",
        b.bit_length(),
        "primes",
        len(pr),
        "product bits",
        prod(pr).bit_length(),
        flush=True,
    )
    if workers == 1:
        for p, n in map(prime_worker, pr):
            print("Passed prime", p, "pair basis products", n, flush=True)
    else:
        with get_context("fork").Pool(workers) as pool:
            for p, n in pool.imap_unordered(prime_worker, pr):
                print("Passed prime", p, "pair basis products", n, flush=True)
    print(
        "Exact rank 3 for direct neutral W18, rank 2 without split insertions, no q dependence",
        flush=True,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=1)
    run(parser.parse_args().workers)
