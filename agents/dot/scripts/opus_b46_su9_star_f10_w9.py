"""All regular neutral W9 mixed jets at F10 on the W7 reference."""

from functools import lru_cache
from itertools import permutations, product

import sympy as sp
from opus_b46_su9_normal_parallel import K
from opus_b46_su9_star_asymmetric import unequal_hessian
from opus_b46_su9_star_f8_general import representative
from opus_b46_su9_star_f9 import repair, word_gradient_basis
from opus_b46_su9_star_f10_reference import full_neutral, verify_spectators
from opus_b46_su9_star_quadratic import certificate, dm, simp
from opus_b46_su9_star_w7_flat import orders
from opus_b46_su9_w5_matched_triangles import EXT


def reim(x):
    v = [0, 0, *K.from_sympy(x).to_list()]
    return tuple(map(sp.Rational, (v[-1], v[-2])))


def encode(v0, d, p, q):
    parts = [[reim(x) for x in v] for v in (v0, d, p, q)]
    den = int(sp.ilcm(*[z.q for vs in parts for ab in vs for z in ab]))

    def piece(i):
        return {
            r: tuple(int(c * den ** (0 if r == 0 else (2 if r == 3 else 1))) for c in vs[i])
            for r, vs in enumerate(parts)
            if any(vs[i])
        }

    return [piece(i) for i in range(len(v0))]


one = {0: (1, 0)}


def add(a, b):
    z = a.copy()
    for r, (u, v) in b.items():
        x, y = z.get(r, (0, 0))
        out = x + u, y + v
        if any(out):
            z[r] = out
        elif r in z:
            del z[r]
    return z


def scale(a, k):
    return {r: (x * k, y * k) for r, (x, y) in a.items()} if k else {}


def mul(a, b):
    out = {}
    for i, (x, y) in a.items():
        for j, (u, v) in b.items():
            if i & j:
                continue
            p, q = out.get(i | j, (0, 0))
            out[i | j] = (p + x * u - 3 * y * v, q + x * v + y * u)
    return {k: v for k, v in out.items() if any(v)}


def addmany(xs):
    out = {}
    for x in xs:
        out = add(out, x)
    return out


def mx(a, b):
    return tuple(
        tuple(
            addmany(mul(x, y) for x, y in zip(row, col, strict=True))
            for col in zip(*b, strict=True)
        )
        for row in a
    )


def ma(a, b, k=1):
    return tuple(
        tuple(add(x, scale(y, k)) for x, y in zip(aa, bb, strict=True))
        for aa, bb in zip(a, b, strict=True)
    )


def ms(a, k):
    return tuple(tuple(scale(x, k) for x in row) for row in a)


def mv(a, v):
    return tuple(addmany(mul(x, y) for x, y in zip(row, v, strict=True)) for row in a)


def block(arr):
    return tuple(tuple(arr[j : j + 4]) for j in range(0, 16, 4))


def dot2(a, b):
    u = v = 0
    for a0, b0 in zip(a, b, strict=True):
        for i, (x, y) in a0.items():
            if 3 - i in b0:
                p, q = b0[3 - i]
                u += x * p - 3 * y * q
                v += x * q + y * p
    return u, v


def directional_test(data, d, p, eta):
    A, B, fs, *_ = data
    c0 = sp.zeros(4, 1)
    c0[EXT.index((0, 1, 2))] = 1
    v0 = [x for f in fs for x in f] + list(c0) + [x for i in range(16) for x in (A[i], B[i])]
    assert all(x == int(x) for x in v0)
    vs = encode(v0, list(d), list(p), list(eta))
    F = [tuple(vs[j : j + 4]) for j in range(0, 36, 4)]
    C = tuple(vs[36:40])
    Aa, Bb = block(vs[40::2]), block(vs[41::2])
    identity = tuple(tuple(one if i == j else {} for j in range(4)) for i in range(4))
    AP = [identity, Aa, mx(Aa, Aa)]
    M = ma(ma(mx(AP[2], Aa), ms(AP[2], 28)), ms(Aa, -14))
    E = ma(Aa, Bb)
    groups = [
        AP,
        [mx(w, M) for w in AP] + [mx(mx(x, E), y) for x, y in product(AP, repeat=2)],
        [mx(mx(w, M), M) for w in AP]
        + [mx(mx(mx(x, M), E), y) for x, y in product(AP, repeat=2)]
        + [mx(mx(mx(x, E), y), M) for x, y in product(AP, repeat=2)]
        + [mx(mx(mx(mx(x, E), y), E), z) for x, y, z in product(AP, repeat=3)],
    ]
    mats = []
    inds = []
    for k, grp in enumerate(groups):
        inds.append(tuple(range(len(mats), len(mats) + len(grp))))
        assert all(all(all(j.bit_count() >= k for j in t) for row in W for t in row) for W in grp)
        mats += grp
    Fs = [[mv(W, f) for f in F] for W in mats]
    # C_{ijk} completely alternating. Pair contraction against C first.
    pc = [[[{} for _ in range(4)] for _ in range(4)] for _ in range(4)]
    for ix, val in zip(EXT, C, strict=True):
        for p in permutations(range(3)):
            i, j, k = (ix[n] for n in p)
            pc[i][j][k] = scale(
                val, (-1) ** sum(p[a] > p[b] for a in range(3) for b in range(a + 1, 3))
            )
    ts = orders()

    @lru_cache(None)
    def pair(a, b, h):
        v, w = (Fs[m][f] for m, f in zip((a, b), ts[h][:2], strict=True))
        u = [[mul(x, y) for y in w] for x in v]
        return tuple(
            addmany(
                mul(pc[i][j][k], u[i][j])
                for i, j in product(range(4), repeat=2)
                if pc[i][j][k] and u[i][j]
            )
            for k in range(4)
        )

    count = 0
    for aa, bb, cc in product(range(3), repeat=3):
        if aa + bb + cc > 2:
            continue
        for i, j, k in product(inds[aa], inds[bb], inds[cc]):
            x = y = 0
            for h, t in enumerate(ts):
                u, v = dot2(pair(i, j, h), Fs[k][t[2]])
                x += u
                y += v
            if x or y:
                raise ArithmeticError(((aa, bb, cc), (i, j, k), x, y))
            count += 1
    assert count == 2943


def response_map(a, b, d2, d3, d4, linear):
    W = word_gradient_basis(*a[:3])
    U = W[:, list(dm(W).rref()[1])]
    d, _, _, _, _, Q, J = b
    P = (dm(J).nullspace() * dm(Q.T)).to_Matrix()
    base = full_neutral(a, [d, d2, d3, d4], 5)
    assert (dm(P) * dm(base)).is_zero_matrix
    # In coefficient order five, no product of two changes at order
    # >=3 fits. Thus the response to W9's leading gradient is linear.
    Z = sp.Matrix.hstack(
        *[simp(P * (full_neutral(a, [d, d2, d3 + u, d4 + v], 5) - base)) for u, v in linear[1:]]
    )
    rows = dm(U.T).rref()[1]
    result = (dm(Z) * dm(U[list(rows), :]).inv()).to_Matrix()
    eta = sp.zeros(P.rows, 72)
    for j, r in enumerate(rows):
        eta[:, r] = result[:, j]
    assert (dm(eta) * dm(U) - dm(Z)).is_zero_matrix
    return P, eta


def run(a, b, d2, d3, d4, linear):
    P, eta = response_map(a, b, d2, d3, d4, linear)
    # Negative control: turn on a mixed gradient coordinate in a
    # nonzero first-jet column. It must not be declared zero by the
    # little truncated-ring routine.
    W = word_gradient_basis(*a[:3])
    nonzero_row = next(i for i in range(72) if any(W[i, :]))
    v = sp.eye(72).row(nonzero_row)
    try:
        directional_test(a, sp.zeros(1, 72), sp.zeros(1, 72), v)
    except ArithmeticError:
        pass
    else:
        raise AssertionError("mixed-jet negative control unexpectedly zero")

    for i in range(P.rows):
        directional_test(a, b[0], P[i, :], eta[i, :])
    print("47088 mixed-word checks: no W9 obstruction to F10", flush=True)
    verify_spectators(*a[:3], [b[0], d2, d3, d4])
    for u, v in linear[1:]:
        verify_spectators(*a[:3], [b[0], d2, d3 + u, d4 + v])
    print("seven W9 basis directions preserve all F10 spectators", flush=True)


if __name__ == "__main__":
    data = unequal_hessian()
    args = certificate(*data)
    D2, D3 = representative(*data, *args)
    D3, D4, shifts = repair(data, args, D2, D3)
    run(data, args, D2, D3, D4, shifts)
