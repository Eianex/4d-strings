"""Tensor contraction of the bare triplet with two disjoint Cauchy kernels."""

import argparse
import json
from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path
from time import monotonic

import numpy as np
from flint import acb, acb_mat, arb, ctx, fmpq, fmpq_mat
from opus_b46_su9_neutral_g5_bare_exterior_left import AX, GRID, OFF
from opus_b46_su9_neutral_g5_bare_shape_norm import certify as certify_shape
from opus_b46_su9_neutral_g5_crossed_exterior_grid import inverse
from opus_b46_su9_neutral_g5_crossed_exterior_moments import moments

DATA = Path(__file__).resolve().parents[1] / "data"


def read(paths):
    out = {}
    for path in paths:
        with path.open() as f:
            for p, d in map(json.loads, f):
                p = tuple(p)
                v = tuple(map(fmpq, d))
                if p in out:
                    assert out[p] == v
                out[p] = v
    return out


def sym_basis(nodes):
    d = len(nodes) - 1
    ex = tuple((m, n) for m in range(d) for n in range(m, d))
    val = tuple(combinations(nodes, 2))
    assert len(ex) == len(val)
    S = fmpq_mat([[a**i * b**j + (b**i * a**j if i < j else 0) for i, j in ex] for a, b in val])
    return val, ex, S.inv()


def apply(M, arr, index):
    # All tensors carry coefficient axes, not sample-space measures.
    raw = np.moveaxis(arr, index, 0)
    n = raw.shape[0]
    assert n == M.ncols()
    k = raw.size // n
    klass = type(M)
    flat = M * klass(n, k, list(raw.flat))
    return np.moveaxis(
        np.array(flat.entries(), dtype=object).reshape((M.nrows(), *raw.shape[1:])),
        0,
        index,
    )


def eval_axis(nodes, x, y=None, degree=None, offset=0):
    if y is None:
        return tuple(fmpq(x) ** (i + offset) for i in range(len(nodes)))
    return tuple(
        fmpq(x) ** (i + offset) * fmpq(y) ** (j + offset)
        + (fmpq(y) ** (i + offset) * fmpq(x) ** (j + offset) if i < j else 0)
        for i, j in degree
    )


def reduce_tensor(T, weights):
    for W in weights:
        T = apply(fmpq_mat([list(W)]), T, 0)[0]
    return tuple(T)


def left_tensor(directory):
    rows = read([directory / "left.jsonl"])
    G = [GRID[i][: 6 if i % 2 == 0 else 9] for i in range(4)]
    px, ix, A = sym_basis(AX[:9])
    shape = (*map(len, G), len(px), 2)
    L = np.empty(shape, dtype=object)
    assert len(rows) == L.size // 2 + len(OFF), (len(rows), L.shape)
    for indices in np.ndindex(*shape[:-1]):
        p = tuple(G[j][indices[j]] for j in range(4)) + px[indices[4]]
        factor = int(np.prod(p, dtype=object))
        L[indices] = tuple(factor * v for v in rows[p])
    print("left exact input", L.shape, flush=True)
    for i, op in enumerate((*map(inverse, G), A)):
        L = apply(op, L, i)
        print("left interpolated axis", i, flush=True)
    for p in OFF:
        f = reduce_tensor(
            L,
            [
                *(eval_axis(d, t, offset=-1) for d, t in zip(G, p[:4], strict=True)),
                eval_axis(AX[:9], *p[4:], degree=ix, offset=-1),
            ],
        )
        assert f == rows[p], p
    print("left off-grid tests", len(OFF), flush=True)
    ax_pole = [k for k, (i, j) in enumerate(ix) if i == 0 or j == 0]
    for i, j in combinations(range(4), 2):
        ix0 = [slice(None)] * 6
        ix0[i] = ix0[j] = 0
        assert not any(L[tuple(ix0)].flat), (i, j)
    for i in range(4):
        ix0 = [slice(None)] * 6
        ix0[i] = 0
        ix0[4] = ax_pole
        assert not any(L[tuple(ix0)].flat), i
    assert not any(L[:, :, :, :, 0, :].flat)
    # Node-pole pairs at total Laurent degree -1 have opposite residues.
    assert not any((L[0, 1] + L[1, 0]).flat)
    assert not any((L[:, :, 0, 1] + L[:, :, 1, 0]).flat)
    print("bare opposite Laurent residues verified coefficientwise", flush=True)
    return L, ix


def right_tensor(directory):
    rows = read([directory / "right-sym.jsonl", directory / "right-rev.jsonl"])
    axes, ix, GI = sym_basis(AX[:8])
    asmp, ia, AI = sym_basis(GRID[0][:5])
    Cs = GRID[1][:8]
    E = np.empty((len(asmp), 7, 7, len(axes), 4), dtype=object)
    assert len(rows) == E.size // 4 + len(OFF), (len(rows), E.shape)
    for k, c in enumerate(Cs[:7]):
        nodes = tuple(x for x in Cs if x != c)
        raw = np.empty((len(asmp), 7, len(axes), 4), dtype=object)
        for t, j, ell in np.ndindex(*raw.shape[:-1]):
            a, b = asmp[t]
            d = nodes[j]
            x, y = axes[ell]
            raw[t, j, ell] = rows[a, c, b, d, x, y]
        E[:, k, :, :, :] = apply(inverse(nodes), raw, 1)
    for i, P in ((0, AI), (1, inverse(Cs[:7])), (3, GI)):
        E = apply(P, E, i)
        print("right interpolated axis", i, flush=True)
    assert all(x == y for x, y in zip(E.flat, np.swapaxes(E, 1, 2).flat, strict=True))
    for a, c, b, d, x, y in OFF:
        f = reduce_tensor(
            E,
            (
                eval_axis(GRID[0][:5], a, b, ia),
                eval_axis(Cs[:7], c),
                eval_axis(Cs[:7], d),
                eval_axis(AX[:8], x, y, ix),
            ),
        )
        assert f == rows[a, c, b, d, x, y], (a, c, b, d, x, y)
    print("right off-grid tests", len(OFF), "and C3/C7 coefficient symmetry", flush=True)
    return E, ia, ix


def mixed(A, C, B, m, n, p, q):
    if m == n == -1:
        return acb(0)
    # The partner (0,-1) is set to zero only after exact antisymmetry is checked.
    if m == -1 and n == 0:
        return -A[-1, p] * C[-1, q]
    if m == 0 and n == -1:
        return acb(0)
    if m == -1:
        return B[0, n - 1, p, q] - A[-1, p] * C[n - 1, q]
    if n == -1:
        return B[m - 1, 0, p, q] + A[m - 1, p] * C[-1, q]
    return B[m, n, p, q]


def orb(i, j):
    return ((i, j),) if i == j else ((i, j), (j, i))


def reduce_pairs():
    """Integer change of basis to the independent mixed anchors and products."""

    def bare(d, m):
        lo = max(0, d - 7)
        assert lo <= m <= min(4, d)
        return {("B", d, 0): 1, **{("AC", j, d - j - 1): 1 for j in range(lo, m)}}

    terms = []
    for i, j in product(range(-1, 5), range(-1, 8)):
        if (i, j) in ((-1, -1), (0, -1)):
            q = {}
        elif (i, j) == (-1, 0):
            q = {("AC", -1, -1): -1}
        elif i == -1:
            q = bare(j - 1, 0)
            q["AC", -1, j - 1] = -1
        elif j == -1:
            q = bare(i - 1, i - 1)
            q["AC", i - 1, -1] = 1
        else:
            q = bare(i + j, i)
        terms.append(q)
    keys = sorted(set().union(*(d.keys() for d in terms)))
    K = fmpq_mat([[q.get(k, 0) for q in terms] for k in keys])
    return keys, K


def centred(L, X, Gm, Gz):
    """Cancel the linear dependence on shared anchor errors before enclosing it.

    For fixed axial Gram the expression is bilinear in the two copies of Gm.
    Use its exact expansion at the common midpoint matrix; the remainder is
    quadratic in the radius, rather than a sum of unrelated mixed-moment boxes.
    """
    Rz = apply(Gz, X, 2)
    point = acb_mat(Gm.nrows(), Gm.ncols(), [acb(v.real.mid(), v.imag.mid()) for v in Gm.entries()])
    delta = Gm - point

    def gradient(arr, index):
        ell = np.moveaxis(L, index, 0)
        rhs = np.moveaxis(arr, index, 0)
        size = rhs.size // rhs.shape[0]
        M = acb_mat(ell.shape[0], size, [acb(arb(v)) for v in ell.flat])
        N = acb_mat(rhs.shape[0], size, list(rhs.flat))
        return M * N.transpose()

    mid2 = apply(point, Rz, 1)
    mid1 = apply(point, Rz, 0)
    val0 = apply(point, mid2, 0)
    dd = gradient(mid2, 0) + gradient(mid1, 1)
    both = apply(delta, apply(delta, Rz, 1), 0)
    s0 = sum(arb(q) * z for q, z in zip(L.flat, val0.flat, strict=True) if q)
    s1 = sum(u * v for u, v in zip(dd.entries(), delta.entries(), strict=True))
    s2 = sum(arb(q) * z for q, z in zip(L.flat, both.flat, strict=True) if q)
    print("Mixed-anchor error bounds", s1, s2, flush=True)
    return s0 + s1 + s2


def integrate(L, il, R, ar, ir):
    import opus_b46_su9_neutral_g5_axial_node_moment as ax
    from opus_b46_su9_neutral_g5_double_c_exterior import precise

    ctx.dps = 100
    _, _, B = moments(DATA / "w18-mixed-bank", DATA / "w18-crossed-anchor-bank")
    A = precise(3, (F(1, 2),) * len(ax.NODES))
    C = ax.precise_c_gram()
    rightpairs = tuple(product(range(4), range(7)))
    keys, K = reduce_pairs()
    L = L.reshape((54, 54, 36, 2))
    L = apply(K, L, 0)
    L = apply(K, L, 1)

    def moment(row, p, q):
        kind, i, j = row
        if kind == "B":
            lo = max(0, i - 7)
            val = B[lo, i - lo, p, q]
            assert val.imag.contains(0)
            return val.real
        return A[i, p] * C[j, q]

    Gm = acb_mat([[acb(moment(row, p, q)) for p, q in rightpairs] for row in keys])
    Gz = acb_mat(
        [
            [
                acb(sum(C[a - 1, c] * C[b - 1, d] for a, b in orb(i, j) for c, d in orb(k, ell)))
                for k, ell in ir
            ]
            for i, j in il
        ]
    )
    X = np.empty((28, 28, 28, 2), dtype=object)
    ai = {v: k for k, v in enumerate(ar)}
    sq = arb(3).sqrt()
    for i, (p, q) in enumerate(rightpairs):
        for j, (r, s) in enumerate(rightpairs):
            k = ai[tuple(sorted((p, r)))]
            for ell in range(28):
                u = acb(arb(R[k, q, s, ell, 0]), -sq * arb(R[k, q, s, ell, 1]))
                v = acb(arb(R[k, q, s, ell, 2]), -sq * arb(R[k, q, s, ell, 3]))
                X[i, j, ell] = 2 * u + v, u + 2 * v
    result = centred(L, X, Gm, Gz)
    print("Bare interlaced contraction", result, flush=True)
    return result


def contraction(directory):
    t = monotonic()
    L, il = left_tensor(directory)
    R, ar, ir = right_tensor(directory)
    print("Exact tensor seconds", monotonic() - t, flush=True)
    return integrate(L, il, R, ar, ir)


def fibre(directory, recompute_shape=False):
    if recompute_shape:
        J, _ = certify_shape()
    else:
        J = arb("12.737816440535 +/- 0.000000000005")
    return J * contraction(directory)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--directory", type=Path, required=True)
    parser.add_argument("--recompute-shape", action="store_true")
    args = parser.parse_args()
    print(
        "Bare reduced shape and ordinary coefficient",
        fibre(args.directory, args.recompute_shape),
        flush=True,
    )


if __name__ == "__main__":
    main()
