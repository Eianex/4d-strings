"""Nine-dimensional affine slice of d2 with all the F12 spectator operators zero."""

import sys

import sympy as sp
from opus_b46_su9_star_f10_d2 import K, coeff, extend, matrix_map, ring
from opus_b46_su9_star_f12_channels import (
    FIBRES,
    Series,
    dressed_covectors,
    dressed_wedge,
    exterior_frame,
    fourier,
    orders,
    point,
    q6,
    short,
    simp,
    source,
    spectator_triads,
    sumw,
    terms5,
    w6_rows,
    words3,
    words_up_to,
)
from opus_b46_su9_star_f13_channels import check_f13
from opus_b46_su9_star_f14_channels import check_f14_higher
from opus_b46_su9_star_quadratic import dm, solve


def affine(R, rows):
    assert all(sum(m) <= 1 for v in rows for m in v)
    return sp.Matrix(
        [
            [
                K.to_sympy(v.get(tuple(int(j == i) for j in range(R.ngens)), K.zero))
                for i in range(-1, R.ngens)
            ]
            for v in rows
            if v
        ]
    )


def constraints(data, R, ds):
    A, B, fs = data[:3]
    _, L = exterior_frame(A)
    P = matrix_map(L.inv()[2:, :], R)
    U = Series(A, B, fs, ds[:5], 6, parameters=R)
    z = coeff(U, w6_rows(U), 6)
    M = affine(R, z)
    assert dm(M[:, 1:]).rank() == dm(M).rank() == 4

    V = Series(A, B, fs, ds[:4], 4, parameters=R)
    Q5 = sumw(
        [[V.cv(c) * v for v in dressed_wedge(V, t, w)] for t, w, s, c in terms5() if s == "s"]
    )
    z += P(coeff(V, Q5, 4))
    for i, t0 in FIBRES.items():
        mono = i in (2, 5, 8)
        ts = spectator_triads(i, t0)
        for v in q6(V, mono, ts):
            z += P(coeff(V, v, 4))
        for w in [*words3(), *short(), ((), (), ())]:
            v = source(V, ts, w, mono)
            assert not any(coeff(V, [V.dot(c, v) for c in (V.C, V.Cs)], 4))
    M = affine(R, z)
    assert dm(M[:, 1:]).rank() == dm(M).rank() == 7

    T = Series(A, B, fs, ds[:2], 2, parameters=R)
    N = matrix_map(L[:, :2].T, R)
    p = [v for r in dressed_covectors(T) for v in N(coeff(T, r, 2))]
    q = []
    for w in [*words3(), *short(), ((), (), ())]:
        q7 = sumw([dressed_wedge(T, t, w) for t in orders()])
        q += P(coeff(T, q7, 2))
        for i, t0 in FIBRES.items():
            mono = i in (2, 5, 8)
            ts = spectator_triads(i, t0)
            q += P(coeff(T, source(T, ts, w, mono), 2))
    bigger = M.col_join(affine(R, p + q))
    assert dm(bigger).rank() == 7
    for i, t0 in FIBRES.items():
        mono = i in (2, 5, 8)
        ts = spectator_triads(i, t0)
        for w in words_up_to(5):
            v = source(T, ts, w, mono)
            assert not any(coeff(T, [T.dot(c, v) for c in (T.C, T.Cs)], 2))
    return M


def reparametrize(M, ds):
    A, b = M[:, 1:], M[:, 0]
    N = dm(A).nullspace().to_Matrix().T
    assert N.cols == 9
    x0 = solve(A, -b)
    R, *y = ring(",".join(f"y{i}" for i in range(N.cols)), K)
    x = [R(K.from_sympy(a)) + v for a, v in zip(x0, matrix_map(N, R)(y), strict=True)]
    degree = max(sum(m) for v in ds for s in v for m in s)
    powers = [[R.one, *(u**k for k in range(1, degree + 1))] for u in x]

    def evaluate(v):
        out = R.zero
        for monomial, c in v.items():
            p = R(c)
            for i, k in enumerate(monomial):
                if k:
                    p *= powers[i][k]
            out += p
        return out

    return R, [[evaluate(v) for v in d] for d in ds]


def next_w6(data, R, points):
    """First F13 diagnostic, not yet the whole spectator system."""
    S = Series(*data[:3], points[:6], 7, parameters=R)
    residual = affine(R, coeff(S, w6_rows(S), 7))
    assert dm(residual[:, 1:]).rank() == dm(residual).rank() == 4
    print("F13 W6 alone cuts out a five-dimensional affine slice", flush=True)
    return solve(residual[:, 1:], -residual[:, 0])


def f13_point(data, args, W9, points, x):
    xx = [K.from_sympy(v) for v in x]
    R, _ = ring("u", K)

    def evaluate(w):
        out = K.zero
        for monomial, v in w.items():
            term = v
            for i, k in enumerate(monomial):
                if k:
                    term *= xx[i] ** k
            out += term
        return R(out)

    ds = [[evaluate(v) for v in d] for d in points]
    extend(data, args, R, ds, 8, W9)
    check_f13(data, [sp.Matrix([K.to_sympy(v.const()) for v in d]) for d in ds])
    print("F13 point passes with W11 and W13 neutral zero", flush=True)
    return R, ds


def f14_diagnostic(data, args, W9, R, ds):
    S = Series(*data[:3], ds[:7], 8, parameters=R)
    r = coeff(S, w6_rows(S), 8)
    assert all(r[:18]) and not any(r[18:])
    extend(data, args, R, ds, 9, W9)
    print("F14 neutral closes at the F13 point; the W6 eighth jet has 18 rows", flush=True)
    fourier(sp.Matrix([K.to_sympy(v.const()) for v in r]))
    check_f14_higher(data, [sp.Matrix([K.to_sympy(v.const()) for v in d]) for d in ds])
    print("Only the three linear W6 coefficient equations remain at F14", flush=True)


def run():
    data, args, W9, ref = point()
    Q, J = args[-2:]
    N = simp(Q * dm(J).nullspace().to_Matrix().T)
    R, *p = ring(",".join(f"x{i}" for i in range(N.cols)), K)
    ds = [[R(K.from_sympy(v)) for v in d] for d in ref[:2]]
    ds[1] = [a + b for a, b in zip(ds[1], matrix_map(N, R)(p), strict=True)]
    extend(data, args, R, ds, 6, W9)
    M = constraints(data, R, ds)
    S, points = reparametrize(M, ds)
    extend(data, args, S, points, 7, W9)
    print(
        "F12 all tracked operators and neutral equations pass in the affine nine-space", flush=True
    )

    x = next_w6(data, S, points)
    if "--f13" in sys.argv or "--f14-diagnostic" in sys.argv:
        R, ds = f13_point(data, args, W9, points, x)
        if "--f14-diagnostic" in sys.argv:
            f14_diagnostic(data, args, W9, R, ds)


if __name__ == "__main__":
    run()
