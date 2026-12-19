"""Neutral F11 and a conditional spectator obstruction at fixed d1,d2."""

from itertools import product

import sympy as sp
from opus_b46_su9_normal_parallel import OM
from opus_b46_su9_star_all_flavors import FIBRES
from opus_b46_su9_star_asymmetric import unequal_hessian
from opus_b46_su9_star_f8_general import representative
from opus_b46_su9_star_f9 import dressed_wedge, spectator_triads, sumw, word_gradient_basis
from opus_b46_su9_star_f9_spectator_general import exterior_frame
from opus_b46_su9_star_f10_reference import full_neutral, lift, source
from opus_b46_su9_star_quadratic import certificate, dm, simp, solve
from opus_b46_su9_star_series import Series, terms5
from opus_b46_su9_star_w7_flat import rank, words3
from opus_b46_su9_star_w7_jet_representative import check as check_gl


def w6(A, B, fs, ds, order=5):
    # The first derivative at the background vanishes in every tracked channel.
    S = Series(A, B, fs, ds[: max(0, order - 1)], order)
    out = []
    for i, t0 in FIBRES.items():
        mono = i in (2, 5, 8)
        ts = spectator_triads(i, t0)
        for k in (0, 1):
            cov = S.Cs if ((k != 0) if mono else (k == 0)) else S.C
            if mono:
                for j in range(3):
                    w = tuple((k,) if j == n else () for n in range(3))
                    out.append(S.dot(cov, dressed_wedge(S, ts[0], w)))
            else:
                vv = []
                for t in ts:
                    a = dressed_wedge(S, t, ((k,), (), ()))
                    b = dressed_wedge(S, t, ((), (k,), ()))
                    vv.append([x - y for x, y in zip(a, b, strict=True)])
                out.append(S.dot(cov, sumw(vv)))
    return S.extract(out, order)


def other_direct(A, B, fs, ds):
    T = Series(A, B, fs, ds[:3], 3)
    U = Series(A, B, fs, ds[:1], 1)
    _, L = exterior_frame(A)
    P = L.inv()[2:, :]
    short = [tuple((k,) if j == n else () for n in range(3)) for j, k in product(range(3), (0, 1))]
    n8 = n10 = 0
    for i, t0 in FIBRES.items():
        mono = i in (2, 5, 8)
        ts = spectator_triads(i, t0)
        for k in (0, 1):
            if mono:
                vs = [dressed_wedge(T, ts[0], short[2 * j + k]) for j in range(3)]
            else:
                vs = [
                    sumw(
                        [
                            [
                                a - b
                                for a, b in zip(
                                    dressed_wedge(T, t, short[k]),
                                    dressed_wedge(T, t, short[2 + k]),
                                    strict=True,
                                )
                            ]
                            for t in ts
                        ]
                    )
                ]
            for v in vs:
                assert not any(simp(P * T.extract(v, 3)))
        for w in [*words3(), *short, ((), (), ())]:
            v = source(T, ts, w, mono)
            assert not any(T.extract([T.dot(cov, v) for cov in (T.C, T.Cs)], 3))
            assert not any(simp(P * U.extract(source(U, ts, w, mono), 1)))
            n8 += 1
        for n in range(6):
            for i0 in range(n + 1):
                for i1 in range(n - i0 + 1):
                    for word in product((0, 1), repeat=n):
                        w = (word[:i0], word[i0 : i0 + i1], word[i0 + i1 :])
                        v = source(U, ts, w, mono)
                        assert not any(U.extract([U.dot(cov, v) for cov in (U.C, U.Cs)], 1))
                        n10 += 1
    assert (n8, n10) == (783, 9207)
    print("Other direct rows (both species tested):", n8, n10, flush=True)


def fourier_rows(z):
    F = sp.Matrix([[OM ** (j * k) for j in range(3)] for k in range(3)])
    for i in range(0, 18, 6):
        a, b = [simp(F * z[i + k : i + k + 3, :]) for k in (0, 3)]
        assert all(a) and all(b)
        pair = simp(a + b[[0, 2, 1], :])
        assert not any(pair[:2]) and pair[2]


def linear_screen(data, args, ds):
    _, _, _, H, _ = data
    _, _, _, _, G, Q, J = args
    N = simp(Q * dm(J).nullspace().to_Matrix().T)
    assert N.cols == 16
    z = w6(*data[:3], ds)
    assert all(z[:18]) and not any(z[18:])
    fourier_rows(z)

    def residual(d3, d4):
        return w6(*data[:3], [ds[0], ds[1], ds[2] + d3, ds[3] + d4]) - z

    zero = sp.zeros(72, 1)

    # t^4 response to δd3 is the polarization of the quadratic
    # coefficient of grad W5 between d1 and δd3; W7 cannot see δd3 here.
    def quadratic(v):
        T = Series(*data[:3], [v], 2)
        return T.extract(T.gradient(terms5()), 2)

    q1 = quadratic(ds[0])
    C = []
    for v in [*G.columnspace(), *N.columnspace()]:
        L = simp(quadratic(ds[0] + v) - quadratic(v) - q1)
        b = solve(H, -L)
        C.append(residual(v, b))
    assert len(C) == 36
    D = Q.row_join(G)
    M = simp(sp.Matrix.hstack(*(residual(zero, D[:, j]) for j in range(D.cols)), *C))
    observed = (
        rank(M[:, : D.cols]),
        rank(M[:, : D.cols].row_join(z)),
        rank(M),
        rank(M.row_join(z)),
    )
    print("Fixed d3 and relaxed W6 ranks:", observed, flush=True)
    assert observed == (0, 1, 0, 1)
    for i in range(z.rows):
        if z[i]:
            print(i, simp(z[i : i + 1, :])[0], flush=True)
            break
    return M, z


def delayed_branch(data, args, X):
    """For W7=0 and compatible g9, defer the first escape to t^3."""
    A, B, fs, H, null = data
    d, q, g0 = args[:3]
    o = simp(null * g0)
    coeffs = solve(o, simp(null * X))
    assert not any(simp(null * (X + q * coeffs)))
    W9 = simp(X - g0 * coeffs)
    # This entire six-dimensional contribution just fixes the t^4 jet.
    assert rank(W9) == 6 and not any(simp(null * W9))
    solve(H, -W9)
    # Representative projection 1; the formula with σ² gives every column.
    d6 = solve(H, -q - g0)
    zero = sp.zeros(72, 1)
    S = Series(A, B, fs, [zero, zero, d, zero, zero, d6], 6)
    F5 = S.gradient(terms5())
    for n in range(6):
        assert not any(S.extract(F5, n))
    assert not any(simp(S.extract(F5, 6) + g0))
    assert not any(w6(A, B, fs, [zero, zero, d, zero]))
    _, L = exterior_frame(A)
    P = L.inv()[2:, :]
    short = [tuple((k,) if j == n else () for n in range(3)) for j, k in product(range(3), (0, 1))]
    for i, t0 in FIBRES.items():
        mono = i in (2, 5, 8)
        ts = spectator_triads(i, t0)
        for w in [*words3(), *short, ((), (), ())]:
            v = source(S, ts, w, mono)
            assert not any(S.extract([S.dot(cov, v) for cov in (S.C, S.Cs)], 3))
    # The uncontracted W6 first t^3 jet is required in heavy chains.
    T = Series(A, B, fs, [d], 1)
    for i, t0 in FIBRES.items():
        mono = i in (2, 5, 8)
        ts = spectator_triads(i, t0)
        for k in (0, 1):
            if mono:
                vs = [dressed_wedge(T, ts[0], short[2 * j + k]) for j in range(3)]
            else:
                vs = [
                    sumw(
                        [
                            [
                                a - b
                                for a, b in zip(
                                    dressed_wedge(T, t, short[k]),
                                    dressed_wedge(T, t, short[2 + k]),
                                    strict=True,
                                )
                            ]
                            for t in ts
                        ]
                    )
                ]
            for v in vs:
                assert not any(T.extract(v, 0))
                assert not any(simp(P * T.extract(v, 1)))
    check_gl(A, fs, [d], verbose=False)
    print("Delayed F11 branch for neutral W7=0, compatible g9, W11 unrestricted.", flush=True)


def run():
    data = unequal_hessian()
    args = certificate(*data)
    D2, D3 = representative(*data, *args)
    ds = [args[0], D2, D3]
    for _ in range(3):
        ds = lift(data, args, ds)
    for n in range(7):
        assert not any(simp(full_neutral(data, ds[:n], n)))
    check_gl(data[0], data[2], ds[:3], verbose=False)
    X = word_gradient_basis(*data[:3])
    G, Q, J = args[-3:]
    assert not any(simp(G.T * X))
    assert rank(X) == 7 and rank(J.row_join(simp(Q.T * X))) == rank(J)
    print("Neutral F11 reference and unrestricted W11 leading jet passed.", flush=True)
    delayed_branch(data, args, X)
    linear_screen(data, args, ds)
    other_direct(*data[:3], ds)


if __name__ == "__main__":
    run()
