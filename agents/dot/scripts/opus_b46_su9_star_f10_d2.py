"""Polynomial lift over the entire 16-dimensional affine d2 family."""

from itertools import product

import sympy as sp
from opus_b46_su9_normal_parallel import K
from opus_b46_su9_star_all_flavors import FIBRES
from opus_b46_su9_star_asymmetric import unequal_hessian
from opus_b46_su9_star_f8_general import representative
from opus_b46_su9_star_f9 import W7_REP, dressed_wedge, spectator_triads, sumw, word_gradient_basis
from opus_b46_su9_star_f9_spectator_general import exterior_frame
from opus_b46_su9_star_f10_reference import source
from opus_b46_su9_star_quadratic import certificate, dm, poly_cubic, simp, solve
from opus_b46_su9_star_series import Series, terms5
from opus_b46_su9_star_w7_flat import words3
from sympy.polys.rings import ring


def matrix_map(M, R):
    coeff = [[R(K.from_sympy(x)) for x in M.row(i)] for i in range(M.rows)]
    active = [[(j, x) for j, x in enumerate(row) if x] for row in coeff]
    return lambda v: [sum((x * v[j] for j, x in row if v[j]), R.zero) for row in active]


def solver(M, R):
    _, cols = dm(M).rref()
    B = M[:, list(cols)]
    _, rows = dm(B.T).rref()
    Bmap = matrix_map(B, R)
    pivot_solve = matrix_map(simp(B[list(rows), :].inv()), R)

    def apply(b):
        sol = pivot_solve([b[i] for i in rows])
        assert Bmap(sol) == b
        out = [R.zero] * M.cols
        for i, v in zip(cols, sol, strict=True):
            out[i] = v
        return out

    return apply


def coeff(S, vals, n):
    return [v.get((n,), S.coefficients.zero) for v in vals]


def w6(S):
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
                vs = []
                for t in ts:
                    a = dressed_wedge(S, t, ((k,), (), ()))
                    b = dressed_wedge(S, t, ((), (k,), ()))
                    vs.append([x - y for x, y in zip(a, b, strict=True)])
                out.append(S.dot(cov, sumw(vs)))
    return out


def chart(data, args, D2, stop=5):
    d = args[0]
    _, Q, J = args[-3:]
    N = simp(Q * dm(J).nullspace().to_Matrix().T)
    R, *p = ring(",".join(f"x{i}" for i in range(N.cols)), K)

    def convert(vec):
        return [R(K.from_sympy(v)) for v in vec]

    ds = [convert(d), [a + b for a, b in zip(convert(D2), matrix_map(N, R)(p), strict=True)]]
    raw = extend(data, args, R, ds, stop)
    return R, p, ds, raw


def extend(data, args, R, ds, stop, W9=(), *, modulus=None):
    """Repair neutral jets, optionally modulo a monic polynomial in R."""
    if modulus is not None:
        assert modulus.ring == R and modulus.LC == K.one
    A, B, fs, H, _ = data
    d = args[0]
    G, Q, J = args[-3:]
    qmap = matrix_map(Q, R)
    qT = matrix_map(Q.T, R)
    ward = matrix_map(G.T, R)
    jsolve = solver(J, R)
    hsolve = solver(H, R)
    _, active = dm(J).rref()

    def quadratic(u):
        S = Series(A, B, fs, [u], 2)
        return S.extract(S.gradient(terms5()), 2)

    q1 = quadratic(d)
    directions = [Q[:, j] for j in active]
    L = matrix_map(
        sp.Matrix.hstack(*(simp(quadratic(d + v) - q1 - quadratic(v)) for v in directions)), R
    )
    raw = {}
    for n in range(len(ds) + 1, stop + 1):
        S = Series(A, B, fs, ds, n, parameters=R, modulus=modulus)
        u = coeff(S, S.gradient(terms5()), n)
        T7 = Series(A, B, fs, ds[: n - 2], n - 2, parameters=R, modulus=modulus)
        v = coeff(T7, T7.gradient(W7_REP), n - 2)
        b = [a + c for a, c in zip(u, v, strict=True)]
        if W9 and n >= 4:
            # Only the shorter jet of the later potential enters.
            T = Series(A, B, fs, ds[: n - 4], n - 4, parameters=R, modulus=modulus)
            b = [a + c for a, c in zip(b, coeff(T, T.gradient(W9), n - 4), strict=True)]
        if modulus is not None:
            b = [v.rem(modulus) for v in b]
        assert not any(ward(b))
        jcoord = jsolve([-x for x in qT(b)])
        delta = qmap(jcoord)
        if n == 3:
            assert not any(delta)
        ds[-1] = [a + c for a, c in zip(ds[-1], delta, strict=True)]
        b = [a + c for a, c in zip(b, L([jcoord[j] for j in active]), strict=True)]
        ds.append(hsolve([-x for x in b]))
        raw[n] = b
        print(
            "neutral degree",
            n,
            "terms",
            sum(map(len, b)),
            "maxjet terms",
            max(map(len, ds[-1])),
            flush=True,
        )
    return raw


def screens(data, R, ds):
    A, B, fs = data[:3]
    S = Series(A, B, fs, ds[:4], 5, parameters=R)
    out = w6(S)
    for n in range(4):
        assert not any(coeff(S, out, n))
    a = coeff(S, out, 4)
    b = coeff(S, out, 5)
    print(
        "W6 fourth terms",
        sum(map(len, a)),
        "fifth rows",
        sum(bool(v) for v in b),
        "fifth parameter terms",
        sum(len(v - v.const()) for v in b),
        flush=True,
    )
    return a, b, spectator_higher(data, R, ds, 2)


def spectator_higher(data, R, ds, jet):
    A, B, fs = data[:3]
    _, L = exterior_frame(A)
    P = matrix_map(L.inv()[2:, :], R)
    T = Series(A, B, fs, ds[:jet], jet, parameters=R)
    short = [tuple((k,) if i == j else () for i in range(3)) for j, k in product(range(3), (0, 1))]
    Q5 = sumw(
        [[T.cv(c) * val for val in dressed_wedge(T, t, w)] for t, w, s, c in terms5() if s == "s"]
    )
    nq5 = sum(bool(v) for v in P(coeff(T, Q5, jet)))
    n8 = nq6 = nq8 = 0
    for i, t0 in FIBRES.items():
        mono = i in (2, 5, 8)
        ts = spectator_triads(i, t0)
        for k in (0, 1):
            if mono:
                vs = [dressed_wedge(T, ts[0], short[2 * j + k]) for j in range(3)]
            else:
                a = [dressed_wedge(T, t, short[k]) for t in ts]
                b0 = [dressed_wedge(T, t, short[2 + k]) for t in ts]
                vs = [
                    sumw(
                        [
                            [x - y for x, y in zip(u, v, strict=True)]
                            for u, v in zip(a, b0, strict=True)
                        ]
                    )
                ]
            for w in vs:
                nq6 += sum(bool(v) for v in P(coeff(T, w, jet)))
        for w in [*words3(), *short, ((), (), ())]:
            v = source(T, ts, w, mono)
            n8 += sum(bool(q) for q in coeff(T, [T.dot(cov, v) for cov in (T.C, T.Cs)], jet))
            nq8 += sum(bool(q) for q in P(coeff(T, v, jet - 2)))
    print("nonzero W8/Q5/Q6/Q8 rows for jet", jet, (n8, nq5, nq6, nq8), flush=True)
    return n8, nq5, nq6, nq8


def w6_shift_invariant(data, args):
    """Hess(W6)(N,N+G)=0, asserted by checking every related monomial."""
    A, B, fs = data[:3]
    G, Q, J = args[-3:]
    N = simp(Q * dm(J).nullspace().to_Matrix().T)
    D = N.row_join(G)
    R, *p = ring(",".join(f"u{i}" for i in range(D.cols)), K)
    S = Series(A, B, fs, [matrix_map(D, R)(p)], 2, parameters=R)
    second = coeff(S, w6(S), 2)
    mixed = sum(1 for v in second for monomial in v if any(monomial[: N.cols]))
    print("W6 Hessian monomials meeting N:", mixed, flush=True)
    return mixed


def cross_w9(data, args):
    """F10 projection linear in both d2 displacement and leading W9 gradient."""
    A, B, fs = data[:3]
    _, Q, J = args[-3:]
    N = dm(J).nullspace().to_Matrix()
    U = word_gradient_basis(A, B, fs)
    U = U[:, list(dm(U).rref()[1])]
    assert U.cols == 7
    shifts = solve(J, -simp(Q.T * U))
    _, z, cubic = poly_cubic(A, B, fs, Q, verbose=False)
    symbols = [v.as_expr() for v in z]
    for i in range(U.cols):
        values = dict(zip(symbols, shifts[:, i], strict=True))
        hess = sp.Matrix(
            20,
            20,
            [cubic.diff(s).diff(t).as_expr().subs(values, simultaneous=True) for s in z for t in z],
        )
        assert not any(simp(N * hess * N.T))
    print("Seven W9/d2 mixed neutral projections vanish at F10", flush=True)


def run():
    data = unequal_hessian()
    args = certificate(*data)
    D2, _ = representative(*data, *args)
    R, _, ds, _ = chart(data, args, D2)
    a, b, others = screens(data, R, ds)
    assert not any(a) and all(b[:18]) and not any(b[18:])
    assert not any(v - v.const() for v in b)
    example = sp.Rational(49122440, 79507) + sp.Rational(38135420, 238521) * sp.sqrt(-3)
    assert b[0] == R(K.from_sympy(example))
    assert others == spectator_higher(data, R, ds, 3) == (0, 0, 0, 0)
    assert w6_shift_invariant(data, args) == 0
    cross_w9(data, args)


if __name__ == "__main__":
    run()
