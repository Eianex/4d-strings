"""Two direct W9 gauge polynomials cancel the fifth jet of W6."""

import sympy as sp
from opus_b46_su9_star_asymmetric import unequal_hessian
from opus_b46_su9_star_f8_general import representative
from opus_b46_su9_star_f9 import W7_REP, word_gradient_basis
from opus_b46_su9_star_f10_d2 import (
    K,
    chart,
    coeff,
    extend,
    matrix_map,
    ring,
    screens,
    spectator_higher,
)
from opus_b46_su9_star_f10_d2 import w6 as w6_symbolic
from opus_b46_su9_star_f11_reference import w6
from opus_b46_su9_star_quadratic import certificate, dm, simp, solve
from opus_b46_su9_star_series import Series, terms5, terms7

WORDS = ((((), (0, 0), (0, 0, 0)), "t"), (((), (0, 0), (1, 0, 0)), "s"))
COEFFICIENTS = (
    sp.Rational(2397, 1849) - sp.Rational(1963, 11094) * sp.sqrt(-3),
    sp.Rational(1079, 7396) - sp.Rational(18997, 22188) * sp.sqrt(-3),
)


def check(data, args, ds):
    A, B, fs, H, _ = data
    _, Q, J = args[-3:]
    N = simp(Q * dm(J).nullspace().to_Matrix().T)
    U = word_gradient_basis(A, B, fs)
    U = U[:, list(dm(U).rref()[1])]
    shifts = simp(Q * solve(J, -simp(Q.T * U)))

    def quadratic(d):
        S = Series(A, B, fs, [d], 2)
        return S.extract(S.gradient(terms5()), 2)

    q1 = quadratic(ds[0])
    B4 = sp.Matrix.hstack(
        *(
            solve(H, -simp(U[:, j] + quadratic(ds[0] + v) - q1 - quadratic(v)))
            for j in range(U.cols)
            for v in (shifts[:, j],)
        )
    )
    z = w6(A, B, fs, ds)
    cols = [
        simp(w6(A, B, fs, [ds[0], ds[1], ds[2] + shifts[:, j], ds[3] + B4[:, j]]) - z)
        for j in range(U.cols)
    ]
    W = sp.Matrix.hstack(*cols)
    assert dm(W).rank() == dm(W.row_join(z)).rank() == 2

    # The extra mixing with d2 is the W6 Hessian on N × image(shifts).
    D = N.row_join(shifts)
    R, *p = ring(",".join(f"u{i}" for i in range(D.cols)), K)
    S = Series(A, B, fs, [matrix_map(D, R)(p)], 2, parameters=R)
    second = coeff(S, w6_symbolic(S), 2)
    assert not any(any(k[: N.cols]) and any(k[N.cols :]) for v in second for k in v)

    S = Series(A, B, fs, [], 0)
    gs = sp.Matrix.hstack(*(S.extract(S.gradient(terms7(w, s)), 0) for w, s in WORDS))
    assert dm(W * solve(U, gs)).rank() == 2
    g = simp(gs * sp.Matrix(COEFFICIENTS))
    u = solve(U, g)
    dd = [ds[0], ds[1], simp(ds[2] + shifts * u), simp(ds[3] + B4 * u)]
    assert not any(w6(A, B, fs, dd))
    W9 = [
        (t, w, s, coef * c)
        for (ww, ss), c in zip(WORDS, COEFFICIENTS, strict=True)
        for t, w, s, coef in terms7(ww, ss)
    ]
    print("Two direct W9 polynomials cancel all 30 W6 fifth jets", flush=True)
    return dd, W9


def neutral(data, args, ds, W9):
    A, B, fs, H, _ = data
    G, Q, J = args[-3:]
    P = simp(dm(J).nullspace().to_Matrix() * Q.T)

    def rhs(n):
        S = Series(A, B, fs, ds, n)
        vals = S.extract(S.gradient(terms5()), n)
        for k, W in ((2, W7_REP), (4, W9)):
            if n >= k:
                vals += S.extract(S.gradient(W), n - k)
        return simp(vals)

    for n in (5, 6):
        res = rhs(n)
        assert not any(simp(G.T * res))
        p = simp(P * res)
        print("neutral cokernel at degree", n, "nonzero rows", sum(bool(v) for v in p), flush=True)
        if any(p):
            return ds, p
        ds[-1] += simp(Q * solve(J, -simp(Q.T * res)))
        ds.append(solve(H, -rhs(n)))
    for n in range(7):
        assert not any(rhs(n))
    return ds, p


def check_spectators(data, ds):
    A, B, fs = data[:3]
    for n in range(6):
        assert not any(w6(A, B, fs, ds[:n], order=n))
    R, _ = ring("u", K)
    pds = [[R(K.from_sympy(a)) for a in v] for v in ds]
    assert spectator_higher(data, R, pds, 2) == (0, 0, 0, 0)
    assert spectator_higher(data, R, pds, 3) == (0, 0, 0, 0)
    print("All changed spectator channels vanish through F11", flush=True)


def check_family(data, args, R, ds, tuned, W9):
    # F9 depends on the W9 first jet and on B(d1, δd3); both
    # responses are fixed as d2 varies. Lift the same changes to the chart.
    for i in (2, 3):
        ds[i] = [v - v.const() + R(K.from_sympy(w)) for v, w in zip(ds[i], tuned[i], strict=True)]
    extend(data, args, R, ds, 6, W9)
    a, b, others = screens(data, R, ds)
    assert not any(a) and not any(b)
    assert others == spectator_higher(data, R, ds, 3) == (0, 0, 0, 0)
    print("F11 neutral and spectator sources vanish across all sixteen d2 parameters", flush=True)


def reference_f12(data, args, ds, W9):
    """Diagnostic at d2_ref and zero neutral W11; not a full F12 test."""
    name, _ = ring("q", K)
    point = [[name(v.const()) for v in u] for u in ds]
    extend(data, args, name, point, 7, W9)
    A, B, fs = data[:3]
    S = Series(A, B, fs, point[:5], 6, parameters=name)
    rows = w6_symbolic(S)
    assert not any(v for n in range(6) for v in coeff(S, rows, n))
    sixth = coeff(S, rows, 6)
    assert all(sixth[:18]) and not any(sixth[18:])
    first = sp.Rational(8385516435800, 30769209) + sp.Rational(1819280105720, 3418801) * sp.sqrt(-3)
    assert sixth[0] == name(K.from_sympy(first))
    print("F12 diagnostic: neutral reference repaired, 18 W6 sixth-jet rows nonzero", flush=True)


if __name__ == "__main__":
    data = unequal_hessian()
    args = certificate(*data)
    D2, _ = representative(*data, *args)
    R, _, ds, _ = chart(data, args, D2, stop=4)
    d0 = [sp.Matrix([K.to_sympy(v.get((0,) * R.ngens, K.zero)) for v in u]) for u in ds]
    tuned, W9 = check(data, args, d0)
    check_family(data, args, R, ds, tuned, W9)
    reference_f12(data, args, ds, W9)
