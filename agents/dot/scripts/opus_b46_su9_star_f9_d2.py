"""Exact F9 freedom in d2 with the reference W7, neutral W9 zero."""

import sympy as sp
from opus_b46_su9_star_asymmetric import unequal_hessian
from opus_b46_su9_star_f8_general import representative
from opus_b46_su9_star_f10_reference import full_neutral, lift
from opus_b46_su9_star_f11_reference import w6
from opus_b46_su9_star_quadratic import certificate, dm, poly_cubic, simp, solve
from opus_b46_su9_star_series import Series, terms5


def check(data, args, ds):
    A, B, fs, H, _ = data
    G, Q, J = args[-3:]
    K = dm(J).nullspace().to_Matrix()
    N = simp(Q * K.T)
    P = (K * Q.T).col_join(G.T)
    assert N.cols == 16
    d1, d2, d3, d4 = ds[:4]
    baseline = full_neutral(data, ds[:4], 4)
    assert not any(simp(P * baseline))

    # The quadratic part of the only obstruction of degree two on N.
    _, z, cubic = poly_cubic(A, B, fs, Q, verbose=False)
    y = sp.Matrix(sp.symbols("y:16"))
    substitution = dict(zip((v.as_expr() for v in z), K.T * y, strict=True))
    reduced = cubic.as_expr().subs(substitution, simultaneous=True)
    assert sp.expand(reduced) == 0  # its projected derivative is identically zero

    def quadratic(v):
        S = Series(A, B, fs, [v], 2)
        return S.extract(S.gradient(terms5()), 2)

    q1 = quadratic(d1)
    w0 = w6(A, B, fs, [d1, d2], order=3)
    assert not any(w0)
    for i in range(N.cols):
        v = N[:, i]
        qv = quadratic(v)
        bd3 = solve(H, -simp(quadratic(d1 + v) - q1 - qv))
        n4 = full_neutral(data, [d1, d2 + v, d3 + bd3, d4], 4)
        lin = simp(P * (n4 - baseline - qv))
        assert not any(lin) and not any(simp(G.T * n4))
        assert not any(w6(A, B, fs, [d1, d2 + v], order=3))
        print("F9 compatible d2 direction", i + 1, flush=True)
    print("F9 for the full affine 16-dimensional d2 family (fixed d1 and reference W7).")


if __name__ == "__main__":
    data = unequal_hessian()
    args = certificate(*data)
    D2, D3 = representative(*data, *args)
    ds = lift(data, args, [args[0], D2, D3])
    check(data, args, ds)
