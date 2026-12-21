"""Find the exact raw W6 F14 conic in the neutral d2 chart."""

import sys

import sympy as sp
from opus_b46_su9_star_f12_slice import (
    FIBRES,
    K,
    Series,
    affine,
    coeff,
    dm,
    dressed_wedge,
    extend,
    exterior_frame,
    matrix_map,
    point,
    q6,
    ring,
    simp,
    solve,
    spectator_triads,
    sumw,
    terms5,
    w6_rows,
)
from opus_b46_su9_star_f13_channels import check_f13
from opus_b46_su9_star_f14_channels import check_f14_higher


def ring_for(label, n):
    return ring(",".join(f"{label}{i}" for i in range(n)), K)


def restrict(M, ds, label, rank):
    A, b = M[:, 1:], M[:, 0]
    x0 = solve(A, -b)
    RR, piv = dm(A).rref()
    rr = RR.to_Matrix()
    rest = [j for j in range(A.cols) if j not in piv]
    N = sp.zeros(A.cols, len(rest))
    for k, j in enumerate(rest):
        N[j, k] = 1
        for t, i in enumerate(piv):
            N[i, k] = -rr[t, j]
    assert len(piv) == rank and not any(simp(A * N)) and not any(simp(A * x0 + b))
    R, *p = ring_for(label, len(rest))
    x = [R(K.from_sympy(a)) + v for a, v in zip(x0, matrix_map(N, R)(p), strict=True)]
    degree = max(sum(m) for v in ds for s in v for m in s)
    powers = [[R.one, *(u**k for k in range(1, degree + 1))] for u in x]

    def evaluate(v):
        out = R.zero
        for m, c in v.items():
            val = R(c)
            for i, k in enumerate(m):
                if k:
                    val *= powers[i][k]
            out += val
        return out

    return R, [[evaluate(v) for v in d] for d in ds]


def w6co(data, R, ds, n):
    S = Series(*data[:3], ds[: n - 1], n, parameters=R)
    return coeff(S, w6_rows(S), n)


def invariance(data, d1):
    N = dm(data[3]).nullspace().to_Matrix().T
    R, *p = ring_for("v", 1 + N.cols)
    S = Series(*data[:3], [matrix_map(d1.row_join(N), R)(p)], 2, parameters=R)
    w = w6_rows(S)
    assert not any(coeff(S, w, 1))
    assert not any(m[0] and any(m[1:]) for v in coeff(S, w, 2) for m in v)


def conic(raw, *, generic=False):
    assert [i for i, v in enumerate(raw) if v] == list(range(18))
    active = sorted(set(k for d in raw for k in d), key=lambda k: (sum(k), k), reverse=True)
    assert len(active) == 12 and max(map(sum, active)) == 2
    M = sp.Matrix([[K.to_sympy(d.get(k, K.zero)) for k in active] for d in raw if d])
    rr, ix = dm(M).rref()
    assert len(ix) == 4 and [sum(active[j]) for j in ix] == [2, 2, 2, 1]
    u = sp.symbols("u0:5")
    basis = [
        sum(
            v * sp.prod(s**p for s, p in zip(u, k, strict=True))
            for v, k in zip(row, active, strict=True)
            if v
        )
        for row in rr.to_Matrix()[:4, :].tolist()
    ]
    ext = sp.sqrt(-3)
    (lin,) = [v for v in basis if sp.Poly(v, *u, extension=ext).total_degree() < 2]
    (u1,) = sp.solve(lin, u[1])
    red = [sp.Poly(v.subs(u[1], u1), *u, extension=ext).as_expr() for v in basis if v != lin]
    A, b = sp.linear_eq_to_matrix(red, (u[0], u[4]))
    _, ii = dm(A.T).rref()
    assert len(ii) == 2 and not any(v.free_symbols for v in A)
    chi = simp(A[list(ii), :].inv()) * b[list(ii), :]
    (c,) = [p for v in A * chi - b if (p := sp.Poly(v, u[2], u[3], extension=ext))]
    c = c.monic()
    assert c.monoms() == [(2, 0), (1, 1), (1, 0), (0, 2), (0, 1), (0, 0)]
    a, d, e, f, g, h = c.coeffs()
    assert dm(sp.Matrix([[a, d / 2, e / 2], [d / 2, f, g / 2], [e / 2, g / 2, h]])).rank() == 3
    line = sp.Poly(c.as_expr().subs(u[3], 0), u[2], extension=ext)
    assert line.degree() == 2 and line.is_irreducible
    fixed = dict(zip((u[0], u[4]), chi.subs(u[3], 0), strict=True))
    fixed[u[1]] = u1.subs(u[3], 0).subs(fixed, simultaneous=True)
    fixed[u[3]] = sp.S.Zero
    for v in basis:
        assert not sp.Poly(v.subs(fixed, simultaneous=True), u[2], extension=ext).rem(line)
    print("Raw W6 t8 rank 4; smooth conic; two quadratic points at u3=0", flush=True)
    if generic:
        image = {u[0]: chi[0], u[4]: chi[1]}
        image[u[1]] = u1.subs(image, simultaneous=True)
        return u, image, c
    return u, fixed, line


def chart():
    data, args, W9, ref = point()
    Q, J = args[-2:]
    N = simp(Q * dm(J).nullspace().to_Matrix().T)
    R, *p = ring_for("x", N.cols)
    d1 = [R(K.from_sympy(v)) for v in ref[0]]
    d2 = [R(K.from_sympy(a)) + b for a, b in zip(ref[1], matrix_map(N, R)(p), strict=True)]
    ds = [d1, d2]
    A, B, fs = data[:3]
    H, *x = ring_for("h", len(ref[0]))
    T = Series(A, B, fs, [x], 1, parameters=H)
    assert not any(coeff(T, w6_rows(T), 1))
    invariance(data, ref[0])
    # Compute the affine cut before repairing d5: the later repair along
    # ker(H5) cannot change W6 t6, and the projected wedges use only d1...d4.
    extend(data, args, R, ds, 5, W9)
    _, L = exterior_frame(A)
    P = matrix_map(L.inv()[2:, :], R)
    V = Series(A, B, fs, ds[:4], 4, parameters=R)
    q5 = sumw(
        [[V.cv(c) * v for v in dressed_wedge(V, t, w)] for t, w, s, c in terms5() if s == "s"]
    )
    q = P(coeff(V, q5, 4))
    for i, t0 in FIBRES.items():
        for v in q6(V, i in (2, 5, 8), spectator_triads(i, t0)):
            q += P(coeff(V, v, 4))
    assert dm(affine(R, q)).rank() == 3
    M = affine(R, w6co(data, R, ds, 6) + q)
    assert dm(M).rank() == dm(M[:, 1:]).rank() == 7
    print("Joint affine cut: 9 coordinates", flush=True)
    R, ds = restrict(M, ds, "y", rank=7)
    extend(data, args, R, ds, 6, W9)
    R, ds = restrict(affine(R, w6co(data, R, ds, 7)), ds, "u", rank=4)
    extend(data, args, R, ds, 7, W9)
    return data, args, W9, R, ds


def quotient_lift(ds, R, m, x):
    n = max(sum(k) for d in ds for v in d for k in v)
    powers = [[R.one, *((h**j).rem(m) for j in range(1, n + 1))] for h in x]

    def ev(v):
        y = R.zero
        for mon, c in v.items():
            term = R(c)
            for i, j in enumerate(mon):
                if j:
                    term = (term * powers[i][j]).rem(m)
            y += term
        return y

    return [[ev(v) for v in d] for d in ds]


def certify(data, args, W9, ds, u, fixed, line):
    """Verify neutral and spectator sources at both roots without rounded VEVs."""
    R, q = ring("q", K)
    sy = sp.Symbol("q")

    def as_poly(v, x=sy):
        return R.from_dict(
            {k: K.from_sympy(c) for k, c in sp.Poly(v, x, extension=sp.sqrt(-3)).terms()}
        )

    m = as_poly(line.as_expr(), u[2])
    x = [as_poly(fixed.get(t, t), u[2]).rem(m) for t in u]
    assert x[2] == q
    ds = quotient_lift(ds, R, m, x)
    extend(data, args, R, ds, 9, W9, modulus=m)

    def as_expr(p):
        p = p.rem(m)
        return sum(K.to_sympy(c) * sy**k for (k,), c in p.items())

    def simplify(M):
        return M.applyfunc(lambda v: as_expr(as_poly(v)) if v else sp.S.Zero)

    class QuadraticSeries(Series):
        def __init__(self, A, B, fs, directions, n):
            super().__init__(A, B, fs, directions, n, parameters=R)

        def extract(self, g, k):
            return sp.Matrix([as_expr(v) for v in coeff(self, g, k)])

    S = QuadraticSeries(*data[:3], ds[:7], 8)
    ws = w6_rows(S)
    for k in range(9):
        assert not any(S.extract(ws, k))
    check_f13(data, ds, series=QuadraticSeries, simplify=simplify)
    check_f14_higher(data, ds, series=QuadraticSeries, simplify=simplify)
    print("Both exact roots pass the neutral and all F14 spectator tests", flush=True)
    Sn = QuadraticSeries(*data[:3], ds[:8], 9)
    z = Sn.extract(w6_rows(Sn), 9)
    assert all(z[:18]) and not any(z[18:])
    print("F15 raw W6: 18 nonzero rows at both points", flush=True)


def exclude_sourcewise_f15(data, args, W9, ds, u, image, c):
    """Two coprime resultants exclude a common raw W6 zero on this conic."""
    R, _, _ = ring("q,v", K)

    def convert(t):
        p = sp.Poly(t, u[2], u[3], extension=sp.sqrt(-3))
        return R.from_dict({k: K.from_sympy(a) for k, a in p.terms()})

    m = convert(c.as_expr())
    assert m.LM == (2, 0) and m.LC == K.one
    x = [convert(image.get(t, t)).rem(m) for t in u]
    ds = quotient_lift(ds, R, m, x)
    extend(data, args, R, ds, 8, W9, modulus=m)
    rs = [v.rem(m) for v in w6co(data, R, ds, 9)]
    assert [i for i, r in enumerate(rs) if r] == list(range(18))
    U, _ = ring("v", K)

    def vpoly(p, i):
        return U.from_dict({(j,): a for (k, j), a in p.items() if k == i})

    m1, m0 = vpoly(m, 1), vpoly(m, 0)
    resultants = []
    for r in rs[:2]:
        A, B = vpoly(r, 1), vpoly(r, 0)
        resultants.append(B * B - m1 * A * B + m0 * A * A)
    assert [p.degree() for p in resultants] == [6, 6]
    assert resultants[0].gcd(resultants[1]).monic() == U.one
    print("F15 raw W6: two degree-six resultants are coprime", flush=True)


if __name__ == "__main__":
    data, args, W9, R, ds = chart()
    raw = w6co(data, R, ds, 8)
    u, fixed, line = conic(raw)
    if "--raw-only" not in sys.argv:
        certify(data, args, W9, ds, u, fixed, line)
    if "--next-w6" in sys.argv:
        u, fixed, c = conic(raw, generic=True)
        exclude_sourcewise_f15(data, args, W9, ds, u, fixed, c)
