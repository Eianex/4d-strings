"""Quadratic escape from the asymmetric star W7 cokernel.

All coefficients of the physical projected superpotential are still
conditional on the W5 profiles and flavor lift.  The calculation is
exact over Q(sqrt(-3)); no world-sheet coefficient is fitted.
"""

from itertools import combinations, permutations, product

import sympy as sp
from opus_b46_su9_normal_parallel import K
from opus_b46_su9_star_all_flavors import ASS, FIBRES
from opus_b46_su9_star_asymmetric import COEFF, cls, gradient_general, unequal_hessian
from opus_b46_su9_star_series import Series, terms5
from opus_b46_su9_star_w7_flat import rank
from opus_b46_su9_w5_effective import TRI
from opus_b46_su9_w5_matched_triangles import EX, EXT, TERMS, exterior, wedge
from sympy.polys.matrices import DomainMatrix
from sympy.polys.rings import ring


def dm(M):
    return DomainMatrix.from_Matrix(M).convert_to(K)


def normalize(M):
    cols = []
    for i in range(M.cols):
        z = M[:, i]
        a = next(x for x in z if x != 0)
        cols.append(dm(z / a).to_Matrix())
    return sp.Matrix.hstack(*cols)


def quotient(A, B, fs, H, null):
    ID = sp.eye(4)
    C = ID.row(EX[0, 1, 2])

    def tangent(U):
        dF = [v for f in fs for v in U * f]
        dC = list(-C * exterior(tuple(U)))
        dA, dB = U * A - A * U, U * B - B * U
        return sp.Matrix(
            dF + dC + [x for i, j in product(range(4), repeat=2) for x in (dA[i, j], dB[i, j])]
        )

    G = sp.Matrix.hstack(*(tangent(ID[:, i] * ID[j, :]) for i, j in product(range(4), repeat=2)))
    N = sp.Matrix([[int(f in t) for f in range(9)] for t in TRI])
    for z in N.nullspace():
        v = sp.zeros(72, 1)
        for f in range(9):
            v[4 * f + ASS[f]] = z[f]
        G = G.row_join(v)
    assert rank(G) == 20 and rank(H * G) == 0
    M = dm(H[:, 36:]).nullspace().to_Matrix().T
    ac = sp.zeros(36, M.cols).col_join(normalize(M))
    assert ac.cols == 20
    Q0 = G.row_join(ac).row_join(normalize(null.T))
    _, piv = dm(Q0).rref()
    assert len(piv) == 40 and piv[:20] == tuple(range(20))
    Q = Q0[:, list(piv[20:])]
    print(
        "quotient ac only",
        sum(i < 40 for i in piv[20:]),
        "F projection rank",
        rank(Q[:36, :]),
        "piv",
        piv,
        flush=True,
    )
    # Swap so F modes lead.
    inds = [i for i in range(Q.cols) if any(Q[:36, i])]
    Q = Q[:, inds + [i for i in range(Q.cols) if i not in inds]]
    print(
        "F modes",
        len(inds),
        "quotient target",
        dm(Q.T * gradient_general(A, B, fs, ((), (0,), (0, 1)), "s")).to_Matrix().T,
        flush=True,
    )
    return G, Q


def poly_cubic(A, B, fs, Q, check_null=True, verbose=True):
    R, *z = ring(",".join(f"z{i}" for i in range(Q.cols)), K)

    def cv(a):
        return R.ground_new(K.from_sympy(sp.sympify(a)))

    def aff(row):
        return sum((cv(x) * z[i] for i, x in enumerate(row) if x), R.zero)

    def mat(M):
        return [[cv(M[i, j]) for j in range(M.cols)] for i in range(M.rows)]

    def mm(A, B):
        return [
            [
                sum((a * b for a, b in zip(row, col, strict=True) if a and b), R.zero)
                for col in zip(*B, strict=True)
            ]
            for row in A
        ]

    def mv(A, v):
        return [sum((a * b for a, b in zip(row, v, strict=True) if a and b), R.zero) for row in A]

    def add(a, b):
        return [x + y for x, y in zip(a, b, strict=True)]

    def scale(a, s):
        return [v * s for v in a]

    def dot(a, b):
        return sum((x * y for x, y in zip(a, b, strict=True) if x and y), R.zero)

    def wedge(a, b, c):
        rows = [a, b, c]
        out = []
        for t in EXT:
            p = R.zero
            for pp in permutations(range(3)):
                x, y, w = (rows[i][t[pp[i]]] for i in range(3))
                if x and y and w:
                    p += (
                        (-1) ** sum(pp[i] > pp[j] for i, j in combinations(range(3), 2)) * x * y * w
                    )
            out.append(p)
        return out

    def exterior_poly(U):
        cols = []
        for p in EXT:
            v = [[R.one if j == i else R.zero for j in range(4)] for i in p]
            out = [R.zero] * 4
            for i in range(3):
                vv = v.copy()
                vv[i] = mv(U, v[i])
                out = add(out, wedge(*vv))
            cols.append(out)
        return list(map(list, zip(*cols, strict=True)))

    dF = [[aff(Q[4 * f + j, :]) for j in range(4)] for f in range(9)]
    dC = [aff(Q[36 + j, :]) for j in range(4)]
    dA = [[aff(Q[40 + 2 * (4 * i + j), :]) for j in range(4)] for i in range(4)]
    dB = [[aff(Q[41 + 2 * (4 * i + j), :]) for j in range(4)] for i in range(4)]
    # coefficient expansions in epsilon for the two three-form weighted sums.
    T = {g: [[R.zero] * 4 for _ in range(4)] for g in ("s", "t")}
    for (tri, i, g), coeff in zip(TERMS, COEFF, strict=True):
        m0, m1 = (mat(A), dA) if g == "t" else (mat(B), dB)
        legs = [[list(map(cv, fs[f])), dF[f]] for f in tri]
        v0, v1 = legs[i]
        legs[i] = [mv(m0, v0), add(mv(m0, v1), mv(m1, v0)), mv(m1, v1)]
        for ix in product(*(range(len(v)) for v in legs)):
            d = sum(ix)
            if d > 3:
                continue
            val = wedge(*(v[j] for v, j in zip(legs, ix, strict=True)))
            T[g][d] = add(T[g][d], scale(val, cv(coeff)))
    assert not any(T["s"][0]) and not any(T["t"][0])
    # Cs(t) = -C(t) B3(t) A3(t)^-1; at B=-A, Cs0=C0.
    C0 = [cv(x) for x in sp.eye(4).row(EX[0, 1, 2])]
    ai = mat(exterior(tuple(A)).inv())
    da = exterior_poly(dA)
    db = exterior_poly(dB)
    D = [[x + y for x, y in zip(row, col, strict=True)] for row, col in zip(da, db, strict=True)]
    M = mm(D, ai)
    D1 = mm([C0], M)[0]
    Cs1 = add(dC, scale(D1, -1))
    Cs2 = add(scale(mm([dC], M)[0], -1), mm([D1], mm(da, ai))[0])
    P1 = dot(C0, add(T["s"][1], T["t"][1]))
    P2 = dot(C0, add(T["s"][2], T["t"][2])) + dot(dC, T["t"][1]) + dot(Cs1, T["s"][1])
    assert not P1
    if check_null:
        assert not P2
    P3 = (
        dot(C0, add(T["s"][3], T["t"][3]))
        + dot(dC, T["t"][2])
        + dot(Cs1, T["s"][2])
        + dot(Cs2, T["s"][1])
    )
    if verbose:
        print("cubic terms", len(P3), "degree", max(map(sum, P3.monoms()), default=0), flush=True)
    if verbose:
        for i, zz in enumerate(z):
            print("grad", i, len(P3.diff(zz)), flush=True)
    return R, z, P3


def simp(M):
    return dm(M).to_Matrix()


def solve(M, b):
    rr, piv = dm(M.row_join(b)).rref()
    assert all(x < M.cols for x in piv)
    out = sp.zeros(M.cols, b.cols)
    mat = rr.to_Matrix()
    for i, j in enumerate(piv):
        out[j, :] = mat[i, M.cols :]
    assert not any(simp(M * out - b))
    return out


def root_cubic(Q, P):
    # The 20-dimensional normal-null quotient has only 8 active
    # cubic variables.  z6..9,z16..19 drop out, and z10..15
    # appear through U=z10+z15, V=z11-3/2*z12-6*z13-6*z14.
    z = sp.symbols("z0:20")
    P = P.subs({x: z[int(str(x)[1:])] for x in P.free_symbols})
    U, V = z[10:12]
    P8 = sp.expand(P.subs({z[i]: 0 for i in range(6, 20) if i not in (10, 11)}))
    assert (
        sp.expand(
            P
            - P8.subs(
                {U: z[10] + z[15], V: z[11] - sp.Rational(3, 2) * z[12] - 6 * z[13] - 6 * z[14]},
                simultaneous=True,
            )
        )
        == 0
    )
    rho = sp.sqrt(-3)
    p = {
        z[3]: 1,
        z[0]: sp.Rational(126, 43) + 520 * rho / 129,
        z[1]: sp.Rational(315, 86) + 650 * rho / 129,
        z[11]: sp.Rational(273, 43) - 21 * rho / 43,
    }
    sub = {x: p.get(x, 0) for x in z}
    d = simp(Q * sp.Matrix([sub[x] for x in z]))
    J = simp(sp.hessian(P, z).subs(sub))
    assert rank(J) == 4
    print("reduced eigenspace witness", p, "cubic Hessian rank", rank(J), flush=True)
    return d, J, sub


def explicit_witness():
    # Normalized to obstruction of C_s(I,A,AB). Coefficients in
    # the 72 neutral coordinates of the asymmetric W5 Hessian.
    rho = sp.sqrt(-3)
    out = sp.zeros(72, 1)
    vals = {
        3: sp.Rational(126, 43) + 520 * rho / 129,
        7: sp.Rational(315, 86) + 650 * rho / 129,
        11: 1,
        15: 2,
        23: 3,
        27: sp.Rational(249, 86) - 39 * rho / 86,
        31: sp.Rational(83, 43) - 13 * rho / 43,
        35: sp.Rational(83, 86) - 13 * rho / 86,
        37: sp.Rational(273, 86) - 21 * rho / 86,
        38: -sp.Rational(91, 43) + 7 * rho / 43,
        39: sp.Rational(91, 86) - 7 * rho / 86,
        40: sp.Rational(728, 43) - 56 * rho / 43,
        42: -sp.Rational(182, 43) + 14 * rho / 43,
        44: -sp.Rational(273, 43) + 21 * rho / 43,
        48: -sp.Rational(182, 43) + 14 * rho / 43,
        50: sp.Rational(455, 43) - 35 * rho / 43,
        52: -sp.Rational(546, 43) + 42 * rho / 43,
        56: -sp.Rational(273, 43) + 21 * rho / 43,
        58: -sp.Rational(546, 43) + 42 * rho / 43,
    }
    for k, v in vals.items():
        out[k] = v
    return out


def spectator_quadratic(A, B, fs, d):
    # Coefficient of epsilon^2 in each S source of W6.  Twisted
    # sources are summed in the repeated-class exchange convention.
    dF = [d[4 * f : 4 * f + 4, :] for f in range(9)]
    dC = d[36:40, :].T
    dA = sp.Matrix(4, 4, [d[40 + 2 * i] for i in range(16)])
    dB = sp.Matrix(4, 4, [d[41 + 2 * i] for i in range(16)])
    C = sp.eye(4).row(EX[0, 1, 2])
    ai = exterior(tuple(A)).inv()
    da, db = exterior(tuple(dA)), exterior(tuple(dB))
    M = (da + db) * ai
    Cs1 = dC - C * M
    Cs2 = -dC * M + C * M * da * ai

    def coeffs(t, leg, kind, cs):
        m, dm0 = (A, dA) if kind == 0 else (B, dB)
        vs = [[fs[f], dF[f]] for f in t]
        v, v1 = vs[leg]
        vs[leg] = [m * v, m * v1 + dm0 * v, dm0 * v1]
        w = [sp.zeros(4, 1) for _ in range(3)]
        for js in product(*(range(len(v)) for v in vs)):
            k = sum(js)
            if k <= 2:
                w[k] += wedge(*(v[j] for v, j in zip(vs, js, strict=True)))
        cc = [C, Cs1, Cs2] if cs else [C, dC, sp.zeros(1, 4)]
        return sp.Matrix([sum((cc[j] * w[k - j])[0] for j in range(k + 1)) for k in range(3)])

    count = 0
    for i, ts in FIBRES.items():
        for kind in (0, 1):
            cs = (kind == 0) if i not in (2, 5, 8) else (kind != 0)
            if i in (2, 5, 8):
                for j in range(3):
                    assert not any(simp(coeffs(ts[0], j, kind, cs)))
                    count += 1
            else:
                out = sp.zeros(3, 1)
                for t in ts:
                    rep = next(a for a in range(3) if sum(cls(f) == a for f in t) == 2)
                    t = tuple(f for f in t if cls(f) == rep) + tuple(f for f in t if cls(f) != rep)
                    out += coeffs(t, 0, kind, cs) - coeffs(t, 1, kind, cs)
                assert not any(simp(out))
                count += 1
    assert count == 30
    print("all 30 W6 spectator polynomial quadratic variations vanish", flush=True)


def certificate(A, B, fs, H, null, derive=True):
    d = explicit_witness()
    assert not any(simp(H * d))
    g0 = gradient_general(A, B, fs, ((), (0,), (0, 1)), "s")
    assert rank(null * g0) == 1
    ser = Series(A, B, fs, [d], 2)
    g5 = ser.gradient(terms5())
    assert not any(ser.extract(g5, 0)) and not any(ser.extract(g5, 1))
    q = ser.extract(g5, 2)
    assert not any(simp(null * (q + g0)))
    D = solve(H, -q - g0)
    print("full 72-coordinate F7 repaired, delta2 support", sum(bool(v) for v in D), flush=True)
    spectator_quadratic(A, B, fs, d)
    if not derive:
        return d, q, g0, D
    G, Q = quotient(A, B, fs, H, null)
    R, z, p = poly_cubic(A, B, fs, Q)
    assert len(p) == 105
    P = p.as_expr()
    v, J, sub = root_cubic(Q, P)
    assert d == v
    z = sp.symbols("z0:20")
    P = P.subs({x: z[int(str(x)[1:])] for x in P.free_symbols})
    assert not any(simp(sp.Matrix([sp.diff(P, x).subs(sub) for x in z]) + Q.T * g0))
    return d, q, g0, D, G, Q, J


if __name__ == "__main__":
    certificate(*unequal_hessian())
