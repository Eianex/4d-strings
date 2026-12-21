"""Conditional all-order star: sign-character Hessian modulo gauge Ward identity.

The finite checks do not prove the physical projected intertwiner lift.
If it exists, the R-symmetry and holomorphic implicit-function theorem
give a formal flat branch, and also protect visible vectorlike matter.
"""

import sys
from fractions import Fraction as F
from itertools import combinations, product

import sympy as sp
from opus_b46_su9_normal_parallel import K
from opus_b46_su9_parallel_hessian import hessian
from opus_b46_su9_star_all_flavors import ASS, FIBRES, background, profile
from opus_b46_su9_star_w7_flat import neutral_hessian, rank
from opus_b46_su9_w5_matched_triangles import EX, exterior
from sympy.polys.matrices import DomainMatrix

PERMS = ((1, 0, 3, 2, 4, 5, 6, 8, 7), (0, 4, 2, 5, 1, 3, 7, 6, 8))


def colors(p):
    c = [ASS[p[next(f for f in ASS if ASS[f] == i)]] for i in range(3)] + [3]
    assert all(ASS[p[f]] == c[ASS[f]] for f in ASS)
    return c


def pmat(p):
    return sp.Matrix([[int(p[i] == j) for j in range(len(p))] for i in range(len(p))])


def wedgeperm(c, k, twist=1):
    ts = list(combinations(range(4), k))
    M = sp.zeros(len(ts))
    for i, t in enumerate(ts):
        y = [c[j] for j in t]
        s = twist * (-1) ** sum(y[a] > y[b] for a, b in combinations(range(k), 2))
        M[i, ts.index(tuple(sorted(y)))] = s
    return M


def spaces(Rs):
    Z = sp.eye(Rs[0].rows)
    assert all(R**2 == Z for R in Rs) and (Rs[0] * Rs[1]) ** 3 == Z
    out = []
    for sgn in (1, -1):
        cs = ((Rs[0] - sgn * Z).col_join(Rs[1] - sgn * Z)).nullspace()
        out.append(sp.Matrix.hstack(*cs) if cs else sp.zeros(Z.rows, 0))
    return out


def mults(Rs):
    t, s = spaces(Rs)
    n = Rs[0].rows - t.cols - s.cols
    assert n % 2 == 0
    return t.cols, s.cols, n // 2


def neutral(A, B, fs, H):
    Rs = []
    for p in PERMS:
        c = colors(p)
        R = sp.zeros(72)
        for f, j in product(range(9), range(4)):
            R[4 * f + j, 4 * p[f] + c[j]] = 1
        R[36:40, 36:40] = wedgeperm(c, 3, -1)
        for i, j in product(range(4), repeat=2):
            for k in (0, 1):
                R[40 + 2 * (4 * i + j) + k, 40 + 2 * (4 * c[i] + c[j]) + k] = 1
        assert (R.T * H * R + H).applyfunc(sp.simplify) == sp.zeros(72)
        Rs.append(R)
    T, S = spaces(Rs)
    assert mults(Rs) == (21, 5, 23)
    C = sp.eye(4).row(EX[0, 1, 2])

    def tangent(U):
        dF = [v for f in fs for v in U * f]
        dC = list(-C * exterior(tuple(U)))
        dA, dB = U * A - A * U, U * B - B * U
        return sp.Matrix(
            dF + dC + [x for i, j in product(range(4), repeat=2) for x in (dA[i, j], dB[i, j])]
        )

    ts = sp.Matrix.hstack(
        *(tangent(sp.eye(4)[:, i] * sp.eye(4)[j, :]) for i, j in product(range(4), repeat=2))
    )
    assert rank(ts) == 16 and not any((H * ts).applyfunc(sp.simplify))
    # Antisymmetric endomorphism of the two-dimensional standard
    # representation; its gauge tangent supplies the missing Ward identity.
    U = sp.Matrix([[0, 1, -1, 0], [-1, 0, 1, 0], [1, -1, 0, 0], [0, 0, 0, 0]])
    t = tangent(U)
    assert any(t) and all(R * t == -t for R in Rs)
    assert not any((H * t).applyfunc(sp.simplify))
    M = S.T * H * T
    D = DomainMatrix.from_Matrix(M).convert_to(K)
    assert D.rank() == rank(H * T) == 4 == S.cols - 1
    _, cols = D.rref()
    _, rows = D.transpose().rref()
    assert rows == (0, 1, 3, 4) and cols == (0, 3, 5, 8)
    det = sp.simplify(M[list(rows), list(cols)].det())
    assert det == -11664 * sp.I * sp.sqrt(3)
    assert mults([ts.gauss_jordan_solve(R * ts)[0] for R in Rs]) == (5, 1, 5)
    nt, ns = T.cols - rank(H * T), S.cols - rank(H * S)
    nd = (72 - rank(H) - nt - ns) // 2
    assert (nt, ns, nd) == (17, 1, 11)
    print("neutral null multiplicities", nt, ns, nd, flush=True)
    print("neutral multiplicities (triv, sign, doublet)", mults(Rs), flush=True)
    print("sign Ward quotient rank4; nonsingular minor", rows, cols, det, flush=True)
    return Rs


def visible():
    P, N, G, P10, N10, X = [], [], [], [], [], []
    for p in PERMS:
        c = colors(p)
        Pc = pmat(c)
        G.append(Pc)
        P.append(sp.diag(pmat(p), Pc, Pc))
        N.append(sp.diag(wedgeperm(c, 2, -1), Pc, Pc))
        P10.append(-sp.eye(1))
        N10.append(-Pc)
        X.append(wedgeperm(c, 3))
    assert mults(P) == (7, 0, 5) and mults(N) == (5, 1, 4) and mults(G) == (2, 0, 1)
    assert mults(P10) == (0, 1, 0) and mults(N10) == (0, 2, 1)
    assert mults(X) == (0, 2, 1)  # invariant neutral X must vanish
    # At any invariant critical point, subtract gauge tangent
    # representations. A sign-covariant bilinear pairs triv with
    # sign and standard with standard. Ranks count whole doublets.
    pp = tuple(x - y for x, y in zip(mults(P), mults(G), strict=True))
    nn = tuple(x - y for x, y in zip(mults(N), mults(G), strict=True))
    cap = min(pp[0], nn[1]) + min(pp[1], nn[0]) + 2 * min(pp[2], nn[2])
    assert pp == (5, 0, 4) and nn == (3, 1, 3) and cap == 7
    print("5/anti5 quotient", pp, nn, "rank bound", cap, "of 10", flush=True)
    print("10/anti10", mults(P10), mults(N10), "rank bound 0 of 1", flush=True)
    coeff = profile() * sp.Matrix([-1, -1, -1, -1, 1, 1])
    for v in (4, 8):
        H, Gp, Gm = hessian(v, bg=background, raw=True)
        M = (H * coeff).reshape(17, 14)
        for rp, rm, rc in zip(P, N, G, strict=True):
            assert (rp.T * M * rm + M).applyfunc(sp.simplify) == sp.zeros(17, 14)
            assert rp * Gp == Gp * rc and rm * Gm == Gm * rc
        assert not any((M * Gm).applyfunc(sp.simplify))
        assert not any((Gp.T * M).applyfunc(sp.simplify))
        assert rank(M) == 5
        tp, _ = spaces(P)
        _, sn = spaces(N)
        assert rank(tp.T * M * sn) == 1
        print("actual leading W5 mass ranks", v, "total 5, triv-sign 1, doublets 4", flush=True)


def spectator_stabilizers(saved, right, mom, shift, Rlight, Hlight):
    """Fixed W6 external states determine scalar phases without W6 values."""
    from opus_b46_su9_flat import A, B, add, neg
    from opus_b46_su9_flavor_monoid import spectrum
    from opus_b46_su9_w5_screens import helper
    from opus_b46_su9_w6_spectator import flavor_reflections

    # isort: split
    from strings4d.front_a3 import Z6II_V
    # isort: split
    from strings4d.leech import short_vectors_exact

    sing, _, fam = spectrum(saved, right, mom)
    Q = sp.Matrix([s for g, s, r in fam])
    Q = Q[:, list(Q.rref()[1])]
    assert Q.cols == 4
    ts = sp.zeros(72, 4)
    for f in range(9):
        ts[4 * f + ASS[f], :] = Q[f, :]
    assert not any((Hlight * ts).applyfunc(sp.simplify))
    assert mults([ts.gauss_jordan_solve(R * ts)[0] for R in Rlight]) == (2, 0, 1)
    print("spectator torus gauge tangents (triv, sign, doublet)", (2, 0, 1), flush=True)
    q, _ = helper(saved)
    w = saved[5]
    perms, _, Rs = flavor_reflections(saved, right, mom, shift)
    assert tuple(perms) == PERMS
    _, gram, _, _, _, _, rb, hr = right[0]
    rg = -rb * gram * rb.T
    H = hr * gram * rb.T * (rb * gram * rb.T).inv()
    roots = [
        tuple(v) + (0,) * 4
        for v in short_vectors_exact(rg[:2, :2].tolist(), 2)
        if (sp.Matrix([v]) * rg[:2, :2] * sp.Matrix(v))[0] == 2
    ] + [
        (0,) * 2 + tuple(v)
        for v in short_vectors_exact(rg[2:, 2:].tolist(), 2)
        if (sp.Matrix([v]) * rg[2:, 2:] * sp.Matrix(v))[0] == 2
    ]
    currents = [
        [
            u
            for u in roots
            if (not any(u[2:]) if i == 1 else not any(u[:2]))
            and (-sp.Matrix([u]) * rg * H.T)[0] % 1 == (-Z6II_V[i + 1]) % 1
        ]
        for i in range(3)
    ]
    hA = (F(-1, 2), F(0), F(-1, 2))
    cq = q(neg(add(*(w[j] for j in (5, 6, 7)))))

    def label(f, j):
        g, s, r = fam[f]
        return g, q(add(w[j], s)), tuple(x - F(1, 2) for x in r)

    count = 0
    fixed_U = []
    for perm, R in zip(perms, Rs, strict=True):
        for i, triads in FIBRES.items():
            g, s, h, _, _, p = sing[i]
            qs = sp.Matrix([s]) + sp.Matrix([p]) * rb
            (j,) = [
                k
                for k in FIBRES
                if sing[k][0] == g
                and sing[k][2] == h
                and (sp.Matrix([sing[k][1]]) + sp.Matrix([sing[k][5]]) * rb) == qs * R
            ]
            assert {tuple(sorted(perm[f] for f in t)) for t in triads} == set(FIBRES[j])
            if i != j:
                continue
            (t,) = [t for t in triads if tuple(sorted(perm[f] for f in t)) == t]
            if i in (2, 5, 8):
                fixed_U.append(i)
                assert h[1] == -1
                species = ((A, B), (B, A))
            else:
                assert h[1] == 0
                species = ((A, A), (B, B))
            for gc, ga in species:
                legs = [
                    (g, q(s), h),
                    *(label(f, k) for f, k in zip(t, (5, 6, 7), strict=True)),
                    (gc, cq, hA),
                    (ga, (0,) * 14, hA),
                ]
                assert all(sum(x[0][j] for x in legs) % m == 0 for j, m in enumerate((6, 2)))
                Hrem = [sum(x[2][k] for x in legs) + 1 for k in range(3)]
                ps = [next(iter(mom[x])) for x in legs]
                planes = [k for k in range(3) for _ in range(-int(Hrem[k]))]
                rrs = [
                    rs
                    for rs in product(*(currents[k] for k in planes))
                    if add(*rs, *ps) == (0,) * 6
                ]
                assert rrs
                if i in (2, 5, 8):
                    assert all(perm[f] == f for f in t)
                    assert planes.count(1) == 1
                    assert all(
                        sp.Matrix([rr[planes.index(1)]]) * rb * R
                        == sp.Matrix([rr[planes.index(1)]]) * rb
                        for rr in rrs
                    )
                else:
                    assert 1 not in planes
                print("S stabilizer", i, "species", gc, ga, "PCO planes", planes, flush=True)
                count += 1
    assert set(fixed_U) == {2, 5} and count == 28
    print("spectator stabilizer phases: 12 fixed twisted, 2 fixed U, both species", flush=True)


if __name__ == "__main__":
    A, B, fs, H, _ = neutral_hessian()
    R = neutral(A, B, fs, H)
    visible()
    if "--algebra-only" not in sys.argv:
        from opus_b46_su9_flavor_monoid import rebuild

        spectator_stabilizers(*rebuild(with_shift=True), R, H)
