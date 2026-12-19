"""Conditional equal-modulus W5 profile obstruction for matched two-triangle supports.

The proof is in OPUS-B46-SU9-MATCHED-TRIANGLES.md. These small 4D
matrices verify the wedge variation identity and two 36-case controls.
No assumption of actual left-cover gluing is made by the script.
"""

from functools import cache
from itertools import combinations, permutations, product

import sympy as sp
from opus_b46_su9_w5_effective import TRI

EXT = list(combinations(range(4), 3))
EX = {t: i for i, t in enumerate(EXT)}
IDENTITY = sp.eye(4)
zero = sp.zeros(4, 1)


def wedge(a, b, c):
    return sp.Matrix([(sp.Matrix.hstack(a, b, c)[list(p), :]).det() for p in EXT])


@cache
def exterior(a):
    a = sp.Matrix(4, 4, a)
    cols = []
    for p in EXT:
        v = [IDENTITY[:, j] for j in p]
        out = sp.zeros(4, 1)
        for i in range(3):
            vv = v.copy()
            vv[i] = a * vv[i]
            out += wedge(*vv)
        cols.append(out)
    return sp.Matrix.hstack(*cols)


TERMS = [(t, i, g) for t in TRI for i in range(3) for g in ("t", "s")]


def fm(A, B, ass, parallel=False, vectors=None):
    A3 = exterior(tuple(A))
    B3 = exterior(tuple(B))
    Ai = A3.inv()
    M = -B3 * Ai
    C = sp.eye(4).row(EX[0, 1, 2])
    Cs = C * M
    assert Cs == sp.eye(4).row(EX[0, 1, 2] if parallel else EX[0, 1, 3])
    fs = (
        [IDENTITY[:, ass[i]] if i in ass else zero for i in range(9)]
        if vectors is None
        else vectors
    )
    assert len(fs) == 9
    vs = []
    for t, i, g in TERMS:
        v = [fs[k] for k in t]
        v[i] = (A if g == "t" else B) * v[i]
        vs.append((v, wedge(*v)))
    rows = []
    for f, j in product(range(9), range(4)):
        rr = []
        for (t, i, g), (v, _w) in zip(TERMS, vs, strict=True):
            if f not in t:
                rr.append(0)
                continue
            k = t.index(f)
            vv = v.copy()
            vv[k] = (A if g == "t" else B) * IDENTITY[:, j] if i == k else IDENTITY[:, j]
            rr.append(((C if g == "t" else Cs) * wedge(*vv))[0])
        rows.append(rr)
    for j in range(4):
        rows.append(
            [(w if g == "t" else M * w)[j] for (t, i, g), (v, w) in zip(TERMS, vs, strict=True)]
        )
    for i, j in product(range(4), repeat=2):
        E = IDENTITY[:, i] * IDENTITY[j, :]
        E3 = exterior(tuple(E))
        da = -Cs * E3 * Ai
        db = -C * E3 * Ai
        for kind in ("t", "s"):
            rr = []
            for (t, a, g), (v, w) in zip(TERMS, vs, strict=True):
                if g == "t" and kind == "s":
                    rr.append(0)
                    continue
                vv = v.copy()
                vv[a] = E * fs[t[a]]
                dw = wedge(*vv) if kind == g else sp.zeros(4, 1)
                rr.append(
                    (C * dw)[0] if g == "t" else (Cs * dw + (da if kind == "t" else db) * w)[0]
                )
            rows.append(rr)
    return sp.Matrix(rows)


def volume_covector(v):
    return sp.Matrix([[sp.Matrix.hstack(*v, IDENTITY[:, j]).det() for j in range(4)]])


def dual_variation_certificate():
    # Test the general single-leg wedge formula in two nontrivial
    # orthonormal frames, one with nonorthogonal normals.
    frames = [
        (IDENTITY[:, 0], IDENTITY[:, 1], IDENTITY[:, 2], IDENTITY[:, 3]),
        (
            IDENTITY[:, 0],
            IDENTITY[:, 1],
            (4 * IDENTITY[:, 2] - 3 * IDENTITY[:, 3]) / 5,
            (3 * IDENTITY[:, 2] + 4 * IDENTITY[:, 3]) / 5,
        ),
    ]
    for f0, f1, f2, k in frames:
        f = (f0, f1, f2)
        assert sp.Matrix.hstack(*f, k).T * sp.Matrix.hstack(*f, k) == IDENTITY
        ell = volume_covector(f)
        d = (ell * k)[0]
        assert ell == d * k.T
        for i, j in product(range(4), repeat=2):
            D = IDENTITY[:, i] * IDENTITY[j, :]
            total = sp.zeros(1, 4)
            for a in range(3):
                vv = list(f)
                vv[a] = D * f[a]
                lhs = volume_covector(vv)
                rhs = d * ((f[a].T * D * f[a])[0] * k.T - (k.T * D * f[a])[0] * f[a].T)
                assert lhs == rhs
                total += lhs
            assert total == ell * D.trace() - ell * D
    print("dual three-form single-leg variation certificate passed", flush=True)


def census():
    from collections import Counter

    for which in ("old", "scalar"):
        A = sp.diag(-15, -10, -2, -1) if which == "old" else -7 * sp.eye(4)
        d = 26 if which == "old" else 21
        B = sp.zeros(4)
        for i in range(3):
            B[i, i + 1] = B[i + 1, i] = d
        counts = Counter()
        for p, q in product(permutations((0, 1, 2)), permutations((0, 1, 3))):
            ass = dict(zip(TRI[0] + TRI[3], p + q, strict=True))
            F = fm(A, B, ass)
            N = F.nullspace()
            forced = [
                TERMS[i] for i in range(36) if TERMS[i][2] == "t" and not any(v[i] for v in N)
            ]
            assert set((TRI[0], i, "t") for i in range(3)) <= set(forced)
            counts[len(forced)] += 1
            if which == "old" and p == (0, 1, 2) and q == (0, 1, 3):
                assert F.rank() == 13
        assert counts == {4: 36}
        print(which, "36 exact assignments: forced t coefficients", counts, flush=True)


def parallel_witness():
    """Parallel C planes: algebraic F5 witness under the conditional t profile."""
    from opus_b46_su9_w5_effective import exterior as exterior9

    A = sp.diag(4, 4, 4, 8, 8, -15, -10, -2, -1)
    for i in range(5, 8):
        A[i, i + 1] = A[i + 1, i] = 1
    D = sp.diag(-sp.Rational(1, 3), -sp.Rational(1, 3), -sp.Rational(1, 3), 0, 0, 0, 0, 0, 1)
    B = -A + D
    assert A.trace() == B.trace() == 0 and A == A.T and B == B.T and A * B != B * A
    A3 = exterior9(A)
    assert A3.rank() == 84
    # Pure hidden anti-triple 567 (both C fields). The cubic condition
    # C_s A3+C_t B3=0 simplifies to C*D3=0; D is zero on 567.
    from opus_b46_su9_w5_effective import EX as EX9

    C = sp.eye(84).row(EX9[5, 6, 7])
    assert not any(C * (A3 + exterior9(B)))
    ass = dict(zip(TRI[0] + TRI[3], (0, 1, 2, 0, 1, 2), strict=True))
    FF = sum((IDENTITY[:, j] * IDENTITY[j, :] for j in ass.values()), sp.zeros(4))
    assert FF == 2 * sp.diag(1, 1, 1, 0)
    # Stabilizer: each occupied F line is an eigenline of the
    # Hermitian gauge generator; its restriction to H is diagonal.
    # A connects all four directions; C then fixes the common value.
    d = sp.symbols("d0:4")
    U = sp.diag(*d)
    eq = list(U * A[5:, 5:] - A[5:, 5:] * U) + [d[0] + d[1] + d[2]]
    assert sp.linear_eq_to_matrix(eq, d)[0].rank() == 4
    F = fm(A[5:, 5:], B[5:, 5:], ass, parallel=True)
    assert F.rank() == 17
    # Unknown t normalizations and freely varying s polynomials,
    # expressed over Q[omega]/(omega^2+omega+1).
    T0 = sp.zeros(36, 24)
    T1 = sp.zeros(36, 24)
    scol = 6
    for j, (tri, i, g) in enumerate(TERMS):
        if g == "t":
            k = TRI.index(tri)
            f = tri[i]
            n = 0 if f in (0, 1, 4) else 1 if f in (2, 3, 5) else 2
            T0[j, k] = (1, 0, -1)[n]
            T1[j, k] = (0, 1, -1)[n]
        else:
            T0[j, scol] = 1
            scol += 1
    A0 = F * T0
    A1 = F * T1
    R = A0.row_join(-A1).col_join(A1.row_join(A0 - A1))
    ti = list(range(6)) + list(range(24, 30))
    si = [i for i in range(48) if i not in ti]
    Rt, Rs = R[:, ti], R[:, si]
    # All six t normalizations of the SAME modulus: (+,+,+,-,+,+).
    t = sp.Matrix([1, 1, 1, -1, 1, 1] + [0] * 6)
    sol = Rs.gauss_jordan_solve(-Rt * t)[0]
    forced_s = [i - 6 for i in range(6, 24) if sol[i - 6] == 0 and sol[i - 6 + 18] == 0]
    print("forced zero s polynomial coefficients", forced_s, flush=True)
    symbols = sorted(sol.free_symbols, key=str)
    for k in range(1, 100):
        vsol = sol.subs({v: k**j for j, v in enumerate(symbols)})
        if all(vsol[i] or vsol[i + 18] or i in forced_s for i in range(18)):
            break
    else:
        raise AssertionError("generic s witness not found")
    sol = vsol
    V = sp.zeros(48, 1)
    for i, x in zip(ti, t, strict=True):
        V[i] = x
    for i, x in zip(si, sol, strict=True):
        V[i] = x
    assert not any(R * V)
    coeff0 = T0 * V[:24, :] - T1 * V[24:, :]
    coeff1 = T1 * V[:24, :] + (T0 - T1) * V[24:, :]
    assert not any(F * coeff0) and not any(F * coeff1)
    # The complete spectator charge fibers of #683, restricted to
    # these six active flavours, have the following degree-three
    # bases (three U sources have no such base). Every one repeats a
    # hidden position and cannot contract with the triple 567.
    bases = ((3, 5, 8), (0, 1, 6), (0, 3, 5), (0, 1, 5), (3, 5, 8), (1, 6, 8))
    assert all(len({ass[k] for k in b}) < 3 for b in bases)
    print("parallel planes: A3 invertible, canonical D and effective F5 witness", flush=True)
    print("t normalizations", (1, 1, 1, -1, 1, 1), flush=True)
    print(
        "s coefficients Q(omega)",
        [
            (TERMS[i], coeff0[i], coeff1[i])
            for i in range(36)
            if TERMS[i][2] == "s" and (coeff0[i] or coeff1[i])
        ],
        flush=True,
    )


if __name__ == "__main__":
    dual_variation_certificate()
    census()
    parallel_witness()
