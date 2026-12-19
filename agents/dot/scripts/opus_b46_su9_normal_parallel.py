"""A normal non-Hermitian counterexample to the matched-plane obstruction.

Both conjugate cubic profiles are imposed; their normalizations are
still algebraic choices, NOT computed projected string amplitudes.
"""

import sympy as sp
from opus_b46_su9_parallel_hessian import ASS, EX, ID5, hessian
from opus_b46_su9_w5_effective import TRI
from opus_b46_su9_w5_matched_triangles import TERMS, fm
from sympy.polys.domains import QQ
from sympy.polys.matrices import DomainMatrix

OM = (-1 + sp.I * sp.sqrt(3)) / 2
K = QQ.algebraic_field(sp.sqrt(-3))


def normal_background(visible):
    A = sp.diag(visible, -7, -7, -7, -7)
    B = -A
    for i, phase in enumerate((OM, 1, -1, -1)):
        A[1 + (i + 1) % 4, 1 + i] = sp.Rational(1, 2)
        B[1 + (i + 1) % 4, 1 + i] = phase * sp.Rational(1, 2)
    assert (A * A.conjugate().T - A.conjugate().T * A).applyfunc(sp.simplify) == sp.zeros(5)
    assert (B * B.conjugate().T - B.conjugate().T * B).applyfunc(sp.simplify) == sp.zeros(5)
    assert A != A.conjugate().T and B != B.conjugate().T
    C = sp.eye(10).row(EX[1, 2, 3])
    fs = [ID5[:, ASS[f]] if f in ASS else sp.zeros(5, 1) for f in range(9)]
    return A, B, C, fs


def certificate():
    from opus_b46_su9_w5_effective import EX as EX9
    from opus_b46_su9_w5_effective import exterior

    A, B, _, _ = normal_background(4)
    A9 = sp.diag(4, 4, 4, 8, 8, 0, 0, 0, 0)
    B9 = -A9
    A9[5:, 5:] = A[1:, 1:]
    B9[5:, 5:] = B[1:, 1:]
    assert A9.trace() == B9.trace() == 0
    assert (A9 * A9.conjugate().T - A9.conjugate().T * A9).applyfunc(sp.simplify) == sp.zeros(9)
    assert (B9 * B9.conjugate().T - B9.conjugate().T * B9).applyfunc(sp.simplify) == sp.zeros(9)
    A3 = exterior(A9)
    B3 = exterior(B9)
    C = sp.eye(84).row(EX9[5, 6, 7])
    assert A3.rank() == 84 and not any((C * (A3 + B3)).applyfunc(sp.simplify))
    # Compact stabilizer: the six F force a diagonal generator on
    # their three directions; commuting with the directed cycle
    # forces all four hidden eigenvalues to be equal, then C kills it.
    d = sp.symbols("d0:4")
    T = sp.diag(*d)
    mat = sp.linear_eq_to_matrix(list(T * A[1:, 1:] - A[1:, 1:] * T) + [d[0] + d[1] + d[2]], d)[0]
    assert mat.rank() == 4
    F = fm(A[1:, 1:], B[1:, 1:], {f: j - 1 for f, j in ASS.items()}, parallel=True)
    T = sp.zeros(36, 12)
    for j, (tri, i, g) in enumerate(TERMS):
        k = TRI.index(tri) + (6 if g == "s" else 0)
        f = tri[i]
        n = 0 if f in (0, 1, 4) else 1 if f in (2, 3, 5) else 2
        T[j, k] = OM ** (n if g == "t" else (-n) % 3)
    D = DomainMatrix.from_Matrix(F * T).convert_to(K)
    assert D.rank() == 6
    N = D.nullspace().to_Matrix().T
    # Six independent complex parameters. Every t and s normalization
    # can be nonzero, even with equal modulus across all twelve.
    target = sp.Matrix([1, 1, 1, -1, 1, 1] * 2)
    assert not any((F * T * target).applyfunc(sp.simplify))
    # A basis with small rational entries for the exact kernel.
    Q = sp.zeros(12, 6)
    Q[4, 0] = 1
    Q[1, 1] = Q[7, 1] = 1
    Q[2, 2] = Q[8, 2] = 1
    Q[0, 3] = Q[6, 3] = 1
    Q[3, 3] = Q[9, 3] = -1
    Q[10, 4] = 1
    Q[5, 5] = Q[11, 5] = 1
    assert Q.rank() == 6 and not any((F * T * Q).applyfunc(sp.simplify))
    assert N.cols == 6
    print(
        "normal directed cycle: A3 invertible, D, F3, conjugate-profile F5 witness; "
        "all 12 normalizations unit modulus",
        flush=True,
    )
    return T, Q, target


def masses(T, Q, target):
    for visible in (4, 8):
        H, Gp, Gm = hessian(visible, bg=normal_background, raw=True)
        M = DomainMatrix.from_Matrix(H * T * Q).convert_to(K).to_Matrix()
        mats = [M[:, i].reshape(17, 14) for i in range(Q.cols)]
        for m in mats:
            assert not any((m * Gm).applyfunc(sp.simplify)) and not any(
                (Gp.T * m).applyfunc(sp.simplify)
            )

        def rank(a):
            return DomainMatrix.from_Matrix(a).convert_to(K).rank()

        nr = rank(sp.Matrix.vstack(*mats))
        nl = rank(sp.Matrix.vstack(*(m.T for m in mats)))
        val = rank((H * T * target).reshape(17, 14))
        assert (nr, nl, val) == (3, 6, 3)
        print(
            "normal cycle W5 visible",
            visible,
            "common ranks",
            nr,
            nl,
            "witness rank",
            val,
            flush=True,
        )


def arbitrary_ratio_control(T):
    """Different physical normalizations can be absorbed in normal VEVs.

    This checks the multilinear rescaling argument at a point with
    c=2*omega, F moduli 1 and 2, t globals 8 and -1 on the two
    active triangles. The full proof does not assume these values.
    """
    A, B, _, _ = normal_background(4)
    F = fm(A[1:, 1:], B[1:, 1:], {f: j - 1 for f, j in ASS.items()}, parallel=True)
    scales = {f: sp.S.One for f in range(9)}
    for f in TRI[3]:
        scales[f] = 2
    for row in range(F.rows):
        for col, (tri, _leg, _g) in enumerate(TERMS):
            # F rows differentiate once in this flavor; the other
            # rows retain all three fundamental insertions.
            f = row // 4 if row < 36 else None
            F[row, col] *= sp.prod(scales[j] for j in tri if j != f)
    u = sp.Matrix([8, 2, 3, -1, 4, 5])
    c = 2 * OM
    v = u / c**2
    # With B=c*B_base and Cs=c*Cs_base every effective s term
    # acquires c^2. The substitution is invertible, so vanishing
    # gradients in rescaled variables are equivalent.
    coefficients = T * (u.col_join(c**2 * v))
    assert not any((F * coefficients).applyfunc(sp.simplify))
    assert sp.simplify(1 + c * sp.conjugate(c)) == 1 + 4
    assert u[0] * scales[TRI[0][0]] ** 3 + u[3] * scales[TRI[3][0]] ** 3 == 0
    print(
        "unequal-normalization rescaling control: c=2*omega, s/t=omega/4, F norms 1,2", flush=True
    )


if __name__ == "__main__":
    args = certificate()
    masses(*args)
    arbitrary_ratio_control(args[0])
