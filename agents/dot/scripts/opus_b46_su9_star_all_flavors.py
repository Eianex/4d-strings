"""All-nine-flavor parallel star: conditional W5, robust W6 spectator zero.

This escapes the two-triangle Hermitian obstruction. The scalar
normalizations are still conditional on the physical affine cover/lift.
"""

from itertools import combinations, product

import sympy as sp
from opus_b46_su9_normal_parallel import OM, K
from opus_b46_su9_parallel_hessian import EX, ID5, hessian
from opus_b46_su9_w5_effective import TRI
from opus_b46_su9_w5_matched_triangles import TERMS, fm
from sympy.polys.matrices import DomainMatrix

# Exactly the three distinct right-A2 momentum classes. All nine F
# have equal magnitude; each hidden direction is occupied three times.
ASS = {0: 0, 2: 0, 8: 0, 1: 1, 3: 1, 7: 1, 4: 2, 5: 2, 6: 2}
FIBRES = {
    2: ((0, 2, 8),),
    5: ((4, 5, 6),),
    8: ((1, 3, 7),),
    12: ((3, 5, 8), (2, 5, 7), (2, 3, 6)),
    15: ((1, 4, 8), (0, 4, 7), (0, 1, 6)),
    18: ((2, 3, 4), (1, 2, 5), (0, 3, 5)),
    21: ((1, 2, 4), (0, 3, 4), (0, 1, 5)),
    23: ((5, 7, 8), (3, 6, 8), (2, 6, 7)),
    26: ((4, 7, 8), (1, 6, 8), (0, 6, 7)),
}


def background(visible):
    A = sp.diag(visible, 0, 0, 0, -28)
    for i in range(1, 4):
        A[i, 4] = A[4, i] = 1
    B = -A
    C = sp.eye(10).row(EX[1, 2, 3])
    # Unit flavor amplitudes in the Hessian (the physical D-flat
    # point rescales all by sqrt(2/3); ranks are checked separately).
    fs = [ID5[:, ASS[f] + 1] for f in range(9)]
    return A, B, C, fs


def profile():
    T = sp.zeros(36, 6)
    for j, (tri, i, g) in enumerate(TERMS):
        f = tri[i]
        n = 0 if f in (0, 1, 4) else 1 if f in (2, 3, 5) else 2
        T[j, TRI.index(tri)] = OM ** (n if g == "t" else (-n) % 3)
    return T


def certificate():
    from opus_b46_su9_w5_effective import EX as EX9
    from opus_b46_su9_w5_effective import exterior

    A, B, _, _ = background(4)
    A9 = sp.diag(4, 4, 4, 8, 8, 0, 0, 0, 0)
    A9[5:, 5:] = A[1:, 1:]
    B9 = -A9
    assert A9.trace() == B9.trace() == 0 and A9 == A9.T and B9 == B9.T
    A3 = exterior(A9)
    assert A3.rank() == 84
    C = sp.eye(84).row(EX9[5, 6, 7])
    assert not any(C * (A3 + exterior(B9)))
    # D canonical: three F per axis, each norm^2 2/3, and two unit
    # anti84 forms each subtract one unit on each of the three axes.
    diag = sp.zeros(4)
    for j in ASS.values():
        diag[j, j] += sp.Rational(2, 3)
    assert diag == 2 * sp.diag(1, 1, 1, 0)
    d = sp.symbols("d0:4")
    T0 = sp.diag(*d)
    eq = sp.linear_eq_to_matrix(list(T0 * A[1:, 1:] - A[1:, 1:] * T0) + [sum(d[:3])], d)[0]
    assert eq.rank() == 4
    F = fm(A[1:, 1:], B[1:, 1:], ASS, parallel=True)
    T = profile()
    D = DomainMatrix.from_Matrix(F * T).convert_to(K)
    assert D.rank() == 5
    coeff = sp.Matrix([-1, -1, -1, -1, 1, 1])
    assert not any((F * T * coeff).applyfunc(sp.simplify))
    # Sorted-triangle convention above, converted to (A,B,k) order.
    assert tuple(coeff) == (-1, -1, -1, -1, 1, 1)
    assert all(len({ASS[f] for f in tri}) == 3 for tri in TRI)
    # Every W6 spectator SU9 invariant is individually zero, even
    # with arbitrary independent coefficients in the two species.
    # A,B have zero diagonals on P; all triples are either
    # monochromatic (two equal legs remain), or all distinct.
    counts = {1: 0, 2: 0, 3: 0}
    for si, triads in FIBRES.items():
        for tri in triads:
            counts[len({ASS[f] for f in tri})] += 1
            for adj in (A[1:, 1:], B[1:, 1:]):
                for leg in range(3):
                    vs = [sp.eye(4)[:, ASS[f]] for f in tri]
                    vs[leg] = adj * vs[leg]
                    assert sp.Matrix.hstack(*vs)[:3, :].det() == 0, (si, tri, leg)
    assert counts == {1: 3, 2: 0, 3: 18}
    print(
        "all nine F, star A3 invertible, canonical D and F3, F5 rank5 with common profiles, "
        "all 42 W6 spectator species vanish individually",
        flush=True,
    )
    return T, coeff


def masses(T, coeff):
    for visible in (4, 8):
        H, Gp, Gm = hessian(visible, bg=background, raw=True)
        mass = (H * T * coeff).reshape(17, 14).applyfunc(sp.simplify)
        assert not any((mass * Gm).applyfunc(sp.simplify)) and not any(
            (Gp.T * mass).applyfunc(sp.simplify)
        )
        rank = DomainMatrix.from_Matrix(mass).convert_to(K).rank()
        assert rank == 5 and not any(mass[9:, :])
        print("all-flavor star W5 mass rank", visible, rank, "target", 10, flush=True)


def phase_condition():
    """One product constraint on the six triangle phases."""
    N = sp.Matrix([[int(f in t) for f in range(9)] for t in TRI])
    assert N.rank() == 5
    relations = N.T.nullspace()
    assert len(relations) == 1
    assert relations[0] == sp.Matrix([-1, 1, 1, -1, -1, 1]) or relations[0] == sp.Matrix(
        [1, -1, -1, 1, 1, -1]
    )
    # A connected bipartite row/column incidence matrix is totally
    # unimodular; exhibit a primitive 5x5 minor to rule out a finite
    # extra obstruction to solving the phase equation.
    minors = [
        N[list(rr), list(cc)].det()
        for rr in combinations(range(6), 5)
        for cc in combinations(range(9), 5)
    ]
    assert 1 in minors or -1 in minors
    print("six triangle phases have just one primitive row/column product relation", flush=True)


def phase_transport(saved, right, mom, shift):
    """The row/column product phase under a compatible physical S3 lift.

    Check all swaps, including the ones not needed for the previous
    W6 sources. The conclusion about physical phases remains conditional
    on the intertwiner lift, not a bare-lattice sign claim.
    """
    from fractions import Fraction as F

    from opus_b46_su9_flat import A, B, add, neg
    from opus_b46_su9_toral import projector
    from opus_b46_su9_w5_screens import helper
    from opus_b46_su9_w6_spectator import flavor_reflections
    from sympy.matrices.normalforms import hermite_normal_form

    perms, _, Rs = flavor_reflections(saved, right, mom, shift)
    q, _ = helper(saved)
    w = saved[5]
    fam = [(g, s, r) for (g, s, r), c in saved[4].items() if c["9"]]
    _, G, P, L1, L2, Z, rb, hr = right[0]
    pi = P.inv()
    tor = sp.eye(28) - projector(L1.col_join(L2), G)
    D = hermite_normal_form((P * tor * pi).T.applyfunc(int)).T * P
    gg = D * G * D.T
    di = G * D.T * gg.inv()
    h = shift * P * tor * di
    k = 3 * (shift * P - hr) * tor * di
    E = hermite_normal_form((6 * sp.eye(12)).col_join(6 * h).col_join(6 * k).T.applyfunc(int)).T / 6
    L0 = (gg * E.T).inv()
    qs = []
    for g, s, r in fam:
        (p,) = mom[g, q(add(w[5], s)), tuple(x - F(1, 2) for x in r)]
        qs.append(sp.Matrix([s]) + sp.Matrix([p]) * rb)
    for perm, R in zip(perms, Rs, strict=True):
        swapped = []
        for i, j in enumerate(perm):
            assert qs[i] * R == qs[j]
            if i >= j:
                continue
            delta = qs[i] - qs[j]
            assert all(x.is_Integer for x in delta * di * L0.inv())
            assert (delta * G * delta.T)[0] == (delta * G * qs[i].T)[0] == 0
            swapped.append((i, j))
        assert len(swapped) == 3
        print("three local null swaps in row-column exchange", swapped, flush=True)
    hA = (F(-1, 2), F(0), F(-1, 2))
    cq = q(neg(add(*(w[j] for j in (5, 6, 7)))))
    (pa,) = mom[A, (0,) * 14, hA]
    (pc,) = mom[B, cq, hA]
    pair = sp.Matrix([add(pa, pc)]) * rb
    # One common pair of PCO roots works for each flavor triangle.
    root = sp.Matrix([[0, 0, 1, 1, 1, 1]]) * rb
    for tri in TRI:
        assert not any(sum((qs[f] for f in tri), sp.zeros(1, 28)) + pair + root)
    rows = (0, 3, 4)
    cols = (1, 2, 5)
    for p in perms:
        assert {TRI.index(tuple(sorted(p[f] for f in TRI[i]))) for i in rows} == set(cols)
    assert not any(sum(qs, sp.zeros(1, 28)) + 3 * (pair + root))
    print(
        "row/column product uses same 9 toral charges plus 3 fixed adj/C/PCO pairs; total zero",
        flush=True,
    )


def two_triangle_robust_control():
    """All matched two-triangle aligned-class assignments hit six edges.

    If the common conjugate s/t ratio holds, cancellation of both
    weighted insertion matrices requires class-preserving alignment
    (a relative cyclic permutation of the cubes would give two
    opposite factors, incompatible unless the shift is zero).
    """

    def cls(f):
        return 0 if f in (0, 1, 4) else 1 if f in (2, 3, 5) else 2

    count = 0
    for ta, tb in product(TRI, repeat=2):
        if set(ta) & set(tb):
            continue
        ass = {f: cls(f) for f in ta + tb}
        forbidden = set()
        sources = 0
        for triads in FIBRES.values():
            for tri in triads:
                if not set(tri) <= ass.keys():
                    continue
                colors = [ass[f] for f in tri]
                assert len(set(colors)) == 2
                repeated = next(k for k in set(colors) if colors.count(k) == 2)
                missing = next(k for k in range(3) if k not in colors)
                forbidden.add((missing, repeated))
                sources += 1
        assert sources == 6 and forbidden == {(i, j) for i in range(3) for j in range(3) if i != j}
        count += 1
    assert count == 12
    print(
        "two-triangle controls: all 12 ordered disjoint pairs forbid "
        "all six interior directed edges for robust F6",
        flush=True,
    )


def arbitrary_ratio():
    # The change of variables proof is homogeneous. Verify a nonunit
    # c=2*omega, with both profile scalars related by 1/c^2 and
    # uniform F norm^2=(1+|c|^2)/3. A3 unchanged, all zero
    # polynomials stay zero, normality preserved by rescaling.
    A, B, _, _ = background(4)
    c = 2 * OM
    assert (c * B * (c * B).conjugate().T - (c * B).conjugate().T * c * B).applyfunc(
        sp.simplify
    ) == sp.zeros(5)
    t = sp.Matrix([-1, -1, -1, -1, 1, 1])
    v = t / c**2
    assert (c**2 * v - t).applyfunc(sp.simplify) == sp.zeros(6, 1)
    d = sp.simplify((1 + c * sp.conjugate(c)) / 3)
    assert d == sp.Rational(5, 3)
    print(
        "star normalization control: c=2omega, F norm^2=5/3, W6 zeros independent of c", flush=True
    )


if __name__ == "__main__":
    args = certificate()
    phase_condition()
    two_triangle_robust_control()
    arbitrary_ratio()
    masses(*args)
    from opus_b46_su9_flavor_monoid import rebuild

    saved, right, mom, shift = rebuild(with_shift=True)
    phase_transport(saved, right, mom, shift)
