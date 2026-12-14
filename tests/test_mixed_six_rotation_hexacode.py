"""Exact residual hexacode, the scaled (2,2) core, and twist fixed lattices."""

from collections import Counter
from fractions import Fraction

from sympy import Matrix, Rational, diag, eye, zeros

from strings4d.mixed_six_cusp import root_rows
from strings4d.mixed_six_cusp_glue import restriction
from strings4d.mixed_six_modular import discriminant_factors
from strings4d.mixed_six_modules import fixed_lattice, kernel_rows
from strings4d.mixed_six_rotation import chiral_shifts, commuting_lift_phases, rotation_candidates
from strings4d.mixed_six_rotation_aux_e8 import shortened_chiral_stabilizers
from strings4d.mixed_six_rotation_compact import compact_cusp_split
from strings4d.mixed_six_rotation_cusp import joint_rank_four_cusp, reduced_cusp_frame
from strings4d.mixed_six_rotation_hexacode import (
    action_in_block_coordinates,
    binary_words,
    commuting_triality_lift,
    half_turn_lattices,
    hexacode_systematic_certificate,
    local_period_lattice,
    local_period_preimages,
    mixed_triality_diagonal,
    moved_ground_discriminant,
    residual_primary_glue,
    residual_root_blocks,
    scalar_triality,
    spectator_permutation,
    ternary_torus,
)
from strings4d.mixed_six_rotation_level import cyclic_level_residue, fixed_character, product_phase
from strings4d.mixed_six_rotation_sewing import diagonal_charge_graph
from strings4d.mixed_six_rotation_tau_trace import (
    crossed_momentum_phases,
    quadratic_histogram_mod_three,
)
from strings4d.z6ii_chirality import model
from test_mixed_six_rotation import CERTIFICATES


def test_residual_hexacode_and_ternary_torus_in_all_cusps():
    m = model(1728)
    g, gram = m.action_in_basis(), m.gram
    positive = m.coords * diag(m.form[:24, :24], -m.form[24:, 24:]) * m.coords.T
    fixed_g = fixed_lattice(g)
    for t in rotation_candidates(m, CERTIFICATES):
        lifts = [
            commuting_lift_phases(gram, g, t, h)
            for h in chiral_shifts(m).values()
            if all(x.is_integer for x in (h * t - h) * gram * fixed_g.T)
        ]
        assert len(lifts) == 2
        mom, _ = joint_rank_four_cusp(gram, positive, g, t)
        mom, q, _ = reduced_cusp_frame(gram, positive, mom)
        for b in (1, 2):
            c = g * t**b
            compact, q0 = compact_cusp_split(gram, positive, mom, q, c)
            h, r = q0 * gram * q0.T, restriction(q0, c)
            blocks = residual_root_blocks(h, r)
            cover = Matrix.vstack(*blocks)
            grams = [k * h * k.T for k in blocks]
            assert cover * h * cover.T == diag(*grams)
            assert abs(cover.det()) == 192
            assert [v.det() for v in grams] == [4] * 4 + [12, 12]
            assert all(len(root_rows(v)) == 24 for v in grams[:4])
            assert all(v[0, 0] == v[1, 1] == 4 and abs(v[0, 1]) == 2 for v in (grams[4], -grams[5]))
            blockaction = action_in_block_coordinates(blocks, r)
            assert all(x.is_integer for x in blockaction)
            assert spectator_permutation(blocks, r) in ((1, 2, 0), (2, 0, 1))
            assert blockaction**3 == diag(-eye(4), eye(12), -eye(4))

            two, three = residual_primary_glue(h, blocks)
            lhs, short, stabilizers = shortened_chiral_stabilizers(h, r, blocks, two)
            left_gram = lhs * h * lhs.T
            assert len(short) == 16 and tuple(map(len, stabilizers)) == (16, 16, 1)
            assert left_gram.det() == 12 and discriminant_factors(left_gram) == (2, 6)
            rl = restriction(lhs, r)
            assert all(x.is_integer for x in left_gram.inv() * (rl + eye(18)))
            right = blocks[-1]
            right_gram = right * h * right.T
            assert lhs * h * right.T == zeros(18, 2)
            assert h.det() == 1 and abs(Matrix.vstack(lhs, right).det()) == 12
            assert restriction(right, r) == -eye(2)
            graph, (dl, dr), gates = diagonal_charge_graph(h, r, lhs, right)
            assert len(graph) == len(dl) == len(dr) == 12
            assert {v[:18] for v in graph} == dl and {v[18:] for v in graph} == dr
            assert all(
                (Matrix([v]) * diag(left_gram, right_gram) * Matrix(v))[0] % 2 == 0
                for v in graph
            )
            assert tuple(map(len, gates)) == (3, 1, 3)
            assert tuple(map(len, ({v[18:] for v in gate} for gate in gates))) == (3, 1, 3)
            words = binary_words(two)
            assert Counter(sum(bool(x) for x in w) for w in words) == {0: 1, 4: 45, 6: 18}
            _, parity = hexacode_systematic_certificate(words)
            assert parity == ((1, 1, 1), (1, 2, 3), (1, 3, 2))
            tau, tau_blocks = scalar_triality(h, r, blocks, two)
            assert tau**3 == eye(20) and tau * h * tau.T == h and tau * r == r * tau
            assert [v.trace() for v in tau_blocks] == [-2, 1, 1, 1, -1, -1]
            assert tau != r**2 and tau != r**4
            j, mixed, mf, ff = mixed_triality_diagonal(h, r, tau, blocks)
            assert j in (1, 2) and mixed**3 == eye(20)
            assert blocks[0] * tau == blocks[0] * r ** (-2 * j)
            assert blocks[4] * tau == blocks[4] * r ** (2 * j)
            common_fixed = kernel_rows(Matrix.hstack(r - eye(20), tau - eye(20)))
            assert common_fixed.rows == 2 and (common_fixed * h * common_fixed.T).det() == 27
            assert (mf * h * mf.T).det() == 324
            assert len(root_rows(mf * h * mf.T / 3)) == 24
            fixed_gram = ff * h * ff.T
            assert fixed_gram.det() == 81 and (4 * 324) // fixed_gram.det() == 16
            assert (3 * fixed_gram.inv()).applyfunc(int) == 3 * fixed_gram.inv()
            assert all(x % 2 == 0 for x in (3 * fixed_gram.inv()).diagonal())
            assert restriction(blocks[-1], mixed).charpoly().all_coeffs() == [1, 1, 1]
            basis = Matrix.vstack(compact, q0)
            full_tau = basis.inv() * diag(eye(8), tau) * basis
            khalf = kernel_rows(restriction(compact, c) ** 3 - eye(8)) * compact
            lefts = tuple(kernel_rows(tau_blocks[i] - eye(4)) * blocks[i] * q0 for i in (1, 2, 3))
            joint_fixed = Matrix.vstack(khalf, *lefts)
            assert ((joint_fixed * gram * joint_fixed.T).det()) == 432
            actual = fixed_lattice(c**3 * full_tau)
            assert actual.rows == 10 and (actual * gram * actual.T).det() == 432
            assert quadratic_histogram_mod_three(khalf * gram * khalf.T) == {0: 33, 1: 24, 2: 24}
            assert all(quadratic_histogram_mod_three(v * gram * v.T) == {0: 3, 1: 6} for v in lefts)
            pure_tau_fixed = fixed_lattice(full_tau)
            pure_tau_gram = pure_tau_fixed * gram * pure_tau_fixed.T
            assert pure_tau_gram.rows == 14 and abs(pure_tau_gram.det()) == 27

            for pg, pt in lifts:

                def phase_r(y, pg=pg, pt=pt, t=t, b=b):
                    return product_phase(y, g, t, 1, b, pg, pt)

                phase_tau = commuting_triality_lift(gram, c, full_tau, phase_r)
                assert all(
                    (product_phase(v, g, t, 3, 0, pg, pt) + phase_tau(v)) % 1 == 0
                    for v in (joint_fixed.row(i) for i in range(joint_fixed.rows))
                )
                assert cyclic_level_residue(
                    3, pure_tau_gram.inv(), Rational(2, 3), zeros(1, 14)
                ) == (0, (0,) * 14, (0,) * 196)
                for exponent in (1, 2):

                    def phase_power(y, e=exponent, phase=phase_r, c=c):
                        return sum(phase(y * c**j) for j in range(e)) % 1

                    pp, phases = crossed_momentum_phases(
                        gram, c**exponent, q0, full_tau, phase_power, phase_tau, 6 // exponent
                    )
                    assert pp.rows == 2 and phases == (0,) * 9
                    pp_gram = 3 * pp * h * pp.T
                    assert pp_gram.det() == 3 and len(root_rows(pp_gram)) == 6
                    assert all(x.is_integer for x in 3 * pp)
                exponents = []
                for i in range(ff.rows):
                    y = ff.row(i) * q0
                    eta = phase_r(y) + phase_r(y * c)
                    z = y * c**2
                    for _ in range(j):
                        eta += phase_tau(z)
                        z *= full_tau
                    assert z == y
                    exponents.append(eta % 1)
                a0, a1, a2 = cyclic_level_residue(
                    3, fixed_gram.inv(), Rational(14, 18), Matrix([exponents])
                )
                assert a0 == Rational(1, 3) and not any(a1) and not any(a2)

            assert len(three) == 3 and all(not any(row[:16]) for row in three)
            assert sum(bool(row[16:18].count(0) == 2) for row in three) == 1
            assert sum(bool(row[18:].count(0) == 2) for row in three) == 1

            torus, ht = ternary_torus(h, blocks)
            assert abs(ht.det()) == 16 and (ht / 2).det() == 1
            assert all(x % 2 == 0 for x in ht) and all(x % 4 == 0 for x in ht.diagonal())
            assert restriction(torus, r) ** 3 == -eye(4)
            assert restriction(blocks[-2], r).charpoly().all_coeffs() == [1, -1, 1]
            assert restriction(blocks[-1], r) == -eye(2)

            f, v = half_turn_lattices(r)
            mid = Matrix.vstack(*blocks[1:4])
            mv = Matrix.vstack(blocks[0], torus)
            assert f.rows == mid.rows == 12 and v.rows == mv.rows == 8
            assert f * h * v.T == zeros(12, 8)
            assert (f * h * f.T).det() == (mid * h * mid.T).det() == 64
            assert (v * h * v.T).det() == (mv * h * mv.T).det() == 64
            assert discriminant_factors(2 * (v * h * v.T).inv()) == (2, 2)
            fixedgrams = moved_ground_discriminant(h, r)
            assert [(j.rows, abs(j.det())) for j in fixedgrams] == [(4, 324), (6, 243), (12, 64)]

            periods = Matrix.vstack(blocks[0], blocks[4])
            assert restriction(periods, r) ** 2 - restriction(periods, r) + eye(6) == zeros(6)
            for n, index in ((1, 1), (2, 9), (3, 4), (4, 9), (5, 1)):
                kernel = local_period_lattice(periods, r**n)
                assert abs(kernel.det()) == index
                assert all(x.is_integer for x in (eye(6)[4:, :] * kernel.inv()))

            for n in (1, 2, 3):
                # r is the inverse of the physical generator C, hence these
                # spatial powers are C^(-1), C^4, C^3.
                p = local_period_preimages(blocks[4], r**n)
                assert p * (eye(20) - r**n) == blocks[4]
                fixed = fixed_lattice(c**n)
                for pg, pt in lifts:
                    assert fixed_character(fixed, g, t, n, b * n % 3, pg, pt) == zeros(
                        1, fixed.rows
                    )
                    for j in range(p.rows):
                        y = p.row(j) * q0
                        eta = product_phase(y, g, t, n, b * n % 3, pg, pt)
                        neg_eta = product_phase(-y, g, t, n, b * n % 3, pg, pt)
                        assert eta == neg_eta and eta in (0, Fraction(1, 2))
