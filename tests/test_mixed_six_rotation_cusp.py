"""Exact null cusp, integral extension, and the lift's fractional translation."""

from fractions import Fraction as Q

from sympy import diag, eye, zeros

from strings4d.mixed_six_cusp_glue import restriction
from strings4d.mixed_six_modular import discriminant_factors
from strings4d.mixed_six_modules import fixed_lattice, kernel_rows
from strings4d.mixed_six_rotation import (
    chiral_shifts,
    commuting_lift_phases,
    rotation_candidates,
)
from strings4d.mixed_six_rotation_cross import order_three_cross_character
from strings4d.mixed_six_rotation_cusp import (
    cusp_quotient_action,
    joint_rank_four_cusp,
    momentum_character,
    reduced_cusp_frame,
)
from strings4d.mixed_six_rotation_level import product_phase
from strings4d.z6ii_chirality import model
from test_mixed_six_rotation import CERTIFICATES


def test_rank_four_joint_cusp_keeps_a_residual_two_right_directions():
    m = model(1728)
    g, gram = m.action_in_basis(), m.gram
    positive = m.coords * diag(m.form[:24, :24], -m.form[24:, 24:]) * m.coords.T
    unit = eye(g.rows)
    for t in rotation_candidates(m, CERTIFICATES):
        mom, norms = joint_rank_four_cusp(gram, positive, g, t)
        assert norms == (Q(16, 3), 16)
        mom, q, w = reduced_cusp_frame(gram, positive, mom)
        assert mom * g == restriction(mom, g) * mom and mom * t == mom
        assert w * g == restriction(w, g) * w and w * t == w
        assert w * positive * mom.T == zeros(4)
        e = q * gram * q.T
        assert q.rows == 20 and e.det() == 1 and all(v % 2 == 0 for v in e.diagonal())
        for b in (1, 2):
            c = g * t**b
            minus = kernel_rows(c + unit)
            assert minus.rows == 2 and (minus * gram * minus.T).is_negative_definite
        for action, rank, disc, order in (
            (g, 6, (2, 2, 2, 6, 6, 6), 3),
            (t, 8, (3,) * 6, 1),
            (g * t, 4, (3, 3, 6, 6), 1),
            (g * t**2, 4, (3, 3, 6, 6), 1),
        ):
            induced, k = cusp_quotient_action(mom, q, action)
            fixed = fixed_lattice(induced)
            assert fixed.rows == rank and discriminant_factors(fixed * e * fixed.T) == disc
            assert k == order


def test_t_momentum_character_matches_crossed_phase_on_the_cusp():
    m = model(1728)
    g, gram = m.action_in_basis(), m.gram
    positive = m.coords * diag(m.form[:24, :24], -m.form[24:, 24:]) * m.coords.T
    fixed = fixed_lattice(g)
    shifts = chiral_shifts(m)
    trivial, shifted = set(), set()
    for t in rotation_candidates(m, CERTIFICATES):
        mom, _ = joint_rank_four_cusp(gram, positive, g, t)
        for s, h in shifts.items():
            if any(not q.is_integer for q in (h * t - h) * gram * fixed.T):
                continue
            pg, pt = commuting_lift_phases(gram, g, t, h)
            eta = momentum_character(mom, pt)
            assert all((3 * p).is_integer for p in eta)
            (shifted if any(eta) else trivial).add(s)

            def insertion(x, pg=pg):
                return (pg(x) + pg(x * g)) % 1

            for b in (1, 2):
                a = g**2 * t**b
                crossed = order_three_cross_character(
                    gram,
                    a,
                    g**2,
                    lambda y, t=t, b=b, pg=pg, pt=pt: product_phase(y, g, t, 2, b, pg, pt),
                    insertion,
                    mom,
                )
                assert crossed == tuple(-b * x % 1 for x in eta)
    assert trivial == {(0, 1, 1, 0, 0, 2), (0, 2, 2, 0, 0, 1)}
    assert shifted == set(shifts) - trivial
