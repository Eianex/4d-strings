"""Cyclic anchoring of the parity in the sectors that mix the two rotations."""

from fractions import Fraction as Q
from itertools import product

from strings4d.mixed_six_modules import fixed_lattice
from strings4d.mixed_six_rotation import (
    chiral_shifts,
    commuting_lift_phases,
    rotation_candidates,
)
from strings4d.mixed_six_rotation_level import cyclic_geometry, fixed_character
from strings4d.mixed_six_rotation_parity import (
    inverse_eta_at_parity_cusp,
    projected_helicity_counts,
    right_ramond_at_parity_cusp,
    theta_zero_mode_at_parity_cusp,
)
from strings4d.z6ii_chirality import model
from test_mixed_six_rotation import CERTIFICATES


def test_cyclic_parity_trace_is_real_and_opposite_for_the_two_helicities():
    m = model(1728)
    g, gram = m.action_in_basis(), m.gram
    fixed = fixed_lattice(g)
    shifts = chiral_shifts(m)
    tested = 0
    right = {sgn: right_ramond_at_parity_cusp(sgn) for sgn in (1, -1)}
    frame = {1: 3, 2: -4, 3: 1, 6: 4}
    lp, ln2, ex = inverse_eta_at_parity_cusp(frame)
    assert (lp, ln2, ex) == (Q(3, 4), 243, Q(1, 12))
    for t in rotation_candidates(m, CERTIFICATES):
        lifts = [
            commuting_lift_phases(gram, g, t, h)
            for h in shifts.values()
            if all(q.is_integer for q in (h * t - h) * gram * fixed.T)
        ]
        for power, b in product((1, 5), (1, 2)):
            c = g**power * t**b
            assert c**3 == g**3 and c**4 == g ** (power * 4 % 6) * t**b
            n, basis, dual, counts, _ = cyclic_geometry(gram, g, t, power, b)
            assert n == 6 and counts == (0, 10, 8) and basis.rows == 4
            assert dual.det() == Q(1, 324)
            # Counts are real multiplicities, so the two primitive pair
            # counts are 5 and 4; the 22 left bosons give signed frame above.
            assert g.rows == 28
            for pg, pt in lifts:
                h = fixed_character(basis, g, t, power, b, pg, pt)
                assert not any(h)
                gp, gn2, hist = theta_zero_mode_at_parity_cusp(dual.inv(), h)
                assert (gp, gn2, hist) == (0, Q(1, 81), (16, 96, 48, 96))
                for pol, (_, rp, rn2) in right[1 if power == 1 else -1].items():
                    assert gn2 * ln2 * rn2 == 9
                    assert (lp + gp - rp) % 1 == (
                        Q(1, 2) if pol == (1 if power == 1 else -1) else 0
                    )
                tested += 1
    assert tested == 32


def test_parity_resolves_the_direction_of_the_helicity_imbalance():
    assert projected_helicity_counts(True, 1) == ((5, 4),) * 3
    assert projected_helicity_counts(True, -1) == ((4, 5),) * 3
    assert projected_helicity_counts(False, 1) == ((3, 0), (6, 6), (6, 6))
    assert projected_helicity_counts(False, -1) == ((0, 3), (6, 6), (6, 6))
