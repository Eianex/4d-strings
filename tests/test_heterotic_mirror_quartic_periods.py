"""Periods, kinetic energies and the first projected commuting quartic maps."""

from itertools import product

import mpmath as mp
import sympy as sp

from strings4d.cubic_mirror import CLASS_REPRESENTATIVES, IDENTITY
from strings4d.heterotic_mirror_cubic_selection import CubicVertex, marked_yukawa_vertices
from strings4d.heterotic_mirror_hypercharge import mixed_dflat_support
from strings4d.heterotic_mirror_marked_orbits import _marked_phase, marked_fixed_orbits
from strings4d.heterotic_mirror_mass_blocks import charged_mass_block
from strings4d.heterotic_mirror_quartic_lifts import midpoint_lifts
from strings4d.heterotic_mirror_quartic_periods import (
    quartic_classical_term,
    quartic_period_matrices,
)

_P1 = ((2, 1), (2, 1), (0, 0))
_PARTNER = ((0, 0), (0, 0), (0, 0))


def _most_economical_lifts(c2_third, a1_third):
    c2 = ((1, 2), (1, 2), c2_third)
    a1 = ((2, 1), (0, 0), a1_third)
    lifts = tuple(midpoint_lifts((_P1, c2, _PARTNER, a1), 72))
    minimum = min(lift.energy for lift in lifts)
    return tuple(lift for lift in lifts if lift.energy == minimum)


def test_real_segment_matrix_matches_direct_quadrature():
    with mp.workdps(55):
        x = mp.mpf(2) / 5
        periods = quartic_period_matrices(x)

        def direct(moment):
            def integrand(u):
                # This substitution regularizes the singularities at both ends.
                left, right = u**6, (1 - u)**6
                denominator = left + right
                z = x * left / denominator
                separation = x * right / denominator
                jacobian = 6 * x * u**5 * (1 - u)**5 / denominator**2
                return z ** (moment - mp.mpf(5) / 6) * (1 - z) ** (-mp.mpf(5) / 6) * (
                    separation ** (-mp.mpf(2) / 3)
                ) * jacobian

            return mp.quad(integrand, [0, mp.mpf(1) / 2, 1])

        for moment in (0, 1):
            assert abs(periods.antisymmetric[0, moment] - 1j * direct(moment)) < mp.mpf("1e-49")
        determinant = mp.det(periods.antisymmetric) / (1j * mp.expjpi(-mp.mpf(5) / 6))
        assert abs(mp.im(determinant)) < mp.mpf("1e-49")
        assert mp.re(determinant) > 0


def test_leading_lifts_and_wilson_character_at_the_midpoint():
    primitive = marked_yukawa_vertices()[0]
    same, opposite = charged_mass_block(primitive, 0)
    p1, = (row.vertex for row in same if row.vertex.translation == 1)
    partner, = (row.vertex for row in opposite)
    a1, c2 = (CubicVertex(*mixed_dflat_support()[i][:3]) for i in (0, 4))
    central = CLASS_REPRESENTATIVES[1]
    assert [_marked_phase(v, central, 0, v.spatial.exchange) for v in (p1, c2, partner, a1)] == [
        4, 4, 0, 0,
    ]
    assert [_marked_phase(v, IDENTITY, 1, v.spatial.exchange) for v in (p1, c2, partner, a1)] == [
        4, 2, 0, 0,
    ]
    assert all(_marked_phase(v, CLASS_REPRESENTATIVES[6], 0, v.spatial.exchange) == 0
               for v in (p1, c2, partner, a1))

    centres = ((p1, _P1), (partner, _PARTNER), (c2, ((1, 2), (1, 2), (0, 0))),
               (a1, ((2, 1), (0, 0), (0, 0))))
    for vertex, centre in centres:
        site = tuple(sp.Rational(q, 3) for plane in centre for q in plane)
        orbits = marked_fixed_orbits(vertex, vertex.spatial.exchange)
        assert any(site in orbit.sites for orbit in orbits)

    first = _most_economical_lifts((0, 0), (0, 0))
    assert len(first) == 3 and {lift.energy for lift in first} == {36}
    assert {lift.wilson_turn for lift in first} == {0, 1, 2}
    with mp.workdps(45):
        periods = quartic_period_matrices(mp.mpf(1) / 2)
        omega = mp.expjpi(mp.mpf(2) / 3)
        weights = []
        for lift in first:
            term = quartic_classical_term(periods, *lift.complex_displacements())
            assert mp.almosteq(term.symmetric_energy, mp.sqrt(3) / 6)
            assert mp.almosteq(term.antisymmetric_energy, mp.sqrt(3) / 6)
            assert term.third_energy == 0
            weights.append(omega**(-lift.wilson_turn) * term.oscillator_weight)
        scale = -periods.symmetric[0, 0] * abs(periods.antisymmetric[0, 0])**2
        expected = (omega - 1) / (2 * mp.sqrt(2) * scale)
        assert abs(sum(weights) - expected) < mp.mpf("1e-40")


def test_midpoint_shells_for_origin_and_even_pair_flavours():
    for c2_third, a1_third in product(((0, 0), (1, 2), (2, 1)), repeat=2):
        first = _most_economical_lifts(c2_third, a1_third)
        excited = sum(point != (0, 0) for point in (c2_third, a1_third))
        assert {lift.energy for lift in first} == {(36, 72, 54)[excited]}
        assert len(first) == (3, 27, 9)[excited]
