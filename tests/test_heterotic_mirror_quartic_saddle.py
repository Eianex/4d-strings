"""Exact low-action arithmetic and analytic controls for the quartic saddle."""

from itertools import product

import mpmath as mp

from strings4d.heterotic_mirror import _dot
from strings4d.heterotic_mirror_cubic_selection import CubicVertex, marked_yukawa_vertices
from strings4d.heterotic_mirror_hypercharge import mixed_dflat_support
from strings4d.heterotic_mirror_marked_orbits import marked_gauge_momenta
from strings4d.heterotic_mirror_mass_blocks import charged_mass_block
from strings4d.heterotic_mirror_quartic_lifts import _norm
from strings4d.heterotic_mirror_quartic_periods import (
    quartic_classical_term,
    quartic_period_matrices,
)


def test_off_common_small_antiplane_norms_force_positive_minimum_signed_area():
    possibilities = set()
    for a, b, c, d in product(range(-2, 3), repeat=4):
        if (a + b + c + d) % 3 != 2:
            continue
        norm_sum = _norm((a, b)) + _norm((c, d)) + _norm((a + c - d, b + c))
        if norm_sum > 3:
            continue
        # 3u, 3v have the same parities as the scaled symmetric periods,
        # with both symmetric periods also (1,2) modulo three.
        s, t = 1 + 3 * ((a - 1) % 2), 2 + 3 * (b % 2)
        p, q = 1 + 3 * ((c - 1) % 2), 2 + 3 * (d % 2)
        signed_area = 2 * s * q - s * p - t * p - t * q
        possibilities.add((norm_sum, signed_area % 18))

    assert possibilities == {(2, 6)}


def test_period_calibration_and_cubic_modular_coordinate():
    with mp.workdps(55):
        tolerance = mp.mpf("1e-49")
        midpoint = mp.mpf(1) / 2
        omega = mp.expjpi(mp.mpf(2) / 3)
        x_values = (midpoint, mp.mpc("0.32", "0.19"), mp.mpc("0.23", "-0.18"))
        reference = mp.det(quartic_period_matrices(midpoint).antisymmetric) / 2
        for x in x_values:
            periods = quartic_period_matrices(x)
            ratio = periods.symmetric[1, 0] / (omega * periods.symmetric[0, 0])
            tau = 1j * ratio / mp.sqrt(3)
            nome = mp.exp(2j * mp.pi * tau)
            eta_product = mp.fprod((1 - nome**n) / (1 - nome**(3 * n)) for n in range(1, 101))
            assert abs(27 * nome / (27 * nome + eta_product**12) - x) < tolerance
            assert abs(mp.det(periods.antisymmetric) * mp.sqrt(x * (1 - x)) - reference) < tolerance

            left, right = mp.mpc(1, 1), mp.mpc(2, -1)
            term = quartic_classical_term(periods, (left, right), (0, 0), (0, 0))
            normalized = right / omega
            signed = mp.re(mp.conj(left) * normalized)
            excess = abs(ratio * left - normalized)**2 / (2 * mp.re(ratio))
            assert abs(term.symmetric_energy - mp.sqrt(3) * (signed + excess)) < tolerance


def test_cross_ratio_gauge_powers_of_the_commuting_channel():
    primitive = marked_yukawa_vertices()[0]
    same, opposite = charged_mass_block(primitive, 0)
    p1, = (row.vertex for row in same if row.vertex.translation == 1)
    partner, = (row.vertex for row in opposite)
    c2 = CubicVertex(*mixed_dflat_support()[4][:3])
    left, right, moving = (sum(marked_gauge_momenta(v, True), ()) for v in (p1, partner, c2))
    assert (_dot(left, moving), _dot(right, moving)) == (0, -24)
