"""Check unit instantons using an integer lift of the compensated R charge."""

from itertools import product

import sympy as sp

from strings4d.cubic_mirror import CLASS_REPRESENTATIVES, IDENTITY
from strings4d.e8_alcove import SIMPLE_DOUBLED
from strings4d.heterotic_mirror import _dot
from strings4d.heterotic_mirror_cubic_selection import CubicVertex
from strings4d.heterotic_mirror_hypercharge import MIXED_DFLAT_FRAME
from strings4d.heterotic_mirror_marked_masses import _third_scalar_momentum
from strings4d.heterotic_mirror_mass_blocks import residual_charge, sixth_rotation_weights
from strings4d.heterotic_mirror_rotation_anomaly import (
    _twisted_chiral_weights,
    cocharacter_anomaly_forms,
    parity_rotation_compensation,
    parity_rotation_spin_anomaly_sums,
    rotation_gravitational_charge,
    rotation_instanton_charges,
    rotation_matter_traces,
    rotation_spin_anomaly_sums,
    rotation_squared_gauge_trace,
)
from strings4d.heterotic_mirror_six_a import ABELIAN_GENERATOR
from strings4d.heterotic_mirror_wilson import (
    _wilson_shift,
    projected_wilson_weights,
    wilson_a2_factors,
)


def test_compensated_rotation_has_no_unit_instanton_phase():
    traces = rotation_matter_traces()
    assert not any(trace.gauge_compensation for trace in traces.values())
    charges = rotation_instanton_charges()
    assert charges == {"colour": 360, "left": 360, "right": 288, "spectator": 180, "hidden": 216}
    assert all(charge % 36 == 0 for charge in charges.values())
    assert traces["Y²"].geometric == 11196
    assert traces["YT"].geometric == 0
    assert traces["T²"].geometric == 34992
    assert rotation_gravitational_charge() == 3492


def test_discrete_mixed_index_is_integral_on_all_massless_cocharacters():
    electric, geometric, compensation = cocharacter_anomaly_forms()
    assert electric.shape == (15, 15) and electric.det() == 9
    assert compensation == sp.zeros(15)
    assert all(value % 36 == 0 for value in geometric)
    assert all(value % 72 == 0 for value in geometric.diagonal())


def test_product_rotation_background_anomaly_indices():
    linear, cubic = rotation_spin_anomaly_sums()
    assert (linear, cubic) == (3492, 1452492)
    order = 36
    assert (2 * linear) % order == 0
    assert ((order**2 + 3 * order + 2) * cubic) % (6 * order) == 0
    assert rotation_squared_gauge_trace() == (0,) * 15


def test_rotation_parity_representative_on_all_shifted_e8_modules():
    colour, left, _, spectator = MIXED_DFLAT_FRAME.orient(wilson_a2_factors())
    first_lattice = tuple(2 * x for x in ABELIAN_GENERATOR)
    second_lattice = tuple(
        (a - b - d - 2*e - f - 2*g) // 3
        for a, b, d, e, f, g in zip(*colour, *left, *spectator, strict=True)
    )
    assert second_lattice == (-2, 0, 0, 0, 0, 0, 0, -2)
    for lattice in (first_lattice, second_lattice):
        assert all(_dot(root, lattice) % 2 == 0 for root in SIMPLE_DOUBLED)
    for sector in CLASS_REPRESENTATIVES:
        for insertion, translation in product(sector.centralizer(), range(3)):
            shift = _wilson_shift(sector, translation, bool(sector.exchange or insertion.exchange))
            pairing = _dot(shift.first, first_lattice) + _dot(shift.second, second_lattice)
            assert (pairing + 2 * _third_scalar_momentum(sector)) % 12 == 0


def test_parity_identified_rotation_passes_odd_charge_conditions():
    for weight, _, charge in _twisted_chiral_weights():
        assert (charge - parity_rotation_compensation(weight)) % 6 == 3
    for weight in projected_wilson_weights(IDENTITY, 0):
        assert (-3 - parity_rotation_compensation(weight)) % 6 == 3
    linear, cubic = parity_rotation_spin_anomaly_sums()
    assert (linear, cubic) == (1164, 60084)
    half_order = 6
    assert ((2 * half_order**2 + half_order + 1) * cubic
            - (half_order + 3) * linear) % (48 * half_order) == 0
    assert (half_order * cubic + linear) % (2 * half_order) == 0


def test_hidden_pair_is_massless_and_its_first_pure_degree_is_ten():
    reflection = CLASS_REPRESENTATIVES[6]
    hidden_pair = []
    for phase in range(6):
        for weight, multiplicity in sixth_rotation_weights(reflection, 0, phase).items():
            if weight.hidden in {(1, 0, 0, 0, 0, 0), (0, 0, 0, 0, 0, 1)}:
                vertex = CubicVertex(reflection, 0, weight)
                charge = residual_charge(vertex, phase).rotation
                hidden_pair.extend([(weight.abelian, charge)] * multiplicity)
                assert weight.level == 0 and not any(map(any, weight.visible))
    assert sorted(hidden_pair) == [(-3, 21), (3, 21)]
    assert [pairs for pairs in range(1, 7) if (42 * pairs + 6) % 36 == 0] == [5]
    assert (21 * 12) % 36 == 0  # The discriminant of the product eigenvalues.


def test_hidden_discriminant_is_independent_of_the_trace_coordinate():
    z, trace, u, v = sp.symbols("z trace u v")
    centred = z - trace / 3
    discriminant = sp.discriminant(centred**3 + u * centred + v, z)
    assert discriminant == -4 * u**3 - 27 * v**2
    assert [sp.diff(discriminant, coordinate) for coordinate in (trace, u, v)] == [
        0, -12 * u**2, -54 * v,
    ]
