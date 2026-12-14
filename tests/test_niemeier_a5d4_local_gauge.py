"""Local E8 lifts and the zero-winding gauge momentum obstruction."""

from collections import Counter
from itertools import product
from math import gcd

import sympy as sp
from sympy.matrices.normalforms import smith_normal_form

from strings4d.e8_alcove import alcove_minimum, doubled_shift
from strings4d.e8_lattice import shifted_e8_momenta
from strings4d.heterotic_mirror import _dot, bosonic_twist_weight, ramond_ground_spins
from strings4d.mixed_six_cusp_glue import restriction
from strings4d.mixed_six_modules import fixed_lattice, kernel_rows
from strings4d.niemeier_a5d4 import LEFT_FORM
from strings4d.niemeier_a5d4_cusp import (
    diagonal_right_embedding,
    gauge_root_systems,
    isotropic_cusp,
)
from strings4d.niemeier_a5d4_cusp_wilson import winding_components
from strings4d.niemeier_a5d4_elliptic_cover import primitive_slope_lattice, winding_action
from strings4d.niemeier_a5d4_local_gauge import diagonal_local_gauge_shifts
from strings4d.niemeier_a5d4_shifts import diagonal_rotation


def test_the_twelve_local_gauge_lifts_and_the_only_primitive_ascent_centres():
    model = diagonal_rotation()
    cusp = isotropic_cusp(model, diagonal_right_embedding())
    classes = diagonal_local_gauge_shifts(model, cusp)
    minima: Counter = Counter()
    for (first, second), n in classes.items():
        shells = tuple((alcove_minimum(first, k), alcove_minimum(second, k)) for k in (1, 2, 3))
        minima[shells] += n
        for k, powers in enumerate(shells, 1):
            order = 6 // gcd(6, k)
            assert order * (sum(powers) - 14 * k**2) % 72 == 0
    assert minima == {
        ((24, 14), (24, 8), (0, 18)): 2,
        ((26, 24), (32, 24), (18, 36)): 4,
        ((32, 18), (32, 24), (0, 18)): 4,
        ((30, 32), (24, 8), (18, 36)): 2,
    }
    compact_weights = tuple(bosonic_twist_weight(tuple(k * v for v in (1, 2, -3)))
                            for k in (1, 2, 3))
    assert compact_weights == (22, 16, 18)
    eligible, = (shells for shells in minima if sum(shells[0]) + compact_weights[0] + 12 == 72)
    assert minima[eligible] == 2
    labels = ((0, 0, 0, 0, 0, 0, 2, 0), (0, 0, 0, 0, 0, 0, 1, 1))
    assert classes[labels] == 2
    assert eligible == tuple(tuple(alcove_minimum(lab, k) for lab in labels) for k in (1, 2, 3))

    # V3 of the first factor is a lattice vector, so it only contributes
    # the zero momentum at a total gauge allotment of 54 < 72.
    p, q, u = eligible
    assert u[0] == 0
    assert 72 - compact_weights[2] == 54

    # The primitive oscillator of g is in E8 number two. The marked
    # order-three oscillator of g² is in E8 number one and adds 24/72.
    assert p[0] == 24
    assert q[0] + 24 == 48

    lift_indices = []
    for k in (1, 2, 3):
        gauge_fixed = fixed_lattice(cusp.gauge_action**k)
        narain_fixed = fixed_lattice(cusp.perpendicular_action**k)[:, cusp.momentum.rows:]
        coordinates = gauge_fixed.T.gauss_jordan_solve(narain_fixed.T)[0].T
        diagonal = smith_normal_form(coordinates, domain=sp.ZZ).diagonal()
        lift_indices.append(abs(sp.prod(diagonal)))
    assert lift_indices == [6, 3, 8]


def test_no_middle_geometric_vacuum_can_pair_the_primitive_first_e8_weight():
    labels = ((0, 0, 0, 0, 0, 0, 2, 0), (0, 0, 0, 0, 0, 0, 1, 1))
    first, second = (tuple(x // 2 for x in doubled_shift(lab)) for lab in labels)
    twist = (1, 2, -3)
    [spin] = ramond_ground_spins(tuple(2 * v for v in twist))
    primitive_first = [p for p, norm in shifted_e8_momenta(first, 24) if norm == 24]
    middle_second = [q for q, norm in shifted_e8_momenta(tuple(2 * v for v in second), 32)
                     if norm == 32]
    assert len(primitive_first) == 3
    assert len(middle_second) == 1
    level_form = _dot(first, first) + _dot(second, second) - _dot(twist, twist)
    phases = {(2 * (-_dot(p, first) + _dot(q, second) - _dot(spin, twist)) - 2 * level_form) % 72
              for p, q in product(primitive_first, middle_second)}
    assert phases == {36}


def test_marked_oscillators_and_odd_wilson_periods_in_both_gauge_factors():
    model = diagonal_rotation()
    embedding = diagonal_right_embedding()
    cusp = isotropic_cusp(model, embedding)
    gauge = cusp.perpendicular[cusp.momentum.rows:, :] * model.coords
    gauge_left = gauge[:, :24] - gauge[:, 24:] * embedding

    action = model.element
    primitive = kernel_rows(action**2 - action + sp.eye(24))
    gauge_primitive = kernel_rows(primitive * LEFT_FORM * embedding.T) * primitive
    two_cycles = sp.eye(24)[:10, :]
    cycle_action = restriction(two_cycles, action)
    middle = kernel_rows(cycle_action**2 + cycle_action + sp.eye(10)) * two_cycles

    periods = primitive_slope_lattice(winding_action(cusp))
    wilson = periods * winding_components(model, cusp, embedding).gauge
    parity = sp.Matrix([[1, 0], [0, 1], [1, 1]])
    by_primitive_rank = {}
    for roots in gauge_root_systems(cusp):
        factor = roots[roots.T.rref()[1], :]
        block = factor * gauge_left
        first_rank = (gauge_primitive * LEFT_FORM * block.T).rank()
        middle_rank = (middle * LEFT_FORM * block.T).rank()

        gram = cusp.gauge_gram
        dual = gram * factor.T * (factor * gram * factor.T).inv()
        doubled_residues = 2 * parity * wilson * dual * factor
        assert all(x.is_integer for x in doubled_residues)
        assert all(any(x % 2 for x in row) for row in doubled_residues.tolist())
        quadratic = doubled_residues * gram * doubled_residues.T
        by_primitive_rank[first_rank] = middle_rank, tuple(x / 2 % 2 for x in quadratic.diagonal())
    assert by_primitive_rank == {0: (4, (0, 0, 0)), 2: (0, (1, 1, 1))}
