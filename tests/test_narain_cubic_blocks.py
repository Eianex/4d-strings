"""Reproduce the geometric rank witnesses and the discrete B-field groups."""

from itertools import combinations, product
from math import exp, fsum, prod, sqrt

import pytest
from mpmath import mp
from sympy import ZZ, Matrix, diag, eye
from sympy.matrices.normalforms import smith_normal_form

ZETA = complex(0.5, sqrt(3) / 2)
TWO_FIXED = (1 + ZETA) / 3
THREE_FIXED = 0.5
HEXAGONAL_CUTOFF = tuple(m + n * ZETA for m, n in product(range(-4, 5), repeat=2))


def _norm_squared(z):
    return z.real**2 + z.imag**2


def _theta_and_derivative(x, y, mixing):
    terms, slopes = [], []
    for u, v in product(HEXAGONAL_CUTOFF, repeat=2):
        p, q = u + x, v + y
        slope = -2 * (p.conjugate() * q).real
        weight = exp(-12 * (_norm_squared(p) + _norm_squared(q)) + mixing * slope)
        terms.append(weight)
        slopes.append(weight * slope)
    return fsum(terms), fsum(slopes)


def test_mixed_metric_opens_fifth_channel_per_center():
    a, b = TWO_FIXED, THREE_FIXED
    rows = ((0, 0), (a, 0), (0, a), (a, a), (a, -a))
    columns = ((0, 0), (b, 0), (0, b), (b, b), (b, ZETA * b))
    entries = [
        [
            (
                _theta_and_derivative(x - u, y - v, 0),
                _theta_and_derivative(x - u, y - v, 0.1)[0],
            )
            for u, v in columns
        ]
        for x, y in rows
    ]

    base = [[entry[0][0] for entry in row] for row in entries]
    slopes = [[entry[0][1] for entry in row] for row in entries]
    mixed = [[entry[1] for entry in row] for row in entries]
    assert base[3] == pytest.approx(base[4], rel=0, abs=1e-14)
    assert [row[3] for row in base] == pytest.approx([row[4] for row in base], rel=0, abs=1e-14)
    with mp.workdps(30):
        assert float(mp.det([row[:4] for row in base[:4]])) == pytest.approx(
            0.0176008546, rel=0, abs=1e-10
        )
        assert float(mp.det(mixed)) == pytest.approx(-0.000116764443, rel=0, abs=1e-12)
    difference = slopes[3][3] - slopes[3][4] - slopes[4][3] + slopes[4][4]
    d = a - b
    moment = sum((p + d) * exp(-12 * _norm_squared(p + d)) for p in HEXAGONAL_CUTOFF)
    assert _norm_squared(moment) > 0.01
    assert difference == pytest.approx(-6 * _norm_squared(moment), rel=0, abs=1e-12)


@pytest.mark.parametrize(
    ("glued", "fixed_components", "expected_torsion"),
    ((False, 16, [2] * 4), (True, 4, [])),
)
def test_integral_gluing_and_flat_b_fields(glued, fixed_components, expected_torsion):
    rotation = Matrix([[0, -1], [1, 1]])
    action = diag(rotation, rotation, -rotation)
    if glued:
        lattice_basis = eye(6)
        lattice_basis[:, 4] = (lattice_basis[:, 0] + lattice_basis[:, 4]) / 2
        lattice_basis[:, 5] = (lattice_basis[:, 1] + lattice_basis[:, 5]) / 2
        action = lattice_basis.inv() * action * lattice_basis
    assert all(value.is_integer for value in action)
    assert (eye(6) - action).det() == 3
    assert (eye(6) - action**2).det() == 27

    fixed_component_smith = smith_normal_form(eye(6) - action**3, domain=ZZ)
    component_invariants = [abs(value) for value in fixed_component_smith.diagonal()]
    assert component_invariants.count(0) == 2
    assert prod(value for value in component_invariants if value) == fixed_components

    pairs = tuple(combinations(range(6), 2))
    exterior_square = Matrix(
        [
            [action[i, k] * action[j, ell] - action[i, ell] * action[j, k] for k, ell in pairs]
            for i, j in pairs
        ]
    )
    coinvariant_smith = smith_normal_form(exterior_square - eye(len(pairs)), domain=ZZ)
    b_invariants = [abs(value) for value in coinvariant_smith.diagonal()]
    assert b_invariants.count(0) == 5
    assert [value for value in b_invariants if value > 1] == expected_torsion


def test_nonzero_mixed_b_holonomies_leave_four_components():
    rotation = Matrix([[0, -1], [1, 1]])
    two_planes = diag(rotation, rotation)
    representatives = [Matrix(bits) for bits in product((0, 1), repeat=4)]
    invariant_nonzero = 0
    for entries in product((0, 1), repeat=8):
        phase = Matrix(4, 2, entries)
        if not any(phase):
            continue
        if any(value % 2 for value in two_planes.T * phase * (-rotation) - phase):
            continue
        invariant_nonzero += 1
        survivors = [u for u in representatives if all(value % 2 == 0 for value in u.T * phase)]
        assert len(survivors) == 4
        assert sum(u == (two_planes * u).applyfunc(lambda value: value % 2) for u in survivors) == 1
    assert invariant_nonzero == 15
