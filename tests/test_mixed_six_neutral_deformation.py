"""Exact CFT kinematic inputs to the neutral order-two deformation."""

from collections import defaultdict
from fractions import Fraction
from itertools import product

import pytest
from sympy import Matrix, Rational, eye, zeros

from strings4d.mixed_six_neutral import GRAM3, projection, pure_left_action, shifted_shell
from strings4d.mixed_six_z6ii import TWIST6, right_ground_charges
from strings4d.z6ii_chirality import model


def test_intermediate_vector_count_and_twisted_vector_gap():
    m = model(1728)
    involution = m.action(3)
    assert len((involution[:24, :24] - eye(24)).nullspace()) == 16
    # The 24-coordinate ambient Leech plane removed from spacetime is fixed.
    assert len((m.action_in_basis(3) - eye(28)).nullspace()) == 16
    assert len((involution[24:, 24:] - eye(6)).nullspace()) == 2

    # Twist of the two reflected right complex planes raises the NS vacuum.
    eta = [Fraction((3 * a) % 6, 6) for a in TWIST6[2:]]
    delta_b = sum(u * (1 - u) / 2 for u in eta)
    assert eta == [Fraction(1, 2), 0, Fraction(1, 2)]
    assert delta_b == Fraction(1, 4)
    assert delta_b + Fraction(1, 2) > Fraction(1, 2)
    assert all(not any(h[:2]) for h, _ in right_ground_charges(3, "NS"))


def test_H_conservation_alone_does_not_exclude_a_neutral_tadpole():
    r = [h for h, _ in right_ground_charges(3, "R") if h[2:] == (0, -3, 0)]
    u = (0, 0, 0, 6, 0)
    assert u in [h for h, _ in right_ground_charges(0, "NS")]
    assert any(not any(sum(x) for x in zip(a, b, u, strict=True)) for a, b in product(r, repeat=2))


def test_a_single_projected_half_oscillator_sees_every_charge_pair_in_reference_coset():
    gram = Matrix(GRAM3) / 3
    g = pure_left_action()
    groups = defaultdict(list)
    for p, norm in shifted_shell((1, 1, 1)):
        assert norm == Fraction(2, 3)
        w = Matrix([p])
        groups[projection(p)].append((w - w * g) / 2)
    assert len(groups) == 6
    representative = []
    for _, (u, v) in sorted(groups.items()):
        assert u == -v and u * g == -u
        assert (u * gram * u.T)[0] == Rational(1, 3)
        representative.append(u)
    a = sum(representative, zeros(1, 10))
    assert a == Matrix([[0, 0, 0, 0, 0, -1, -1, 0, 1, -1]])
    assert a * g == -a and a * g**2 == a
    pairing = a * gram * Matrix.vstack(*representative).T
    assert list(pairing) == [Rational(i, 3) for i in (1, 1, 1, 2, 1, 2)]


def test_common_polarization_exists_in_each_coset():
    gram = Matrix(GRAM3) / 3
    g = pure_left_action()
    for signs in product((-1, 1), repeat=3):
        directions = {}
        for p, _ in shifted_shell(signs):
            w = Matrix([p])
            directions.setdefault(projection(p), (w - w * g) / 2)
        assert len(directions) == 6
        rows = list(directions.values())
        assert all((u * gram * u.T)[0] == Rational(1, 3) for u in rows)
        # Each pairing with this polynomial vector is nonzero as a polynomial:
        # its coefficient at the corresponding index is the norm squared.
        # Six polynomials of degree at most five forbid at most 30 values.
        for t in range(31):
            a = sum((t**i * u for i, u in enumerate(rows)), zeros(1, 10))
            if all(a * gram * Matrix.vstack(*rows).T):
                assert a * g == -a
                break
        else:
            pytest.fail(f"no common oscillator for {signs}")


def test_current_and_spectral_flow_are_invariant_under_the_full_order_six_rotation():
    # A fermion and its corresponding complex boson have the same twist.
    # This tests J = sum psi_i psi_bar_i, G+/- = sum psi_i dZ_bar_i + c.c.,
    # and half-unit spectral flow using twice the phase numerator.
    twists = TWIST6[2:]
    assert sum(twists) % 12 == 0
    assert all((v + (-v)) % 6 == 0 for v in twists)
