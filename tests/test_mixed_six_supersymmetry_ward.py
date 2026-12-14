"""Exact Ward matrices for the massless pure-matter dimension test."""

from fractions import Fraction
from itertools import product

import pytest
from sympy import I, Matrix, eye, zeros

from strings4d.mixed_six_modular import H_TWIST


def _wedge_and_contract(n, i):
    """Matrices for eta_i multiplication and its left derivative."""
    bit = 1 << i
    wedge = zeros(1 << n)
    for mask in range(1 << n):
        if not mask & bit:
            wedge[mask | bit, mask] = (-1) ** (mask & (bit - 1)).bit_count()
    return wedge, wedge.T


def _ward_system(lam, tilde, n_susy):
    n = 3 * n_susy
    ops = [_wedge_and_contract(n, i) for i in range(n)]
    blocks = [
        sum((row[i] * ops[3 * a + i][op] for i in range(3)), zeros(1 << n))
        for op, spinors in enumerate((lam, tilde))
        for row in spinors.tolist()
        for a in range(n_susy)
        if any(row)
    ]
    return Matrix.vstack(*blocks)


def _handed_spinors():
    full = Matrix([[1, 0, -1], [0, 1, -1]])
    collinear = Matrix([[1, 1, 1], [0, 0, 0]])
    return full, collinear


@pytest.mark.parametrize("holomorphic", [True, False])
def test_three_hyper_ward_solution_has_no_physical_fermion_parity(holomorphic):
    full, collinear = _handed_spinors()
    lam, tilde = (full, collinear) if holomorphic else (collinear, full)
    assert lam * tilde.T == zeros(2)
    assert lam.rank() + tilde.rank() == 3
    ward = _ward_system(lam, tilde, 2)
    (solution,) = ward.nullspace()
    support = [i.bit_count() for i, c in enumerate(solution) if c]
    assert set(support) == {2 * lam.rank()}
    # A hyper on-shell superfield starts with a fermion on each leg.
    # An even amplitude with three such legs would require odd eta degree.
    odd = [i for i in range(64) if i.bit_count() % 2]
    assert ward[:, odd].rank() == len(odd)


def test_one_supersymmetry_allows_the_pure_matter_yukawa():
    tilde, lam = _handed_spinors()
    ward = _ward_system(lam, tilde, 1)
    (solution,) = ward.nullspace()
    support = [i for i, c in enumerate(solution) if c]
    assert support == [1, 2, 4]
    # The coefficient of eta_i is [jk] in all-outgoing top-fermion conventions.
    cofactor = (tilde[:, 1:3].det(), -tilde[:, (0, 2)].det(), tilde[:, 0:2].det())
    assert tuple(solution[i] for i in support) == cofactor
    assert all(cofactor)


def test_generic_null_pair_spans_a_nondegenerate_four_plane_in_higher_d():
    # Analytically continue the time axis to use the Euclidean complex Gram;
    # neither vector is confined to the first four coordinate axes.
    p = Matrix([1, I, 1, I, 0, 0])
    q = Matrix([0, 0, 1, I, 1, I])
    e = Matrix.hstack(p, q)
    assert e.rank() == 2 and e.T * e == zeros(2)
    seed = eye(6)[:, (0, 4)]
    f = seed * (e.T * seed).inv()
    f -= e * (f.T * f) / 2
    plane = Matrix.hstack(e, f)
    expected = Matrix.vstack(Matrix.hstack(zeros(2), eye(2)), Matrix.hstack(eye(2), zeros(2)))
    assert plane.T * plane == expected
    assert expected.det() == 1


def test_cyclic_right_twist_leaves_one_weyl_supercharge_pair_and_no_twisted_vector():
    twist = H_TWIST[1:]
    signs = [
        r for r in product((-1, 1), repeat=3)
        if sum(a * b for a, b in zip(r, twist, strict=True)) / 2 % 1 == 0
    ]
    assert signs == [(-1, -1, -1), (1, 1, 1)]
    weights = []
    for a in range(1, 6):
        eta = tuple(a * x % 1 for x in twist)
        vacuum = sum(x * (1 - x) for x in eta) / 2
        assert Fraction(1, 2) + vacuum > Fraction(1, 2)  # NS vector is massive
        weights.append(vacuum)
    assert weights == [Fraction(x, 36) for x in (11, 8, 9, 8, 11)]
