"""Exact lattice data and flavored traces for the asymmetric A2 cubed model."""

from functools import cache
from itertools import product
from math import gcd

import pytest
from mpmath import mp
from sympy import Matrix, eye, symbols, zeros

from strings4d.mixed_six_translations import (
    moved_quotient,
    rank_mod_three,
    translation_commutator,
)

LEFT = (0, 1, 1, -2)
RIGHT = (0, 1, -3, 2)


def _phase(x):
    return mp.exp(2j * mp.pi * x)


@cache
def _eta(tau):
    nome = _phase(tau)
    return _phase(tau / 24) * mp.fprod(1 - nome**n for n in range(1, 111))


@cache
def _oscillator(tau, x, y):
    """Normalized complex boson determinant for a nontrivial holonomy."""
    characteristic = mp.mpf("0.5")
    alpha = characteristic + x
    beta = characteristic + y
    theta = mp.fsum(_phase(tau * (n + alpha) ** 2 / 2 + (n + alpha) * beta) for n in range(-14, 15))
    return _phase((x * y + x) / 2) * _eta(tau) / theta


@cache
def _a2_characters(tau):
    def character(j):
        weight_a, weight_b = mp.mpf(2 * j) / 3, mp.mpf(j) / 3
        return (
            mp.fsum(
                _phase(
                    tau
                    * ((m + weight_a) ** 2 - (m + weight_a) * (n + weight_b) + (n + weight_b) ** 2)
                )
                for m, n in product(range(-10, 11), repeat=2)
            )
            / _eta(tau) ** 2
        )

    return (character(0), character(1), character(2))


@cache
def _a2_torus(tau):
    return mp.fsum(abs(chi) ** 2 for chi in _a2_characters(tau))


def _geometric_plane(tau, order, a, b):
    a, b = a % order, b % order
    if a == b == 0:
        return _a2_torus(tau)
    x, y = mp.mpf(a) / order, mp.mpf(b) / order
    d = gcd(order, a, b)
    fixed = {2: 4, 3: 3, 6: 1}[order // d]
    return fixed * abs(_oscillator(tau, x, y)) ** 2


def _asymmetric_plane(tau, a, b):
    if a == b == 0:
        return _a2_torus(tau)
    u, v = mp.mpf(a) / 6, mp.mpf(b) / 6
    left = _oscillator(tau, u, v)
    if a % 2 or b % 2:
        normal = -4 if gcd(6, a, b) == 3 else 2
        return normal * left * _oscillator(tau, 3 * u, 3 * v).conjugate()

    chi0, chi1, chi2 = _a2_characters(tau)
    if a == 0:
        return -mp.sqrt(3) * left * chi0.conjugate()
    step = (b // 2) * pow(a // 2, -1, 3) % 3
    # Reducing b+4 modulo six in the a=4 orbit requires a fermion phase correction.
    normal = 1j if (a, b) == (4, 2) else -1j
    return (
        normal * left * (chi0.conjugate() + _phase(-mp.mpf(step) / 3) * (chi1 + chi2).conjugate())
    )


def _bosons(tau, a, b):
    return (
        _geometric_plane(tau, 6, a, b)
        * _asymmetric_plane(tau, a, b)
        * _geometric_plane(tau, 3, a, b)
        / (tau.imag * abs(_eta(tau)) ** 4)
    )


@cache
def _parity_tower(tau, offset, chemical):
    center = round(-offset)
    terms = [
        _phase(tau * (n + offset) ** 2 / 2 + (n + offset) * chemical)
        for n in range(center - 12, center + 13)
    ]
    return mp.fsum(terms), mp.fsum((-1) ** n * t for n, t in enumerate(terms, start=center - 12))


def _spin(tau, v, a, b, fugacity):
    shift = [mp.mpf(x) / 6 for x in v]
    phases = _phase(-mp.mpf(a * b) * sum(x * x for x in shift) / 2)
    result = []
    for half, odd in ((0, 1), (mp.mpf("0.5"), 0)):
        towers = [
            _parity_tower(tau, a * x + half, z + b * x)
            for x, z in zip(shift, fugacity, strict=True)
        ]
        result.append(
            (mp.fprod(t[0] for t in towers) + (-1) ** odd * mp.fprod(t[1] for t in towers)) / 2
        )
    return phases * (result[0] - result[1]) / _eta(tau) ** 4


def _twined_trace(tau, a, b, z, w):
    return _bosons(tau, a, b) * _spin(tau, LEFT, a, b, z) * _spin(tau, RIGHT, a, b, w).conjugate()


def _chiral_part(tau, twist, a, b):
    vector = tuple(mp.mpf(n) / 6 for n in twist)
    charge = tuple(mp.mpf((a * n) % 6) / 6 for n in twist)
    insertion = b * sum(v * r - a * v * v / 2 for v, r in zip(vector, charge, strict=True))
    return _phase(tau * sum(r * r for r in charge) / 2 + insertion) / _eta(tau) ** 4


@pytest.fixture(autouse=True)
def high_precision():
    with mp.workdps(63):
        yield
    for cached in (_eta, _oscillator, _a2_characters, _a2_torus, _parity_tower):
        cached.cache_clear()


def test_asymmetric_integral_lift_and_translation_commutator():
    gram_a2 = Matrix([[2, -1], [-1, 2]])
    turn = Matrix([[1, -1], [1, 0]])
    glue_gram = Matrix.vstack(Matrix.hstack(gram_a2, eye(2)), Matrix.hstack(eye(2), zeros(2)))

    blocks = []
    for left, right in ((turn, turn), (turn, -eye(2)), (turn**4, turn**2)):
        glued = Matrix.vstack(
            Matrix.hstack(left, (left - right) * gram_a2.inv()),
            Matrix.hstack(zeros(2), right.T.inv()),
        )
        blocks.append(glued)
    action = Matrix.diag(*blocks).T  # The translation routines act on row vectors.
    gram = Matrix.diag(glue_gram, glue_gram, glue_gram)
    assert gram.det() == 1
    assert action * gram * action.T == gram
    assert all(x.is_integer for x in action)
    assert action**6 == eye(12)
    assert all(action**d != eye(12) for d in (1, 2, 3))
    assert all(n % 2 == 0 for n in (action**3 * gram).diagonal())
    x = symbols("x")
    assert action.charpoly(x).as_expr().factor() == (
        (x**2 - x + 1) ** 3 * (x**2 + x + 1) ** 2 * (x + 1) ** 2
    )
    factors = tuple(moved_quotient(action**k) for k in (1, 2, 3))
    assert factors == ((6, 6), (3, 3, 3, 3), (2,) * 8)
    first, second, third = (translation_commutator(action, gram, k) for k in (1, 2, 3))
    assert rank_mod_three(first) == 2
    assert (first + second).applyfunc(lambda n: n % 3) == third == zeros(2)


@pytest.mark.parametrize(("real_part", "imag_part"), (("0.217", "1.03"), ("-0.31", "0.87")))
def test_all_asymmetric_holonomies_transform_with_flavored_spin(real_part, imag_part):
    tau = mp.mpc(real_part, imag_part)
    z = tuple(mp.mpf(n) / 100 for n in (1, 3, 7, 15))
    w = tuple(mp.mpf(n) / 100 for n in (2, 4, 9, 13))
    prefactor = _phase(
        sum(u * u for u in z) / (2 * tau) - sum(u * u for u in w) / (2 * tau.conjugate())
    )
    tolerance = mp.mpf("1e-45")
    for a, b in product(range(6), repeat=2):
        s_actual = _twined_trace(
            -1 / tau, a, b, tuple(u / tau for u in z), tuple(u / tau for u in w)
        )
        s_expected = prefactor * _twined_trace(tau, b, (-a) % 6, z, w)
        t_actual = _twined_trace(tau + 1, a, b, z, w)
        t_expected = _twined_trace(tau, a, (a + b) % 6, z, w)
        assert abs(s_actual - s_expected) < tolerance, (a, b)
        assert abs(t_actual - t_expected) < tolerance, (a, b)
        assert abs(t_expected) > mp.mpf("1e-12"), (a, b)


def test_asymmetric_projected_chiral_ground_states():
    tau = mp.mpc(0, 50)
    expected = (
        (6,) * 6,
        (9, 3) * 3,
        tuple(16 if b % 3 == 0 else -2 * _phase(mp.mpf(b) / 3) for b in range(6)),
    )
    tolerance = mp.mpf("1e-20")
    for a, traces in enumerate(expected, start=1):
        for twist in (LEFT, RIGHT):
            charges = tuple((a * v) % 6 for v in twist)
            assert sum(charges) == 6
            assert sum((r - a * v) // 6 for r, v in zip(charges, twist, strict=True)) % 2 == 1
        values = tuple(
            tau.imag
            * _bosons(tau, a, b)
            * _chiral_part(tau, LEFT, a, b)
            * _chiral_part(tau, RIGHT, a, b).conjugate()
            for b in range(6)
        )
        assert all(
            abs(actual - target) < tolerance for actual, target in zip(values, traces, strict=True)
        )
        assert abs(mp.fsum(values) / 6 - 6) < tolerance
