"""High-precision modular covariance for heterotic Z6-I spin and gauge blocks."""

from functools import cache
from itertools import product
from math import gcd

from mpmath import mp

GAUGE = ((3, 3, 0, 0, 2, -2, 0, 0), (2, -2, 0, 2, -2, 0, 0, 0))
TWIST = (0, 1, 1, -2)
D4_S = ((1, 1, 1, 1), (1, 1, -1, -1), (1, -1, 1, -1), (1, -1, -1, 1))


def _phase(exponent):
    return mp.exp(2j * mp.pi * exponent)


@cache
def _eta(tau):
    nome = _phase(tau)
    return _phase(tau / 24) * mp.fprod(1 - nome**n for n in range(1, 110))


@cache
def _parity_tower(tau, offset, chemical):
    center = round(-offset)
    terms = [
        _phase(tau * (n + offset) ** 2 / 2 + (n + offset) * chemical)
        for n in range(center - 12, center + 13)
    ]
    ordinary = mp.fsum(terms)
    alternate = mp.fsum(
        (-1 if n % 2 else 1) * term for n, term in enumerate(terms, start=center - 12)
    )
    return ordinary, alternate


def _theta_coset(tau, shift, spatial, temporal, chemical, half, odd):
    towers = [
        _parity_tower(tau, spatial * x + half, z + temporal * x)
        for x, z in zip(shift, chemical, strict=True)
    ]
    unconstrained = mp.fprod(tower[0] for tower in towers)
    insertion = mp.fprod(tower[1] for tower in towers)
    cocycle = _phase(-spatial * temporal * mp.fsum(x**2 for x in shift) / 2)
    return cocycle * (unconstrained + (-1)**odd * insertion) / 2


def _gauge(tau, a, b, fugacity):
    values = []
    for vector in GAUGE:
        shift = [mp.mpf(x) / 6 for x in vector]
        values.append(
            _theta_coset(tau, shift, a, b, fugacity, 0, 0)
            + _theta_coset(tau, shift, a, b, fugacity, mp.mpf("0.5"), 0)
        )
    return values[0] * values[1] / _eta(tau) ** 16


def _spin(tau, a, b, fugacity):
    shift = [mp.mpf(x) / 6 for x in TWIST]
    return [
        _theta_coset(tau, shift, a, b, fugacity, half, odd) / _eta(tau) ** 4
        for half, odd in product((0, mp.mpf("0.5")), range(2))
    ]


@cache
def _seed_a2(tau):
    x, y = tau.real, tau.imag
    square_radius = mp.mpf("1.17") ** 2
    indices = list(product(range(-9, 10), repeat=2))
    left = [
        mp.exp(-mp.pi * y * 4 * (a * a - a * b + b * b) / (3 * square_radius))
        for a, b in indices
    ]
    right = [
        mp.exp(-mp.pi * y * square_radius * (a * a + a * b + b * b))
        for a, b in indices
    ]
    cosines = [mp.cos(2 * mp.pi * x * n) for n in range(163)]
    return mp.fsum(
        left[i] * right[j] * cosines[abs(m[0] * n[0] + m[1] * n[1])]
        for i, m in enumerate(indices) for j, n in enumerate(indices)
    ) / abs(_eta(tau)) ** 4


@cache
def _complex_boson(tau, order, a, b):
    a, b = a % order, b % order
    if a == b == 0:
        return _seed_a2(tau)
    fixed_points = {1: 1, 2: 3, 3: 4}[gcd(order, a, b) * (6 // order)]
    alpha, beta = mp.mpf("0.5") + mp.mpf(a) / order, mp.mpf("0.5") + mp.mpf(b) / order
    theta = mp.fsum(_phase(tau * (n + alpha) ** 2 / 2 + (n + alpha) * beta)
                    for n in range(-13, 14))
    return fixed_points * abs(_eta(tau) / theta) ** 2


def _geometry(tau, a, b):
    internal = _complex_boson(tau, 6, a, b)**2 * _complex_boson(tau, 3, -a, -b)
    return internal / (tau.imag * abs(_eta(tau)) ** 4)


def _assert_close(actual, expected):
    assert abs(actual - expected) < mp.mpf("1e-42") * max(1, abs(expected))


def test_heterotic_flavored_blocks_transform_without_using_gso_cancellation():
    with mp.workdps(63):
        tau = mp.mpc("0.217", "1.03")
        z = tuple(mp.mpf(n) / 100 for n in (1, 4, 2, 3, 0, -2, 1, 0))
        w = tuple(mp.mpf(n) / 100 for n in (1, 3, 7, 15))
        gauge_s = _phase(mp.fsum(u**2 for u in z) / tau)
        spin_s = _phase(mp.fsum(u**2 for u in w) / (2 * tau))
        for a, b in product(range(6), repeat=2):
            _assert_close(_geometry(-1 / tau, a, b), _geometry(tau, b, -a))
            _assert_close(_geometry(tau + 1, a, b), _geometry(tau, a, a + b))

            base_s_gauge, base_t_gauge = _gauge(tau, b, -a, z), _gauge(tau, a, a + b, z)
            spin_target = _spin(tau, b, -a, w)
            s_gauge = _gauge(-1 / tau, a, b, tuple(u / tau for u in z))
            t_gauge = _gauge(tau + 1, a, b, z)
            _assert_close(s_gauge, gauge_s * base_s_gauge)
            _assert_close(t_gauge, _phase(mp.mpf(1) / 3) * base_t_gauge)
            for i, actual in enumerate(_spin(-1 / tau, a, b, tuple(u / tau for u in w))):
                _assert_close(actual, spin_s * mp.fsum(
                    d * value for d, value in zip(D4_S[i], spin_target, strict=True)
                ) / 2)
            spin_target = _spin(tau, a, a + b, w)
            for i, actual in enumerate(_spin(tau + 1, a, b, w)):
                t_phase = _phase(mp.mpf(1) / 3 if i else -mp.mpf(1) / 6)
                _assert_close(actual, t_phase * spin_target[i])

            neutral = _spin(tau, a, b, (0, 0, 0, 0))
            flavored = _spin(tau, a, b, w)
            _assert_close(neutral[1], neutral[2])
            assert abs(flavored[1] - flavored[2]) > mp.mpf("1e-8")
            full = _gauge(tau, a, b, z) * (flavored[1] - flavored[2]).conjugate()
            for a_shift, b_shift in ((6, 0), (0, 6)):
                lifted = _spin(tau, a + a_shift, b + b_shift, w)
                actual = _gauge(tau, a + a_shift, b + b_shift, z) * (
                    lifted[1] - lifted[2]
                ).conjugate()
                _assert_close(actual, full)
    for cached in (_parity_tower, _eta, _seed_a2, _complex_boson):
        cached.cache_clear()
