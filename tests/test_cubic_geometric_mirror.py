"""A toroidal mirror of the permutation orbifold of nine cubic minimal models."""

from functools import cache
from itertools import product

import pytest
from mpmath import mp

from strings4d.cubic_mirror import ELEMENTS
from strings4d.torus_spectrum import (
    State,
    internal_traces,
    permutation_invariants,
    scalar_invariants,
)
from test_asymmetric_six_torus import _eta, _geometric_plane, _phase
from test_torus_modularity import pair_block, seed


@cache
def _elliptic_block(tau, a, b, r, s, zl, zr):
    """The right source is expressed in the mirrored charge convention."""
    alpha, beta = mp.mpf(r) / 2 + mp.mpf(a) / 6, mp.mpf(s) / 2 + mp.mpf(b) / 6
    left = mp.fsum(
        _phase(tau * (n + alpha) ** 2 / 2 + (n + alpha) * (beta + zl)) for n in range(-14, 15)
    )
    right = mp.fsum(
        _phase(-tau.conjugate() * (n + alpha) ** 2 / 2 - (n + alpha) * (beta + zr))
        for n in range(-14, 15)
    )
    return _geometric_plane(tau, 6, a, b) * left * right / abs(_eta(tau)) ** 2


def _geometric_block(tau, a, b, r, s, zl, zr):
    p, q = a.exchange, b.exchange
    third = _elliptic_block(tau, (2 * a.third + 3 * p) % 6, (2 * b.third + 3 * q) % 6, r, s, zl, zr)
    if not p and not q:
        first = _elliptic_block(tau, 2 * a.first, 2 * b.first, r, s, zl, zr)
        second = _elliptic_block(tau, 2 * a.second, 2 * b.second, r, s, zl, zr)
        pair = first * second
    elif not p:
        pair = _elliptic_block(2 * tau, 2 * a.first, 2 * b.compose(b).first, r, 1, 2 * zl, 2 * zr)
    elif not q:
        pair = _elliptic_block(tau / 2, 2 * a.compose(a).first, 2 * b.first, 1, s, zl, zr)
    else:
        # The geometric determinant uses T:(a,b) -> (a,b+a).
        pair = _elliptic_block(
            (tau + 1) / 2,
            2 * a.compose(a).first,
            2 * a.inverse().compose(b).first,
            1,
            (r + s + 1) % 2,
            zl,
            zr,
        )
    return (-1) ** (r * s) * third * pair


def _lg_projected_block(tau, zl, zr, p, q, r, s, insertion):
    terms = []
    for i, j in product(range(3), repeat=2):
        a, b = p + 2 * i, q + 2 * j
        # The additional temporal phase acts on the last pair and singleton.
        b_third = b + 4 * insertion
        terms.append(
            pair_block(tau, zl, zr, a, b, r, s) ** 3
            * pair_block(tau, zl, zr, a, b_third, r, s)
            * seed(tau, zl, zr, a % 3, b_third % 3, r, s)
        )
    return mp.fsum(terms) / 3


@pytest.mark.parametrize(("real_part", "imag_part"), (("0.274", "0.91"), ("-0.18", "1.06")))
def test_cubic_mirror_torus_with_phase_and_spin_insertions(real_part, imag_part):
    with mp.workdps(63):
        tau = mp.mpc(real_part, imag_part)
        zl, zr = mp.mpc("0.139", "0.027"), mp.mpc("-0.112", "0.036")
        for p, q, r, s in product(range(2), repeat=4):
            geometric = [
                (a.third, _geometric_block(tau, a, b, r, s, zl, zr))
                for a, b in product(ELEMENTS, repeat=2)
                if a.exchange == p and b.exchange == q and a.compose(b) == b.compose(a)
            ]
            assert len(geometric) == (81 if p == q == 0 else 27)
            for u in range(3):
                actual = mp.fsum(_phase(mp.mpf(u * c) / 3) * value for c, value in geometric) / 9
                expected = _lg_projected_block(tau, zl, zr, p, q, r, s, u)
                assert abs(actual - expected) < mp.mpf("1e-45"), (p, q, r, s, u)
    _elliptic_block.cache_clear()
    seed.cache_clear()


def test_cubic_mirror_protected_states():
    # Geometric age-one classes: 2 untwisted, 15 central, 3 x 9 noncentral,
    # 2 on the order-two curves and 3 points of order six.
    mirror_h11 = 2 + 15 + 3 * 9 + 2 + 3
    # The only age-one H^(1,0) form is on the three-component order-two orbit.
    mirror_h21 = 1
    original = []
    for a in range(6):
        ordinary, exchange = internal_traces(a, ramond=False, bound=24)
        projected = permutation_invariants(scalar_invariants(ordinary), scalar_invariants(exchange))
        original.append((projected[State(24, 24, 6, 6)], projected[State(24, 24, -6, 6)]))
    assert tuple(map(sum, zip(*original, strict=True))) == (mirror_h11, mirror_h21)
    assert original[3] == (5, 0)
