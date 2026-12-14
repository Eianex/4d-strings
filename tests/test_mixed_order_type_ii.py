"""Verify the finite-area theta block against a direct hexagonal sum."""

from itertools import product

import pytest
from mpmath import mp


@pytest.mark.parametrize("area", ("1", "2.4", "8", "16"))
def test_hexagonal_theta_block(area):
    with mp.workdps(70):
        scale = mp.mpf(area)
        half = mp.mpf(1) / 2
        sixth = mp.mpf(1) / 6
        cutoff = range(-18, 19)
        tolerance = mp.mpf("1e-54")

        def hexagonal(x, y):
            return mp.fsum(
                mp.exp(-scale * ((m + n * half + x) ** 2 + 3 * (n * half + y) ** 2))
                for m, n in product(cutoff, repeat=2)
            )

        def rectangular(weight, offset):
            return mp.fsum(mp.exp(-weight * scale * (n + offset) ** 2) for n in cutoff)

        zero = mp.mpf(0)
        p0, ph = (rectangular(1, offset) for offset in (zero, half))
        q0, qh, qs, qt = (rectangular(3, offset) for offset in (zero, half, sixth, 2 * sixth))

        direct = (
            hexagonal(zero, zero),
            hexagonal(half, zero),
            hexagonal(half, sixth),
            hexagonal(zero, sixth),
        )
        factorized = (
            p0 * q0 + ph * qh,
            ph * q0 + p0 * qh,
            ph * qs + p0 * qt,
            p0 * qs + ph * qt,
        )
        for actual, expected in zip(direct, factorized, strict=True):
            assert abs(actual - expected) < tolerance

        a, b, c, d = direct
        determinant = (p0**2 - ph**2) * (q0 * qs - qh * qt)
        assert determinant > 0
        assert abs(a * d - b * c - determinant) < tolerance
