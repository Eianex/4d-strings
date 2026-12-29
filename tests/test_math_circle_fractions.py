"""Targeted checks for math-tools/circle_fractions.py (notes/math/circle-fractions.md)."""

import sys
from fractions import Fraction as F
from pathlib import Path

import mpmath as mp
import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "math-tools"))
import circle_fractions as cf  # noqa: E402


def test_grid_counts_are_divisor_counts():
    sq, hx = cf.shells(300, 0), cf.shells(300, 1)
    assert all(sq[n] == cf.r_square(n) and hx[n] == cf.r_hex(n) for n in range(1, 301))
    assert sq[65] == 16 and sq[:66].sum() == 213 and hx[91] == 24


def test_e6_e8_series_are_divisor_sums():
    lat = cf.lattice_series(40)
    assert lat["E6"][:5] == [1, 72, 270, 720, 936] and lat["E8"][:4] == [1, 240, 2160, 6720]
    assert lat["E8"][1:] == list(cf.divisor_sum(40, lambda d, e: 240 * d**3)[1:])


def test_turn_energies_are_a_sum_of_waves():
    for x, e in ((F(1, 2), F(1, 8)), (F(1, 3), F(1, 9)), (F(1, 4), F(3, 32)), (F(1, 6), F(5, 72))):
        assert cf.turn_energy(x) == e
        assert cf.turn_energy_waves(float(x), 20000) == pytest.approx(float(e), abs=1e-8)


def test_threshold_from_the_triangular_grid():
    with mp.workdps(25):
        y = mp.sqrt(3) / 2
        x = 2 * cf.torus_l(mp.mpc(-0.5, y))
        assert abs(x + mp.log(9 * mp.gamma(mp.mpf(1) / 3) ** 12 / (4 * (2 * mp.pi) ** 8))) < 1e-20
        hx = cf.shells(20, 1)
        assert abs(2 * cf.l_from_constant(cf.ewald_constant(hx, y, 20), y) - x) < 1e-20


@pytest.mark.parametrize("dim, limit", [(10, 2112), (4, -1920)])
def test_equal_level_sum_does_not_vanish(dim, limit):
    """Exact levels against the modular invariant function, then the term of the (-1, 0) states."""
    tau = 0.13 + 0.7j
    assert cf.so16_z(-1 / tau, dim) == pytest.approx(cf.so16_z(tau, dim), rel=1e-9)
    lev = cf.so16_levels(1000, dim)
    grid = [cf.so16_z(complex(k / 128, 0.4), dim).real for k in range(128)]
    s = float(cf.smooth_sum(lev, 0.4))
    assert np.mean(grid) == pytest.approx(s * 0.4 ** (1 - dim // 2), rel=1e-8)
    y = 0.1
    naive = mp.pi / 3 * cf.smooth_sum(lev, y) * mp.mpf(y) ** (1 - dim // 2)
    rest = naive - cf.graviton_term(y, dim, 8)
    ref = cf.so16_integral(lev, dim)
    assert ref == pytest.approx({10: -725.967, 4: -1205.725}[dim], abs=2e-3)
    assert abs(naive - ref) > 15 * abs(rest - ref)
    tiny = mp.mpf(10) ** -9
    lead = cf.graviton_term(tiny, dim, 8) * 3 / mp.pi * tiny ** (dim // 2 - 1)
    assert abs(lead - limit) < 1e-3
