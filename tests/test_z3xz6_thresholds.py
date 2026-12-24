"""Thresholds of the models with right-moving E6 and right twists of order 3 (R6580, R6581)."""

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).parents[1] / "agents/opus-5.5-high/scripts"))


def test_formula_and_published_z3():
    import z3xz6_thresholds_formula as tf

    n = (12, 12, 10, 24)
    c, y = tf.threshold(1.0, 0.0, n), tf.threshold(0.0, 1.0, n)
    assert c == pytest.approx(0.06800122229969, abs=1e-9)  # torus at T = U = e^(2 pi i / 3)
    assert y == pytest.approx(-9.887510598, abs=1e-7)
    assert (72 + 90) * c == pytest.approx(11.0162, abs=1e-4)  # hep-th/9205070: 11
    neutral = tf.left(np.array([1.1j]), 1.1, -3.0, 0.0, 1.0)[2]
    assert neutral == pytest.approx(216)
    for chiral, vectors in ((294, 24), (330, 36), (300, 26), (1296, 358)):
        assert chiral - 3 * (vectors + 2) == 216


def test_partition_function_of_z3():
    import z3xz6_thresholds as zt

    z = [0.0] * 8
    p = zt.StandardZ3([[0.5, -0.5, *z[2:], *z], [*z, 0.5, -0.5, *z[2:]]])
    b, d, _, _ = zt.integrate(p)
    assert np.allclose(b.sum(0), [72, -90], atol=1e-6)
    assert np.allclose(d.sum(0), [-4.9914226, -16.0076206], atol=1e-5)
