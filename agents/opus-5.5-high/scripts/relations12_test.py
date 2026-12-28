"""Focused checks of relations-12: tensors, quartic, scales (pytest -o addopts= -q FILE)."""
import numpy as np
from relations12_couplings import cubic, exponential_ratio, quartic, triangle_ratio, twisted
from relations12_scales import C, above, at_gravity, p2, root, standard


def test_cubic_and_quartic_units():
    assert abs(cubic() - 1) < 1e-12
    for a in ([1, 1j, 0, 0, 0, 0], [1, 0, 0, 0, 0, 0], [2, 1j, 0, .5, 0, 0]):
        b = np.array(a, complex)
        assert abs(quartic(a) - .5 * (1 - abs(b @ b)**2 / np.vdot(b, b).real**2)) < 1e-12


def test_twisted_copies_have_the_products_of_the_planes():
    assert np.allclose(twisted(), np.eye(3))
    assert abs(triangle_ratio() - exponential_ratio()) < 1e-9


def test_standard_model_at_the_planck_scale():
    z = standard(173.34, 125.15, .1184)(np.log(1.2209e19))
    assert abs(z[4] + .0143) < .002
    assert abs(z[3] - .3825) < .003


def test_lambda_is_negative_and_the_top_is_below_the_force():
    r = p2()
    assert r["lambda"] < 0
    assert r["sigmas"] < -3
    assert .77 < r["y_t/g2, y_t/g3"][0] < .79
    s = standard(**C)
    assert abs(root(lambda t: s(t)[1] - s(t)[2]) - 16.47) < .05
    assert at_gravity(**C)[4] == r["couplings (g1, g2, g3, y_t, lambda)"][4]


def test_supersymmetric_point():
    m = above(8.572095535e8, 1.4419898, **C)
    assert abs(m[4] / m[5] - 1) < 1e-4
    assert abs(m[3] - m[2] - 1.74) < .02
