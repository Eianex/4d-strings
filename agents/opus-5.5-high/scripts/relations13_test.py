# ruff: noqa: E501
"""Focused checks of relations-13 (pytest -c /dev/null --rootdir . relations13_test.py)."""
import numpy as np
import pytest
from relations13_a17 import MASS, MATTER, SHAPE, W
from relations13_point import load
from relations13_rank import observables
from relations13_vacuum import CO, N, force_and_d, ranks, unpack
from relations13_walk import exact, null, slope, split
from relations13_window import at_string


def cross(h):
    return np.array([[0, -h[2], h[1]], [h[2], 0, -h[0]], [-h[1], h[0], 0]])


def test_one_triangle():
    """Y = [h] x P: y_u = 0, y_t <= |h|, y_c y_t = |cof(P)^T h| |h|; and every pair y_c <= y_t < 1 with any left rotation is reached."""
    r = np.random.default_rng(0)
    c = lambda *s: r.normal(size=s) + 1j * r.normal(size=s)  # noqa: E731
    for _ in range(20):
        P = np.linalg.qr(c(6, 3))[0][:3]                                # plane part of three orthonormal light u with two kinds
        h = c(3)
        h *= r.random() / np.linalg.norm(h)
        s = np.linalg.svd(cross(h) @ P)[1]
        cof = np.linalg.det(P) * np.linalg.inv(P).T
        assert s[2] < 1e-14
        assert s[0] <= np.linalg.norm(h) + 1e-14
        assert abs(s[0] * s[1] - np.linalg.norm(h) * np.linalg.norm(cof.T @ h)) < 1e-12
        y = np.sort(r.random(2)) * .99                                  # asked y_c, y_t
        U = np.linalg.qr(c(3, 3))[0]
        want = U @ np.diag([0, *y])
        k = U[:, 0].conj()                                              # [k] x annihilates k from both sides
        P = -cross(k).conj() @ want                                     # inverse of [k] on its range
        assert np.allclose(cross(k) @ P, want)
        assert np.linalg.norm(P, 2) < 1


def test_several_triangles_stay_below_g():
    r = np.random.default_rng(1)
    for n in (2, 3):
        for _ in range(50):
            P = np.linalg.qr(r.normal(size=(3 * n, 3)))[0].reshape(n, 3, 3)
            h = r.normal(size=(n, 3))
            h /= np.linalg.norm(h)
            assert np.linalg.norm(sum(cross(a) @ b for a, b in zip(h, P, strict=True)), 2) <= 1 + 1e-12


def test_coefficients_and_phases():
    assert {round(z, 6) for z in CO.values()} == {1.}
    E = np.array([[t.split().count(k) for k in [*SHAPE, *MATTER]] for t in W + MASS])
    assert np.linalg.matrix_rank(E[:len(W)]) == len(W)                  # signs of W can be absorbed
    assert np.linalg.matrix_rank(E) == 27                               # nine relative signs of the masses cannot


@pytest.mark.parametrize("name", ["start", "asked"])
def test_vacuum(name):
    r = load(name)
    v = split(r)[0]
    F, D = force_and_d(v)
    assert max(F, D, np.abs(exact(r)).max()) < 1e-12
    assert ranks(v, tol=1e-6) == (6, 6, 17)
    assert abs(np.linalg.norm(v) - 1) < 1e-9 and len(v) == N
    assert len(unpack(v)) == 22


def test_asked_values():
    o = observables(split(load("asked"))[0])
    assert np.allclose([o["y_t/g"], o["c/t"], o["V_cb"]], [.77, .003, .044], atol=1e-6)
    assert len(null(slope(load("asked")))[0]) == 134


def test_extra_matter_raises_lambda():
    base = at_string([], np.log(1e3))[0][4]
    for k in ((3, 1, .3333), (1, 2, .5), (1, 1, 1.), (3, 2, .1667)):
        z = [at_string([("", k, 1)], q)[0][4] for q in np.log([1e3, 1e8, 1e13])]
        assert z[0] > z[1] > z[2] > base
