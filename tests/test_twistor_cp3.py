"""Tests for strings4d.twistor_cp3 (R450-R454): CP^3 versus the internal T^6/Z6 planes."""

from fractions import Fraction as F

import numpy as np
import pytest

from strings4d import twistor_cp3 as t


@pytest.mark.parametrize(
    "v, hodge",
    [(t.Z3, (36, 0)), (t.Z4, (31, 7)), (t.Z6_I, (29, 5)), (t.Z6_II, (35, 11))],
)
def test_orbifold_hodge(v, hodge):
    assert t.orbifold_hodge(v) == hodge
    assert t.orbifold_euler(v) == 2 * (hodge[0] - hodge[1])


def test_topology_comparison():
    assert t.euler(t.cp3_betti()) == 4
    assert t.twistor_k3_betti() == (1, 0, 23, 0, 23, 0, 1)
    assert t.euler(t.twistor_k3_betti()) == 48
    assert t.orbifold_euler(t.Z6_II) == t.orbifold_euler(t.Z4) == 48


def test_k3_6a_on_twistor_space():
    e = t.k3_quotient_euler()
    assert e["K3/6A naive"] == 8 and e["K3/6A stringy"] == 24
    assert e["Z(K3)/6A stringy"] == 48 and e["chi of fixed set in Z(K3)"] == 4


def test_twistor_lift_angles():
    z6ii = t.twistor_lift_angles(F(1, 6), F(1, 3))
    assert z6ii["zeta=0"] == (F(1, 6), F(1, 3), F(1, 2)) and z6ii["su3 at zeta=0"]
    six_a = t.twistor_lift_angles(F(1, 6), F(-1, 6))
    assert six_a["zeta=0"] == (F(1, 6), F(5, 6), 0) and six_a["su3 at zeta=0"]
    assert not t.twistor_lift_angles(F(1, 6), F(1, 6))["su3 at zeta=0"]
    lifts = [t.is_twistor_lift(v) for v in (t.Z3, t.Z4, t.Z6_I, t.Z6_II)]
    assert lifts == [False, True, False, True]


def test_borcea_voisin():
    assert t.borcea_voisin_check() == {
        "lefschetz": 8, "r": 14, "a": 6, "fixed curve genus": 1, "rational fixed curves": 4,
    }


def test_cp3_fixed_points():
    w = t.spinor_weights(t.Z6_II)
    assert sorted(w) == [F(-1, 2), 0, F(1, 6), F(1, 3)]
    fp = t.cp3_fixed_points(w)
    assert len(fp) == 4 and sum(d["cy"] for d in fp) == 2
    at_j = next(d for d in fp if d["weight"] == 0)
    assert at_j["normal"] == (F(1, 6), F(1, 3), F(1, 2))
    assert abs(t.holomorphic_lefschetz_cp3(w) - 1) < 1e-12
    fp1 = t.cp3_fixed_points(t.spinor_weights(t.Z6_I))
    assert sorted(d["dim_C"] for d in fp1) == [0, 0, 1]
    assert next(d for d in fp1 if d["weight"] == 0)["normal"] == (F(1, 6), F(1, 6), F(2, 3))


def test_pure_spinor_map():
    s = t.spin_lift(t.Z6_II)
    weights = []
    for signs in [(1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)]:
        p = t.pure_spinor(t.standard_J(signs))
        assert t.chirality(p) == pytest.approx(1)
        lam = np.vdot(p, s @ p) / np.vdot(p, p)
        assert np.allclose(s @ p, lam * p)
        weights.append(round(np.angle(lam) / (2 * np.pi) * 6) % 6)
    assert sorted(weights) == [0, 1, 2, 3]
    assert t.chirality(t.pure_spinor(-t.standard_J())) == pytest.approx(-1)
    rng = np.random.default_rng(0)
    a = rng.normal(size=(6, 6))
    q, _ = np.linalg.qr(a)
    if np.linalg.det(q) < 0:
        q[:, 0] *= -1
    assert abs(t.chirality(t.pure_spinor(q @ t.standard_J() @ q.T))) == pytest.approx(1)


def test_super_cy_twists():
    tw = t.super_cy_twists()
    assert (0, 1, 2, 3) in tw and (0, 1, 1, 4) in tw
    z6ii = tuple(sorted(int(x * 6) % 6 for x in t.spinor_weights(t.Z6_II)))
    z6i = tuple(sorted(int(x * 6) % 6 for x in t.spinor_weights(t.Z6_I)))
    assert z6ii == (0, 1, 2, 3) and z6i == (0, 1, 1, 4)
