"""Tests for R315-R319 (notes/core-12.md): the Gepner frame of the 6A x Z6-II model and its
4D N = 1 massless spectrum. Exact where stated; the Gepner-point Lie algebra is numerical
(tolerance 1e-6 on an exact algebra)."""

from collections import Counter
from fractions import Fraction as F

import pytest

from strings4d import core_twelve as c
from strings4d.core_ten import Z6II, full_census

SHAPES = [(2, 2, 2, 2), (1, 7, -3, 3), (7, -5, -5, 7)]


@pytest.mark.parametrize("key", SHAPES)
def test_r315_lattice_twist_on_gepner_planes(key):
    """At the Gepner point each right block holds an A2(-1) mapped to itself by g, rotated by
    1/6, 1/3, 1/2 (orders 6, 3, 2; traces 2 cos 2 pi t = 1, -1, -2): the Z6-II angles."""
    expect = {"B6": (6, 1), "B3": (3, -1), "B2": (2, -2)}
    for block, (order, tr) in expect.items():
        pr = c.plane_rotation(block, key)
        assert pr["closed"] and pr["gram"].tolist() == [[-2, 1], [1, -2]]
        assert (pr["order"], pr["trace"]) == (order, tr)


def test_r316_cover_lift_is_a_frame_choice():
    """Every cover lift with the plane's angle acts on the torus Cartan X_G as a scalar (a
    rotation) and differs from the others only on the 3 + 3bar weights (9 translation classes
    of 27 lifts; J acts trivially). 1 - R is invertible for every Z6-II angle, so a right-moving
    translation conjugates them all into the lattice rotation; L holds in some lifts and fails
    in others (R304): L is a property of the frame, T of the model."""
    for t in (F(1, 6), F(1, 3), F(1, 2)):
        s = c.lift_survey(t)
        assert s == {"lifts": 27, "rotation_on_torus_cartan": True, "translation_classes": 9}
        assert c.translation_removable(t)["invertible"]
    assert [c.translation_removable(t)["stays_order_3"] for t in Z6II] == [True, False, True]
    row = full_census()[4][Z6II]
    assert 0 < row["L"] < row["tuples"]


def test_r317_generic_spectrum_and_anomalies():
    """Generic point: U(1)^6, 10 neutral untwisted chiral multiplets and 186 twisted ones
    (64 from theta, 32 + 58 from theta^2 + theta^4, 32 from theta^3). The traces are
    word-independent, the direct count reproduces Z(1, 0), and the U(1)^6 spectrum is
    vector-like: Tr Q = 0 and Tr QQQ = 0, no anomalous U(1)."""
    assert c.model()["checks"]["ok"] and c.model()["checks"]["D"] == [2, 3, 8, 3, 2]
    assert c._close(c.trace(2, 3, 0), c.trace(2, 3, 1))
    assert c._close(c.n0(1), c.trace(1, 0))
    left = Counter()
    for k in range(1, 6):
        for (_, r), n in c.invariant_states(k).items():
            if r[0] == F(-1, 2):
                left[k] += -n
    assert dict(left) == {1: 64, 2: 32, 3: 32, 4: 58}
    fs = c.chiral_fermions()
    assert len(fs) == 186
    cnt = Counter(fs)
    assert all(cnt[q] == cnt[tuple(-x for x in q)] for q in cnt)
    a = c.anomalies()
    assert a["trQ_zero"] and a["cubic_zero"]
    u = c.untwisted_gepner_counts()
    assert (u["generic_vectors"], u["generic_chiral_1"], u["generic_chiral_2"],
            u["generic_chiral_3"]) == (6, 2, 4, 4)


def test_r318_gepner_point_gauge_algebra():
    """Gepner point: Gamma_L (rank 22, det 27) has roots E6 + D7 + E7; the sigma-invariant
    algebra is su(4)^2 + sp(6) + sp(4) + su(2)^2 + u(1)^5 (dim 72, rank 18)."""
    gr = c.gepner_roots()
    assert gr["det"] == 27 and gr["components"] == [(72, 6), (84, 7), (126, 7)]
    ga = c.gauge_algebra()
    assert (ga["dim"], ga["rank"], ga["u1"]) == (72, 18, 5)
    comps = sorted((n, r, nl) for n, r, _, nl in ga["components"])
    # (roots, rank, long roots): A1, A1, C2 (4 long), A3, A3, C3 (6 long of 18)
    assert comps == [(2, 1, 2), (2, 1, 2), (8, 2, 4), (12, 3, 12), (12, 3, 12), (18, 3, 6)]


def test_r319_gepner_point_matter():
    """Gepner point: 72 vector multiplets; untwisted chiral 32 + 64 + 40 (E_1 and E_2 are not
    self-conjugate: the untwisted sector is chiral under g0); twisted: theta^2 / theta^4
    unchanged, theta^3 gains 112 chiral multiplets."""
    u = c.untwisted_gepner_counts()
    assert (u["vectors"], u["chiral_1"], u["chiral_2"], u["chiral_3"]) == (72, 32, 64, 40)
    assert not c.untwisted_weights(1)["self_conjugate"]
    assert c.untwisted_weights(3)["self_conjugate"]
    assert c.gepner_twisted_extra(2) == {} and c.gepner_twisted_extra(4) == {}
    extra = Counter()
    for (_, r), n in c.gepner_twisted_extra(3).items():
        extra[r[0]] += n
    assert extra == {F(-1, 2): -112, F(1, 2): -112, F(0): 224}
