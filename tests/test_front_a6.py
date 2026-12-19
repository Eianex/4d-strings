"""Tests for front A-6 (notes/front-a-6.md, R1150-R1157). The fast ones (well under 20 s) check
the exact search machinery on a toy problem, the hypercharge space of model B, the floor reading
Y3 on a cached-free arithmetic level and the origin no-go. The full spectra (about 30 s each) and
the exhaustive floors (seconds to minutes) need STRINGS4D_SLOW=1."""
import os
from collections import Counter
from fractions import Fraction as Fr

import pytest

from strings4d import front_a5 as f5
from strings4d import front_a6 as f6

SLOW = pytest.mark.skipif(not os.environ.get("STRINGS4D_SLOW"), reason="slow")

# The floor hypercharge of model B (Cartesian: four A5 blocks, then D4): k_Y = 3.
Y3 = tuple(Fr(x) for x in (
    "0 0 0 -1/6 -1/6 1/3  1/6 1/6 -1/6 -1/6 1/6 -1/6  1/6 1/6 1/6 -1/6 -1/6 -1/6  "
    "0 0 0 0 0 0  -1/2 -1/2 -1/2 1/2").split())
# The abelian floor (front-a-5's reading, blocks 3 and 4 as found by the exact search): 25/3.
Y25 = tuple(Fr(x) for x in (
    "0 0 0 -1/6 -1/6 1/3  0 0 0 0 0 0  1/6 1/6 1/6 -5/6 1/6 1/6  "
    "1/2 1/2 1/2 1/6 -5/6 -5/6  1 0 0 0").split())


def _norm2(y):
    return 2 * sum(x * x for x in y)


def test_r1150_toy_floor_is_exact():
    """One family of a toy spectrum: two quark-doublet candidates with charges (1, 0) and (0, 1)
    on a 2-dimensional Y space, etc. The exact search must find the least-norm Y."""
    q = lambda *v: tuple(Fr(x) for x in v)  # noqa: E731
    data = {"Q": [(1, q(1, 0)), (1, q(0, 1)), (-1, q(0, 1))],
            "T": [(1, q(-4, 0)), (1, q(2, 0))],
            "L": [(1, q(-3, 0))], "E": [(1, q(6, 0))], "other": Counter(),
            "g": [Fr(1), Fr(1)]}
    r = f6.ky_floor(data, 1)
    assert r["complete"] and r["k"] == 2 * Fr(1, 36)
    assert r["x"] == [Fr(1, 6), Fr(0)]


def test_r1150_y_spaces_model_b():
    t, d = f6.MODEL_B
    a5 = f6.a5_of(t)
    facs = f6.gauge_factors("diagonal", a5, d)
    assert {k: len(v) for k, v in facs.items()} == {
        "c": 6, "L": 2, "A5@b2": 30, "A2@b3": 6, "A2@b4": 6, "A2@D4": 6}
    assert len(f6.y_space("diagonal", a5, d)) == 8
    assert len(f6.y_space("diagonal", a5, d, "commutant")) == 19
    assert len(f6.y_space("diagonal", a5, d, ["A5@b2"])) == 13
    # Y3 lies in the A5@b2 space and breaks exactly the hidden SU(6); Y25 breaks nothing
    assert f6.broken_factors("diagonal", a5, d, Y3) == ["A5@b2"]
    assert f6.broken_factors("diagonal", a5, d, Y25) == []
    assert _norm2(Y3) == 3 and _norm2(Y25) == Fr(25, 3)
    for y in (Y3, Y25):
        for b in range(4):
            assert sum(y[6 * b:6 * b + 6]) == 0
        assert y[:6] == (0, 0, 0, Fr(-1, 6), Fr(-1, 6), Fr(1, 3))


def test_r1156_no_6a_lift_for_the_diagonal_plane():
    profs = f6.diagonal_weyl_profiles()
    assert len(profs) == 4
    # model B has an unbroken SU(6) (block 2); a lift keeps a whole block only for (1^6)
    assert not any(f6.su6_block_possible(b) for left, _ in profs for b in left)
    assert f6.su6_block_possible((1,) * 6)
    for c in ((2, 1, 1, 1, 1), (3, 1, 1, 1), (6,), (3, 3)):
        assert not f6.su6_block_possible(c)
    t, d = f6.MODEL_B
    assert "A5@b2" in f6.gauge_factors("diagonal", f6.a5_of(t), d)


@pytest.fixture(scope="module")
def model_b():
    t, d = f6.MODEL_B
    return f5.full("diagonal", f6.a5_of(t), d)


@SLOW
def test_r1150_floor_model_b(model_b):
    t, d = f6.MODEL_B
    a5 = f6.a5_of(t)
    net = model_b["net_content"]
    data = f6.prepare(net, "diagonal", a5, d)
    r = f6.ky_floor(data, 3, bound=Fr(25, 3))
    assert r["complete"] and r["k"] == Fr(25, 3)
    for mix in (["A2@D4"], ["A2@b3"]):
        r = f6.ky_floor(f6.prepare(net, "diagonal", a5, d, mix), 3, bound=Fr(25, 3))
        assert r["complete"] and r["k"] == Fr(25, 3)
    r = f6.ky_floor(f6.prepare(net, "diagonal", a5, d, ["A5@b2"]), 3, bound=Fr(25, 3))
    assert r["complete"] and r["k"] == 3
    assert f6.check_reading(net, list(Y3))[0] == 0
    assert f6.check_reading(net, list(Y25))[0] == 0


@SLOW
def test_r1150_floor_model_b_commutant(model_b):
    t, d = f6.MODEL_B
    a5 = f6.a5_of(t)
    data = f6.prepare(model_b["net_content"], "diagonal", a5, d, "commutant")
    r = f6.ky_floor(data, 3, bound=Fr(25, 3))
    assert r["complete"] and r["k"] == 3


@SLOW
def test_r1152_floor_three_orbit(model_b):
    """In the space where Y may break the hidden SU(6): exactly 20 readings at k_Y = 3 (the
    3 + 3 splits of block 2, one Weyl orbit) and the next value is 10/3 (15 readings)."""
    t, d = f6.MODEL_B
    a5 = f6.a5_of(t)
    data = f6.prepare(model_b["net_content"], "diagonal", a5, d, ["A5@b2"])
    r = f6.ky_floor(data, 3, bound=Fr(11, 3), all_below=True)
    assert r["complete"]
    ks = Counter(k for k, _, _ in r["flats"])
    assert ks == Counter({Fr(3): 20, Fr(10, 3): 15})
    for k, _, x in r["flats"]:
        if k == 3:
            y = f6.y_vector(data, x)
            b2 = y[6:12]
            assert sorted(b2) == [Fr(-1, 6)] * 3 + [Fr(1, 6)] * 3
            assert f6.check_reading(model_b["net_content"], y)[0] == 0


@SLOW
def test_r1153_running_and_fractional(model_b):
    from strings4d import core_sixtyfour as c64
    tot = model_b["total"]
    menu3 = f6.vector_like_menu(tot, list(Y3))
    assert menu3 == Counter({(1, 1, Fr(1, 3)): 27, (1, 1, Fr(2, 3)): 9, (1, 1, Fr(1)): 11,
                             (1, 2, Fr(1, 2)): 7, (3, 1, Fr(1, 3)): 14, (3, 1, Fr(2, 3)): 4,
                             (3, 2, Fr(1, 6)): 1})
    mm, cc = f6.running_menu(menu3, "chiral_pair")
    lo, hi = c64.ky_interval(mm, cc, susy=True)
    assert lo < 3 < hi and hi < 25 / 3
    mv, cv = f6.running_menu(menu3, "vl")
    assert c64.ky_interval(mv, cv)[1] < 3                     # no SUSY, no light adjoints
    mv.update(c64.MENU_ADJ)
    cv.update({"octet": 1, "triplet": 1})                     # light gluino and wino
    assert c64.ky_interval(mv, cv)[1] > 3
    # two vector-like D pairs and the extra Q pair suffice with SUSY
    D = (3, 1, Fr(1, 3), "chiral_pair")
    Q = (3, 2, Fr(1, 6), "chiral_pair")
    assert c64.ky_fits(3.0, {"D": D, "Q": Q}, {"D": 2, "Q": 1}, susy=True)
    assert not c64.ky_fits(3.0, {"D": D, "Q": Q}, {"D": 1, "Q": 1}, susy=True)
    menu25 = f6.vector_like_menu(tot, list(Y25))
    m25, c25 = f6.running_menu(menu25, "chiral_pair")
    assert c64.ky_interval(m25, c25, susy=True)[1] < 25 / 3
    t, d = f6.MODEL_B
    a5 = f6.a5_of(t)
    assert f6.fractional_colourless(tot, list(Y3), "diagonal", a5, d) == (72, 0)
    assert f6.fractional_colourless(tot, list(Y25), "diagonal", a5, d) == (72, 0)


@SLOW
def test_r1154_anomalous_u1_and_hidden_higgsing(model_b):
    t_a = [Fr(0)] * 28
    for c in model_b["per_sector"].values():
        for (hw, rem), n in c.items():
            dim = sum(f5._irrep(hw).values())
            for i in range(28):
                t_a[i] += n * dim * rem[i]
    assert sum(x * x for x in t_a) > 0
    assert sum(a * b for a, b in zip(t_a, Y3, strict=True)) == 0
    assert sum(a * b for a, b in zip(t_a, Y25, strict=True)) == 0
    # Higgsing of the hidden SU(6) (block 2) by Y3-neutral SM singlets: every broken root
    # e_i - e_j (i in {0,1,4}, j in {2,3,5}, both signs) raises some neutral weight
    t, d = f6.MODEL_B
    vecs = f5.weyl_vectors("diagonal", model_b["orb"], model_b["spec"])
    col, iso, _ = f5.sm_indices(f6.a5_of(t)[0])
    neutral = [w for c in vecs.values() for w in c
               if any(w[6:12]) and len({w[i] for i in col}) == 1 and len({w[i] for i in iso}) == 1
               and sum(a * b for a, b in zip(w, Y3, strict=True)) == 0]
    assert len(neutral) == 22
    for i in (0, 1, 4):
        for j in (2, 3, 5):
            for s in (1, -1):
                assert any(s * (w[6 + i] - w[6 + j]) == -1 for w in neutral)


@pytest.fixture(scope="module")
def states_b():
    t, d = f6.MODEL_B
    a5 = f6.a5_of(t)
    orb = f5.shift_model("diagonal", a5, d)
    spec = f5.fa.spectrum(orb)
    return f6.chiral_states("diagonal", a5, d, orb, spec), f6.gaugino_weight(orb, spec)


@SLOW
def test_r1155_couplings(states_b):
    st, s = states_b
    t, d = f6.MODEL_B
    a5 = f6.a5_of(t)
    y = list(Y3)
    # listed helicity states are the conjugate SM (orientation -1)
    top = [(-1, True, Fr(-1, 6)), (1, False, Fr(2, 3)), (0, True, Fr(-1, 2))]
    bot = [(-1, True, Fr(-1, 6)), (1, False, Fr(-1, 3)), (0, True, Fr(1, 2))]
    tau = [(0, True, Fr(1, 2)), (0, False, Fr(-1)), (0, True, Fr(-1, 2))]
    sing = f6.y_neutral_singlets(st, y, a5, s)
    c = Counter(sec for sec, _ in f6.trilinear_couplings(st, y, a5, top, s))
    assert c == Counter({(5, 3, 4): 18})
    c4 = Counter(sec for sec, _ in f6.trilinear_couplings(st, y, a5, top, s, extra=sing))
    assert c4[(2, 2, 4, 4)] == 18
    c = Counter(sec for sec, _ in f6.trilinear_couplings(st, y, a5, bot, s))
    assert c == Counter({(2, 4, 0): 18, (5, 4, 3): 6})
    assert not f6.trilinear_couplings(st, y, a5, tau, s)
    assert not f6.trilinear_couplings(st, y, a5, tau, s, extra=sing)
    mass = [(1, True, Fr(1, 6)), (-1, True, Fr(-1, 6)), (0, False, 0)]
    assert not f6.trilinear_couplings(st, y, a5, mass, s)


@SLOW
def test_r1151_model_d_floors():
    t, d = f6.MODEL_D
    a5 = f6.a5_of(t)
    net = f5.full("diagonal", a5, d)["net_content"]
    r = f6.ky_floor(f6.prepare(net, "diagonal", a5, d), 3, bound=Fr(25, 3))
    assert r["complete"] and r["k"] == Fr(25, 3)
    r = f6.ky_floor(f6.prepare(net, "diagonal", a5, d, ["A5@b2"]), 3, bound=Fr(25, 3))
    assert r["complete"] and r["k"] == 3
