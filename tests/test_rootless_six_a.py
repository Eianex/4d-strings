"""Tests for src/strings4d/rootless_six_a.py (notes/rootless-6a.md, R185-R189)."""

from fractions import Fraction as F

import sympy as sp

from strings4d import rootless_six_a as r


def test_blocks_are_automorphisms_and_twisted_blocks_rootless():
    for name, (g, rot) in r.blocks().items():
        assert r.is_automorphism(g, rot), name
    assert r.count_short(r.blocks()["K2"][0], 2) == 0  # D4(3): minimum 6
    assert r.count_short(r.blocks()["K3"][0], 2) == 0  # A2 x D4: minimum 4
    assert r.count_short(r.blocks()["K3"][0], 4) == 72


def test_rotation_model_is_even_self_dual_with_6a_left_and_right_rotation():
    c = r.lattice_checks()
    assert c["integral"] and c["even"] and c["g_integral"] and c["g_isometry"]
    assert c["det"] == 1 and c["signature"] == (22, 6) and c["order"] == 6
    x = sp.symbols("x")
    expected = (x - 1) ** 8 * (x + 1) ** 4 * (x**2 - x + 1) ** 4 * (x**2 + x + 1) ** 4
    assert sp.expand(c["charpoly"] - expected) == 0
    # left on 22 = (x-1)^6 (x+1)^4 Phi3^4 Phi6^2 = (x^2-1)^2 (x^3-1)^2 (x^6-1)^2 (shape 6A);
    # right on 6 = (x-1)^2 Phi6^2: G6 = A2 x (U + U(2)) carries Phi6^4 with signature (4, 4).
    assert r.signature(r.blocks()["G6"][0]) == (4, 4)
    assert r.signature(r.blocks()["G1"][0]) == (6, 2)


def test_rotation_model_level_matching_and_nsv():
    rows = r.level_matching_table()
    assert all(x["vacuum_ok"] and x["fermion_classes_ok"] and x["momenta_ok"] for x in rows)
    assert [x["E_L"] for x in rows] == [F(-1, 6), F(-1, 3), F(-1, 2), F(-1, 3), F(-1, 6)]
    assert [x["D2"] for x in rows] == [4, 1, 64, 1, 4]  # D_k = 2, 1, 8, 1, 2
    assert r.even_power_ok()


def test_rotation_model_twisted_part_has_no_roots():
    t = r.twisted_part_gram()
    assert t.shape == (12, 12) and abs(t.det()) == 324 * 1296  # exactly K2 + K3
    assert r.count_short(t, 2) == 0


def test_rotation_model_twisted_massless_left_states():
    m = r.twisted_massless_left()
    assert (m[1]["oscillators"], m[1]["momenta"]) == (2, 0)
    assert (m[2]["oscillators"], m[2]["momenta"]) == (6, 24)
    assert (m[3]["oscillators"], m[3]["momenta"]) == (8, 0)


def test_chl_z6_on_leech():
    c = r.chl_checks()
    assert c["frame"] == r.FRAME_6A
    assert c["leech_det"] == 1 and c["leech_roots"] == 0
    assert c["coinvariant_rank"] == 16 and c["coinvariant_roots"] == 0
    assert (c["fixed_rank"], c["fixed_det"]) == (8, 1296)
    assert c["lift_order_6"] and c["perm_is_isometry"]
    for row in c["sectors"]:
        assert row["D2"] == 1 and row["vacuum_ok"] and row["momenta_ok"]
    assert r.fixed_disc_length() == {2: 4, 3: 4}  # 16 >= 3 + 4: U's split off (Nikulin)


def test_m1_is_the_weight_one_twining_trace():
    assert [r.twining_weight_one(r.FRAME_6A, k) for k in range(1, 7)] == [2, 6, 8, 6, 2, 24]


def test_mixed_roots_only_from_the_minus_one_eigenspace():
    assert r.coinvariant_dual_min() == 1
    d = r.coinvariant_dual_minimal()
    assert d["count"] == 12
    assert d["orbits"] == {(1, -1, 1, -1, 1, -1)}  # g a = -a for every one of them
    assert d["gram"].rank() == 4
