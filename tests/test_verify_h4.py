"""Independent checks of R220/R219 (notes/verify-h4.md, R265-R269). Does not use core_h4."""

from fractions import Fraction as F

import sympy as sp

from strings4d import verify_h4 as v


def test_lattice_even_unimodular_and_frame():
    c = v.lattice_checks()
    assert c["integral"] and c["even"] and c["det"] == 1 and c["signature"] == (22, 6)
    assert c["g_integral"] and c["g_isometry"] and c["g_order"] == 6
    x = sp.symbols("x")
    assert sp.expand(c["charpoly"] - (x - 1) ** 8 * (x + 1) ** 10 * (x**2 - x + 1) ** 5) == 0
    assert v.left_frame() == {1: 1, 2: 7, 3: -3, 6: 3}
    assert sum(d * m for d, m in v.left_frame().items()) == 24


def test_level_matching_and_degeneracies():
    rows = v.sector_checks()
    assert all(r["vacuum_ok"] and r["momentum_ok"] and r["spin_ok"] for r in rows)
    assert [r["E_L"] for r in rows] == [F(-1, 6), F(-2, 3), 0, F(-2, 3), F(-1, 6)]
    assert [r["D_sq"] for r in rows] == [16, 1, 16384, 1, 16]


def test_rigid_part_rootless_and_no_u():
    r = v.rigid_checks()
    assert r["rank_phi2"] == 10 and r["det_phi2"] == 15552 and r["rank_phi3"] == 0
    assert r["phi2_roots"] == 0 and r["phi2_norms_le_4"] == [4]
    u = v.no_u_in_fixed()
    assert u["signature"] == (6, 2) and u["det"] == 64 and u["no_U"]
    m = v.theta2_momenta()
    assert m["count_4_3"] == 78 and m["min"] == F(4, 3)


def test_r219_phi6_determinant():
    for name in ("4d", "6d"):
        d = v.phi6_det(name)
        assert d["rank_phi6"] == 8 and d["det_phi6"] == 1296 and not d["symmetric_t4_possible"]


def test_twisted_traces_by_modular_transformation():
    expect = {(1, 0): 24, (2, 3): 6, (3, 1): -8, (3, 2): -8}
    for (k, l), val in expect.items():  # noqa: E741
        z, _ = v.massless_trace(k, l, m_pts=48, y=1.2)
        assert abs(z - val) < 0.05
    z30, _ = v.massless_trace(3, 0, base=3, m_pts=48, y=1.2)
    assert abs(z30 - 256) < 0.5
    # invariant bosonic states per sector -> hypermultiplets
    th = 6 * 24 // 6
    th2 = (3 * 174 + 3 * 6) // 6
    th3 = (2 * 256 + 4 * (-8)) // 6
    assert (th, th2, th3) == (24, 90, 80)
    assert 3 + (2 * th + 2 * th2 + th3) // 4 == 80
