"""Fast tests for front A-3 (notes/front-a-3.md, R1120-R1127). The full Leech spectrum, its
36-pair closure and the Z6-II benchmark need STRINGS4D_SLOW=1 (about 1 min each)."""
import cmath
import os
from fractions import Fraction as F

import pytest

from strings4d.front_a3 import (
    LatVec,
    _factor_S,
    _factor_T,
    cubic_anomaly,
    e2pi,
    e6_families,
    gauge_bosons,
    leech_model,
    net_chiral,
    spectrum,
    supersymmetries,
    symmetric_model,
    tachyons,
    theta_numeric,
    weyl_fermions,
)

SLOW = pytest.mark.skipif(not os.environ.get("STRINGS4D_SLOW"), reason="slow")
TAU = 0.31 + 1.07j


def test_r1120_theta_rules():
    for al, be in [(F(1, 3), F(1, 6)), (F(1, 2), F(5, 6)), (F(0), F(1, 2)), (F(2, 3), F(1, 4))]:
        for role in "BF":
            pw = -1 if role == "B" else 1
            g, ph = _factor_T(("L", role, 0, al, be))
            assert abs(theta_numeric(al, be, TAU + 1) ** pw
                       - e2pi(ph) * theta_numeric(g[3], g[4], TAU) ** pw) < 1e-12
            g, ph = _factor_S(("L", role, 0, al, be))
            rhs = e2pi(ph) * theta_numeric(g[3], g[4], TAU) ** pw * cmath.sqrt(-1j * TAU) ** pw
            assert abs(theta_numeric(al, be, -1 / TAU) ** pw - rhs) < 1e-12
    assert LatVec  # the lattice S/T rules are exercised by the closure tests below


def test_r1121_z3_benchmark():
    m = symmetric_model("Z3")
    s = spectrum(m)
    assert supersymmetries(m, s) == 1
    assert sum(s[1].values()) == 27 * 72                  # 27 fixed points x (27 + 3 x 3bar)
    assert abs(e6_families(m, s)) == 36                   # chi/2 = 72/2
    assert m.closure_defect() < 1e-10


def test_r1123_leech_g_sector_and_half_sector():
    m = leech_model("102211")
    assert m.lats[1].det == 1728 and m.lats[2].det == 729 and m.lats[3].det == 1024
    g5 = m.sector(5)
    ferm5 = weyl_fermions({5: g5})
    assert sum(ferm5.values()) == 81 and set(ferm5.values()) == {3}   # 3 x 27, D1 = 3
    g3 = m.sector(3)
    net3 = net_chiral(weyl_fermions({3: g3}))
    assert sum(net3.values()) == 9
    # the 9 + 81 net chiral charges are anomaly free (cubic and linear)
    tot = ferm5 + net3
    for x in [(1, 0, 0, 0, 0, 0), (1, 2, -1, 3, 0, 5), (0, 1, 1, 0, -2, 1)]:
        assert cubic_anomaly(tot, x) == 0


@SLOW
def test_r1122_z6ii_benchmark():
    m = symmetric_model("Z6-II")
    s = spectrum(m)
    assert supersymmetries(m, s) == 1
    assert abs(e6_families(m, s)) == 24
    assert tachyons(m) == 0
    assert m.closure_defect() < 1e-10


@SLOW
def test_r1124_leech_full_spectrum_and_closure():
    m = leech_model("102211")
    s = spectrum(m)
    assert supersymmetries(m, s) == 1
    gb = gauge_bosons(s)                                   # only the 6 Cartans of U(1)^6
    assert list(gb) == [0] and sum(gb[0].values()) == 6 and all(not any(q) for q, _ in gb[0])
    assert sum(weyl_fermions(s).values()) == 184
    assert sum(net_chiral(weyl_fermions(s)).values()) == 90
    assert tachyons(m) == 0
    assert m.closure_defect() < 1e-10
