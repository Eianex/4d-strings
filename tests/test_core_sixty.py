"""core-60 (R950-R956): the E8 x E8 k_Y = 5/3 point under the literature-rule brackets (< 20 s)."""

import json

import pytest

from strings4d import core_forty as c40
from strings4d import core_sixty as m

T40 = m.c35.ROOT / "tests" / "data" / "core40_tables.json"
T60 = m.c35.ROOT / "tests" / "data" / "core60_tables.json"


@pytest.fixture(scope="module")
def point():
    raw, ff, st = c40.load()
    return raw, ff, st, c40.fields(raw, st)


@pytest.fixture(scope="module")
def tabs():
    o, n = json.loads(T40.read_text()), json.loads(T60.read_text())
    return {"H": o["H"], "R": o["R"], **{k: n[k] for k in ("hmom", "litp", "lit0")}}


def test_r950_rule_bracket_inclusions(point):
    """H subset litp subset hmom and R subset lit0 subset litp on every multiset of (sector,
    plane) keys of the spectrum up to degree 7; the five rules agree on cubics."""
    st = point[2]
    c = m.inclusion_census(st, 7)
    assert c["violations"] == []
    assert c["counts"] == {"H": 218, "R": 10, "hmom": 462, "litp": 378, "lit0": 24}
    cub = m.inclusion_census(st, 3)["counts"]
    assert len(set(cub.values())) == 1


def test_r951_su5_unbreakable_whatever_the_rule(point):
    """R750 is group theory: every SM-singlet Y = 0 weight is an su(5) singlet and Y is in su(5),
    so no coupling rule can let a field vev break SU(5)."""
    raw, ff, st, _ = point
    f = c40.su5_facts(raw, ff, st)
    assert f["candidates"] == 238 and f["su5_singlets"] and f["y_in_su5"]


def test_r952_top_and_ten_sector_robust(point, tabs):
    """Top cubic g T T_a H^a untwisted (literature-exact); mu = Tbar T_a untwisted cubic (exact);
    mu_0 = Tbar T needs degree >= 5 even with H-momentum alone, so mu_0 / mu <~ eps^2 and the
    top-charm bound m_t - m_c <= 2 g |mu_0/mu| |h| keeps the pair degenerate."""
    raw, _, st, fl = point
    cub = c40.cubic_structure(fl, st, raw)
    assert len(cub["up"]) == 6 and len(cub["down"]) == 6
    assert m.untwisted_mass_table(st, fl["Qb"], fl["Q"]) == [[None, 1, 1, 1]]
    for r in ("H", "hmom", "litp"):
        assert tabs[r]["mass_T"] == [[5, 3, 3, 3]]
    assert tabs["lit0"]["mass_T"] == [[None, 3, 3, 3]]


def test_r953_tables_under_brackets(point, tabs):
    """Degree tables: litp only lowers entries (266 of 1108, none at degree 3); doublet = triplet
    tables under every rule; 5 x 5bar structural rank 10 everywhere, 6 of it untwisted (certain)."""
    st, fl = point[2], point[3]
    c = m.compare_tables(tabs["H"], tabs["litp"])
    assert len(c["lower"]) == 266 and c["higher"] == [] and c["same"] == 842
    assert all(x[3] >= 4 for x in c["lower"])
    assert m.compare_tables(tabs["litp"], tabs["hmom"])["higher"] == []
    for r, t in tabs.items():
        assert t["mass_H"] == t["mass_D"], r
        assert c40.structural_rank(t["mass_H"]) == 10, r
    assert c40.structural_rank(m.untwisted_mass_table(st, fl["Hu"], fl["L"])) == 6


def test_r953_r752_direction_same_rank(point):
    """R752 with only the 12 vevs of R683 (6 insertions): rank 6 under H, litp and hmom."""
    st, fl = point[2], point[3]
    v = c40.VevSet(st, c40.R683_SUPPORT, 6)
    for r in ("litp", "hmom"):
        with m.use_rule(r):
            dh = c40.mass_degrees(st, fl["Hu"], fl["L"], v)
            assert dh == c40.mass_degrees(st, fl["db"], fl["d"], v)
        assert c40.structural_rank(dh) == 6


def test_r954_textures_litp(point, tabs):
    """Tropical model with the litp tables: SU(5) vacua keep m_c/m_t = 1 - O(eps^2), m_s/m_b =
    O(1) and O(1) CKM; the split-ten scenario still fails m_u/m_c."""
    raw, _, st, fl = point
    cub = c40.cubic_structure(fl, st, raw)
    md = m.texture_medians(tabs["litp"], cub, eps_list=(0.3, 0.1), seeds=30)
    assert md[0.1]["mc_mt"] > 0.98 and 0.05 < 1 - md[0.3]["mc_mt"] < 0.2
    assert all(0.2 < md[e]["ms_mb"] < 0.6 and md[e]["Vcb"] > 0.3 for e in md)
    sp = m.texture_medians(tabs["litp"], cub, eps_list=(0.1,), seeds=30, split=True)[0.1]
    assert sp["mc_mt"] < 0.01 and sp["mu_mt"] / sp["mc_mt"] > 0.1


def test_r955_p50_cubics_unchanged():
    for name, up, dn in (("P50a", {"T1 T1 T4": 4, "T3 T3 U2": 2}, {"T1 T2 T3": 8}),
                         ("P50b", {"T1 T1 T4": 6, "T3 T3 U2": 2}, {"T1 T2 T3": 8})):
        c = m.p50_cubics(name)
        assert c["H"]["up"] == c["lit"]["up"] and c["H"]["down"] == c["lit"]["down"]
        assert c["lit"]["up_sectors"] == up and c["lit"]["down_sectors"] == dn


def test_r956_e7_vacua_still_flat():
    """R551 / R553 vacua of the E7 point: F-flat to degree 8 by absence under every rule."""
    assert all(v == [] for v in m.e7_vacua_flat(8).values())
