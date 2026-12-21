"""Tests for R770-R775 (notes/core-42.md): colour and su(2)_L at level > 1.

Fast (a few seconds): the ladder is arithmetic; the scan results are read from
tests/data/core42_levels.json and the hits are re-verified exactly from the stored reduced
problems (metric, fixed rows and the SM-candidate multiplets)."""

from fractions import Fraction as F

from strings4d import core_fortytwo as m
from strings4d import core_thirty as c30
from strings4d import core_thirtyeight as c38
from strings4d import core_thirtyone as c31


def test_r770_level_ladder():
    """h_J = k3/3 + k2/4 + k_Y/4 in Z; level 1 gives R720 (5/3 + 4m); the table for
    k in {1, 2, 3, 4, 6}; the floor vector is a root only at (1, 1), (1, 2), (2, 1); with hidden
    glue the R730 table is recovered at level 1 and the su(2)_3 current (h = 3/4) of core-38."""
    t = {(r["k3"], r["k2"]): r for r in m.level_table()}
    assert t[(1, 1)]["kmin"] == F(5, 3) and t[(1, 1)]["root"]
    want = {(1, 2): F(2, 3), (1, 3): F(11, 3), (1, 4): F(8, 3), (1, 6): F(2, 3),
            (2, 1): F(1, 3), (2, 2): F(10, 3), (2, 3): F(7, 3), (2, 4): F(4, 3), (2, 6): F(10, 3),
            (3, 1): F(3), (3, 2): F(2), (3, 3): F(1), (3, 4): F(4), (3, 6): F(2),
            (4, 1): F(5, 3), (6, 6): F(2)}
    assert all(t[k]["kmin"] == v for k, v in want.items())
    assert {k for k, r in t.items() if r["root"]} == {(1, 1), (1, 2), (2, 1)}
    for k3, k2 in t:
        assert all(m.h_j(k3, k2, k).denominator == 1 for k in m.ladder(k3, k2, F(40)))
    # level 1 with glue = R730
    for h in (F(0), F(1, 4), F(1, 3), F(3, 8), F(3, 4), F(13, 12)):
        assert m.kmin(1, 1, h) == c38.kmin(h)
    # Lean table (6 k_min)
    lean = {(1, 1): 10, (1, 2): 4, (1, 3): 22, (1, 4): 16, (1, 6): 4, (2, 1): 2, (2, 2): 20,
            (2, 3): 14, (2, 4): 8, (2, 6): 20, (3, 1): 18, (3, 2): 12, (3, 3): 6, (3, 4): 24,
            (3, 6): 12, (4, 1): 10, (4, 2): 4, (4, 3): 22, (4, 4): 16, (4, 6): 4, (6, 1): 18,
            (6, 2): 12, (6, 3): 6, (6, 4): 24, (6, 6): 12}
    assert all(6 * t[k]["kmin"] == v for k, v in lean.items())


def test_r771_windows():
    """Literal window: only (1, 1), (4, 1) at 5/3 and (2, 4) at 4/3. Normalised window
    (k_Y / k2): 5/3 for every equal-level pair (k <= 9), plus 4/3 at (2, 4) and 13/9 at
    (1, 6), (4, 6)."""
    t = {(r["k3"], r["k2"]): r for r in m.level_table()}
    raw = {k: r["raw_window"] for k, r in t.items() if r["raw_window"]}
    assert raw == {(1, 1): [F(5, 3)], (4, 1): [F(5, 3)], (2, 4): [F(4, 3)]}
    odd = {k: r["norm_window"] for k, r in t.items() if r["norm_window"]
           and r["norm_window"] != [F(5, 3)]}
    assert odd == {(2, 4): [F(4, 3)], (1, 6): [F(13, 9)], (4, 6): [F(13, 9)]}
    assert all(t[(k, k)]["norm_window"] == [F(5, 3)] for k in m.LEVELS)
    assert m.equal_level_only_5_3(9)


def test_r771_earlier_records_on_the_ladder():
    """Earlier higher-level records: off the ladder means fractional charges (free or confined),
    as was found. core-23 R461 (su(3)_2 colour, k_Y = 7/3) needs glue h = 1/2 (R462: half-integer
    colour singlets); core-29 R591 diagonal su(2)_L level 2 at 5/3 needs h = 3/4 (fractional
    charges recorded); core-31 R612 level-4 diagonal at 5/3 needs h = 1/4."""
    def need(k3, k2, ky):
        return (-m.h_j(k3, k2, ky)) % 1
    assert need(2, 1, F(7, 3)) == F(1, 2)
    assert need(1, 2, F(5, 3)) == F(3, 4)
    assert need(1, 4, F(5, 3)) == F(1, 4)
    assert need(1, 1, F(5, 3)) == 0


def _pt(rec):
    pt = c30.Point(rec["name"], [[F(x) for x in r] for r in rec["metric"]])
    pt.fixed = [tuple(F(x) for x in r) for r in rec["fixed"]]
    pt.mults = [(tuple(hw), nl, tuple(F(x) for x in r), mult)
                for hw, nl, r, mult in rec["mults"]]
    return pt


def test_r772_scan_summary():
    """Every frozen census point (77) and the four balanced points: all higher-level embeddings
    and both readings. Colour at level 2 (su(3)_2 factors, the short-root su(3) of sp(6)) never
    has three quark doublets; three families appear only with colour at level 1 and su(2)_L =
    su(2)_3."""
    d = m.load_data()
    rows = d["scan"]
    assert len({r["point"] for r in rows} | set(d["no_higher_level"])) == d["n_points"] == 81
    lev2 = [r for r in rows if r["k3"] != "1"]
    assert len(lev2) == 254 and all(r["structural"] for r in lev2)
    # census classes: not a single quark doublet; balanced points: at most 2, except one reading
    # of A2 + D4 + E6 + E8 with (k3, k2) = (2, 4) that has 6 Q but only 2 antitriplets
    assert all(r["max_index"]["Q"] == 0 for r in lev2 if r["point"].startswith("c"))
    many = [r for r in lev2 if r["max_index"]["Q"] >= 3]
    assert [(r["point"], r["k2"], r["max_index"]["u"]) for r in many] == [("A2+D4+E6+E8", "4", 2)]
    # su(2)_L at level 2 (colour level 1): never three families
    assert all(r["structural"] for r in rows if (r["k3"], r["k2"]) == ("1", "2"))
    fam = [r for r in rows if r.get("floor3") is not None]
    assert {(r["k3"], r["k2"]) for r in fam} == {("1", "3")}
    win = sorted([r["point"], r["floor3"]] for r in fam if F(r["floor3"]) <= F(17, 10))
    assert win == d["window_hits"] == [[c, "5/3"] for c in ("c104", "c108", "c57", "c61", "c76",
                                                             "c84")]


def test_r773_hits_exact():
    """The window hits (c57, c61, c76, c84, c104, c108; colour in su(4)_1, su(2)_L = su(2)_3):
    exact floor 5/3 with index 4 for all five SM types; Y = T3 of a level-1 su(2) (k = 1) +
    (B - L)/2 in su(4)_1 (k = 2/3), not SU(5)-like; h_J = 3/2 so the charges need hidden glue of
    weight 1/2, and the audit finds exactly one centre element of that weight (su(2)_2 doublet;
    two su(2)_1 doublets; su(4)_1 class 2; so(8)_1; sp(4)_1), giving h_J = 2."""
    d = m.load_data()
    assert len(d["hits"]) == 6
    for rec in d["hits"]:
        pt = _pt(rec["problem"])
        v = c30.verify(pt, [(i, F(y)) for i, y in rec["S"]])
        assert v["exact"] == F(5, 3) and v["attained"]
        assert v["index"] == {t: 4 for t in c30.TYPES}
        assert rec["parts"] == {"su(4)": "2/3", "su(2)_1": "1", "u(1)": "0"}
        assert m.h_j(1, 3, F(5, 3)) == F(3, 2)
        assert rec["glue_h"] == "1/2" and rec["n_elements"] == 1
        assert (m.h_j(1, 3, F(5, 3)) + F(rec["glue_h"])).denominator == 1
        assert rec["bl"]["pos"] > 0 and rec["bl"]["neg"] > 0     # no R593 obstruction


def test_r774_couplings_level3():
    """su(2)_L at level 3 with k_Y = 5/3: sin^2 theta_W(M_string) = 3 / (3 + 5/3) = 9/14; one-loop
    running without thresholds gives sin^2 theta_W(M_Z) = 0.34 (MSSM) to 0.40 (SM) and no
    perturbative alpha_s, against 0.231 and 0.118 measured; level 1 gives 0.215 (MSSM)."""
    assert F(3) / (3 + F(5, 3)) == F(9, 14)
    a = c31.levels_running(5 / 3, 3, 1, susy=True)
    b = c31.levels_running(5 / 3, 3, 1, susy=False)
    assert 0.33 < a["sin2"] < 0.35 and 0.39 < b["sin2"] < 0.40
    assert not a["alpha_s"] > 0 and not b["alpha_s"] > 0
    c = c31.levels_running(5 / 3, 1, 1, susy=True)
    assert abs(c["sin2"] - 0.2152) < 1e-3
