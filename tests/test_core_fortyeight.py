"""core-48 (R830-R835): the vacuum of the three-family level-2 SU(5) point P47. Fast (< 20 s)."""

from collections import Counter
from fractions import Fraction as Fr

from strings4d import core_fortyeight as m

# the vacua of R832 (MILP over the singlet vevs): V9 F-flat through order 7, V12 through order 5
V9 = [10, 25, 26, 32, 33, 49, 53, 75, 90]
V12 = [11, 12, 13, 21, 30, 31, 36, 50, 53, 60, 74, 84]


def test_r830_fields_and_minimal_vacuum():
    fs = m.fields()
    tot = Counter()
    for f in fs:
        tot.update(f.su5)
    assert (tot["5"], tot["5b"], tot["10"], tot["10b"], tot["24"]) == (23, 20, 3, 6, 2)
    vf = m.vev_fields()
    assert vf["Phi"].sector == vf["Phibar"].sector == "U3"
    assert [f.sector for f in vf["S0"]] == ["T3", "T3"]
    assert {f.pclass for f in vf["S0"]} == {"o", "n"}
    assert vf["s0"] == tuple(-t / 12 for t in vf["T"])
    # every vev field has plane-2 R-charge 0: no pure-vev term at any order
    assert {f.R[1] for f in [vf["Phi"], vf["Phibar"], *vf["S0"]]} == {Fr(0)}
    S = vf["S0"][0]
    for k in range(1, 8):
        for p in range(0, 4):
            fsx = [vf["Phi"]] * p + [vf["Phibar"]] * p + [S] * k
            if len(fsx) >= 3:
                assert not m.rules_ok(fsx, "H") and not m.rules_ok(fsx, "R")
    df = m.d_flat([S.idx])
    assert df["feasible"] and df["n"][S.idx] == 12.0


def test_r831_minimal_vacuum_masses_and_up_texture():
    r = m.minimal_vacuum_report(dmax=2)
    assert r["vev_R2"] == ["0"] and r["F_terms"] == [] and r["vev_invariants"] == 0
    assert (r["pairs"], r["rank"], r["light_pairs"]) == (23, 11, 12)
    # renormalisable up type 10b 10b 5b: theta^3 theta^3 U2 only diagonal in the plane-1 copies
    up = {(a, b, c) for _, a, b, c in m.cubic_couplings(("10b", "10b", "5b"))}
    assert (47, 47, 4) in up and (48, 48, 4) in up and (47, 48, 4) not in up
    assert r["up_degenerate_o_n"] == 1
    t1 = sorted((a, b, c) for a, b, c in up if a in (14, 24, 34))
    assert len(t1) == 12        # theta theta theta^4: Z3 rule j1 + j2 + j3 = 0 mod 3, o and n


def test_r832_vacuum_v9_flat_to_order_7():
    v = m.check_vacuum(V9, dmax=7)
    assert v["d_flat"]["feasible"]
    assert v["n_invariants"] == 0 and v["min_F_order"] == 8
    rk = v["rank_by_order"]
    assert (rk[3], rk[4], rk[6], rk[8]) == (11, 14, 20, 23)
    assert v["rank_by_rep"][6] == {"5": 20, "10": 0}
    cs = m.component_structure([82], dmax=2)                  # minimal vacuum: 17 pairs
    assert len(cs["same"]) == 17 and all(cs["same"].values())   # doublet = triplet entry


def test_r832_vacuum_v12_masses_at_order_6():
    v = m.check_vacuum(V12, dmax=6)
    assert v["d_flat"]["feasible"]
    assert v["min_invariant_order"] == 6 and v["min_F_order"] == 6
    rk = v["rank_by_order"]
    assert (rk[3], rk[4], rk[5], rk[6]) == (11, 14, 14, 23)
    # the theta^3 10 (#54) pairs with both plane-1 copies of the theta^3 10b (#47, #48) at
    # order 6: one combination becomes heavy, the other keeps the theta^3 theta^3 U2 coupling
    mo = v["mass_order"]
    assert mo[(54, 47)] == mo[(54, 48)] == 6
