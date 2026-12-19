"""core-47 (R820-R826): the AFIU level-2 SU(5) point through the standard checks, and
Spin(32)/Z2 Z6-II variants with Wilson lines. Fast (< 20 s)."""

from collections import Counter
from fractions import Fraction as Fr

from strings4d import core_fortyseven as c
from strings4d import core_fortysix as c46
from strings4d import core_fortytwo as c42

AFIU = c.Model(c46.AFIU_SHIFT)
D = c.AFIU_DIAG


def test_r825_engine_reproduces_core46_without_wilson_lines():
    mine, ref = Counter(), Counter()
    for s in c.spectrum(AFIU):
        mine[(s["k"], s["p"], s["qs"])] += s["mult"]
    for k in range(6):
        for (x, qs, _), n in c46.sector_states("spin32", c46.AFIU_SHIFT, k).items():
            ref[(k, x, qs)] += n
    assert mine == ref and sum(mine.values()) == 740
    assert c.group_name(AFIU) == "A5+A4+D4" and AFIU.modular()["ok"]
    assert c.anomalies_ok(AFIU)


def test_r820_charge_audit_afiu():
    assert D.gram_ok()
    au = c.charge_audit(AFIU, D)
    assert au["free"] == 0 and au["free_charges"] == {}
    assert au["triality_violations"] == 0 and au["fractional"] == 357
    assert len(c.hidden_centralizer(AFIU, D)) == 24          # SO(8)


def test_r821_quantisation_and_ladder():
    q = c.lattice_quantisation(D)
    assert q["quantised"] and q["k_Y"] == Fr(10, 3)
    assert c42.kmin(2, 2) == Fr(10, 3)                        # floor of the (2, 2) ladder
    assert q["k_Y"] / 2 == Fr(5, 3)                           # sin^2 = 3/8


def test_r822_sextet_index():
    idx = c.sm_index(AFIU, D)
    assert idx == c.sm_from_weights(AFIU, D)
    assert idx[("6b", 1, Fr(2, 3))] == 1                      # one chiral colour sextet
    assert idx[("3b", 2, Fr(-1, 6))] == 4 and idx[("1", 3, Fr(-1))] == 1
    assert not any(k[0] == "6" for k in idx)
    cnt = c.diag_counts(AFIU, D)
    assert c.net(cnt)["n15"] == -1 and c.net(cnt)["fam"] == 3


def test_r823_top_yukawa_allowed():
    y = c.top_yukawa(AFIU, D)
    assert "T3 T3 U2" in y["top"]["patterns"]                 # 10b 10b 5b, theta^3 theta^3 U2
    assert "U1 U2 U3" in y["down"]["patterns"]
    ex = y["top"]["example"]
    assert [e[0] for e in ex] == ["T3", "T3", "U2"]


def test_r824_couplings():
    s = c.gut_scenario(True, 1e3)                             # SUSY, chiral exotics light
    assert s["M_X"] is None and s["landau"] < 1e10
    h = c.gut_scenario(True, 1e40)                            # exotics removed (counterfactual)
    assert 0.105 < h["alpha_s_pred"] < 0.115 and h["M_string"] > h["M_X"]
    p = c.gut_scenario(True, 1e40, b5_above=-3)               # P47: 3 families + 24 + 5 + 5b
    assert p["ok"] and 4.5e17 < p["M_string"] < 5.5e17
    assert c.gut_scenario(True, 1e40, b5_above=30)["M_string"] is None   # all pairs light
    n = c.gut_scenario(False, 1e3)                            # no spacetime SUSY
    assert n["alpha_s_pred"] < 0.08 and not n["ok"]


def test_r825_twisted_sectors_carry_no_bifundamental():
    # an (R, R') of two level-1 SU(5) needs p^2 >= 4/5 + 4/5; Z6-II twisted p^2 <= 2(1 - E0)
    assert max(2 * (1 - c46.vacuum_e0(k)) for k in range(1, 6)) < Fr(8, 5)


def _fr(xs):
    return [Fr(x) for x in xs]


V_A = _fr(["1/6"] * 5 + ["1/3"] * 9 + ["1/2", "0"])
V_B = _fr(["1/6"] * 5 + ["-1/3"] + ["1/3"] * 8 + ["1/2", "0"])
BL_A = [((0, 1, 2, 3, 4), (1,) * 5), (tuple(range(5, 14)), (-1,) * 5 + (1,) * 4)]
BL_B = [((0, 1, 2, 3, 4), (1,) * 5), (tuple(range(5, 14)), (1,) + (-1,) * 4 + (1,) * 4)]


def test_r825_no_wilson_line_always_one_15():
    m = c.Model(V_A)
    rec = c.evaluate(m, [BL_A[0], (BL_A[1][0], (1,) * 9)])
    assert rec["anomaly_free"] and [d["n15"] for d in rec["diags"]] == [-1]


def test_r825_order3_line_removes_the_15():
    W = _fr(["1/3"] * 5 + ["-1/3"] * 5 + ["0"] * 3 + ["1/3", "1/3", "0"])
    m = c.Model(V_A, W=W)
    assert m.modular()["ok"]
    rec = c.evaluate(m, BL_A)
    assert rec["group"] == "A4+A4+A2" and rec["anomaly_free"]
    assert [(d["fam"], d["n15"], d["n24"]) for d in rec["diags"]] == [(0, 0, 2)]
    # the same line with 3 V.W odd is not modular invariant (mod-2 condition) and anomalous
    W_bad = list(W)
    W_bad[13] = -W_bad[13]
    bad = c.Model(V_A, W=W_bad)
    assert not bad.modular()["VW"] and not c.anomalies_ok(bad)


def test_r825_spinorial_order2_line_removes_the_15():
    W5 = _fr(["1/4"] * 6 + ["-1/4"] * 4 + ["-3/4"] * 2 + ["-1/4"] * 4)
    m = c.Model(V_B, W5=W5)
    assert m.modular()["ok"]
    rec = c.evaluate(m, BL_B)
    assert rec["anomaly_free"]
    assert [(d["fam"], d["n15"]) for d in rec["diags"]] == [(2, 0)]


P47 = c.Model(c.V47, W5=c.W5_47, W6=c.W6_47)
BL47 = [((0, 1, 2, 3, 4, 5, 6, 7, 8), (-1,) + (1,) * 8), ((9, 10, 11, 12, 13), (-1,) * 5)]


def test_r825_three_family_point_without_15():
    assert P47.modular()["ok"] and c.anomalies_ok(P47)
    (d,) = c.diag_candidates(P47, BL47)
    rep = c.candidate_report(P47, d)
    assert rep["group"] == "A4+A4+A2"
    nt = rep["net"]
    assert (nt["fam"], nt["n15"], nt["n5"], nt["n24"]) == (3, 0, 3, 2)
    assert rep["sextets"] == 0 and rep["sm_index"] == {
        "1,1,-1": 3, "1,2,1/2": 3, "3,1,-1/3": 3, "3,1,2/3": 3, "3b,2,-1/6": 3}
    assert rep["audit"]["free"] == 0 and rep["quantised"] and rep["k_Y"] == "10/3"
    assert "T3 T3 U2" in rep["top"]


def test_r825_three_family_point_u1_and_fi():
    u = c.u1_anomaly_check(P47)
    assert u["max_violation"] < 1e-9 and len(set(u["mixed_T_over_dim"])) == 1
    assert u["trace_T"] / u["mixed_T_over_dim"][0] == 12          # same GS ratio as AFIU
    (d,) = c.diag_candidates(P47, BL47)
    fi = c.fi_cancellation(P47, d)
    assert fi["feasible"] and [s[0] for s in fi["support"]] == ["T3"]
