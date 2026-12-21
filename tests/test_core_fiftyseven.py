"""core-57 (R920-R925): three-family search on the 6A Spin(32)/Z2 class V* (< 20 s)."""

import json
from collections import Counter
from fractions import Fraction as Fr

from strings4d import core_fiftyseven as m
from strings4d import core_fiftysix as c56
from strings4d import core_fortyseven as c47

DATA = json.loads(m.DATA.read_text())
Z = m.ZERO16


def test_r920_vstar_and_sixa_classes():
    vs = c47.Model(m.VSTAR)
    assert vs.modular()["ok"] and m.frame_ok(vs) and m.energy_ok(vs)
    assert m.energies(vs) == m.BOUNDS
    assert m._canon(m.VSTAR) == m.VSTAR_CLASS
    assert m.group_label(vs) == "A6+D7+U1^3"
    # the 7 stored 6A classes are the R914 census (shape_reaches on the 75 classes)
    cen = c56.shift_class_census()
    assert {r["canon"] for r in cen["rows"] if r["sixa_generic"]} == m.SIXA_CLASSES


def test_r920_single_line_enumeration():
    """Every single line class on V*: order 3 (11664 residue classes, 368 modular, 36 6A),
    order 2 integer (256, 4 surviving incl. W = 0) and spinorial (256, none)."""
    out = {}
    for kind in ("w3", "w2", "w2s"):
        c = Counter()
        for w in m.line_options(m.VSTAR, [], kind):
            args = (w, Z, Z) if kind == "w3" else (Z, w, Z)
            mod = m.fast_modular(m.VSTAR, *args)
            c["all"] += 1
            c["modular"] += mod
            c["6A"] += mod and m.prefilter(c47.Model(m.VSTAR, *args)) is None
        out[kind] = dict(c)
    assert out == {"w3": {"all": 11664, "modular": 368, "6A": 36},
                   "w2": {"all": 256, "modular": 12, "6A": 4},
                   "w2s": {"all": 256, "modular": 16, "6A": 0}}


def test_r920_fast_modular_matches_core47():
    ws = list(m.line_options(m.VSTAR, [], "w3"))[::389]
    w2 = list(m.line_options(m.VSTAR, [], "w2"))[::9] + list(
        m.line_options(m.VSTAR, [], "w2s"))[::9]
    for W in ws:
        for a in w2[::4]:
            for b in w2[1::6]:
                assert m.fast_modular(m.VSTAR, W, a, b) == \
                    c47.Model(m.VSTAR, W, a, b).modular()["ok"]


def test_r921_scan_counts():
    rows = DATA["models"]
    st = DATA["stats"]
    assert st["models"] == len(rows) == 138
    s = m.summary(rows)
    assert s == DATA["summary"]
    assert s["anomaly_free"] == 138 and s["three_family"] == 0
    assert s["max_gut1_fam"] == 2 and s["l2_candidates"] == 0
    assert s["sm_by_abs_q"] == {"1": 48} and s["sm_exact_families"] == 0
    # every local theta twist of every stored model is a 6A frame and P1 holds
    for r in rows[::23]:
        mod = m.model_of(r)
        assert m.prefilter(mod) is None
        assert [str(x) for x in m.energies(mod).values()] == r["E_L"]


def test_r922_recompute_sample():
    """Recompute two stored models: V* alone (SU(5) in SU(7): 2 families) and the first model
    with a level-1 SM embedding (|Q index| 1, exotics, anomalous Y)."""
    vs = m.evaluate(c47.Model(m.VSTAR))
    assert vs["sm"] == [] and vs["l2"] == []
    assert sorted(x["fam"] for x in vs["gut1"]) == [0, 2]
    r = next(x for x in DATA["models"] if x["sm"])
    rec = m.evaluate(m.model_of(r))
    assert m.compact(rec) == r
    assert all(x["y_dot_T"] != "0" and x["fam"] is None for x in rec["sm"])
    e = m.sm_embeddings(m.model_of(r))[0]
    assert m.charge_quantised(e) and 2 * c47.dot(e.y, e.y) == Fr(5, 3)


def test_r923_all_sm_hypercharges_anomalous():
    ys = [x["y_dot_T"] for r in DATA["models"] for x in r["sm"]]
    assert len(ys) == 48 and all(y != "0" for y in ys)


def test_r924_energy_comparison():
    """Energy bound only (W + one order-2 line): 2513 models, 16 with a three-family SU(5)_1
    (V* + spinorial W5, SU(7) x SU(7) or SU(7) x SU(6), 6/12 local 6A twists, exact 6A energies,
    P1 at all 12 points); a second line W6 never breaks that SU(5) to a three-family SM."""
    e = json.loads((m.ROOT / "tests" / "data" / "core57_energy.json").read_text())
    s = e["summary"]
    assert (s["models"], s["anomaly_free"], s["three_family"]) == (2513, 2513, 0)
    assert s["models_gut1_fam3"] == 16 and s["l2_candidates"] == 0
    assert s["sm_exact_families"] == 38                     # 19 models x (reading, conjugate)
    assert e["stats"]["models"] == 2513
    assert len(e["fam3"]) == 16
    assert Counter(r["group"] for r in e["fam3"]) == {"A6+A6+U1^4": 8, "A6+A5+U1^5": 8}
    for r in e["fam3"]:
        assert all(x == "0" for x in r["W"]) and r["local_6a"] == 6 and r["p1_points"] == 12
        assert r["E_L"] == ["-1/6", "-1/3", "-1/2"]
        assert any(x["fam"] == 3 and x["n15"] == 0 and not x["other"] for x in r["gut1"])
    c = e["completions_summary"]
    assert (c["models"], c["three_family"], c["sm_exact_families"]) == (250, 0, 0)
    assert max(int(k) for k in c["sm_by_abs_q"]) == 1
    assert {r["local_6a"] for r in e["completions"]} == {3, 6}
    # recompute one of the 16
    r = e["fam3"][0]
    mod = m.model_of(r)
    assert m.energy_ok(mod) and not m.frame_ok(mod) and m.local_6a_count(mod) == 6
    assert [x["fam"] for x in m.su5_level1(mod)] == [x["fam"] for x in r["gut1"]]


def test_r925_reference_unification():
    ref = m.reference_unification()
    assert abs(ref["susy"]["sin2"] - 0.2155) < 1e-3 and abs(ref["susy"]["alpha_s"] - 0.210) < 2e-3
    assert 0.9e13 < ref["nonsusy"]["m12"] < 1.1e13
    assert abs(ref["nonsusy"]["gap3"] + 5.58) < 0.01
