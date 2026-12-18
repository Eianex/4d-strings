"""core-50 (R850-R855): exhaustive Z6-II shift classes of Spin(32)/Z2 and the completed
three-family scan; every three-family model found is P47. Fast (< 20 s): the classification
and one model live, the stored scan summary (scripts/core50_scan.py, scripts/core50_analyze.py
regenerate it) for the rest."""

import hashlib
import json
import random
from collections import Counter
from fractions import Fraction as Fr
from pathlib import Path

from strings4d import core_fifty as c
from strings4d import core_fortynine as c49
from strings4d import core_fortyseven as c47

DATA = json.loads((Path(__file__).parent / "data" / "core50_scan.json").read_text())
P47_SHA = json.loads((Path(__file__).parent / "data" / "core49_reports.json").read_text())[
    "reports"][0]["fingerprint_sha256"]


def test_r850_shift_classes_exhaustive():
    cl = c.shift_classes()
    assert len(cl) == 75
    assert Counter(x["d"] for x in cl) == {6: 51, 12: 24}
    assert len({x["canon"] for x in cl}) == 75
    # the canonical form is invariant under Weyl(D16) x Lambda (random words)
    rng = random.Random(50)
    for x in rng.sample(cl, 25):
        for _ in range(4):
            assert c.canonical_shift(c.random_move(x["V"], rng)) == x["canon"]
    # the 56 shift entries of core-47 are 17 of these classes
    old = {c.canonical_shift(V) for fam in (c47.shift_family_integer(), c47.shift_family_half())
           for V, _ in fam}
    assert len(old) == 17 and old <= {x["canon"] for x in cl}
    db = c.diagonal_bases()
    assert len(db) == 22 and len({c.canonical_shift(V) for V, _ in db}) == 20
    assert len(c.general_bases()) == 58


def test_r851_scan_stages():
    s = DATA["summary"]
    assert s["shifts"]["models"] == 20 and s["shifts"]["diags_n15_0"] == 0
    for st in ("w3", "w2s", "g_w3", "g_w2s"):        # one line: never an odd family number
        assert s[st]["three_family"] == 0
        assert all(int(f) % 2 == 0 for f in s[st]["fam"])
    assert s["core47_w3w2b"]["models"] == 565 and s["core47_w3w2b"]["three_family"] == 0
    assert all(v["anomaly_free"] == v["models"] for v in s.values() if v)


P50A = "7318dc855b930a5a7518b76ccb5d23a1e70a4e643f32f9b7863e15f61d92021e"
P50B = "3db8c6e89ebef7906d07463bfb63d35b29239c8cf89d7633294efd8506875e4a"


def test_r852_three_family_hits_by_stage():
    s = DATA["summary"]
    assert {k: v["three_family"] for k, v in s.items() if v and v["three_family"]} == {
        "w2sw2full": 34, "w2s2s": 12, "w3w2s": 4, "w3w2s2s": 1, "g_w3w2s": 2}
    # integer lines only (with or without W): never three families
    for st in ("w3w2full", "g_w3w2full", "core47_w3w2b"):
        assert s[st]["three_family"] == 0
    assert sum(v["models"] for v in s.values() if v) == 7379


def test_r854_three_models_p47_p50a_p50b():
    assert DATA["n_hits"] == 53 and DATA["n_p47"] == 46
    assert DATA["fingerprints"] == {P47_SHA: 46, P50A: 6, P50B: 1}
    by = {}
    for h in DATA["hits"]:
        by.setdefault(h["fingerprint_sha256"], set()).add((h["stage"], h["group"]))
    assert {g for _, g in by[P47_SHA]} == {"A4+A4+A2"}
    assert {st for st, _ in by[P47_SHA]} == {"w2sw2full", "w2s2s"}
    assert by[P50A] == {("w3w2s", "A4+A4+A1"), ("g_w3w2s", "A4+A4+A1"),
                        ("w3w2s2s", "A4+A4+A1")}
    assert by[P50B] == {("w3w2s", "A4+A4+A2")}
    # P47 copies: one column class, the one of P47 itself
    p47 = {"V": [str(x) for x in c47.V47], "W": ["0"] * 16,
           "W5": [str(x) for x in c47.W5_47], "W6": [str(x) for x in c47.W6_47]}
    cls = {json.dumps(h["column_class"]) for h in DATA["hits"]
           if h["fingerprint_sha256"] == P47_SHA}
    assert cls == {json.dumps(list(c.column_class(p47)))}


def test_r855_criteria_new_models():
    for sha, n5, n10, dim, top in ((P50A, 10, 1, 144, {"T1 T1 T4": 30, "T3 T3 U2": 15}),
                                   (P50B, 17, 2, 234, {"T1 T1 T4": 45, "T3 T3 U2": 15})):
        r = DATA["new_reports"][sha]
        assert r["exactly_3_sm_families"] and r["chiral_exotics"] == {}
        assert r["net_sextets"] == 0 and r["pairs_15"] == 0
        assert r["audit"]["free"] == 0 and r["audit"]["triality_violations"] == 0
        assert r["k_Y"] == "10/3" and r["quantised"]
        assert r["adjoint"]["physical_24"] == 1 and r["adjoint"]["fi_sm"]
        assert r["yukawa"]["top"] == top and r["yukawa"]["down"] == {"T1 T2 T3": 40}
        assert r["vector_like"]["pairs"] == {"5+5b": n5, "10+10b": n10, "15+15b": 0, "24": 2}
        assert r["vector_like"]["vector_like_dim"] == dim < 284          # P47: 284
        assert r["sm_index_weights_agree"] and r["gs_max_violation"] < 1e-10
        assert r["gs_universal_ratio"] == [16.666667]
        # unification with vacuum-tied masses: SUSY fine, non-SUSY no better than P47
        assert r["tied_susy"]["dev"] < 0.002
        assert r["tied_nonsusy"]["dev"] > DATA["tied_nonsusy_p47"]["dev"] > 0.17
    assert DATA["new_reports"][P50A]["group"] == "A4+A4+A1"
    assert DATA["new_reports"][P50A]["n_u1"] == 7


def test_r854_live_p50a():
    r = DATA["new_reports"][P50A]["representative"]
    h = next(x for x in DATA["hits"] if x["fingerprint_sha256"] == P50A
             and all(x[k] == r[k] for k in r))
    m = c47.Model(*(tuple(Fr(x) for x in h[k]) for k in ("V", "W", "W5", "W6")))
    assert m.modular()["ok"]
    bl = [(tuple(b[0]), tuple(b[1])) for b in h["blocks"]]
    rec = c47.evaluate(m, bl)
    assert c47.is_candidate(rec) and rec["anomaly_free"] and rec["group"] == "A4+A4+A1"
    d = next(x for x in c47.diag_candidates(m, bl)
             if abs(c47.net(c47.diag_counts(m, x))["fam"]) == 3)
    assert hashlib.sha256(c.fingerprint(m, d).encode()).hexdigest() == P50A
    c47.clear_caches()


def test_r854_live_p47_hit_and_generic_fingerprint():
    h = next(x for x in DATA["hits"] if x["stage"] == "w2sw2full")
    m = c47.Model(*(tuple(Fr(x) for x in h[k]) for k in ("V", "W", "W5", "W6")))
    bl = [(tuple(b[0]), tuple(b[1])) for b in h["blocks"]]
    d = next(x for x in c47.diag_candidates(m, bl)
             if abs(c47.net(c47.diag_counts(m, x))["fam"]) == 3)
    fp = c.fingerprint(m, d)
    assert fp == c49.fingerprint(m, d)          # generic Weyl dimensions = core-49 on SU(3)
    assert hashlib.sha256(fp.encode()).hexdigest() == P47_SHA
    c47.clear_caches()
    assert c.weyl_dim([[2, -1], [-1, 2]], (1, 1)) == 8
    assert c.weyl_dim([[2, -1, 0], [-1, 2, -1], [0, -1, 2]], (0, 1, 0)) == 6
