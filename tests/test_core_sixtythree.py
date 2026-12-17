"""core-63 (R980-R987): E8 x E8 Z6-II shifts inside the 6A frame (< 20 s)."""

import json
from fractions import Fraction as Fr

import numpy as np

from strings4d import core_fortyseven as c47
from strings4d import core_sixtythree as m

SCAN = json.loads((m.ROOT / "tests" / "data" / "core63_scan.json").read_text())


def test_r980_kac_classes_and_census():
    """27 Kac classes of order | 6 in E8, separated by the adjoint spectrum; 61 modular E8 x E8
    Z6-II classes; 33 pass the 6A energy bound, 20 have P1, 12 (14) are 6A frames at generic T6
    moduli (at the su(3)^3 point); every 6A frame passes the bound; 5 are 6A + P1, 3 of them
    with twisted energies exactly (-1/6, -1/3, -1/2)."""
    assert len(m.kac_labels()) == 27 and m.kac_spectrum_injective()
    for s, r in m.kac_table().items():
        assert m.kac_class_of(r["V"]) == s
    cen = m.shift_class_census()
    rows = cen["rows"]
    assert cen["n"] == 61
    assert sum(r["energy_ok"] for r in rows) == 33
    assert sum(r["p1"] for r in rows) == 20
    assert sum(r["sixa_generic"] for r in rows) == 12
    assert sum(r["sixa_su3"] for r in rows) == 14
    assert all(r["energy_ok"] for r in rows if r["sixa_su3"])
    good = m.sixa_p1_classes()
    assert len(good) == 5 and sum(r["exact"] for r in good) == 3
    assert all(r["sixa_generic"] for r in good if r["exact"])


def test_r981_exact_classes():
    """The three exact 6A + P1 classes: groups and twisted energies (nice representatives)."""
    want = ["A1+A1+D7+D5+U1^2", "A2+E6+E6+U1^2", "A6+D7+U1^3"]
    got = []
    for r in m.sixa_p1_classes()[:3]:
        mod = c47.Model(r["V"], lattice="e8e8")
        assert mod.modular()["ok"]
        assert m.energies(r["V"][:8], r["V"][8:]) == m.BOUNDS
        from strings4d import core_fiftyseven as c57
        got.append(c57.group_label(mod))
    assert sorted(got) == want


def test_r982_tits_lifts_known_cases():
    """Kac's theorems as controls: the lift of the regular order-6 element (Coxeter^5) is
    conjugate to exp(2 pi i rho/6); the lift of -1 (Coxeter^15) is the Spin(16) involution."""
    A = m.adjoint()
    simple = [A.index[tuple(int(i == j) for j in range(8))] for i in range(8)]
    r = m.lift_kac_classes(simple, 5)
    rho = tuple(sum(w[i] for w in m.fundamental_weights()) for i in range(8))
    assert r["eig"] == (0, 0, 0, 4)
    assert r["kac"] == {m.kac_class_of(tuple(x / 6 for x in rho))}
    assert m.lift_kac_classes(simple, 15)["kac"] == {(0, 3, 0, 0, 0, 0, 0, 0, 0)}


def test_r982_lift_table_saturated_and_consistent():
    """Stored lift table: 40 W(E8) signatures of order | 6 (37 shapes), each with an order-|6
    lift; no reachable (class, shape) violates the twisted-weight bound h(kV) >= 1/3 + E_k."""
    d = m.lifts_data()
    assert len(d["classes"]) == 40
    assert len({c["shape"] for c in d["classes"]}) == 37
    assert all(any(r["has_lift"] for r in c["reps"]) for c in d["classes"])
    assert m.frame_consistency() == []
    # recompute one class with a small fixed space (a1 = 0) from scratch
    c = next(c for c in d["classes"] if c["eig"][0] == 0)
    rep = c["reps"][0]
    got = m.lift_kac_classes(tuple(rep["word"]), rep["power"])
    assert sorted(list(k) for k in got["kac"]) == rep["kac"]


def test_r984_scan_counts():
    """Wilson-line scan statistics per class (stored) and the W stage of class 1 recomputed."""
    st = SCAN["stats"]
    assert set(st) == {str(i) for i in range(5)}
    V = m.sixa_p1_classes()[1]["V"]
    v = m._u12(V)
    n = n6 = 0
    for W in m.line_options_e8(V, [], 3):
        w = m._u12(W)
        if (3 * (v @ w)) % 288 or (3 * (w @ w)) % 288:
            continue
        n += 1
        n6 += all(m._local_sixa_u(tuple(v + j * w), "su3^3") for j in (1, 2))
    assert (n, n6) == (st["1"]["w3_mod"], st["1"]["w3_6a"])


def test_r985_recompute_stored_models():
    """Two stored models with a three-family SU(5)_1 block, recomputed from scratch."""
    picks = [r for r in SCAN["models"] if any(x["fam"] == 3 for x in r["gut1"])][:2]
    assert picks
    for r in picks:
        V, W, W5, W6 = (tuple(Fr(x) for x in r[k]) for k in ("V", "W", "W5", "W6"))
        new = m.evaluate(V, W, W5, W6)
        for k in ("group", "anomaly_free", "E_L", "gut1", "sm", "local_6a_generic"):
            assert new[k] == r[k], k


def test_r985_summary():
    """No class gives three SM families (SU(5)-type Y, colour and weak as separate unbroken
    factors); three-family SU(5)_1 blocks exist (unbreakable without an adjoint)."""
    tot3 = sum(c["summary"]["sm_three_family"] for c in SCAN["classes"])
    assert tot3 == 0
    assert sum(c["summary"]["gut1_fam3_clean"] for c in SCAN["classes"]) > 0
    assert all(c["summary"]["anomaly_free"] == c["summary"]["models"] for c in SCAN["classes"])
    assert [c["survivors"] for c in SCAN["classes"]] == [1823, 748, 1364, 8288, 3147]
    assert all(c["evaluated"] == c["survivors"] for c in SCAN["classes"])
    assert sum(c["summary"]["gut1_fam3_clean"] for c in SCAN["classes"]) == 592
    assert max(max(c["summary"]["sm_exact_families"]) for c in SCAN["classes"]) == 2


def test_r986_flipped_and_core57_recheck():
    """Flipped SU(5) readings: none clean with three families; core-57 recheck: readings double,
    max |Q index| stays 1."""
    f = SCAN["flipped"]
    assert f["models"] == 531 and f["clean_three_family"] == 0
    assert set(f["candidates_by_fam_exotic"]) == {"None:True"}
    r = SCAN["recheck57"]
    assert r["sixa"]["old"]["readings"] == 48 and r["sixa"]["new"]["readings"] == 96
    assert r["sixa"]["new"]["max_q"] == 1 and r["completions"]["new"]["max_q"] == 1
    _ = np
