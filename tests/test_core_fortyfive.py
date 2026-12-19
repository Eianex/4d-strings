"""core-45 (R800-R805): fast checks of the frame enumeration tools and of the stored results.

Only stored data (tests/data/core45.json, tests/data/core45_balanced.json) and small exact
computations; the class spectra themselves take minutes (scripts/core45_frames.py).
"""

from __future__ import annotations

import itertools
import json
import random
from fractions import Fraction
from pathlib import Path

import numpy as np
import pytest

from strings4d import core_fortyfive as m45

F = Fraction
DATA = Path(__file__).parent / "data"


def _load(name):
    p = DATA / name
    if not p.exists():
        pytest.skip(f"{name} not stored")
    return json.loads(p.read_text())


def test_solve_mod_matches_brute_force():
    rng = random.Random(45)
    for _ in range(12):
        r, m = rng.randint(1, 3), rng.randint(1, 4)
        a = [[rng.randint(-5, 5) for _ in range(r)] for _ in range(m)]
        c = [rng.randint(0, 11) for _ in range(m)]
        brute = sorted(x for x in itertools.product(range(12), repeat=r)
                       if all(sum(p * q for p, q in zip(row, x, strict=True)) % 12 == ci % 12
                              for row, ci in zip(a, c, strict=True)))
        assert m45._solve_mod(a, c, 12) == brute
        assert len(m45._solve_mod(a, c, 6)) == m45._count_mod(a, [x % 6 for x in c], 6)
        c6 = [ci % 6 for ci in c]
        brute6 = [x for x in itertools.product(range(6), repeat=r)
                  if all(sum(p * q for p, q in zip(row, x, strict=True)) % 6 == ci
                         for row, ci in zip(a, c6, strict=True))]
        assert m45._count_mod(a, c6, 6) == len(brute6)


def test_snap_simplest_rational():
    assert m45.snap(4.222222318989954 + 1.8e-7j) == F(38, 9)
    assert m45.snap(1.000000049151365, 1000) == 1
    assert m45.snap(0.4444449047058103) == F(4, 9)
    assert m45.snap(-0.8888889572217484) == F(-8, 9)
    # the old rounding: a charge 1 + 5e-8 fails its 1e-8 test (the core-32 assertion)
    x = 1.000000049151365
    assert abs(float(F(x).limit_denominator(1000)) - x) > 1e-8


def _cartan(kind: str, n: int) -> np.ndarray:
    a = 2 * np.eye(n, dtype=int)
    if kind == "A":
        for i in range(n - 1):
            a[i, i + 1] = a[i + 1, i] = -1
    elif kind == "D":
        for i in range(n - 2):
            a[i, i + 1] = a[i + 1, i] = -1
        a[n - 3, n - 1] = a[n - 1, n - 3] = -1
    return a


def test_diagram_automorphisms():
    """D4 has the S3 of triality (6), A_n (n >= 2) and D_n (n >= 5) a Z2; two D4 factors give
    6 * 6 * 2 = 72 (with the swap). The -1 flip of core-17 is a Weyl element for D_2n."""
    assert len(m45._diagram_automorphisms(_cartan("D", 4))) == 6
    assert len(m45._diagram_automorphisms(_cartan("A", 5))) == 2
    assert len(m45._diagram_automorphisms(_cartan("D", 7))) == 2
    two = np.block([[_cartan("D", 4), np.zeros((4, 4), dtype=int)],
                    [np.zeros((4, 4), dtype=int), _cartan("D", 4)]])
    assert len(m45._diagram_automorphisms(two)) == 72


def test_r803_balanced_exact_certificate():
    """R803: the snapped A1 + D4 + E6 + E8 data are exact (integer Cartan matrices, integer
    Dynkin labels for all 377 chiral weights) and anomaly free."""
    raw = _load("core45_balanced.json")
    assert raw["factors"] == [["A5", 5], ["A2", 2], ["A1", 1], ["A2", 2], ["A1", 1]]
    assert len(raw["q"]) == 377
    cert = m45.exact_certificate(raw)
    assert cert == {"posdef": True, "cartan_integral": True, "labels_integral": True,
                    "bad_labels": 0, "states": 377}
    assert all(a in (None, 0) for a in raw["anomaly"])


def test_r800_control_and_r801_classes():
    """R800 control: c96 reproduces core-39's spectrum (sectors 150/64/32/128/58). R801: the
    complete candidate lists of c88 and c89 contain no consistent frame; c101 does."""
    d = _load("core45.json")["classes"]
    c96 = d["c96"]
    assert c96["exhausted"] and c96["tried"] == c96["candidates"]
    assert c96["consistent"] and all(c[3] == {"0": 150, "1": 64, "2": 32, "3": 128, "4": 58}
                                     for c in c96["consistent"])
    for lab in ("c88", "c89"):
        assert d[lab]["exhausted"] and d[lab]["tried"] == d[lab]["candidates"]
        assert d[lab]["consistent"] == [] and set(d[lab]["status"]) == {"non-integer"}
        # every candidate is a den-6 shift (standard lift of order 6) passing the order-6 test
        assert all(f["n12"] == f["n6o6"] and not f["lift12"] for f in d[lab]["per_flip"])
    c101 = d["c101"]
    assert c101["exhausted"] and c101["tried"] == c101["candidates"] == 48
    full = [c for c in c101["consistent"] if not c[2]]
    assert full and all(c[3] == {"0": 104, "1": 64, "2": 32, "3": 96, "4": 58} for c in full)
    assert c101["level_matched_consistent"] == [c[:2] for c in full] == [[2, 6], [3, 6]]
    # c70: 288 candidates; the frames passing core-32's checks all have an empty theta sector
    # and a level constant 1/2 or 5/6 (not 0): none is level matched
    c70 = d["c70"]
    assert c70["exhausted"] and c70["tried"] == c70["candidates"] == 288
    assert c70["level_matched_consistent"] == []
    assert c70["status"] == {"non-integer": 144, "consistent": 144}    # all traced
    assert all(1 in c[2] and set(c[4].values()) <= {"1/2", "5/6"} for c in c70["consistent"])
    # R800: every populated consistent frame has level constant 0 (= 6 E_R mod 1)
    for lab in ("c96", "c101", "c107"):
        for c in d[lab]["consistent"]:
            assert (c[4] == {"1": "0", "5": "0"}) == (not c[2])


def test_r802_c107():
    """R802: with every diagram automorphism (D4 triality) Phi is integral; consistent frames
    exist; no three-family hypercharge <= 1.7 except the SU(5) infimum 5/3, not attained, with
    exactly two net families and quantised charges at k_Y = 5/3."""
    data = _load("core45.json")
    c107 = data["classes"]["c107"]
    assert c107["automorphisms"] == 36 and c107["consistent"]
    rows = {k: v for k, v in data["spectra"].items() if k.startswith("c107")}
    assert len(rows) == 34
    hits = {k: v for k, v in rows.items() if (v.get("budget") or {}).get("floor")}
    assert len(hits) == 3 and all(v["budget"]["floor"] == "5/3" for v in hits.values())
    for v in hits.values():
        a = v["audit"]
        assert not v["budget"]["attained"] and not a["attained"]
        assert a["net"] == {"Q": 2, "u": 2, "d": 2, "L": 2, "e": 2}
        assert a["quantised"] and a["ladder"] and a["leptoquark_roots"] > 0
    assert all(list(v["window"]) == ["5/3"] for v in rows.values())


def test_r804_balanced_sweep():
    """R804: A1 + D4 + E6 + E8 (su(6)_1 + su(3)_1 + su(2)_1 + su(3)_2 + su(2)_3): the only
    three-family hypercharge <= 1.7 is 5/3 with colour and su(2)_L inside su(6)_1 (direct
    reading), attained, exactly three families, all charges quantised, SU(5) (6 leptoquark roots,
    none broken by a SM-preserving vev; forcing a breaker to Y = 0 costs >= 8/3). Confined
    windows (h = 13/12 would allow 4/3): nothing below 1.7."""
    data = _load("core45.json")
    sw = {k: v for k, v in data["balanced_sweep"].items() if "|" in k}
    assert data["balanced_sweep"]["levels"] == ["1", "1", "1", "2", "3"]
    assert len(sw) == 10
    hits = {k: v for k, v in sw.items() if (v.get("budget") or {}).get("floor")}
    assert list(hits) == ["0,0/0,3|direct"]
    b = hits["0,0/0,3|direct"]["budget"]
    assert b["floor"] == "5/3" and b["attained"] and set(b["index"].values()) == {3}
    for k, v in sw.items():
        for r in v["confined"]:
            assert r["exact"] is None or (k == "0,0/0,3|direct" and r["h"] == "0"
                                           and r["exact"] == "5/3")
    assert any(r["h"] == "13/12" for v in sw.values() for r in v["confined"])
    g = data["balanced_gut"]
    assert g["net_spectrum"] == {"Q": 3, "u": 3, "d": 3, "L": 3, "e": 3}
    assert g["non_quantised"] == 0 and g["leptoquark_roots"] == g["unbroken_leptoquark"] == 6
    assert g["min_breaking_floor"] == "8/3"


def test_r805_new_spectra_no_window_point():
    """R805: no reading of the new spectra (c101, c107) has three families at 4/3 or 3/2; the
    core-38 filter allows only 5/3 (no glue) on their hidden factors."""
    sp_ = _load("core45.json")["spectra"]
    assert {k.split("|")[0] for k in sp_} == {"c101-2-6", "c101-2-9", "c101-3-6", "c101-3-9",
                                              "c107-0-0", "c87-1-0"}
    for k, v in sp_.items():
        f = (v.get("budget") or {}).get("floor")
        assert f in (None, "5/3")
        assert set(v["window"]) <= {"5/3"}
        if k.startswith(("c101", "c87")):
            assert f is None
    assert sum(k.startswith("c87") for k in sp_) == 12


def test_r801_c87():
    """R801: c87's first consistent frame is outer class 1 (a D4 leg swap, not a -1 flip), all
    sectors populated (66/64/32/128/58), level constant 0."""
    c87 = _load("core45.json")["classes"]["c87"]
    assert c87["automorphisms"] == 288 and c87["candidates"] == 1152
    assert all(f["lift12"] and f["n12"] == f["n6o6"] == 4 for f in c87["per_flip"])
    assert c87["per_flip"][1]["aut"][16:] == [17, 16]
    assert [1, 0] in c87["level_matched_consistent"]
    full = [c for c in c87["consistent"] if c[:2] == [1, 0]][0]
    assert full[2] == [] and full[3] == {"0": 66, "1": 64, "2": 32, "3": 128, "4": 58}
