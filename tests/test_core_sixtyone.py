"""core-61 (R960-R966): global (frame-free) 6A test on V*, G2 x SU(3) x SO(4), Y-independent
family bound (< 20 s)."""

import json
from collections import Counter
from fractions import Fraction as Fr

from strings4d import core_fifty as c50
from strings4d import core_fiftysix as c56
from strings4d import core_fortyseven as c47
from strings4d import core_sixtyone as m

C57 = json.loads((m.ROOT / "tests" / "data" / "core57_scan.json").read_text())
C57E = json.loads((m.ROOT / "tests" / "data" / "core57_energy.json").read_text())


def test_r960_vstar_is_a_theta_series():
    """V* (a 6A frame by R914) gives G = 1 + 12 q + 42 q^2 + ...: non-negative integers,
    12 roots (rank <= 6 root system), as the theorem requires."""
    t = m.global_6a_test(c47.Model(m.VSTAR))
    assert t["p1"] and t["pass"]
    assert t["G"] == [1, 12, 42, 84, 300, 144, 546]
    assert 72 in m.ade_root_counts() and 19 not in m.ade_root_counts()
    assert max(m.ade_root_counts()) == 72 and all(x % 2 == 0 for x in m.ade_root_counts())


def test_r960_pure_shift_classes():
    """On the 28 P1 shift classes (no Wilson lines) the necessary test keeps V* and 5 others;
    the other 22 are excluded in every frame (R912 excludes the 5 from gauge-only frames)."""
    out = Counter()
    for c in c50.shift_classes():
        mod = c47.Model(c["V"])
        if c56.left_energy(mod, 1) != Fr(-1, 6):
            continue
        out[m.global_6a_test(mod)["pass"]] += 1
    assert out == Counter({False: 22, True: 6})


def test_r961_near_misses_fail_globally():
    """The 16 three-family SU(7) x SU(7) / SU(6) near misses: a_1 = 19 or 55, odd, so no 6A frame
    in any frame or moduli point (mixed frames included)."""
    a1 = Counter()
    for r in C57E["fam3"]:
        t = m.global_6a_test(m.model_of(r))
        assert t["p1"] and not t["pass"] and not t["a1_even"]
        a1[(r["group"], t["G"][1])] += 1
    assert a1 == Counter({("A6+A5+U1^5", 19): 8, ("A6+A6+U1^4", 55): 8})


def test_r961_core57_models_split():
    """Of the 138 per-fixed-point 6A models of core-57, 56 fail the global test (a_1 = 9)."""
    c = Counter()
    for r in C57["models"]:
        t = m.global_6a_test(m.model_of(r))
        c[(t["pass"], t["G"][1])] += 1
    assert c == Counter({(False, 9): 56, (True, 12): 28, (True, 6): 52, (True, 8): 2})


def test_r962_tori_same_space_group():
    """G2 x SU(3) x SO(4) and SU(3)^3: same Wilson lines (none, one order 3, two order 2), same
    fixed points and theta-orbits in every sector, theta conjugate plane by plane in GL(2, Z)."""
    a, b = (m.fixed_point_table(t) for t in ("G2xSU3xSO4", "SU3^3"))
    assert a == b
    assert a["lines"] == [(1, 1, 0), (2, 3, 1), (3, 2, 2)]
    assert a["sectors"][1] == [(1, ((1, 1),)), (3, ((1, 3),)), (4, ((1, 4),))]
    assert a["sectors"][2][0] == (3, ((1, 1), (2, 1)))        # gamma table of core-47
    assert a["sectors"][3][0] == (4, ((1, 1), (3, 1)))
    assert all(p is not None for p in m.tori_equivalent())


def test_r963_scan_summary():
    """Stored summary of scripts/core61_scan.py; one stored global-pass record recomputes."""
    data = json.loads(m.DATA.read_text())
    s = data["summary"]
    assert s["models"] == 16109 and s["global_pass"] == 6998
    assert s["models"] == s["global_pass"] + s["global_fail"]
    assert s["q_bound"] == {"0": 2204, "1": 4408, "2": 326, "3": 60}
    assert s["three_family"] == 0 and s["ysearch_hits"] == 0
    assert s["ysearch_models"] == 60 and s["level2_three_family"] == 0
    r = data["global_pass_sample"][0]
    mod = m.model_of({k: v for k, v in zip(("W", "W5", "W6"), json.loads(r["key"]),
                                            strict=True)})
    assert m.global_6a_test(mod)["G"] == r["G"]


def test_r964_q_index_bound():
    """Y-independent bound: V* at most 2 families; the near misses reach 3."""
    assert m.q_index_bound(c47.Model(m.VSTAR))["max_q"] == 2
    assert m.q_index_bound(m.model_of(C57E["fam3"][0]))["max_q"] == 3


def _toy(extra):
    """Multiplets (colour, su2 dim, ex, n) with one abelian coordinate ex = 6 Y."""
    fam = [("3", 2, (Fr(1),), 3), ("3b", 1, (Fr(-4),), 3), ("3b", 1, (Fr(2),), 3),
           ("1", 2, (Fr(-3),), 3), ("1", 1, (Fr(6),), 3), ("1", 1, (Fr(0),), 7)]
    return fam + extra


def test_r965_family_filter_positive_control():
    import numpy as np
    for extra, want in (([], True),
                        ([("3", 1, (Fr(2),), 1), ("3b", 1, (Fr(-2),), 1)], True),   # VL pair
                        ([("1", 1, (Fr(3),), 1)], False),                          # exotic
                        ([("3", 2, (Fr(1),), 1)], False)):                         # 4th Q
        mult = _toy(extra)
        orient, groups = m._orientations(mult, 3)
        nn = np.array([n for *_, n in mult], float)
        isq = np.array([1 if (c, d) == ("3", 2) else (-1 if (c, d) == ("3b", 2) else 0)
                        for c, d, _, _ in mult])
        exm = np.array([[float(x) for x in ex] for _, _, ex, _ in mult])
        Y = np.array([[1.0], [-1.0], [2.0]]) @ exm.T / 6       # Y, -Y (conjugate), 2Y
        ok = m.family_filter(Y, orient, nn, isq, groups, 3)
        assert list(ok) == [want, False, False]
