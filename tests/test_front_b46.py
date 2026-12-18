"""Tests for notes/front-b-46.md (R2280-R2287): the D_1 = 12 lead and discrete Wilson lines on the
D_1 = 3 colour model of N(D4^6).
Fast tests: the stored scan plus the F_3 census of one coset (lattice arithmetic, about 30 s) and
one Wilson-line model through the exact engine (about 1 minute). Slow tests (STRINGS4D_SLOW=1): one
D_1 = 12 coset and the aligned separating Wilson line through the engine (about 45 minutes, 4 GB);
the full scans are scripts/front_b46_scan.py."""
import ast
import itertools
import json
import os
from collections import Counter
from fractions import Fraction
from pathlib import Path

import pytest

from strings4d import front_a3 as fa
from strings4d import front_b25 as f25
from strings4d import front_b44 as f
from strings4d import front_b46 as w

SLOW = os.environ.get("STRINGS4D_SLOW") == "1"
DATA = Path(__file__).parent / "data"


def scan():
    return json.loads((DATA / "front_b46_scan.json").read_text())


@pytest.fixture(scope="module")
def plane0():
    m = f.d4_model_on(0)
    a = next(iter(f25.chiral_shifts(m).values()))
    return m, f25.orbifold(m, a, "Z6-II")


# ---------------------------------------------------------------- R2280: the D_1 = 12 lead

def test_r2280_d1_twelve_group_and_spectrum():
    d = scan()["d1_twelve"]
    assert d["cosets"] == 80
    full = [r for r in d["rows"] if "group" in r]
    assert len(full) == 8
    assert Counter(r["roots"] for r in d["rows"]) == Counter({12: 72, 24: 8})
    for r in full:
        # SO(7) at level 3 (12 long roots c^2 = 2/3, 6 short c^2 = 1/3) x SU(3) at level 1 (c^2 = 2)
        assert r["group"] == {"B3/C3(c2=1/3/2/3)": 1, "A2(c2=2)": 1}
        assert r["root_norms"] == {"2/3": 12, "1/3": 6, "2": 6}
        assert r["susy"] == "1" and r["tachyons"] == 0 and not r["anomaly_free"]
        # theta: 9 charges x 12 (the 8 of SO(7) and a singlet); theta^2: 9 charges x 3
        assert r["net_by_sector"] == {"0": 0, "1": 108, "2": 27, "3": 0, "4": -27, "5": -108}
        # no net chiral charge carries weights of both non-abelian factors: no (3, 2)
        assert r["mixed_charges"] == 0


# ---------------------------------------------------------------- R2281-R2283: the F_3 census

def test_r2282_mod3_form():
    # sum n_i^2 = 0 mod 3 only for no shifted line or all three (-1 is not a square mod 3)
    assert w.mod3_form_isotropic(3) == [(False, False, False), (True, True, True)]
    assert w.mod3_form_isotropic(2) == [(False, False)]


def test_r2281_r2283_census_one_coset(plane0):
    m, orb = plane0
    kb, ker = w.order3_shift_space(orb)
    assert len(ker) == 7                                    # V = F_3^7
    tab = w.shift_census(m, orb)
    assert sum(tab.values()) == 3 ** 7 - 1
    by_class = Counter()
    for (cls, lm, kept), n in tab.items():
        by_class[cls] += n
        assert lm == (not any(cls) or all(cls))             # R2282
        if all(cls):
            assert kept == ((1, 2), (2, 2))                  # R2283: SU(3) -> SU(2) x U(1) twice
    # each class of Z3^3 is hit 81 times: a pattern with s shifted lines covers 2^s classes
    assert by_class == {cls: 81 * 2 ** sum(cls) - (0 if any(cls) else 1)
                        for cls in itertools.product((False, True), repeat=3)}


def test_r2281_census_all_planes():
    data = scan()["census"]
    assert len(data) == 96 and all(v["dim"] == 7 for v in data.values())
    for v in data.values():
        for key in v["table"]:
            cls, lm, kept = ast.literal_eval(key)
            assert lm == (not any(cls) or all(cls))
            if all(cls):
                assert sorted(c for _, c in kept) == [2, 2]


def test_r2283_aligned_separating_line():
    d = scan()["aligned"]
    assert d["A_class"] == [str((-Fraction(x)) % 1) for x in d["h_class"]]
    assert all(d["classes"])
    # colour is not restored: no line carries the six roots of an SU(3)
    assert d["susy"] == "1" and d["tachyons"] == 0 and d["anomaly_free"]
    assert d["det_IA"] == 15552
    # colour is not restored: 2 roots per SU(3) line, no twisted-sector vectors
    assert d["roots_by_line"] == {"1": 2, "2": 2} and d["vectors_by_sector"] == {"0": 4}
    assert d["colour"] == {}


# ---------------------------------------------------------------- R2285: the theta^2 window

def test_r2285_theta2_window_plain(plane0):
    import sympy as sp
    _, orb = plane0
    j = w.theta2_window(orb)
    assert j == 2 * sp.eye(6)                                 # J = 2 I* in dual coordinates
    g = sp.Matrix(orb.I.G.tolist())
    gram = orb.gram_l - orb.gram_r
    hc = list(sp.Matrix([orb.h]) * gram * orb.I.basis.T)
    assert not w.short_coset_vectors(j, [2 * x for x in hc], g, Fraction(2, 3))
    # 2 (I* + h): the shortest vectors are twice the families, norm 4/3
    short = w.short_coset_vectors(j, [2 * x for x in hc], g, Fraction(4, 3))
    assert short == Counter({Fraction(4, 3): 27})


def test_r2285_window_all_lines():
    d = scan()["window"]
    assert d["plain_index"] == "64"
    rows = d["rows"]
    assert {r["index"] for r in rows if not r["separating"]} == {"64", "192"}
    assert sum(r["count"] for r in rows) == 80 + 648
    assert all("2/3" not in r["short"] for r in rows)


# ---------------------------------------------------------------- R2286: the hypercharge

def test_r2286_trinification_hypercharge():
    r = w.trinification_hypercharge()
    assert r["beta"] == Fraction(-1, 6)
    assert r["g"] == (Fraction(1, 3), Fraction(1, 3), Fraction(-2, 3))
    assert r["k_Y"] == 10 and r["sin2"] == Fraction(3, 8)
    assert set(r["S27"].values()) == {Fraction(1, 6), Fraction(-5, 6), Fraction(2, 3),
                                      Fraction(-1, 3)}
    # R1985 alone (Y = n_w / 6) has k_Y = 2
    assert 2 * w.functional_norm((Fraction(1, 6), Fraction(1, 6))) == 2


# ---------------------------------------------------------------- R2284: non-separating lines

def test_r2284_probe_stored():
    d = scan()["probe"]
    rows = d["rows"]
    assert len(rows) == 22
    assert all(c["3"] == 81 and "3b" not in c for c in d["plain_colour"].values())
    for r in rows:
        assert not any(r["classes"])
        assert r["susy"] == "1" and r["tachyons"] == 0 and r["anomaly_free"]
        assert r["states"]["2"] == r["states"]["4"] == 0          # theta^2, theta^4 empty
        # net left-handed colour weights: 81 of triplets (27 triplets), no antitriplet weight
        assert r["colour"] and all(c["3"] == 81 and "3b" not in c for c in r["colour"].values())
    restored = [r for r in rows
                if len(r["kept_by_projection"]) == 1 and len(r["roots_by_line"]) == 2]
    assert len(restored) == 10                               # Gamma_A gives back a broken SU(3)
    groups = Counter((tuple(sorted(r["roots_by_line"].items())), r["neutral_vectors"])
                     for r in rows)
    # 14: SU(3) x SU(3) on the two lines; 8: the weak line broken to U(1)^2 and every colour root
    # charge carried three times, with 8 neutral vectors (a hidden enhancement, 32 vectors)
    assert sum(n for (k, nv), n in groups.items() if len(k) == 2 and nv == 0) == 14
    assert sum(n for (k, nv), n in groups.items()
               if len(k) == 1 and k[0][1] == 18 and nv == 8) == 8


def test_r2284_one_engine_model(plane0):
    m, orb0 = plane0
    plain = f25.orbifold(m, next(iter(f25.chiral_shifts(m).values())), "Z6-II")
    kb, ker = w.order3_shift_space(orb0)
    bv = w.shift_vector(kb, ker, (0, 0, 0, 0, 1, 0, 1))
    assert not any(w.line_classes(orb0, bv)) and w.level_matched(orb0, bv)
    orb, t = w.wilson_orbifold(orb0, bv)
    spec = fa.spectrum(orb)
    assert fa.supersymmetries(orb, spec) == 1 and fa.tachyons(orb) == 0
    assert f25.anomaly_free(spec)
    assert sum(spec[2].values()) == sum(spec[4].values()) == 0
    lns = w.lines(orb0)
    assert w.roots_by_line(w.frame_roots(spec, t), lns) == Counter({1: 6, 2: 6})
    pspec = {1: plain.sector(1)}
    cc = w.colour_content(spec, t, pspec, lns, 2)
    assert cc["3"] == 81 and cc["3b"] == 0


@pytest.mark.skipif(not SLOW, reason="engine run (STRINGS4D_SLOW=1)")
def test_r2280_slow_one_coset():
    from strings4d import front_b42 as f42
    m = f42.b3_model(108, 0)
    key, a = next((k, a) for k, a in f25.chiral_shifts(m).items()
                  if str(k) == "(1/3, 0, 1/3, 2/3, 0, 0)")
    orb = f25.orbifold(m, a, "Z6-II")
    spec = fa.spectrum(orb)
    assert len(w.gauge_roots(spec)) == 24
    assert {k: sum(v.values()) for k, v in w.net_by_sector(spec).items()}[1] == 108


@pytest.mark.skipif(not SLOW, reason="engine run, about 45 minutes (STRINGS4D_SLOW=1)")
def test_r2283_slow_aligned_engine():
    import sys
    sys.path.insert(0, str(Path(__file__).parents[1] / "scripts"))
    import front_b46_scan as sc
    d = sc.aligned()
    assert d["colour"] == {} and all(d["classes"])
