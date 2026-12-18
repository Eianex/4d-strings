"""Tests for notes/front-b-39.md (R1980-R1987): the line rule (gauge group inside SU(3)^3), the
index-6 sources of colour, the colour census and the N(D4^6) model with SU(3) x SU(3) on the
fixed-point families. Fast tests take about 3 min (one exact-engine run of about 75 s); the slow
one (STRINGS4D_SLOW=1) runs the engine on all 8 chiral cosets (about 10 min)."""
import json
import os
from collections import Counter
from fractions import Fraction as Fr
from pathlib import Path

import pytest
import sympy as sp

from strings4d import front_b25 as f25
from strings4d import front_b37 as f37
from strings4d import front_b39 as f

SLOW = os.environ.get("STRINGS4D_SLOW") == "1"
DATA = Path(__file__).parent / "data"


# ---------------------------------------------------------------- R1980: the line rule

def test_r1980_symmetries_of_s27_and_their_reflections():
    iso = f.s27_isometries()
    assert len({tuple(m) for m in iso}) == 1296                      # S3 wr S3
    g = f.s27_gram()
    assert all(m * g * m.T == g for m in iso)
    normals = f.s27_reflections()
    assert len(normals) == 9                                         # 3 transpositions per line
    assert all(f.lines_moved(c) == 1 for c in normals)
    assert {(c * g * c.T)[0] for c in normals} == {sp.Rational(1, 3)}


def test_r1980_only_line_roots_reflect_s27():
    # differences of two families: Hamming distance 1, 2, 3 -> norm 1/3, 2/3, 1; only d = 1 works
    pts = f.s27()
    q = pts[(0, 0, 0)]
    g = f.s27_gram()
    seen = Counter()
    for v in pts.values():
        if v == q:
            continue
        c = v - q
        seen[(f.lines_moved(c), (c * g * c.T)[0], f.reflection_preserves_s27(c))] += 1
    assert seen == Counter({(1, sp.Rational(1, 3), True): 6, (2, sp.Rational(2, 3), False): 12,
                            (3, 1, False): 8})


# ---------------------------------------------------------------- R1981: index six

def test_r1981_index_six_splittings():
    assert f.index_six_splittings() == [(2, 3), (3, 2), (6, 1)]


def test_r1981_d4_triality_two_cycle_roots_have_norm_one_third():
    # a short root of G2 = D4^triality projects to norm 2/3; in a 2-cycle: 1/3 (index 6)
    import numpy as np

    from strings4d.niemeier_completion import component_roots
    from strings4d.rigid_wilson_lines import cartan
    t = f.perm_matrix(f.TRIALITY)
    c = np.array(cartan("D", 4).tolist(), dtype=np.int64)
    p = (np.eye(4, dtype=np.int64) + t + t @ t)
    norms = Counter()
    for r in component_roots("D", 4):
        v = np.array(r, dtype=np.int64)
        pv = v @ p
        norms[Fr(int(pv @ c @ pv), 9)] += 1
    assert norms == Counter({Fr(2, 3): 18, Fr(2): 6})                # G2: short, long
    # in a 2-cycle the norms halve: 1/3 (line roots) and 1 (the c^2 = 1 roots, which die)


# ---------------------------------------------------------------- R1982: the colour census

def test_r1982_census_summary():
    data = json.loads((DATA / "front_b39_colour_census.json").read_text())
    assert data["E6^4"]["code_automorphisms"] == 16 and data["A5^4D4"]["code_automorphisms"] == 16
    for name in ("E6^4", "A5^4D4"):
        rows = data[name]["rows"]
        assert rows and all(r["d1_three_h1"] == 0 for r in rows)
        # with the outer monodromy on the 3-cycle (the case with an index-6 SU(3)): no D_1 = 3
        outer3 = [r for r in rows if [3, True] in r["cycle_outer"]]
        assert outer3 and all(r["d1_three"] == 0 for r in outer3)
    d4 = data["D4^6"]["rows"]
    assert {(r["d1_three"], r["d1_three_h1"]) for r in d4} == {(12, 12)}


def test_r1982_d4_element_is_an_umbral_code_automorphism():
    w = f.d4_element()
    assert f37.is_six_a(w) and w ** 6 == sp.eye(24)
    assert w ** 3 != sp.eye(24) and w ** 2 != sp.eye(24)
    autos = f.code_automorphisms("D4^6", lambda s: s == (1, 1, 2, 2))
    assert (f.D4_SIGMA, (f.TRIALITY,) * 6) in autos
    det_s, cnt, good = f.d1_three_h1_planes("D4^6", w)
    assert det_s == 1296 and cnt == Counter({1728: 12, 108: 2}) and len(good) == 12


# ---------------------------------------------------------------- R1983-R1985: the D4^6 model

@pytest.fixture(scope="module")
def d4():
    m = f.d4_model()
    shifts = f25.chiral_shifts(m)
    return m, shifts, f.readout(m, next(iter(shifts.values())))


def test_r1983_roots_survive_in_every_chiral_coset(d4):
    m, shifts, _ = d4
    assert m.g_cubed_even() and len(shifts) == 8
    for a in shifts.values():
        assert f.survival(m, a) == Counter({(6, sp.Rational(1, 3), True): 72,
                                            (2, 1, False): 24})


def test_r1983_d4_model_is_su3_su3(d4):
    _, _, s = d4
    assert s["vectors"] == {0: 18} and s["neutral"] == 6
    assert s["root_norms"] == Counter({Fr(1, 3): 12})
    assert s["anomaly_free"] and s["tachyons"] == 0 and s["susy"] == 1
    assert s["profile"] == Counter({(0, 3, 0, 0, 3): 27})
    lines = f.lines_of_gram(s["gram"])
    assert all(s["gram"][i, j] in (2, -2) and s["gram"][i, i] == 4 for i, j in lines)  # A2(2)^3
    per_line = Counter(next(k for k, (i, j) in enumerate(lines) if r[i] or r[j])
                       for r in s["roots"])
    assert all(sum(1 for k, (i, j) in enumerate(lines) if r[i] or r[j]) == 1 for r in s["roots"])
    assert sorted(per_line.values()) == [6, 6]                       # SU(3) x SU(3)
    # each SU(3) acts on its line as on a triplet: its roots are the differences of the 3 weights
    fam = [q for q, n in s["net"].items() if n == 3]
    for k, (i, j) in enumerate(lines):
        us = {(q[i], q[j]) for q in fam}
        assert len(us) == 3
        rs = {(r[i], r[j]) for r in s["roots"] if r[i] or r[j]}
        if per_line.get(k):
            assert rs == {(a[0] - b[0], a[1] - b[1]) for a in us for b in us if a != b}
    assert len(fam) == 27 and s["moves"] == 108


def test_r1984_net_chiral_spectrum(d4):
    _, _, s = d4
    gi = s["gram"].inv()

    def nrm(q):
        return (sp.Matrix([list(q)]) * gi * sp.Matrix(list(q)))[0]
    assert Counter((n, nrm(q)) for q, n in s["net"].items()) == Counter(
        {(3, sp.Rational(1, 3)): 27, (1, 1): 9})
    # the 9 norm-1 states (sector 3) sit on one line each, at -3 times a family weight of it
    lines = f.lines_of_gram(s["gram"])
    fam = [q for q, n in s["net"].items() if n == 3]
    extra = [q for q, n in s["net"].items() if n == 1]
    for i, j in lines:
        us = {(q[i], q[j]) for q in fam}
        on = {(q[i], q[j]) for q in extra if q[i] or q[j]}
        assert on == {(-3 * a, -3 * b) for a, b in us}
    assert all(sum(1 for i, j in lines if q[i] or q[j]) == 1 for q in extra)


def test_r1985_hypercharge(d4):
    _, _, s = d4
    lines = f.lines_of_gram(s["gram"])
    su3 = [k for k, (i, j) in enumerate(lines)
           if any(r[i] or r[j] for r in s["roots"])]
    (ia, ja), (ic, jc) = lines[su3[0]], lines[su3[1]]                # colour, weak
    fam = [q for q, n in s["net"].items() if n == 3]
    us = sorted({(q[ic], q[jc]) for q in fam})
    # Y on the weak line: 1/6 on two weights (the doublet), -1/3 on the third
    y1, y2 = sp.symbols("y1 y2")
    sol = sp.solve([us[0][0] * y1 + us[0][1] * y2 - sp.Rational(1, 6),
                    us[1][0] * y1 + us[1][1] * y2 - sp.Rational(1, 6)], [y1, y2])
    t1, t2 = sp.symbols("t1 t2")
    tsol = sp.solve([us[0][0] * t1 + us[0][1] * t2 - sp.Rational(1, 2),
                     us[1][0] * t1 + us[1][1] * t2 + sp.Rational(1, 2)], [t1, t2])

    def hyper(q):
        return q[ic] * sol[y1] + q[jc] * sol[y2]

    def charge(q):
        return hyper(q) + q[ic] * tsol[t1] + q[jc] * tsol[t2]
    assert sorted(hyper(q) for q in fam) == \
        sorted([sp.Rational(1, 6)] * 18 + [sp.Rational(-1, 3)] * 9)
    states = list(s["net"].items())
    assert sum(n * hyper(q) for q, n in states) == 0                 # mixed gravitational
    assert sum(n * hyper(q) ** 3 for q, n in states) == 0            # Y^3
    assert all((3 * charge(q)).is_integer for q, _ in states)        # charges in Z/3
    # colour-neutral weights (no component on the colour line) have integer electric charge
    assert all(charge(q).is_integer for q, _ in states if not (q[ia] or q[ja]))
    # sector-3 states on the weak line: Y = -1/2 (twice) and +1: a quadruplet corner and e^c
    extra_y = sorted(hyper(q) for q, n in states if n == 1 and (q[ic] or q[jc]))
    assert extra_y == [sp.Rational(-1, 2), sp.Rational(-1, 2), 1]


@pytest.mark.skipif(not SLOW, reason="slow; set STRINGS4D_SLOW=1")
def test_r1983_all_eight_chiral_cosets(d4):
    m, shifts, _ = d4
    for a in shifts.values():
        s = f.readout(m, a)
        assert s["root_norms"] == Counter({Fr(1, 3): 12}) and s["susy"] == 1
        assert s["anomaly_free"] and s["tachyons"] == 0 and s["vectors"] == {0: 18}
        assert s["profile"] == Counter({(0, 3, 0, 0, 3): 27})
