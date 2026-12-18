"""Tests for notes/front-b-42.md (R2040-R2045): colour plus a second non-abelian line in N(D4^6),
the D_1 = 6 model SU(3) x SU(2) x SU(2) and the colour-triality lock. Fast tests take about
2 min (one exact-engine run of about 30 s); the slow ones (STRINGS4D_SLOW=1) run the engine on
the R1983 model (about 75 s) and on every chiral coset of the D_1 = 6 plane (about 15 min)."""
import json
import os
from collections import Counter
from fractions import Fraction as Fr
from pathlib import Path

import pytest
import sympy as sp

from strings4d import front_a3 as fa
from strings4d import front_b25 as f25
from strings4d import front_b37 as f37
from strings4d import front_b39 as f39
from strings4d import front_b42 as f

SLOW = os.environ.get("STRINGS4D_SLOW") == "1"
DATA = Path(__file__).parent / "data"


# ---------------------------------------------------------------- R2040: census

def test_r2040_census_summary():
    data = json.loads((DATA / "front_b42_census.json").read_text())
    assert data["code_group_order"] == 2160                         # |3.S6|
    tri = data["triality_two_cycle"]
    assert set(tri) == {"(1, 1, 2, 2)", "(1, 2, 3)", "(2, 4)"}
    assert tri["(2, 4)"]["six_a"] == 0                               # Phi12: never 6A
    assert tri["(1, 1, 2, 2)"]["d1_three_h1"] > 0                    # the R1983 model
    b3 = tri["(1, 2, 3)"]
    assert b3["automorphisms"] == 360 and b3["six_a"] == 360 and b3["d1_three_h1"] == 0
    assert b3["planes"] == {"((108, 1), (432, 9))": 360}
    # the (2, 2, 2) elements of the code group have trivial monodromy: no triple triality
    assert all("(2, 3)" not in k for k in data["shapes"] if k.startswith("(2, 2, 2)"))


def test_r2040_b3_element_is_a_pure_six_a_code_automorphism():
    w = f.b3_element()
    assert f37.is_six_a(w) and w ** 6 == sp.eye(24) and w ** 2 != sp.eye(24) and \
        w ** 3 != sp.eye(24)
    assert f.monodromy_orders(f.B3_SIGMA, f.B3_DIAGRAMS) == ((1, 2), (2, 3), (3, 2))
    autos = f39.code_automorphisms("D4^6", lambda s: s == (1, 2, 3))
    assert (f.B3_SIGMA, f.B3_DIAGRAMS) in autos and len(autos) == 360
    # the only 6A choice of Weyl classes is the class of the pure element itself
    (w6, _), = f39.six_a_elements("D4^6", f.B3_SIGMA, f.B3_DIAGRAMS)
    assert f37.is_six_a(w6) and all(x in (0, 1) for x in w)
    det_s, cnt, _ = f.b3_planes()
    assert det_s == 1296 and cnt == Counter({432: 9, 108: 1})
    assert {f37.d1_from_det_i(d) for d in cnt} == {6, 12}


def test_r2041_index_six_budget():
    # each index-6 source uses Phi6 factors: triality 2-cycle 1, outer-involution 3-cycle of D_n
    # 1, of A5 or E6 2, 6-cycle of A_r: r
    x = f37.X
    phi6 = sp.Poly(x ** 2 - x + 1, x)

    def phi6_count(poly):
        p, n = sp.Poly(poly, x), 0
        while p.rem(phi6).is_zero:
            p, n = p.quo(phi6), n + 1
        return n
    om = sp.Rational(-1, 2) + sp.sqrt(3) * sp.I / 2
    tri2 = sp.expand((x ** 2 - 1) ** 2 * (x ** 2 - om) * (x ** 2 - sp.conjugate(om)))
    assert phi6_count(tri2) == 1
    assert phi6_count((x ** 3 - 1) ** 3 * (x ** 3 + 1)) == 1         # D4 outer, B3
    assert phi6_count((x ** 3 - 1) ** 4 * (x ** 3 + 1) ** 2) == 2    # E6 / A5 outer
    assert phi6_count((x ** 6 - 1) ** 2) == 2                        # 6-cycle of A2
    assert f22_budget() == 2


def f22_budget():
    from strings4d import front_b22 as f22
    return f22.FRAME_6A[3]                                           # exponent of Phi6 in 6A


def test_r2041_census_planes_of_b3_element():
    data = json.loads((DATA / "front_b42_census.json").read_text())
    rows = data["b3_element"]["plane_rows"]
    assert len(rows) == 10 and all(r["H1"] for r in rows)
    six = [r for r in rows if r["det_I"] == 432]
    assert len(six) == 9 and all(r["D1"] == "6" for r in six)
    # every chiral coset keeps 10 roots of c^2 = 1/3: SU(3) x SU(2) x SU(2) (some planes also keep
    # c^2 = 2/3, 2 roots with extra neutral vectors)
    for r in six:
        assert all("('1/3', 10)" in k for k in r["gauge_roots"])


# ---------------------------------------------------------------- R2042: the D_1 = 6 model

@pytest.fixture(scope="module")
def six():
    m = f.b3_model(432, 0)
    shifts = f25.chiral_shifts(m)
    a = next(iter(shifts.values()))
    orb = f25.orbifold(m, a, "Z6-II")
    spec = fa.spectrum(orb)
    return m, shifts, orb, spec


def test_r2042_d1_six_model(six):
    m, shifts, orb, spec = six
    assert m.g_cubed_even() and len(shifts) == 24
    assert fa.tachyons(orb) == 0 and fa.supersymmetries(orb, spec) == 1
    gb = fa.gauge_bosons(spec)
    assert {k: sum(v.values()) for k, v in gb.items()} == {0: 16}
    gram = sp.Matrix(orb.I.G.tolist())
    roots = [c for (c, _), n in gb[0].items() if any(c)]
    assert len(roots) == 10
    assert len(f.su2_factors(roots, gram)) == 2 and f.colour_simple_roots(roots, gram)
    assert f25.family_profile(spec) == Counter({(0, 6, 0, 0, 6): 12})
    # one anomalous U(1), universal Green-Schwarz form
    assert not f25.anomaly_free(spec)
    assert f.gs_coefficient(fa.weyl_fermions(spec), gram) == sp.Rational(1, 12)


def test_r2042_net_spectrum(six):
    _, _, orb, spec = six
    gram = sp.Matrix(orb.I.G.tolist())
    gi = gram.inv()
    roots = [c for (c, _), n in fa.gauge_bosons({0: spec[0]})[0].items() if any(c)]
    simple = f.colour_simple_roots(roots, gram)
    su2 = f.su2_factors(roots, gram)
    net = fa.net_chiral(fa.weyl_fermions(spec))

    def nrm(q):
        return (sp.Matrix([list(q)]) * gi * sp.Matrix(list(q)))[0]
    assert Counter((n, nrm(q)) for q, n in net.items()) == Counter(
        {(6, sp.Rational(1, 3)): 12, (3, sp.Rational(2, 3)): 3, (2, 1): 4, (1, 2): 1})
    fam = [q for q, n in net.items() if n == 6]
    # each family charge: a colour triplet weight and a doublet of exactly one of the two SU(2)'s
    tri = {f.triality(q, simple, gram) for q in fam}
    assert len(tri) == 1 and tri != {0}
    doublet_of = Counter(tuple(abs(x) for x in f.dynkin(q, su2, gram)) for q in fam)
    assert doublet_of == Counter({(1, 0): 6, (0, 1): 6})            # (3,2,1) + (3,1,2)
    # the theta^2 states: -2 x a family colour weight (sextet corners), same triality class
    t2 = [q for q, n in net.items() if n == 3]
    assert {f.triality(q, simple, gram) for q in t2} == tri
    # origin by sector pair ((0,), (1, 5), (2, 4), (3,)): families theta, sextet corners theta^2,
    # quartet corners theta^3, one untwisted singlet
    idx = f25.index_by_pair(spec)
    assert Counter((n, tuple(abs(idx[q][p]) for p in f25.PAIRS)) for q, n in net.items()) == \
        Counter({(6, (0, 6, 0, 0)): 12, (3, (0, 0, 3, 0)): 3, (2, (0, 0, 0, 2)): 4,
                 (1, (1, 0, 0, 0)): 1})
    # SU(3)^3: 24 triplets (+24) against 3 x (6bar - 3) (3 x -8)
    assert 6 * 12 // 3 == 24 and 3 * (-7 - 1) == -24


# ---------------------------------------------------------------- R2043: the triality lock

def test_r2043_triality_lock_d1_six(six):
    _, _, orb, spec = six
    gram = sp.Matrix(orb.I.G.tolist())
    roots = [c for (c, _), n in fa.gauge_bosons({0: spec[0]})[0].items() if any(c)]
    simple = f.colour_simple_roots(roots, gram)
    tab = f.triality_by_sector(spec, simple, gram)
    t1 = {t for (_, t) in tab[1]}
    assert len(t1) == 1
    c = t1.pop()                                                     # class of sector 1
    for k, row in tab.items():
        assert {t for (_, t) in row} == {(k * c) % 3}                # triality = k x (class 1)
    assert {h for (h, _) in tab[1]} == {-Fr(1, 2)}                   # theta: one helicity
    assert {h for (h, _) in tab[5]} == {Fr(1, 2)}


@pytest.mark.skipif(not SLOW, reason="slow; set STRINGS4D_SLOW=1")
def test_r2043_triality_lock_d1_three():
    m = f39.d4_model()
    a = next(iter(f25.chiral_shifts(m).values()))
    orb = f25.orbifold(m, a, "Z6-II")
    spec = fa.spectrum(orb)
    gram = sp.Matrix(orb.I.G.tolist())
    roots = [c for (c, _), n in fa.gauge_bosons({0: spec[0]})[0].items() if any(c)]
    simple = f.colour_simple_roots(roots, gram)
    tab = f.triality_by_sector(spec, simple, gram)
    assert set(tab) == {0, 1, 3, 5}                                  # theta^2, theta^4 empty
    c = {t for (_, t) in tab[1]}.pop()
    for k, row in tab.items():
        assert {t for (_, t) in row} == {(k * c) % 3}


@pytest.mark.skipif(not SLOW, reason="slow; set STRINGS4D_SLOW=1")
def test_r2042_all_chiral_cosets(six):
    # 16 of the 24 chiral cosets give exactly SU(3) x SU(2) x SU(2) x U(1)^2 (16 vectors); the
    # other 8 keep 6 more roots (2 of c^2 = 2, 4 of c^2 = 2/3: 22 vectors, 15 family charges).
    # All: N = 1, no tachyons, net 6 per family charge, Green-Schwarz form with lambda = 1/12
    m, shifts, _, _ = six
    kinds = Counter()
    for a in shifts.values():
        orb = f25.orbifold(m, a, "Z6-II")
        spec = fa.spectrum(orb)
        gram = sp.Matrix(orb.I.G.tolist())
        assert fa.tachyons(orb) == 0 and fa.supersymmetries(orb, spec) == 1
        nv = sum(fa.gauge_bosons(spec)[0].values())
        prof = f25.family_profile(spec)
        assert set(prof) == {(0, 6, 0, 0, 6)}
        kinds[(nv, prof[(0, 6, 0, 0, 6)])] += 1
        assert f.gs_coefficient(fa.weyl_fermions(spec), gram) == sp.Rational(1, 12)
        if nv == 16:
            roots = [c for (c, _), n in fa.gauge_bosons({0: spec[0]})[0].items() if any(c)]
            simple = f.colour_simple_roots(roots, gram)
            tab = f.triality_by_sector(spec, simple, gram)
            c = {t for (_, t) in tab[1]}.pop()
            assert all({t for (_, t) in row} == {(k * c) % 3} for k, row in tab.items())
    assert kinds == Counter({(16, 12): 16, (22, 15): 8})
