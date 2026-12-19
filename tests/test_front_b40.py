"""Tests for notes/front-b-40.md (R2000-R2009): the complete spectrum of the M24 model
(N(A1^24), M24 6A, rootless A2(2) plane, D_1 = 3, Z6-II) and its left-right lepton reading.
Fast tests: one exact-engine run (about 45 s) shared by a module fixture, about 2 min in all.
Slow tests (STRINGS4D_SLOW=1): all 8 chiral cosets and the other 3 D_1 = 3 planes (about 14 min)."""
import os
from collections import Counter
from fractions import Fraction as Fr

import pytest

from strings4d import front_b25 as f25
from strings4d import front_b37 as f37
from strings4d import front_b40 as f

SLOW = os.environ.get("STRINGS4D_SLOW") == "1"

# (sector, dim SU(2)_L, dim SU(2)_R, B - L): number of chiral multiplets, in every chiral coset
LR_TABLE = Counter({
    (0, 1, 1, -2): 2, (0, 1, 1, 0): 4, (0, 1, 1, 2): 2, (0, 1, 3, 0): 3, (0, 3, 1, 0): 3,
    (1, 1, 1, 0): 9, (1, 1, 2, 1): 9, (1, 2, 1, -1): 9, (1, 2, 2, 0): 9,
    (2, 1, 2, -1): 3, (2, 2, 1, 1): 3,
    (3, 1, 1, -2): 1, (3, 1, 1, 0): 17, (3, 1, 1, 2): 1, (3, 1, 2, -1): 1, (3, 1, 2, 1): 2,
    (3, 1, 3, 0): 2, (3, 1, 4, -1): 1, (3, 2, 1, -1): 2, (3, 2, 1, 1): 1, (3, 3, 1, 0): 2,
    (3, 4, 1, 1): 1,
    (4, 1, 2, 1): 3, (4, 2, 1, -1): 3})


def _lr(fr, fields):
    return Counter({(s, dl, dr, int(bl)): n
                    for (s, dl, dr, bl), n in f.lr_table(f.multiplets(fr, fields)).items()})


@pytest.fixture(scope="module")
def m24():
    orb, spec = f.m24_spectrum(0)
    fr = f.Frame(orb, spec)
    return orb, spec, fr, f.chiral_fields(spec)


# ---------------------------------------------------------------- R2000: complete spectrum

def test_r2000_chiral_superfields_by_sector(m24):
    _orb, spec, _fr, fields = m24
    assert len(f.m24_shifts()) == 8
    per = Counter()
    for x in fields:
        per[x.sector] += x.n
    assert per == Counter({0: 26, 1: 81, 2: 12, 3: 51, 4: 12})      # 182 chiral superfields
    assert f.scalar_partners_exist(spec, fields)
    assert f25.anomaly_free(spec)                                    # no Green-Schwarz needed


def test_r2000_lr_multiplets_vector_like_and_net(m24):
    _orb, _spec, fr, fields = m24
    assert _lr(fr, fields) == LR_TABLE
    mult = f.multiplets(fr, fields)
    assert f.vector_like_pairs(mult) == 24
    net = Counter()
    for (dl, dr, bl, _x, _l3), n in f.net_multiplets(mult).items():
        net[(dl, dr, int(bl))] += n
    # 9 lepton bi-triplets (3 fixed points x 3 line-3 values) plus a sector-3 remainder
    assert net == Counter({(2, 1, -1): 10, (1, 2, 1): 10, (2, 2, 0): 9, (1, 1, 0): 12,
                           (4, 1, 1): 1, (1, 4, -1): 1, (1, 1, 2): 1, (1, 1, -2): 1})


# ---------------------------------------------------------------- R2001: anomalies

def test_r2001_nonabelian_and_global_anomalies_vanish(m24):
    _orb, _spec, fr, fields = m24
    assert not any(f.mixed_anomalies(fr, fields).values())
    a, b = f.witten_doublets(f.multiplets(fr, fields))
    assert (a, b) == (36, 36) and a % 2 == b % 2 == 0


# ---------------------------------------------------------------- R2002: B - L and Y

def test_r2002_bl_is_forced_and_hypercharge_gives_lepton_charges(m24):
    _orb, _spec, fr, fields = m24
    sols = f.bl_solutions(fr)
    assert len(sols) == 1 and sols[0] == fr.vector(fr.bl)           # unique B - L
    fam = [x for x in fields if x.sector == 1]
    q = Counter((fr.t3l(x.charge), fr.t3r(x.charge), fr.bl(x.charge), fr.qem(x.charge))
                for x in fam)
    # L = (nu, e): Q = 0, -1; L^c = (e^c, nu^c): Q = +1, 0; bidoublet: Q = +1, 0, 0, -1
    assert {k[3] for k in q if k[2] == -1} == {0, -1}
    assert {k[3] for k in q if k[2] == 1} == {1, 0}
    assert sorted(k[3] for k in q if k[2] == 0 and (k[0] or k[1])) == [-1, 0, 0, 1]


def test_r2003_no_fractional_charge_anywhere(m24):
    _orb, _spec, fr, fields = m24
    assert f.bl_integral_on_lattice(fr)
    qs = Counter()
    for x in fields:
        qs[fr.qem(x.charge)] += x.n
    assert qs == Counter({0: 96, -1: 42, 1: 42, 2: 1, -2: 1})
    # the same Z3 on the three lines: families (1, 1, 1), untwisted (0, 0, 0)
    for k in range(5):                                               # (k, k, k) mod 3
        assert {f.triality(fr, x.charge) for x in fields if x.sector == k} == {(k % 3,) * 3}


# ---------------------------------------------------------------- R2004: levels

def test_r2004_levels_give_sin2_three_eighths(m24):
    _orb, _spec, fr, _fields = m24
    k2, kr, kbl, ky = (fr.level(z) for z in (fr.t3l, fr.t3r, fr.bl, fr.y))
    assert (k2, kr, kbl, ky) == (6, 6, 16, 10)
    assert Fr(ky, k2) == Fr(5, 3)
    assert Fr(k2, k2 + ky) == Fr(3, 8)                               # sin^2 theta_W at M_string


# ---------------------------------------------------------------- R2005: breaking to U(1)_Y

def test_r2005_breaking_d_flat_stringent_f_fails_weak_f_passes(m24):
    _orb, _spec, fr, fields = m24
    ok_d, sup_d = f.breaking_milp(fr, fields, f_flat=False)
    assert ok_d and any(fr.bl(x.charge) for x in sup_d)
    assert f.check_support(fr, sup_d, [Fr(1)] * len(sup_d))         # a vector-like nu^c pair
    assert not f.breaking_milp(fr, fields, f_flat=True)[0]
    ok_w, sup_w = f.breaking_milp(fr, fields, f_flat=True, weak=True)
    assert ok_w and {x.sector for x in sup_w} == {3}
    assert f.check_support(fr, sup_w, [Fr(1)] * len(sup_w))


# ---------------------------------------------------------------- R2006: family-symmetry ceiling

def test_r2006_only_one_line_roots_act_on_the_27():
    assert f.admissible_roots() == Counter({1: 18})                 # su(3)^3 ceiling


def test_r2007_all_four_d1_three_planes_have_the_same_root_orbits():
    w = f37.a1_element(f37.M24_6A)
    _, _, reps = f37.a2_2_planes("A1^24", w)
    from strings4d.niemeier_completion import GluedModelNiemeier
    assert len(reps[1728]) == 4
    for u, v in reps[1728]:
        m = GluedModelNiemeier("A1^24", u, v, w)
        assert f37.root_orbit_norms(m) == Counter({(6, Fr(1, 3)): 24, (2, Fr(1)): 8})


@pytest.mark.skipif(not SLOW, reason="slow; set STRINGS4D_SLOW=1")
def test_r2007_all_cosets_and_planes_same_lr_content():
    for i in range(8):
        orb, spec = f.m24_spectrum(i)
        fr = f.Frame(orb, spec)
        fields = f.chiral_fields(spec)
        assert _lr(fr, fields) == LR_TABLE
        assert fr.level(fr.y) == 10 and f.bl_integral_on_lattice(fr)
        assert f.breaking_milp(fr, fields, f_flat=True, weak=True)[0]
    from strings4d import front_a3 as fa
    from strings4d.niemeier_completion import GluedModelNiemeier
    w = f37.a1_element(f37.M24_6A)
    _, _, reps = f37.a2_2_planes("A1^24", w)
    for u, v in reps[1728]:
        m = GluedModelNiemeier("A1^24", u, v, w)
        shifts = sorted(f25.chiral_shifts(m).values())
        assert len(shifts) == 8
        orb = f25.orbifold(m, shifts[0], "Z6-II")
        spec = fa.spectrum(orb)
        fr = f.Frame(orb, spec)
        assert _lr(fr, f.chiral_fields(spec)) == LR_TABLE and fr.level(fr.y) == 10
