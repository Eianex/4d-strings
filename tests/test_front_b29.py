"""Tests for notes/front-b-29.md (R1490-R1494): the last spacetime plane with roots, K = A1 + <6>,
and the complete Z6-I census through the exact engine. Fast tests: about 2 min in all. The census
behind the JSON summaries is in scripts/front_b29_a1_six_census.py (about 1 h) and
scripts/front_b29_z6i_census.py (several hours); the slow tests (STRINGS4D_SLOW=1) recompute parts
of them."""
import itertools
import json
import os
from collections import Counter
from pathlib import Path

import pytest
import sympy as sp

from strings4d import front_b19 as b19
from strings4d import front_b29 as f

SLOW = pytest.mark.skipif(not os.environ.get("STRINGS4D_SLOW"), reason="set STRINGS4D_SLOW=1")
DATA = Path(__file__).parent / "data"


def _subgroups_z2_z6():
    elems = [(a, b) for a in range(2) for b in range(6)]
    out = set()
    for gens in itertools.combinations(elems, 2):
        out.add(frozenset(_span(gens)))
    for g in elems:
        out.add(frozenset(_span([g])))
    return out


def _span(gens):
    grp, front = {(0, 0)}, [(0, 0)]
    while front:
        nxt = []
        for x in front:
            for g in gens:
                y = ((x[0] + g[0]) % 2, (x[1] + g[1]) % 6)
                if y not in grp:
                    grp.add(y)
                    nxt.append(y)
        front = nxt
    return grp


# ---------------------------------------------------------------- R1490: the arithmetic

def test_r1490_d1_three_needs_i_divisible_by_four():
    # D_1 = 12 D_L / i, i | 12; D_1 = 3 needs i = 4 D_L, and D_L^2 is an integer index
    assert f.d1_three_solutions() == [(1, 4), (3, 12)]
    subs = _subgroups_z2_z6()
    assert sorted({len(h) for h in subs}) == [1, 2, 3, 4, 6, 12]
    matched = [h for h in subs if f.level_matched(h)]
    assert sorted({len(h) for h in matched}) == [1, 2, 3, 6]     # the kernel of a - b mod 2
    for h in matched:
        for dl2 in range(1, 1297):
            assert sp.Rational(144 * dl2, len(h) ** 2) != 9        # D_1^2 = 144 D_L^2 / i^2


def test_r1490_only_three_right_lattices_and_two_rooted_planes():
    from strings4d import front_b18 as b18
    from strings4d.leech_plane import find_anti_isometry
    systems = {d["system"]: d["det"] for d in b18.right_twist_census()}
    assert systems == {(("A", 1), ("A", 5)): 12, (("A", 2), ("D", 4)): 12, (("E", 6),): 3}
    # even binary forms with a root and det 3 or 12: A2 and A1 + <6> (reduced, 2|B| <= A = 2)
    rooted = [(2, b, c) for b in (0, 1) for c in range(2, 14, 2) if 2 * c - b * b in (3, 12)]
    assert rooted == [(2, 0, 6), (2, 1, 2)]                        # A1 + <6> and A2
    k = sp.Matrix([[2, 0], [0, 6]])
    assert find_anti_isometry(k, b18.cartan((("A", 1), ("A", 5)))) is not None
    assert find_anti_isometry(k, b18.cartan((("A", 2), ("D", 4)))) is None
    gn, theta = f.a1_a5_right()
    lam = sp.symbols("lam")
    assert sp.factor(theta.charpoly(lam).as_expr()) == sp.factor(
        (lam + 1) ** 2 * (lam ** 2 + lam + 1) * (lam ** 2 - lam + 1))
    assert theta * gn * theta.T == gn


# ---------------------------------------------------------------- R1490: an explicit D_1 = 3 plane

@pytest.fixture(scope="module")
def a12_rows():
    return f.a1_six_census("A12^2")


def test_r1490_a12_planes_and_d1_formula(a12_rows):
    row = a12_rows[0]
    assert row.product.d_l == 1
    by_i = {p.i: p for p in row.planes}
    assert {4, 6, 12} <= set(by_i)
    for p in row.planes:
        assert p.det_kp * 12 == row.product.det_fixed * p.i ** 2
    assert not by_i[4].level_matched


def test_r1490_d1_three_plane_is_not_level_matched(a12_rows):
    row = a12_rows[0]
    w = row.product.element()
    fb, _, basis = f.fixed_lattice("A12^2", w)
    p = next(p for p in row.planes if p.i == 4)
    r, s = f.plane_rows(fb, basis, p)
    m = f.z6ii_on_a1_six("A12^2", w, r, s)
    assert m.is_even_unimodular() and m.preserved()
    assert [b19.nsv(m, k) for k in (1, 2, 3)] == [3, 3, 1]          # three fixed points ...
    assert not m.spin_quantised(1)                                   # ... but no level matching


def test_r1490_census_summary():
    data = json.loads((DATA / "front_b29_a1_six.json").read_text())
    assert data["summary"]["d1_three_planes"] > 0
    assert data["summary"]["d1_three_level_matched"] == 0
    for e in data["d1_three"]:
        assert e["i"] in (4, 12) and not e["level_matched"]
    for e in data["level_matched_examples"]:
        assert e["i"] in (1, 2, 3, 6)


# ---------------------------------------------------------------- R1491: Z6-II on A1 + <6> nets D_1

def _d16e8_model():
    d = json.loads((DATA / "front_b29_d16e8_model.json").read_text())
    w = sp.diag(*[sp.Matrix(b) for b in d["blocks"]])
    r = sp.Matrix([[sp.Rational(x) for x in d["r"]]])
    s = sp.Matrix([[sp.Rational(x) for x in d["s"]]])
    return f.z6ii_on_a1_six(d["lattice"], w, r, s), d


def test_r1491_consistent_z6ii_model_on_a1_six():
    m, d = _d16e8_model()
    assert m.gk == f.K_A1_SIX
    assert f.consistent(m)
    assert [b19.nsv(m, k) for k in (1, 2, 3)] == [6, 9, 4]          # D_1 = 12 D_L / i, i = 6
    assert d["det_fixed"] == 144 and d["i"] == 6                     # D_L = 3


def test_r1491_z6ii_on_a1_six_nets_d1_from_the_engine():
    from strings4d import front_a3 as fa
    from strings4d import front_b25 as f25
    m, _ = _d16e8_model()
    cs = f25.chiral_shifts(m)
    assert len(cs) == 24
    orb = f25.orbifold(m, next(iter(cs.values())), "Z6-II")
    assert orb.closure_defect() < 1e-9
    spec = fa.spectrum(orb)
    assert f25.family_profile(spec) == Counter({(0, 6, 0, 0, 6): 15})
    assert f25.green_schwarz(orb, spec) == (True, 12)                # one Green-Schwarz U(1)
