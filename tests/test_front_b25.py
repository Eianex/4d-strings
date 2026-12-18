"""Tests for notes/front-b-25.md (R1450-R1454): the net family count of every sector from the exact
modular engine (front_a3.Orbifold). Each fast test runs one chiral shift coset of one model
(about 10-40 s each, about 3 min in all). The engine runs over all the D_1 = 3 Z6-I models of the
Weyl census and all their chiral cosets need STRINGS4D_SLOW=1 (about 1 h)."""
import os
from collections import Counter

import pytest

from strings4d import front_a3 as fa
from strings4d import front_b19 as b19
from strings4d import front_b22 as f22
from strings4d import front_b25 as f

SLOW = pytest.mark.skipif(not os.environ.get("STRINGS4D_SLOW"), reason="set STRINGS4D_SLOW=1")

# (pair (0), pair (1, 5), pair (2, 4), pair (3), total) for every unpaired family charge
Z6I_ROW = (0, 3, -9, 0, -6)
Z6II_ROW = (0, 3, 0, 0, 3)


def _first_chiral(m):
    return next(iter(f.chiral_shifts(m).values()))


def _spec(m, kind):
    orb = f.orbifold(m, _first_chiral(m), kind)
    return orb, fa.spectrum(orb)


# ---------------------------------------------------------------- R1450: R1443 without hypothesis

@pytest.mark.parametrize("name", ["VI", "VII"])
def test_r1450_z6i_net_minus_six_from_the_engine(name):
    m = f.z6_model_on_a2("E6^4", f.e6_4_blocks()[name], 0, "Z6-I")
    assert len(f.chiral_shifts(m)) == 8
    orb, spec = _spec(m, "Z6-I")
    assert f.family_profile(spec) == Counter({Z6I_ROW: 9})
    assert f.green_schwarz(orb, spec) == (True, None)             # anomaly free
    # sector 1: 9 charges x 3 left-handed fermions (+ 3 scalars each), sector 2: 9 x 9 x 2 + ...
    s1 = Counter(r[0] for (_, r, _), n in spec[1].items() for _ in range(n))
    assert s1 == {0: 27, -fa.HALF: 27}


def test_r1450_engine_input_is_modular_invariant():
    m = f.z6_model_on_a2("E6^4", f.e6_4_blocks()["VI"], 0, "Z6-I")
    orb = f.orbifold(m, _first_chiral(m), "Z6-I")
    assert orb.closure_defect() < 1e-9                             # all 36 Z(a, b)


# ---------------------------------------------------------------- R1451: N(D4^6) with Z6-II

def test_r1451_d4_6_z6ii_net_three():
    m = f.d4_6_model()
    assert m.g_cubed_even() and all(m.spin_quantised(k) for k in (1, 2, 3))
    assert [b19.nsv(m, k) for k in (1, 2, 3)] == [3, 3, 8]
    assert len(f.chiral_shifts(m)) == 8
    orb, spec = _spec(m, "Z6-II")
    assert f.family_profile(spec) == Counter({Z6II_ROW: 27})
    assert f.green_schwarz(orb, spec) == (True, None)


# ---------------------------------------------------------------- R1452: Z6-II with K = A2

def test_r1452_z6ii_on_a2_is_consistent_with_d1_six():
    m = f.z6_model_on_a2("E6^4", f.e6_4_blocks()["VI"], 0, "Z6-II")
    assert m.is_even_unimodular() and m.preserved() and m.g_cubed_even()
    assert all(m.spin_quantised(k) for k in (1, 2, 3))
    assert [b19.nsv(m, k) for k in (1, 2, 3)] == [6, 3, 8]        # D_1 = 6 D_L / i = 6
    assert f22.d_l_from_smith("E6^4", m.element) == 3


def test_r1452_z6ii_on_a2_family_count():
    m = f.z6_model_on_a2("E6^4", f.e6_4_blocks()["VI"], 0, "Z6-II")
    orb, spec = _spec(m, "Z6-II")
    prof = f.family_profile(spec)
    assert set(prof) == {(0, 6, 0, 0, 6)}                          # net D_1 = 6, never 3
    assert f.green_schwarz(orb, spec) == (True, None)


def test_r1452_d1_formula_never_three():
    # D_1 = 6 D_L / i with i in {1, 3}: D_1 = 3 would need D_L = i / 2
    assert all(f.d1_z6ii_on_a2(dl, i) != 3 for dl in range(1, 40) for i in (1, 3))


# ---------------------------------------------------------------- slow: every D_1 = 3 Z6-I model

@SLOW
def test_r1450_all_d1_three_z6i_models_net_minus_six():
    total, cosets = 0, 0
    for name in ("E6^4", "D10E7^2"):
        seen = set()
        for h in f22.census(name):
            if h.d1 != 3 or (h.host, h.classes) in seen:
                continue
            seen.add((h.host, h.classes))
            m = f22.hit_model(h)
            if not (m.g_cubed_even() and all(m.spin_quantised(k) for k in (1, 2, 3))):
                continue
            total += 1
            for prof, _, _ in f.model_report(m, "Z6-I").values():
                cosets += 1
                assert prof == Counter({Z6I_ROW: 9}), (name, h.classes)
    assert total == 28 and cosets == 28 * 8


# ---------------------------------------------------------------- R1453: three net families in Z6-I

def test_r1453_z6i_with_d1_six_gives_three_net_families():
    m = f.z6_model_on_a2("E6^4", f.e6_4_from_labels(f.VIII), 0, "Z6-I")
    assert m.is_even_unimodular() and m.preserved() and m.g_cubed_even()
    assert all(m.spin_quantised(k) for k in (1, 2, 3))
    assert b19.nsv(m, 1) == 6 and f22.d_l_from_smith("E6^4", m.element) == 2
    orb, spec = _spec(m, "Z6-I")
    assert f.family_profile(spec) == Counter({(0, 6, -9, 0, -3): 9})   # |6 - 9| = 3
    assert f.green_schwarz(orb, spec) == (True, None)


# ---------------------------------------------------------------- R1454: the last plane with roots

def test_r1454_a1_plus_six_glues_only_to_a1_a5():
    import sympy as sp

    from strings4d import front_b18 as b18
    from strings4d.leech_plane import find_anti_isometry
    k = sp.Matrix([[2, 0], [0, 6]])                               # A1 + <6>, det 12, one root pair
    assert find_anti_isometry(k, b18.cartan((("A", 1), ("A", 5)))) is not None
    assert find_anti_isometry(k, b18.cartan((("A", 2), ("D", 4)))) is None
    assert "Z6-II" in b18.z6_types((("A", 1), ("A", 5)))
