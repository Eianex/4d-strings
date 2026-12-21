"""Tests for notes/front-b-10.md (R1290-R1297). The fast ones take about 12 s; the comparisons with
the exact modular engine of front_a3 (about 20 s per model) and the 13-profile scan need
STRINGS4D_SLOW=1."""
import os
from collections import Counter

import pytest

from strings4d import front_b10 as b
from strings4d.front_a4 import CLASS_REPS, COLOUR_SHIFT_FRAME

SLOW = pytest.mark.skipif(not os.environ.get("STRINGS4D_SLOW"), reason="set STRINGS4D_SLOW=1")


def _v(rep):
    a5, d4 = rep
    return tuple(a5) + (tuple(d4[1:]),)


CLASS_III = _v(CLASS_REPS["III"])
CLASS_I = _v(CLASS_REPS["I"])
COLOUR = _v(COLOUR_SHIFT_FRAME)
RHO6 = b.RHO6
# a level-matched lift of P2 = (6)(6)(1,2,3)(1,1,1,1,2) | (x2 x3 x4), block 4 with SU(3)^2
P2_33 = (RHO6, RHO6, (-5, 3, -1, 3, -3, 3), (-7, -7, -1, 11, 5, -1), (4, 0, -4))
# the cheapest order-six lift of P1 with a 3 + 2 + 1 block (not level matched)
P1_321 = (RHO6, RHO6, (5, 1, -3, 3, -1, -5), (-3, 1, 1, 1, 3, -3), (-2, 4, -2))


def test_r1290_coxeter_lemma_and_shift_frame_degeneracies():
    assert b.coxeter_lemma(b.A2_CARTAN) == (3, 3, 3)       # order 3, det(1 - c) = det Cartan
    assert b.coxeter_lemma(b.D4_CARTAN) == (6, 4, 4)       # order 6, det(1 - c) = det Cartan
    d = b.shift_frame_degeneracies()
    assert [n // m for n, m in d.values()] == [1, 1, 4]     # D = (1, 1, 2) for every shift V


def test_r1291_r1292_lattice_formula_reproduces_front_a4():
    # 1/6 sector: the norm-2 vectors of L* - V, each once (front-a-4: 48 singlets, class III)
    assert len(b.shell(b.scale(CLASS_III, -1), 1)) == 48
    # full net chiral index, engine values of front-a-4 (R1132-R1135): 138, 158, 170 weights
    assert sum(b.net_index(CLASS_III).values()) == 138
    assert sum(b.net_index(CLASS_I).values()) == 158
    assert sum(b.net_index(COLOUR).values()) == 170


def test_r1293_family_symmetry_tau_is_free_on_class_III():
    rep = b.symmetry_report(CLASS_III, b.TAU)
    assert rep == {"lambda_in_L": True, "invariant": True, "fixed": 0, "total": 138}


def test_r1293_sigma_a2_is_the_third_plane_in_p2():
    assert b.in_L(b.scale(P2_33, 6)) and sum(x * x for blk in P2_33 for x in blk) % 48 == 0
    rep = b.symmetry_report(P2_33, b.SIGMA_A2)
    # a glue-class shift, compensated on the right
    assert rep["invariant"] and not rep["lambda_in_L"]
    for k in (1, 2):                                        # free on the 1/6 and 1/3 sectors
        for x, _ in b.shell(P2_33, k):
            assert b.act(x, b.SIGMA_A2) != x


def test_r1295_no_321_with_the_d4_plane():
    assert b.odd_321_norms() == {30}
    for prof in ("P1", "P2"):
        lifts = b.d4_plane_lifts(prof)
        assert lifts[((3, 2, 1), True)] == 0 and lifts[((3, 2, 1), False)] > 0
        assert {p for (p, lm), n in lifts.items() if lm and n} == {(2, 2, 1, 1), (3, 3)}
    assert sum(x * x for blk in P1_321 for x in blk) % 48 == 24    # V^2 = 1/6 mod 1/3


def test_r1296_untwisted_32_rule():
    # d = r_T - r_P (twelfths): 10, 8 give one (3,2); 2, 4 give one (3b,2); 6 gives none
    assert b.untwisted_32((11, 11, 11, 1, 1, 5)) == 1      # d = 10
    assert b.untwisted_32((1, 1, 1, 5, 5, 3)) == 1         # d = 8
    assert b.untwisted_32((1, 1, 1, 11, 11, 5)) == -1      # d = 2
    assert b.untwisted_32((1, 1, 1, 9, 9, 5)) == -1        # d = 4
    assert b.untwisted_32((1, 1, 1, 7, 7, 5)) == 0         # d = 6


@SLOW
def test_r1292_blind_engine_comparison():
    from strings4d import front_a3 as fa
    from strings4d import front_a4 as f4
    p1_2211 = (RHO6, RHO6, (5, 1, -3, 3, -1, -5), (-5, 1, 1, 3, 3, -3), (-2, 4, -2))
    for V in (p1_2211, _v(CLASS_REPS["II"])):
        orb = f4.shift_frame_model(V[:4], (0,) + V[4])
        spec = fa.spectrum(orb)
        plus = Counter()
        for a in spec:
            for v, m in f4.weyl_vectors(orb, spec, sectors=[a]).items():
                t = [int(x * 12) for x in v]
                plus[tuple(tuple(t[6 * i:6 * i + 6]) for i in range(4)) + (tuple(t[25:28]),)] += m
        eng = Counter({x: plus[x] - plus[b._neg(x)] for x in plus if plus[x] > plus[b._neg(x)]})
        assert eng == b.net_index(V)


@SLOW
def test_r1295_engine_closure_fails_for_321():
    from strings4d import front_a4 as f4
    orb = f4.shift_frame_model(P1_321[:4], (0,) + P1_321[4])
    assert orb.closure_defect() > 1


@SLOW
def test_r1296_which_profiles_can_carry_321():
    scan = b.profile_321_scan()
    ok = {k: set(v) for k, v in scan.items() if v}
    assert len(ok) == 5
    for dset in ok.values():
        assert all(d in ((2,), (10,), (4,), (8,)) for d in dset)   # never 6: |N_0(3,2)| = 1
    assert (((6,), (6,), (3, 3), (1, 1, 1, 1, 1, 1)), ((2, 1), (2, 1))) not in ok
