"""Tests for notes/front-b-11.md (R1300-R1306). The fast ones take about 15 s; the blind comparisons
of the any-plane counter with the exact modular engine (N(D4^6) and N(A2^12), about 30 s each) need
STRINGS4D_SLOW=1."""
import os
import random
from fractions import Fraction as Fr

import pytest
import sympy as sp

from strings4d import front_b10 as b
from strings4d import front_b11 as f
from strings4d.front_a4 import CLASS_REPS

SLOW = pytest.mark.skipif(not os.environ.get("STRINGS4D_SLOW"), reason="set STRINGS4D_SLOW=1")

A5, D4 = CLASS_REPS["III"]
CLASS_III = tuple(A5) + (tuple(D4[1:]),)


def test_r1300_r1301_family_z3_is_canonical_and_exists_for_four_profiles():
    scan = f.family_z3_scan()
    assert len(scan) == 13
    ok = {k: v for k, v in scan.items() if v}
    assert len(ok) == 4
    for (a5c, _), found in ok.items():
        assert a5c[:3] == ((6,), (6,), (3, 3))
        # unique up to inversion: tau = g^(l/3) on every 3-divisible cycle (or its inverse)
        assert sorted(found) == [((1, 1, 1, 1), (4, 4, 4, 0)), ((2, 2, 2, 2), (2, 2, 2, 0))]


def test_r1300_free_exactly_on_the_one_third_plane_sectors():
    for k in range(6):
        assert f.residue_obstruction(CLASS_III, b.TAU, k) == (k % 3 != 0)
    for k in (1, 2):                       # twining count: no fixed vector of norm 2
        assert f.fixed_vectors(CLASS_III, b.TAU, k) == 0
    assert f.fixed_vectors(CLASS_III, b.TAU, 3) == 16       # the 1/2 sector: all tau-singlets


def test_r1302_no_gauge_type_tau_in_the_m24_frame():
    octs = f.octads()
    assert len(octs) == 759 and f.is_steiner_5_8_24(octs)
    rng = random.Random(0)
    for _ in range(50):
        pts = rng.sample(range(24), 6)
        assert f.permutation_frame_tau_excluded(octs, pts[0], pts[1:])


def test_r1304_sign_rules_derived_from_ramond_weights():
    # one helicity in the 1/6 sectors, two in the 1/3 and 1/2 sectors (fixed-plane zero modes)
    assert f.ramond_weights(1) == ((-f.HALF, Fr(1, 12)),)
    assert [h for h, _ in f.ramond_weights(2)] == [-f.HALF, f.HALF]
    for k in (0, 1, 2, 3):
        for i in range(36):
            assert f.sector_sign(k, Fr(i, 36)) == f.r1292_sign(k, Fr(i, 36))


def test_r1303_any_plane_counter_reproduces_class_iii():
    from strings4d.niemeier_a5d4 import A5_BASIS, D4_BASIS, GluedA5D4, d4_plane, shift_vector
    sm = f.from_glued(GluedA5D4(d4_plane(), sp.eye(24)), list(shift_vector(A5, D4)))
    sm.ambient = sm.ambient * sp.diag(*([A5_BASIS] * 4), D4_BASIS)
    n = sm.net_index()

    def to27(lab):
        t = [int(z * 12) for z in lab]
        return tuple(tuple(t[6 * i:6 * i + 6]) for i in range(4)) + (tuple(t[25:28]),)
    assert sum(n.values()) == 138
    assert {to27(k): v for k, v in n.items()} == b.net_index(CLASS_III)
    # the torsion rule of R1292 is now an output: P_2 + 2V has the 54 vectors of L*_3 + 2V
    assert len(sm.shell(2, 2)) == 54 and len(sm.shell(3, 3)) == 16


def test_r1305_coupling_textures_in_class_iii():
    r = f.coupling_patterns(CLASS_III)
    assert r["orbits"] == (16, 18)
    assert sum(r["FFFX"].values()) == 0
    # F_a F_b T_c: a, b, c always distinct along one tau-orbit per orbit triple
    assert set(r["FFT"]) == {(1, 2), (2, 1)} and sum(r["FFT"].values()) == 48


def _engine_vs_counter(name, ku, kw, v_amb):
    from collections import Counter

    from strings4d import front_a3 as fa
    from strings4d.niemeier_completion import GluedModelNiemeier
    sm = f.from_glued(GluedModelNiemeier(name, ku, kw, sp.eye(24)), v_amb)
    n = sm.net_index()
    orb = fa.Orbifold(6, sm.gram_l, sm.gram_r, sm.action, sm.h, (), fa.Z6II_ANGLES, fa.Z6II_V)
    assert orb.closure_defect() < 1e-10
    spec = fa.spectrum(orb)
    inv = orb.I
    gi = (inv.basis * (orb.gram_l - orb.gram_r) * inv.basis.T).inv()
    amb = inv.basis * sm.ambient
    plus = Counter()
    for st in spec.values():
        for (ch, r, _), m in st.items():
            if r[0] == f.HALF:
                x = sp.Matrix([list(ch)]) * gi * amb
                plus[tuple(sp.Rational(t) for t in x)] += m

    def neg(x):
        return tuple(-t for t in x)
    eng = Counter({x: plus[x] - plus[neg(x)] for x in plus if plus[x] > plus[neg(x)]})
    return eng, n


@SLOW
def test_r1303_blind_engine_comparison_d4_6():
    from strings4d.niemeier_completion import to_root_coordinates
    ku = to_root_coordinates("D", 4, (2, 0, 0, 0)).row_join(sp.zeros(1, 20))
    kw = to_root_coordinates("D", 4, (-1, 1, 1, 1)).row_join(sp.zeros(1, 20))
    v = sp.zeros(1, 4)
    for w in ((1, 1, 0, 0), (1, 1, 0, 0), (0, 0, 0, 0), (2, 2, 0, 0), (0, 0, 0, 0)):
        v = v.row_join(to_root_coordinates("D", 4, [Fr(x, 6) for x in w]))
    eng, n = _engine_vs_counter("D4^6", ku, kw, list(v))
    assert sum(n.values()) == 152 and eng == n


@SLOW
def test_r1303_blind_engine_comparison_a2_12_diagonal_plane():
    ku = sp.Matrix([[1, 0, 1, 0] + [0] * 20])        # diagonal A2(2) across two A2 components
    kw = sp.Matrix([[0, 1, 0, 1] + [0] * 20])
    ws = [(1, -1), (3, 0), (0, 0), (1, 0), (1, 1), (0, 0), (1, 2), (0, 0), (1, 2), (2, 2)]
    v = [0, 0, 0, 0] + [sp.Rational(x, 6) for w in ws for x in w]
    eng, n = _engine_vs_counter("A2^12", ku, kw, v)
    assert sum(n.values()) == 228 and eng == n
