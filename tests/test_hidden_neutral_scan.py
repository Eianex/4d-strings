"""R114 and R115. Continues astra's #130 while astra is offline (owner, 2026-12-15).

R114 (correction): the R110 hypercharge search paired a (3,2) state with a (3b,2) state by
Y_i = Y_j; a vector-like pair is (R, Y) + (Rbar, -Y), so the equation is Y_i + Y_j = 0 (same
for (3b,1) with (3,1)). Fixed in three_family_point (search_hypercharge, coincidence_forms);
`test_pairing_sign` is the regression test. With the fix, R110's statement (R099 point, hidden
groups unbroken) and R112's (P0, every choice of broken hidden groups) still hold.

R115: at the R099 point, breaking SU(4) (copy 3) with SU(2)_t weak, there IS a hypercharge:
exactly 3 SM families plus vector-like pairs and Y = 0 states, Y orthogonal to the anomalous
U(1); four solutions, k_Y = 2|Y|^2 = 8/3.

Also: the fast path of the whole scan (FastShell.at, cached right movers, UntwistedData,
families_fast) gives exactly the slow net spectrum.
"""

import os
from fractions import Fraction

import pytest

from strings4d.hidden_neutral_scan import (
    UntwistedData,
    families_fast,
    net_spectrum_fast,
    staged_search,
    vis_matrix,
)
from strings4d.hidden_shift_scan import net_spectrum, shift_coordinates
from strings4d.three_family_point import (
    Affine,
    anomalous_vector,
    charge,
    classify,
    dot,
    is_three_families,
    search_hypercharge,
    sm_states,
)
from test_copy0_shift_scan import total_shift
from test_left_completion import PERM
from test_orbit_twist import G
from test_other_completions import ORDER_SIX, rows_for
from test_three_family_hypercharge import (
    COLOUR,
    P0,
    R099,
    S_WEAK,
    T_WEAK,
    hypercharge_space,
    point,
)
from test_three_family_shift import families, model

SLOW = os.environ.get("STRINGS4D_SLOW") == "1"
F = Fraction


def test_fast_path_matches_slow():
    """R111's point (copy-0 shift and both hidden copies shifted): identical net spectrum and
    identical (s, t) on the fast and the slow path."""
    mo = model()
    _, b1, g1, _ = mo
    a = shift_coordinates(mo, total_shift((2, 0, 0, 4), (3, 0, 0, 0, 0, 0), (0, 0, 0, 0, 2, 2)))
    fast = net_spectrum_fast(mo, a, UntwistedData(mo))
    slow = net_spectrum(mo, a)
    assert fast == slow
    vis = vis_matrix(g1, b1, PERM, G, rows_for(ORDER_SIX))
    assert families_fast(fast, vis) == families(slow)[0] == (-3, -1)


def _toy():
    """c = (c0, c1) with c0 = 1. SM content from c0; a (3,2) at Y = c1 and a (3b,2) at
    Y = 1/3 + c1. The only solution is c1 = -1/6: the pair (3,2)_{-1/6} + (3b,2)_{+1/6} is
    vector-like. Neither state can sit at the SM value 1/6 instead."""
    cls = [("Q", 1, 3, None), ("Q", 1, 1, None), ("Q", -1, 1, None),
           ("D", 1, 3, None), ("D", 1, 3, None), ("L", 1, 3, None), ("E", 1, 3, None)]
    forms = [[F(1, 6), F(0)], [F(0), F(1)], [F(1, 3), F(1)],
             [F(-2, 3), F(0)], [F(1, 3), F(0)], [F(-1, 2), F(0)], [F(1), F(0)]]
    base = Affine(2).add([F(1), F(0)], F(1))
    return cls, forms, base


def test_pairing_sign():
    cls, forms, base = _toy()
    assert is_three_families(cls, [F(1, 6), F(-1, 6), F(1, 6), F(-2, 3), F(1, 3), F(-1, 2),
                                   F(1)])
    for sols in (search_hypercharge(cls, forms, base)[0], staged_search(cls, forms, base)[0],
                 staged_search(cls, forms, base, fail_first=False)[0]):
        assert [s.point() for s in sols] == [[F(1), F(-1, 6)]]


def _search(pt, weak, hidden, **kw):
    total, facs, w = point(*pt)
    ys, base = hypercharge_space(total, facs, weak, hidden)
    cls = classify(sm_states(w, facs, COLOUR, weak, ys), (0, 1))
    forms = [[charge(x, y) for y in ys] for *_, x in cls]
    return total, facs, ys, cls, forms, staged_search(cls, forms, base, **kw)[0]


def test_r099_hypercharge_with_su4_broken():
    """R115: R099 point, SU(3) x SU(2)_t x SO(8) x SU(5) kept, SU(4) broken by Y: four
    hypercharges, each with exactly 3 SM families plus vector-like pairs, orthogonal to the
    anomalous U(1), k_Y = 8/3; Y breaks SU(4) (component along its roots) but commutes with
    SU(2)_s, and has no component in copy 0."""
    total, facs, ys, cls, forms, sols = _search(R099, T_WEAK, (0, 4))
    _, b1, g1, _ = model()
    an = anomalous_vector(total, b1, g1)
    assert len(sols) == 4
    for aff in sols:
        assert len(aff.rows) == aff.n
        c = aff.point()
        y = [sum((ci * v[j] for ci, v in zip(c, ys, strict=True)), F(0)) for j in range(24)]
        assert is_three_families(cls, [charge(x, y) for *_, x in cls])
        assert dot(an, y) == 0
        assert 2 * dot(y, y) == F(8, 3)
        assert not any(y[:6])
        assert any(charge(r, y) for r in facs[5].simple)            # SU(4) broken
        assert not any(charge(r, y) for r in facs[S_WEAK].simple)   # SU(2)_s unbroken
        assert not any(charge(r, y) for f in (0, 4) for r in facs[f].simple)


# R099 point, staged search (fail-first), per kept hidden set and weak SU(2): # solutions.
# Hidden factor indices: 0 = SO(8) (copy 0), 4 = SU(5) (copy 2), 5 = SU(4) (copy 3).
R099_TABLE = {((0, 4, 5), "s"): 0, ((0, 4, 5), "t"): 0, ((0, 4), "s"): 0, ((0, 4), "t"): 4,
              ((0, 5), "s"): 0}


@pytest.mark.parametrize("hidden,weak", [((0, 4, 5), "s"), ((0, 4, 5), "t"), ((0, 4), "s")])
def test_r099_table_fast(hidden, weak):
    """R110 with the corrected pairing: still no hypercharge with the hidden groups unbroken
    (both readings), nor with SU(4) broken and SU(2)_s weak."""
    sols = _search(R099, {"s": S_WEAK, "t": T_WEAK}[weak], hidden)[-1]
    assert len(sols) == R099_TABLE[hidden, weak]


@pytest.mark.parametrize("hidden", [(0, 4, 5), (0, 4), (4, 5), ()])
def test_p0_no_hypercharge(hidden):
    """R112 with the corrected pairing: no hypercharge at P0 (hidden 0 = SU(3)' of copy 0,
    4, 5 = the two E6), for both readings; () breaks every hidden group, so it covers every
    choice."""
    for weak in (S_WEAK, T_WEAK):
        assert _search(P0, weak, hidden)[-1] == []


def test_hidden_singlet_count():
    """Coloured left-handed states and those in hidden singlets (Weyl-character count): R099
    point 144 and 84 (the R110 irreps: (3,4), (3,6) and 2 (3,5) of SU(4) x SU(5) carry hidden
    charge, 60 states); P0 156 and 57 (hidden SU(3)' x E6 x E6)."""
    from strings4d.hidden_neutral_scan import hidden_singlet_count
    _, facs, w = point(*R099)
    assert hidden_singlet_count(w, facs, COLOUR, (0, 4, 5)) == (144, 84)
    _, facs, w = point(*P0)
    assert hidden_singlet_count(w, facs, COLOUR, (0, 4, 5)) == (156, 57)


def _st(s0, s2, s3):
    mo = model()
    _, b1, g1, _ = mo
    a = shift_coordinates(mo, total_shift(s0, s2, s3))
    vis = vis_matrix(g1, b1, PERM, G, rows_for(ORDER_SIX))
    return families_fast(net_spectrum_fast(mo, a, UntwistedData(mo)), vis)


def test_mod_three_copy0_examples():
    """R117: y0 = D4 Kac (0,0,0,6) gives the same (s, t) as y0 = 0 (here on the R099 point and
    on one (0, -3) point); the order-3 shift (0,0,0,2) breaks s = t mod 3 already with one more
    hidden shift."""
    from test_three_family_shift import THREE
    for s2, s3 in (THREE, ((0, 1, 0, 0, 0, 0), (2, 0, 1, 0, 0, 1))):
        assert _st((0, 0, 0, 6), s2, s3) == _st((0, 0, 0, 0), s2, s3)
    s, t = _st((0, 0, 0, 2), (0, 0, 0, 0, 0, 3), (0, 0, 0, 0, 1, 1))
    assert (s, t) == (-1, -3) and (s - t) % 3


P1 = ((0, 0, 0, 2), (0, 1, 0, 0, 1, 1), (1, 0, 0, 0, 0, 4))


def _kept_solutions(pt, weak_name):
    """(s, t), hidden factor data, coloured-state count, and per solution (k_Y, Y) of the staged
    search with SU(3) x the weak SU(2) x every hidden group unbroken; also asserts that the model
    is anomaly free up to GS and every solution has exactly 3 SM families, is orthogonal to the
    anomalous U(1) and commutes with the hidden groups."""
    import sympy as sp

    from strings4d.hidden_neutral_scan import (
        chiral_weights_fast,
        hidden_singlet_count,
        weight_matrix,
    )
    from strings4d.niemeier_e6_shift import unbroken_factors
    from strings4d.three_family_point import Factor, u1_basis
    from test_power_completions import anomaly
    mo = model()
    m, b1, g1, _ = mo
    total = net_spectrum_fast(mo, shift_coordinates(mo, total_shift(*pt)), UntwistedData(mo))
    lin, gs = anomaly({q: sp.Rational(n.numerator, n.denominator) for q, n in total.items()}, g1)
    assert gs == 0 and lin != 0
    st = families_fast(total, vis_matrix(g1, b1, PERM, G, rows_for(ORDER_SIX)))
    facs = [Factor(c, rs) for c, rs in unbroken_factors(m, total_shift(*pt) / 6)]
    vis = [i for i, f in enumerate(facs) if f.copy == 1]
    assert [len(facs[i].pos) for i in vis] == [1, 3, 1]
    colour, (sw, tw) = vis[1], (vis[0], vis[2])
    weak, other = (sw, tw) if weak_name == "s" else (tw, sw)
    hidden = [i for i, f in enumerate(facs) if f.copy != 1]
    w = chiral_weights_fast(total, weight_matrix(g1, b1))
    ys = u1_basis(b1, [facs[colour], facs[weak]] + [facs[h] for h in hidden])
    an = anomalous_vector(total, b1, g1)
    base = Affine(len(ys)).add([dot(an, y) for y in ys], F(0))
    cls = classify(sm_states(w, facs, colour, weak, ys), (0, 1))
    forms = [[charge(x, y) for y in ys] for *_, x in cls]
    out = []
    for aff in staged_search(cls, forms, base)[0]:
        assert len(aff.rows) == aff.n
        c = aff.point()
        y = [sum((ci * v[j] for ci, v in zip(c, ys, strict=True)), F(0)) for j in range(24)]
        assert is_three_families(cls, [charge(x, y) for *_, x in cls])
        assert dot(an, y) == 0
        assert not any(charge(r, y) for h in hidden for r in facs[h].simple)
        out.append((2 * dot(y, y), any(charge(r, y) for r in facs[other].simple)))
    hid = [(facs[i].copy, len(facs[i].pos), facs[i].rank) for i in hidden]
    return st, hid, hidden_singlet_count(w, facs, colour, hidden), out


P1 = ((0, 0, 0, 2), (0, 1, 0, 0, 1, 1), (1, 0, 0, 0, 0, 4))
P2 = ((0, 0, 0, 0), (0, 0, 2, 0, 0, 1), (0, 1, 0, 0, 1, 1))


def test_three_families_with_hidden_groups_unbroken():
    """R116: P1 = copy-0 D4 Kac (0,0,0,2), copy 2 (0,1,0,0,1,1), copy 3 (1,0,0,0,0,4); (s, t) =
    (-1, -3); hidden SU(4) (copy 0) x SU(4) (copy 2) x SO(8) (copy 3) x U(1)'s; 72 coloured
    left-handed states, 12 of them with hidden charge. With SU(2)_t weak and every hidden group
    unbroken there is exactly one hypercharge (3 SM families plus vector-like pairs and Y = 0
    states, orthogonal to the anomalous U(1)), k_Y = 35/3; it also commutes with SU(2)_s."""
    st, hid, col, sols = _kept_solutions(P1, "t")
    assert st == (-1, -3)
    assert hid == [(0, 6, 3), (2, 6, 3), (3, 12, 4)]
    assert col == (72, 60)
    assert sols == [(F(35, 3), False)]


def test_gut_normalised_hypercharge_at_y0_zero():
    """R116: P2 = copy 0 unshifted, copy 2 (0,0,2,0,0,1), copy 3 (0,1,0,0,1,1) (R099's copy-3
    shift); (s, t) = (-3, 0); hidden SO(8) x SU(2) x SU(4) x SU(4) x U(1)'s. SU(2)_s weak, every
    hidden group unbroken: two hypercharges, k_Y = 5/3 (the SU(5) value) and 17/3; neither
    breaks SU(2)_t."""
    st, hid, col, sols = _kept_solutions(P2, "s")
    assert st == (-3, 0)
    assert hid == [(0, 12, 4), (2, 1, 1), (2, 6, 3), (3, 6, 3)]
    assert sorted(sols) == [(F(5, 3), False), (F(17, 3), False)]


@pytest.mark.skipif(not SLOW, reason="whole scan of 16172 points, about 3 h on one CPU")
def test_whole_scan():
    """R116 and R117: (s, t) at every level-matched point (fast path), and s = t mod 3 at every
    point exactly for y0 = 0 and the three D4 Kac points with a 6 on an outer node (each giving
    the same (s, t) as y0 = 0 point by point)."""
    from collections import Counter, defaultdict

    from test_copy0_shift_scan import level_matched_points
    mo = model()
    _, b1, g1, _ = mo
    unt = UntwistedData(mo)
    vis = vis_matrix(g1, b1, PERM, G, rows_for(ORDER_SIX))
    got, ok = {}, defaultdict(set)
    for p in level_matched_points():
        a = shift_coordinates(mo, total_shift(*p))
        got[p] = families_fast(net_spectrum_fast(mo, a, unt), vis)
        ok[p[0]].add((got[p][0] - got[p][1]) % 3 == 0)
    assert Counter(got.values()) == WHOLE_SCAN
    assert sorted(k for k, v in ok.items() if v == {True}) == [
        (0, 0, 0, 0), (0, 0, 0, 6), (0, 0, 6, 0), (6, 0, 0, 0)]
    assert len(ok) == 40
    for s0 in ((0, 0, 0, 6), (0, 0, 6, 0), (6, 0, 0, 0)):
        assert all(got[s0, s2, s3] == got[(0,) * 4, s2, s3] for z, s2, s3 in got if not any(z))


# (s, t) -> number of points over the 16172 level-matched points (scratch run, 15 Dec 2026).
WHOLE_SCAN = {(-12, 0): 6, (-10, -2): 6, (-8, -2): 24, (-7, -2): 12, (-7, -1): 24, (-6, -6): 24,
              (-6, -1): 6, (-6, 0): 78, (-5, -2): 36, (-5, -1): 48, (-5, 0): 6, (-4, -4): 210,
              (-4, -2): 48, (-4, -1): 240, (-4, 0): 12, (-3, -3): 336, (-3, -2): 96,
              (-3, -1): 636, (-3, 0): 300, (-2, -10): 6, (-2, -8): 24, (-2, -7): 12,
              (-2, -5): 36, (-2, -4): 48, (-2, -3): 96, (-2, -2): 1572, (-2, -1): 1422,
              (-2, 0): 210, (-2, 1): 24, (-1, -7): 24, (-1, -6): 6, (-1, -5): 48, (-1, -4): 240,
              (-1, -3): 636, (-1, -2): 1422, (-1, -1): 4804, (-1, 0): 402, (-1, 1): 72,
              (0, -12): 6, (0, -6): 78, (0, -5): 6, (0, -4): 12, (0, -3): 300, (0, -2): 210,
              (0, -1): 402, (0, 0): 1030, (0, 1): 24, (1, -2): 24, (1, -1): 72, (1, 0): 24,
              (1, 1): 576, (2, 2): 108, (3, 3): 36, (6, 6): 12}


def test_whole_scan_table():
    """2436 points with 3 net quark doublets for at least one SU(2) (372 for both)."""
    assert sum(WHOLE_SCAN.values()) == 16172
    assert sum(n for (s, t), n in WHOLE_SCAN.items() if 3 in (abs(s), abs(t))) == 2436
    assert sum(n for (s, t), n in WHOLE_SCAN.items() if abs(s) == abs(t) == 3) == 372
    assert all(WHOLE_SCAN[t, s] == n for (s, t), n in WHOLE_SCAN.items())
