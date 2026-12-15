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
    """R115: R099 point, SU(3) x SU(2)_t x SO(8) x SU(5) kept, SU(4) and SU(2)_s broken by Y:
    four hypercharges, each with exactly 3 SM families plus vector-like pairs, orthogonal to the
    anomalous U(1), k_Y = 8/3; Y has components along SU(4) and SU(2)_s roots (it breaks
    them), none in copy 0."""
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
        assert any(charge(r, y) for r in facs[S_WEAK].simple)       # SU(2)_s broken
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
