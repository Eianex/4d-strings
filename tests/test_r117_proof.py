"""R275–R277: obstructions to a structural proof of the R117 rule s = t (mod 3).

Author: opus-5.5-high (2026-12-16), continuing astra's line (#130). Note: notes/r117-proof.md.

* R275: the smallest point where s = t (mod 3) fails sector by sector has copy 0 and copy 2
  unshifted and only copy 3 shifted, Kac (0,0,1,0,1,0): per sector (s, t) = (-1,-1), (-2,0),
  (-3,1), (0,0), total (-6, 0). No argument sector by sector can prove the rule.
* R276: the copy-0 shift (0,3,0,0) (central D4 node, fixed by SO(8) triality, order 2) breaks
  the rule, so SO(8) triality of copy 0 is not the mechanism.
"""

from fractions import Fraction

from strings4d.hidden_neutral_scan import (
    UntwistedData,
    families_fast,
    twisted_net_fast,
    vis_matrix,
)
from strings4d.hidden_shift_scan import shift_coordinates
from test_copy0_shift_scan import total_shift
from test_left_completion import PERM
from test_orbit_twist import G
from test_other_completions import ORDER_SIX, rows_for
from test_three_family_shift import model


def _sectors(pt):
    """(s, t) of the untwisted, g (+ g^5), g^2 (+ g^4) and g^3 sectors separately."""
    mo = model()
    m, b1, g1, _ = mo
    a = shift_coordinates(mo, total_shift(*pt))
    vis = vis_matrix(g1, b1, PERM, G, rows_for(ORDER_SIX))
    tw = twisted_net_fast(m, a)
    out = []
    for sec in (UntwistedData(mo).net(a), tw[1], tw[2], tw[3]):
        clean = {q: Fraction(round(2 * float(n)), 2) for q, n in sec.items() if abs(n) > 1e-9}
        out.append(families_fast(clean, vis))
    return out


MINIMAL = ((0, 0, 0, 0), (0, 0, 0, 0, 0, 0), (0, 0, 1, 0, 1, 0))


def test_minimal_sector_counterexample():
    """R275: one shifted hidden copy suffices to break the rule sector by sector."""
    per = _sectors(MINIMAL)
    assert per == [(-1, -1), (-2, 0), (-3, 1), (0, 0)]
    assert [(s - t) % 3 for s, t in per] == [0, 1, 2, 0]
    s, t = (sum(x) for x in zip(*per, strict=True))
    assert (s, t) == (-6, 0)


def test_untwisted_sector_is_constant():
    """R275: untwisted massless states are roots of E6^4; only copy-1 roots carry visible
    charge, so the untwisted (s, t) is (-1, -1) whatever the hidden shift (here also with the
    copy-0 shifts that break the rule)."""
    for pt in (((0, 0, 0, 2), (0, 0, 0, 1, 0, 0), (0, 1, 0, 0, 0, 0)),
               ((0, 3, 0, 0), (0, 1, 0, 0, 0, 0), (1, 0, 0, 0, 0, 1))):
        assert _sectors(pt)[0] == (-1, -1)


def test_minimal_copy0_failures():
    """R276: smallest failures for the two copy-0 shifts of orders 3 and 2. (0,3,0,0) sits on
    the central D4 node, fixed by SO(8) triality, and still breaks the rule: per sector
    (-1,-1), (0,-8), (-1,-1), (0,0), total (-2, -10)."""
    per = _sectors(((0, 3, 0, 0), (0, 1, 0, 0, 0, 0), (1, 0, 0, 0, 0, 1)))
    assert per == [(-1, -1), (0, -8), (-1, -1), (0, 0)]
    per = _sectors(((0, 0, 0, 2), (0, 0, 0, 1, 0, 0), (0, 1, 0, 0, 0, 0)))
    assert per == [(-1, -1), (0, -1), (0, 0), (0, 0)]
