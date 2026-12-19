"""R292-R293: the R277 anomaly route to s = t (mod 3) with all 18 Cartan directions that commute
with SU(3) x SU(2)_s x SU(2)_t (the rank-22 Cartan minus the visible non-abelian part).

Author: opus-5.5-high (2026-12-16), astra's line (#130). Note: notes/r117-anomaly.md.

* universality: B_s(x) = B_t(x) for all 18 directions (Green-Schwarz, both SU(2) at level 1);
* the colour-centre vector x of R277 (p.x = +-1/3 mod 1 on colour triplets, integral on
  colourless SU(2)-charged weights) exists at P2 and at a y0 = (0,0,0,2) rule-breaking point,
  but not at the y0 = 0 point with only copy 3 shifted by (0,0,0,0,0,6);
* where it exists, s - t = l_t - l_s (mod 3) with l = L/4, an identity: at y0 = 0 the lepton
  side vanishes mod 3, at y0 = (0,0,0,2) it does not;
* the stronger vector (integral mod 3 on the colourless weights), which would prove the rule,
  does not exist, not even in Z_(3).
"""

from functools import cache

from strings4d.hidden_neutral_scan import (
    UntwistedData,
    chiral_weights_fast,
    families_fast,
    net_spectrum_fast,
    vis_matrix,
    weight_matrix,
)
from strings4d.hidden_shift_scan import shift_coordinates
from strings4d.niemeier_e6_shift import unbroken_factors
from strings4d.r117_anomaly import (
    colour_centre_vector,
    lepton_sums,
    mixed_anomalies,
    mod3,
    weight_data,
)
from strings4d.three_family_point import Factor
from test_copy0_shift_scan import model, total_shift
from test_left_completion import PERM
from test_orbit_twist import G
from test_other_completions import ORDER_SIX, rows_for

P2 = ((0, 0, 0, 0), (0, 0, 2, 0, 0, 1), (0, 1, 0, 0, 1, 1))
NO_CENTRE = ((0, 0, 0, 0), (0, 0, 0, 0, 0, 0), (0, 0, 0, 0, 0, 6))
BROKEN = ((0, 0, 0, 2), (0, 0, 0, 1, 0, 0), (0, 1, 0, 0, 0, 0))


@cache
def _data(pt):
    mo = model()
    m, b1, g1, _ = mo
    total = net_spectrum_fast(mo, shift_coordinates(mo, total_shift(*pt)), UntwistedData(mo))
    st = families_fast(total, vis_matrix(g1, b1, PERM, G, rows_for(ORDER_SIX)))
    facs = [Factor(c, rs) for c, rs in unbroken_factors(m, total_shift(*pt) / 6)]
    vi = [i for i, f in enumerate(facs) if f.copy == 1]
    colour = next(i for i in vi if len(facs[i].pos) == 3)
    sw, tw = [i for i in vi if len(facs[i].pos) == 1]
    w = chiral_weights_fast(total, weight_matrix(g1, b1))
    ys, rows = weight_data(w, facs, colour, sw, tw, b1)
    return st, ys, rows


def _identity(pt):
    """(s, t, l_s, l_t) with the R277 vector; asserts S = 12 (s, t) and the mod-3 identity."""
    (s, t), _, rows = _data(pt)
    k = colour_centre_vector(rows, 1, local=True)
    assert k is not None
    ls, lt, ss, st = lepton_sums(rows, k)
    assert (ss, st) == (12 * s, 12 * t)
    assert (mod3(ls / 4) - mod3(lt / 4) + s - t) % 3 == 0
    return s, t, mod3(ls / 4), mod3(lt / 4)


def test_universality():
    for pt in (P2, NO_CENTRE, BROKEN):
        _, ys, rows = _data(pt)
        assert len(ys) == 18
        bs, bt = mixed_anomalies(rows)
        assert bs == bt


def test_identity_at_y0_zero():
    s, t, ls, lt = _identity(P2)
    assert (s, t) == (-3, 0) and ls == lt


def test_identity_where_the_rule_fails():
    s, t, ls, lt = _identity(BROKEN)
    assert (s, t) == (-1, -2) and (ls - lt) % 3 == 2


def test_no_colour_centre_vector():
    (s, t), _, rows = _data(NO_CENTRE)
    assert (s, t) == (0, 0)
    assert colour_centre_vector(rows, 1) is None
    assert colour_centre_vector(rows, 1, local=True) is None


def test_no_proof_vector():
    for pt in (P2, BROKEN):
        _, _, rows = _data(pt)
        assert colour_centre_vector(rows, 3, local=True) is None
