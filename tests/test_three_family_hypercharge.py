"""R110 and R112. Continues astra's #130 while astra is offline (owner, 2026-12-15).

R110: the R099 three-family point (000123 visible; Kac labels (1,0,1,0,0,0) on copy 2 and
(0,1,0,0,1,1) on copy 3) in irreps of SO(8) x SU(2)_s x SU(3) x SU(2)_t x SU(5) x SU(4) x U(1)^7
with all 22 charges, and the search for a hypercharge: with the hidden groups unbroken there is
none (left-right reading with either SU(2) as the weak one; complete search), and the diagonal
SU(2) gives only 2 net quark doublets.

R112 (point P0): the copy-0 shift with D4 Kac labels (0,0,2,2) alone (copies 2 and 3
unshifted) also gives 3 net quark doublets for each SU(2), with hidden SU(3) x U(1)^2 x E6 x E6;
no hypercharge with the hidden groups unbroken either (the quark-doublet sector already fails).

Each test computes one spectrum (about 15 to 45 s on 2 shared CPUs).
"""

from collections import Counter
from fractions import Fraction
from functools import cache

import sympy as sp

from strings4d.hidden_shift_scan import copy0_shift, net_spectrum, shift_coordinates
from strings4d.niemeier_e6_shift import unbroken_factors
from strings4d.three_family_point import (
    Affine,
    Factor,
    anomalous_vector,
    charge,
    chiral_weights,
    classify,
    decompose,
    dot,
    search_hypercharge,
    sm_states,
    u1_basis,
)
from test_power_completions import anomaly
from test_three_family_shift import THREE, families, model, shift

S_WEAK, COLOUR, T_WEAK = 1, 2, 3          # factor indices of the visible SU(2)_s, SU(3), SU(2)_t


@cache
def point(s0, s2, s3):
    m, b1, g1, _ = model()
    s = shift(s2, s3)
    s[0, :6] += copy0_shift(s0)
    a = shift_coordinates(model(), s)
    total = net_spectrum(model(), a)
    facs = [Factor(c, rs) for c, rs in unbroken_factors(m, s / 6)]
    return total, facs, chiral_weights(total, b1, g1)


R099 = ((0, 0, 0, 0),) + THREE
P0 = ((0, 0, 2, 2), (0,) * 6, (0,) * 6)

# Left-handed irreps at the R099 point: (SO(8), SU(2)_s, SU(3), SU(2)_t, SU(5), SU(4)) dims.
IRREPS = {(1, 1, 1, 1, 1, 1): 12, (1, 1, 1, 1, 1, 4): 10, (1, 1, 1, 1, 1, 6): 3,
          (1, 1, 1, 1, 5, 1): 6, (1, 1, 1, 1, 5, 4): 1, (1, 1, 1, 1, 10, 1): 4,
          (1, 1, 1, 2, 1, 1): 10, (1, 1, 1, 2, 1, 4): 2, (1, 1, 1, 2, 5, 1): 3,
          (1, 1, 3, 1, 1, 1): 12, (1, 1, 3, 1, 1, 4): 1, (1, 1, 3, 1, 1, 6): 1,
          (1, 1, 3, 1, 5, 1): 2, (1, 1, 3, 2, 1, 1): 3, (1, 2, 1, 1, 1, 1): 6,
          (1, 2, 1, 1, 1, 4): 4, (1, 2, 1, 1, 5, 1): 3, (1, 2, 1, 2, 1, 1): 1,
          (1, 2, 3, 1, 1, 1): 3, (1, 2, 3, 2, 1, 1): 1, (8, 1, 1, 1, 1, 1): 6}


def hypercharge_space(total, facs, weak, hidden):
    _, b1, g1, _ = model()
    keep = [facs[COLOUR], facs[weak]] + [facs[h] for h in hidden]
    ys = u1_basis(b1, keep)
    base = Affine(len(ys)).add([dot(anomalous_vector(total, b1, g1), y) for y in ys],
                               Fraction(0))
    return ys, base


def test_three_family_point_irreps():
    """94 left-handed irreps (496 states), every weight of chirality +-1; 7 U(1)'s (2 visible,
    2 in copy 2, 3 in copy 3; none in copy 0); the anomalous U(1) has components in copies 1,
    2 and 3; the visible colour content per SU(2) is the R099 table."""
    total, facs, w = point(*R099)
    assert [(f.copy, len(f.pos)) for f in facs] == [(0, 12), (1, 1), (1, 3), (1, 1), (2, 10),
                                                    (3, 6)]
    hw = decompose(Counter({k: 1 for k, v in w.items() if v > 0}), facs)
    assert set(hw.values()) == {1}
    dims = Counter(tuple(f.dim(x) for f in facs) for x in hw)
    assert dims == IRREPS
    assert sum(n * sp.prod(k) for k, n in dims.items()) == 496
    _, b1, g1, _ = model()
    ys = u1_basis(b1, facs)
    assert [[c for c in range(4) if any(y[6 * c:6 * c + 6])] for y in ys] == [
        [1], [1], [2], [2], [3], [3], [3]]
    a = anomalous_vector(total, b1, g1)
    assert [dot(a, y) for y in ys] == [72, 0, 48, -40, -96, 72, -24]
    lin, gs = anomaly({q: sp.Rational(n.numerator, n.denominator) for q, n in total.items()}, g1)
    assert gs == 0 and lin != 0


def test_no_hypercharge_with_the_hidden_groups_unbroken():
    """Left-right reading (SU(2)_s or SU(2)_t weak, the other broken, its T3 allowed in Y), Y in
    the 8-dim Cartan commuting with SU(3) x SU(2)_L x SO(8) x SU(5) x SU(4) and orthogonal to
    the anomalous U(1): no Y gives exactly 3 SM families plus SM-vector-like states. The
    quark-doublet sector alone fixes Y up to a plane (one solution subspace, s weak)."""
    total, facs, w = point(*R099)
    for weak in (S_WEAK, T_WEAK):
        ys, base = hypercharge_space(total, facs, weak, (0, 4, 5))
        assert len(ys) == 8
        cls = classify(sm_states(w, facs, COLOUR, weak, ys), (0, 1))
        assert sum(sign * m for c, sign, m, _ in cls if c == "Q") == 3
        forms = [[charge(x, y) for y in ys] for *_, x in cls]
        assert search_hypercharge(cls, forms, base)[0] == []


def test_diagonal_su2_gives_two_doublets():
    """SU(2)_diag in SU(2)_s x SU(2)_t: (3b,2,1) and (3b,1,2) give 2 net quark doublets and the
    bidoublet (3b,2,2) becomes a colour triplet weak triplet plus a weak singlet: 2 families
    and a chiral weak-triplet quark, not 3 families."""
    total, facs, w = point(*R099)
    hw = decompose(Counter({k: 1 for k, v in w.items() if v > 0}),
                   [facs[S_WEAK], facs[COLOUR], facs[T_WEAK]])
    net = Counter()
    for x, n in hw.items():
        lab = facs[COLOUR].labels(x)
        if lab == (0, 0):
            continue
        sign = 1 if lab == (0, 1) else -1
        net[(facs[S_WEAK].dim(x), facs[T_WEAK].dim(x))] += sign * n
    assert net == {(2, 1): 1, (1, 2): 1, (2, 2): 1, (1, 1): -8}
    diag_doublets = net[2, 1] + net[1, 2]
    diag_triplets = net[2, 2]
    assert (diag_doublets, diag_triplets) == (2, 1)


def test_copy0_three_family_point():
    """P0: copy-0 D4 Kac labels (0,0,2,2), nothing else: 3 net quark doublets for each SU(2);
    hidden SU(3) (copy 0) x E6 x E6 (copies 2, 3); anomaly free up to Green-Schwarz; no
    hypercharge with the hidden groups unbroken (the quark doublets already fail)."""
    total, facs, w = point(*P0)
    _, b1, g1, _ = model()
    assert families(total)[0] == (-3, -3)
    assert [(f.copy, len(f.pos)) for f in facs] == [(0, 3), (1, 1), (1, 3), (1, 1), (2, 36),
                                                    (3, 36)]
    lin, gs = anomaly({q: sp.Rational(n.numerator, n.denominator) for q, n in total.items()}, g1)
    assert gs == 0 and lin != 0
    for weak in (S_WEAK, T_WEAK):
        ys, base = hypercharge_space(total, facs, weak, (0, 4, 5))
        cls = classify(sm_states(w, facs, COLOUR, weak, ys), (0, 1))
        forms = [[charge(x, y) for y in ys] for *_, x in cls]
        assert search_hypercharge(cls, forms, base)[0] == []
