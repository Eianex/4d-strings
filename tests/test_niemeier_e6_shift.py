"""Tests for the shift picture of the N(E6^4) element-IV model (notes/niemeier-e6-z6ii.md §3b)."""

from collections import Counter, defaultdict

import numpy as np
import pytest
import sympy as sp

from strings4d.niemeier_e6 import (
    GluedModelE6,
    a2_2_plane_in_component,
    element,
    massless_untwisted_roots,
)
from strings4d.niemeier_e6_shift import (
    _LF,
    equivalent_shifts,
    left_coordinates,
    left_factor_shift,
    shift_model,
    simple_roots,
    unbroken_factors,
    untwisted_roots,
)
from strings4d.z6ii_anomaly import twisted_net, untwisted_net
from strings4d.z6ii_chirality import invariant_basis

TRINIFICATION = (0, 0, 0, 0, 2, 4)   # an order-3 coset (SU(3)^3 visible)
LEFT_RIGHT = (0, 0, 0, 1, 2, 3)      # an order-6 coset (SU(3) x SU(2)^2 x U(1)^2 visible)


def test_weyl_twist_is_equivalent_to_a_unique_shift():
    """Among all candidate shifts, exactly one reproduces Tr(g^k q^L0) on V_L, k = 1..5, to q^2."""
    ws = equivalent_shifts()
    assert len(ws) == 1
    assert all(x == 0 for x in ws[0][6:12])          # copy 1 (untwisted) is not shifted
    assert all((6 * x).denominator == 1 for x in ws[0])


def _nets(a):
    m, an, s = shift_model(a)
    tw = twisted_net(m, an, left=left_factor_shift)
    un = untwisted_net(m, an, untwisted_roots(m))
    return m, s, {"untw": un, 1: tw[1], 2: tw[2], 3: tw[3]}


@pytest.fixture(scope="module")
def trin():
    return _nets(TRINIFICATION)


@pytest.fixture(scope="module")
def left_right():
    return _nets(LEFT_RIGHT)


def _twisted_picture(a):
    g = element("IV")
    ku, kw = a2_2_plane_in_component(g, 0)
    m = GluedModelE6(ku, kw, g)
    tw = twisted_net(m, a)
    return m, {"untw": untwisted_net(m, a, massless_untwisted_roots(m)),
               1: tw[1], 2: tw[2], 3: tw[3]}


@pytest.mark.parametrize("which", ["trin", "left_right"])
def test_shift_picture_reproduces_the_visible_spectrum(which, request):
    """Projected on the visible (copy-1) charges, every sector agrees with the twisted picture."""
    a = TRINIFICATION if which == "trin" else LEFT_RIGHT
    m, _, nets = request.getfixturevalue(which)
    mt, ref = _twisted_picture(a)
    b1o, _ = invariant_basis(mt, 1)
    b1, g1 = invariant_basis(m, 1)
    gi = g1.inv()
    for lab in ("untw", 1, 2, 3):
        proj: dict = defaultdict(float)
        for q, n in nets[lab].items():
            p = sp.Matrix([list(q)]) * gi * b1
            proj[tuple(b1o * mt.form * p.T)] += n
        want = {k: v for k, v in ref[lab].items() if abs(v) > 1e-9}
        got = {k: v for k, v in proj.items() if abs(v) > 1e-9}
        assert set(got) == set(want)
        assert all(abs(got[k] - want[k]) < 1e-6 for k in want)


def test_gauge_group_visible_and_hidden(trin):
    """SU(3)^3 visible (copy 1) x hidden SU(3)^3 (copy 3) x SU(2)^4 (copy 2) x U(1)^6 (rank 22)."""
    m, s, _ = trin
    facs = Counter((c, len(r)) for c, r in unbroken_factors(m, s))
    assert facs == Counter({(1, 6): 3, (3, 6): 3, (2, 2): 4})
    assert len(untwisted_roots(m)) == 240


def test_one_third_sector_is_visible_hidden_bifundamentals(trin):
    """The 81 net-chiral states of the 1/3 sector have 81 distinct 22-dim charges; each is a
    triplet weight of exactly one visible SU(3) times a triplet weight of exactly one hidden
    SU(3). Every (visible, hidden) pair occurs 9 times (3 x 3 weights): nine bifundamentals."""
    m, s, nets = trin
    pos = {q: n for q, n in nets[2].items() if n > 1e-9}
    assert len(pos) == 81 and all(abs(n - 1) < 1e-6 for n in pos.values())
    facs = [(c, simple_roots(r)) for c, r in unbroken_factors(m, s) if len(r) == 6]
    pairs = Counter()
    for q in pos:
        p = left_coordinates(m, q)
        charged = [i for i, (_, sim) in enumerate(facs)
                   if any(abs(p @ _LF @ x) > 1e-9 for x in sim)]
        assert len(charged) == 2
        assert {facs[i][0] for i in charged} == {1, 3}
        pairs[tuple(charged)] += 1
    assert len(pairs) == 9 and set(pairs.values()) == {9}


@pytest.mark.parametrize("which", ["trin", "left_right"])
def test_full_anomaly_polynomial_has_universal_gs_form(which, request):
    """With all 22 charges (visible and hidden), T(x) = L(x)|x|^2/4 for random x: every
    non-abelian and mixed anomaly cancels, one anomalous U(1) (a pure Green-Schwarz term)."""
    m, _, nets = request.getfixturevalue(which)
    _, g1 = invariant_basis(m, 1)
    gm = np.array(g1.tolist(), dtype=float)
    tot: dict = defaultdict(float)
    for src in nets.values():
        for q, n in src.items():
            tot[q] += n
    qm = np.array([[float(t) for t in q] for q in tot])
    nv = np.array(list(tot.values()))
    rng = np.random.default_rng(7)
    for _ in range(3):
        x = rng.normal(size=22)
        qx = qm @ x
        t, lin = (nv * qx ** 3).sum(), (nv * qx).sum()
        assert abs(t - lin * (x @ gm @ x) / 4) < 1e-6 * max(1, abs(t))
        assert abs(lin) > 1


def test_full_spectrum_and_the_632_coupling(left_right):
    """All states (vector-like included) of the order-6 coset in the shift picture: integer,
    non-negative counts (asserted in shift_counts), the same net helicity as twisted_net, chiral
    left-handed fields in the sectors of order 6, 3 and 2 whose H-momenta add up to (1, 1, 1),
    and yet no gauge-invariant 6-3-2 cubic: sum q = 0 fails already for the visible charges."""
    from strings4d.niemeier_e6_shift import all_sectors, cubic_632
    from strings4d.z6ii_anomaly import _helicity_net
    from strings4d.z6ii_flat import left_handed_with_r

    _, _, nets = left_right
    m, an, _ = shift_model(LEFT_RIGHT)
    sec = all_sectors(m, an)
    for k, half in ((1, 1), (2, 1), (3, 2)):
        got = {q: v / half for q, v in _helicity_net(sec[k]).items() if abs(v) > 1e-9}
        want = {q: v for q, v in nets[k].items() if abs(v) > 1e-9}
        assert set(got) == set(want) and all(abs(got[q] - want[q]) < 1e-6 for q in want)
    lh = left_handed_with_r(sec)
    rb = {t: {r for (_, tt, r), n in lh.items() if tt == t and n > 0} for t in (1, 2, 3)}
    assert all(rb[t] for t in (1, 2, 3))
    assert all(sum(sp.Rational(x[i]) for x in (r1, r2, r3)) == 1
               for r1 in rb[1] for r2 in rb[2] for r3 in rb[3] for i in range(3))
    assert cubic_632(lh) == []
    # visible (copy-1) momenta alone already forbid it
    vis = {t: {tuple(np.round(left_coordinates(m, q)[6:12], 6) + 0.0)
               for (q, tt, _), n in lh.items() if tt == t and n > 0} for t in (1, 2, 3)}
    assert not any(tuple(np.round(-(np.array(a) + np.array(b)), 6) + 0.0) in vis[3]
                   for a in vis[1] for b in vis[2])
