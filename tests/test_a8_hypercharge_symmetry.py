"""The two hypercharges of the A8^3 family (#186, notes/niemeier-a8-family.md) are exchanged by a
lattice symmetry theta that maps the whole massless spectrum to itself (opus-5.5-high, 2026-12-13).

theta = -sigma on R^27, sigma a coordinate permutation (copy 1: 10<->11, 12<->16, 13<->15,
14<->17; copies 0 and 2: the reflections of their cycles). Checked: theta preserves N(A8^3),
inverts the frame element, sends the plane F to -F, FIRST to SECOND, the four FI singlets to
themselves, the trace T to itself, the signed net spectrum (180 weights, 22 charges) to itself,
every left-handed field of the shift picture (with R charges and multiplicity) to a field of the
same sector, and the 24 cubic 6-3-2 triples to themselves. With the right-moving R below,
(theta, R) is an automorphism of the Narain lattice with R^-1 theta_R R = theta_R^-1.
"""

import sys
from collections import Counter
from pathlib import Path

import sympy as sp

from strings4d.a8_family import FIRST, SECOND, singlet_momenta
from strings4d.niemeier_a8 import frame_actions
from strings4d.niemeier_a8_model import ORTHO, GluedModelA8, element_matrix, niemeier_a8_basis

SIGMA = [0, 2, 1, 6, 5, 4, 3, 8, 7, 9, 11, 10, 16, 15, 17, 13, 12, 14,
         18, 20, 19, 23, 22, 21, 26, 25, 24]
R_RIGHT = sp.Matrix([[-1, -1, 0, 0, 0, 0], [0, 1, 0, 0, 0, 0], [0, 0, -1, -1, -1, -1],
                     [0, 0, 0, -1, 0, 0], [0, 0, 0, 1, 0, 1], [0, 0, 0, 1, 1, 0]])
X = [2, -5, -12, -10, -8, -6, -4, -2]
Y = [8, 7, 6, 5, 4, 3, 2, 1]


def _theta():
    th = sp.zeros(27, 27)
    for i, j in enumerate(SIGMA):
        th[i, j] = -1
    return th


def _act():
    return next(a for a in frame_actions() if len(a.cycles) == 3
                and a.cycles[1].returns == (1, 2, 3, 3))


def test_theta_is_a_lattice_symmetry_exchanging_the_hypercharges():
    th = _theta()
    n = niemeier_a8_basis() * ORTHO
    c = n * th * n.T * (n * n.T).inv()
    assert c * n == n * th and all(t.is_integer for t in c)
    act = _act()
    p = sp.eye(27)[list(act.coordinate_permutation()), :] * act.sign
    assert th.inv() * p * th == p**5
    u = sp.Matrix.vstack(sp.Matrix([X + X + Y]) / 9, -sp.Matrix([Y + X + X]) / 9) * ORTHO
    assert u * th == -u
    assert sp.Matrix([FIRST]) * th == sp.Matrix([SECOND])
    s = singlet_momenta()
    assert sorted(map(tuple, (s * th).tolist())) == sorted(map(tuple, s.tolist()))


def test_theta_lifts_to_the_narain_lattice():
    th = _theta()
    act = _act()
    dual = ORTHO.T * (ORTHO * ORTHO.T).inv()
    ml = ORTHO * th * dual
    assert all(t.is_integer for t in ml)
    e = element_matrix(act)
    assert ml.inv() * e * ml == e**5
    m = GluedModelA8(sp.Matrix([X + X + Y]) / 9, -sp.Matrix([Y + X + X]) / 9, act)
    assert R_RIGHT * m.gn * R_RIGHT.T == m.gn
    assert R_RIGHT.inv() * m.theta * R_RIGHT == m.theta**5
    lat = m.coords
    img = lat * sp.diag(ml, R_RIGHT)
    coef = img * lat.T * (lat * lat.T).inv()
    assert coef * lat == img and all(t.is_integer for t in coef)


def test_theta_preserves_the_net_spectrum_and_the_trace():
    sys.path.insert(0, str(Path(__file__).parent))
    import test_niemeier_a8_model as a8

    cap = {}

    def grab(b, gram, net, trace, choice):
        cap.update(b=b, gram=gram, net=net, trace=trace)

    saved = a8._check_family, a8._check_twisted_channels
    a8._check_family, a8._check_twisted_channels = grab, lambda *a, **k: None
    try:
        a8.test_hidden_abelian_chirality_without_three_plus_six()
    finally:
        a8._check_family, a8._check_twisted_channels = saved
    b, gi = cap["b"], cap["gram"].inv()
    th = _theta()
    net = Counter({tuple(sp.Matrix([q]) * gi * b): k for q, k in cap["net"].items()})
    assert len(net) == 180
    mapped = Counter({tuple(sp.Matrix([p]) * th): k for p, k in net.items()})
    assert mapped == net
    t = cap["trace"].T * gi * b
    assert t * th == t


def test_theta_preserves_projected_fields_and_cubic_triples():
    """Not only the net index: every left-handed field of the shift picture, with its internal R
    charges and multiplicity, sector by sector, and the 24 cubic 6-3-2 triples of #188."""
    sys.path.insert(0, str(Path(__file__).parent))
    import test_niemeier_a8_model as a8
    from strings4d.niemeier_a8 import ComponentCycle, FrameAction
    from strings4d.niemeier_e6_shift import shift_counts
    from strings4d.z6ii_chirality import invariant_basis
    from strings4d.z6ii_flat import left_handed_with_r

    cap = {}
    saved = a8._check_family, a8._check_twisted_channels
    a8._check_family = lambda *a, **k: None
    a8._check_twisted_channels = lambda model, v: cap.update(model=model, v=v)
    try:
        a8.test_hidden_abelian_chirality_without_three_plus_six()
    finally:
        a8._check_family, a8._check_twisted_channels = saved
    model, v = cap["model"], cap["v"]

    class InnerModel(GluedModelA8):
        @property
        def element(self):
            return self.action()[:24, :24]

    identity = FrameAction(1, (ComponentCycle(1, (1,) * 9),) * 3)
    shifted = InnerModel(model.ku, model.kw, identity)
    b1, gram = invariant_basis(shifted, 1)
    basis = b1[:, :24] * ORTHO
    a = 6 * v * basis.T * gram.inv()
    sectors = {k: shift_counts(shifted, tuple(map(int, a)), k) for k in (1, 2, 3)}
    fields = left_handed_with_r(sectors)
    # charge q = p.basis^T  ->  charge of theta(p)
    proj = (basis * basis.T).inv() * basis * _theta() * basis.T

    def img(q):
        return tuple(sp.Matrix([q]) * proj)

    assert Counter((img(q), t, r) for q, t, r in fields) == Counter(fields)
    triples = []
    for q, t, r in fields:
        if t != 1:
            continue
        for p, u, s in fields:
            if u != 2:
                continue
            third = tuple(-x - y for x, y in zip(q, p, strict=True))
            h = tuple(1 - x - y for x, y in zip(r, s, strict=True))
            if (third, 3, h) in fields:
                triples.append((q, p, third))
    assert len(triples) == 24
    assert Counter(tuple(img(x) for x in row) for row in triples) == Counter(triples)


def test_theta_respects_the_twisted_sector_shifts():
    """The lift data of the repaired twist: sector g^k momenta lie in (Gamma^(g^k))* + s_k with
    s_k = k h + v_k. (theta, R) must send each class to the class of g^-k, which is -s_k; here
    2 s_k is in the dual lattice, so the condition is theta(s_k) = s_k mod (Gamma^(g^k))*. It holds,
    and it is not empty: s_1 and s_3 are non-trivial classes."""
    from strings4d.repaired_lift import RepairData

    act = _act()
    m = GluedModelA8(sp.Matrix([X + X + Y]) / 9, -sp.Matrix([Y + X + X]) / 9, act)
    rd = RepairData(m)
    h = sp.Matrix([[12, -12, 54, 10, -16, -12, -8, -4, 4, 1, 14, 10, -4, -18,
                    -12, -6, 9, 0, 0, 0, 0, 0, -2, -30, 16, 0, 3, -3]]) / 12
    dual = ORTHO.T * (ORTHO * ORTHO.T).inv()
    ml = ORTHO * _theta() * dual
    lat = m.coords
    img = lat * sp.diag(ml, R_RIGHT)
    coef = img * lat.T * (lat * lat.T).inv()      # theta on Gamma coordinates (rows)
    assert coef.inv() * rd.a * coef == rd.a**5

    def in_lattice(v, d):
        c = v * d.T * (d * d.T).inv()
        return c * d == v and all(t.is_integer for t in c)

    nontrivial = 0
    for k, (dk, vk) in rd.sectors.items():
        s = k * h + vk
        assert in_lattice(2 * s, dk)
        nontrivial += not in_lattice(s, dk)
        assert in_lattice(s * coef - s, dk)
    assert nontrivial == 2
