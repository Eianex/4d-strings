"""Multiplets, diagonal breaking and net quark content of the N(E6^4) element-IV model
(notes/niemeier-e6-z6ii.md §3d). Each fixture builds the full spectrum (about 2 minutes)."""

from collections import Counter

import pytest
import sympy as sp

from strings4d.lie_weights import decompose, dim_a, weights_a
from strings4d.niemeier_e6 import LEFT_FORM
from strings4d.niemeier_e6_diag import (
    SM_FAMILY,
    bifundamental_pairs,
    charge_net,
    diagonal_scan,
    factor_data,
    family_hypercharges,
    fi_obstruction,
    fi_target,
    hypercharge_search,
    hypercharge_space,
    left_handed_states,
    model,
    multiplets,
    net_chirality,
    rep_name,
)
from strings4d.niemeier_e6_shift import shift_model
from strings4d.z6ii_chirality import invariant_basis

TRINIFICATION = (0, 0, 0, 0, 2, 4)
LEFT_RIGHT = (0, 0, 0, 1, 2, 3)


def test_lie_weights():
    from strings4d.lie_weights import dim_kind

    d5 = ((2, -1, 0, 0, 0), (-1, 2, -1, 0, 0), (0, -1, 2, -1, -1), (0, 0, -1, 2, 0),
          (0, 0, -1, 0, 2))
    assert [dim_kind(d5, h) for h in [(1, 0, 0, 0, 0), (0, 0, 0, 1, 0), (0, 1, 0, 0, 0),
                                      (2, 0, 0, 0, 0)]] == [10, 16, 45, 54]
    assert [dim_a(2, hw) for hw in [(1, 0), (1, 1), (2, 0), (3, 0), (2, 1), (2, 2)]] == \
        [3, 8, 6, 10, 15, 27]
    assert dim_a(3, (1, 0, 1)) == 15 and dim_a(1, (3,)) == 4
    # 3 x 3bar = 8 + 1
    w = Counter()
    for a, x in weights_a(2, (1, 0)):
        for b, y in weights_a(2, (0, 1)):
            w[((tuple(i + j for i, j in zip(a, b, strict=True)),), ())] += x * y
    assert decompose(w, (2,)) == Counter({(((1, 1),), ()): 1, (((0, 0),), ()): 1})


@pytest.fixture(scope="module")
def trin_model():
    m, _, s, sec = model(TRINIFICATION)
    return m, s, sec


@pytest.fixture(scope="module")
def trin(trin_model):
    return multiplets(*trin_model)


@pytest.fixture(scope="module")
def lr_model():
    m, _, s, sec = model(LEFT_RIGHT)
    return m, s, sec


@pytest.fixture(scope="module")
def left_right(lr_model):
    return multiplets(*lr_model)


def _names(facs, mults, t):
    return Counter({rep_name(facs, lab): n for (tt, lab, _), n in mults.items()
                    if tt == t and any(any(f) for f in lab)})


def test_trinification_multiplets(trin):
    facs, mu = trin
    assert [f[0] for f in facs] == ["V0", "V1", "V2", "S3", "S4", "S5", "S6", "H7", "H8", "H9"]
    assert _names(facs, mu, 4) == Counter({"V0:3 H7:3b": 1, "V0:3 H8:3b": 1, "V0:3 H9:3": 1,
                                          "V1:3b H7:3b": 1, "V1:3b H8:3b": 1, "V1:3b H9:3": 1,
                                          "V2:3 H7:3b": 1, "V2:3 H8:3b": 1, "V2:3 H9:3": 1})
    u = _names(facs, mu, 0)
    assert u["V0:3b V1:3 V2:3b"] == 1 and u["H7:3 H8:3 H9:3b"] == 1
    assert not _names(facs, mu, 1) and not _names(facs, mu, 2)   # no 1/6 sector
    assert len(bifundamental_pairs(mu, facs)) == 9


def test_diagonal_breaking_is_vector_like(trin):
    """Each of the 6 matchings V_i <-> H_sigma(i) by bifundamental vevs leaves SU(3)^3_diag with
    zero net chirality: the hidden trifundamental becomes the conjugate of the visible one and
    the off-diagonal bifundamentals pair up."""
    facs, mu = trin
    res = diagonal_scan(mu, facs)
    assert len(res) == 6
    assert all(not r["net"] for r in res)
    vis = [0, 1, 2]
    net = net_chirality(mu, facs, vis)
    assert {rep_name([facs[i] for i in vis], lab): n for (lab, _), n in net.items()} == \
        {"V0:3b V1:3 V2:3b": 1, "V0:3": 9, "V1:3b": 9, "V2:3": 9}


def test_left_right_net_quark_family(left_right):
    """Order-6 coset: SU(3) = V1, SU(2)'s V0, V2. Under SU(3) x SU(2)_L (either SU(2)) the net
    chiral content is one (3, 2) and two (3bar, 1): the quarks of one family. Hidden-charged
    colour triplets contribute to the (3bar, 1) count (twist 3 and 4)."""
    facs, mu = left_right
    names = [f[0] for f in facs]
    assert names[:3] == ["V0", "V1", "V2"] and [f[1] for f in facs[:3]] == [1, 2, 1]
    for left in (0, 2):
        k = [1, left]
        net = net_chirality(mu, facs, k)
        got = {rep_name([facs[i] for i in k], lab): n for (lab, _), n in net.items()}
        assert got == {f"V1:3 {names[left]}:2": 1, "V1:3b": 2}
    assert not net_chirality(mu, facs, [1])                # SU(3)^3 anomaly
    assert _names(facs, mu, 4)["V1:3b H7:3b"] == 1
    assert sum(n for (t, lab, _), n in mu.items() if t == 1 and any(lab[1])) == 0


# The two hypercharges found by hypercharge_search (left root coordinates; copies 0, 1, 2, 3).
_H = sp.Rational(1, 2)
HYPERCHARGES = [
    [0, 0, 0, _H, 0, 0] + [-_H, sp.Rational(-2, 3), -1, sp.Rational(-4, 3), -1, -_H] + [0] * 12,
    [0, 0, 0, _H, 0, 0] + [0, sp.Rational(-1, 6), 0, sp.Rational(-1, 3), -_H, -_H] + [0] * 12,
]


def test_left_right_hypercharge_gives_one_family(lr_model):
    """Order-6 coset: of the 147 hypercharges giving one net quark family, exactly two
    (SU(2)_L = V0) make the net chirality under SU(3) x SU(2)_L x U(1)_Y exactly one
    Standard-Model family Q u^c d^c L e^c. Both have k_Y = 2|Y|^2 = 5/3 (the SU(5) value),
    Tr Y = Tr Y^3 = 0, and a component along the hidden copy 0. Under SM x hidden non-abelian
    groups, d^c and L come as three (5bar, hidden triplet) and four (5, S4 doublet). 44
    colour-singlet states have electric charge +-1/2."""
    m, s, sec = lr_model
    st = left_handed_states(m, s, sec)
    facs = factor_data(m, s)
    ranks = [f[1] for f in facs]
    lf = sp.Matrix(LEFT_FORM)
    assert len(hypercharge_space(m, s, st)) == 9
    ys = hypercharge_search(m, s, st)          # one quark family: 147 hypercharges
    assert len(ys) == 147
    full = [list(y) for y in ys if charge_net(st, y, [1, 0], ranks) == SM_FAMILY]
    assert sorted(full, key=str) == sorted(HYPERCHARGES, key=str)
    for yl in HYPERCHARGES:
        y = sp.Matrix([yl])
        assert 2 * (y * lf * y.T)[0] == sp.Rational(5, 3)
        ys = [((p * lf * y.T)[0], n) for p, _, _, n in st]
        assert sum(v * n for v, n in ys) == 0 and sum(v ** 3 * n for v, n in ys) == 0
        assert charge_net(st, y, [1, 0], ranks) == SM_FAMILY
        full = charge_net(st, y, [1, 0] + list(range(3, 10)), ranks)
        named = Counter()
        for (lab, yy), n in full.items():
            named[" ".join(f"{i}:{f}" for i, f in zip([1, 0] + list(range(3, 10)), lab,
                                                     strict=True) if any(f)), yy] += n
        third = sp.Rational(1, 3)
        assert sum(n for (r, yy), n in named.items() if r.startswith("1:(0, 1) ") and
                   yy == third) == 3
        assert sum(n for (r, yy), n in named.items() if r.startswith("0:(1,) ") and
                   yy == -_H) == 3
        assert named["1:(1, 0) 4:(1,)", -third] == 4 and named["0:(1,) 4:(1,)", _H] == 4
        assert named["1:(0, 1)", sp.Rational(-2, 3)] == 1 and named["", 1] == 1
        assert named["1:(1, 0) 0:(1,)", sp.Rational(1, 6)] == 1
        frac = Counter()
        for p, _, lab, n in st:
            if not any(lab[1]):
                q = sp.Rational(lab[0][0], 2) + (p * lf * y.T)[0]
                if q.q != 1:
                    frac[q] += n
        assert frac == Counter({_H: 22, -_H: 22})


def test_fi_term_forces_breaking_of_colour_or_su2l(lr_model):
    """Order-6 coset: no D-flat vacuum cancels the FI term with colour (V1) and SU(2)_L (V0 or
    V2) unbroken, whatever the hypercharge. Exact Farkas certificates z (dual coordinates; both
    are directions of the visible copy 1): z.q >= 0 on the 222 allowed states, z.target = -1."""
    m, s, sec = lr_model
    an = shift_model(LEFT_RIGHT)[1]
    _, target = fi_target(m, an, sec)
    r = sp.Rational
    certs = {("V0", "V1"): [r(1, 72), 0, r(1, 36), r(1, 72)] + [0] * 18,
             ("V1", "V2"): [0, 0, 0, r(-1, 72)] + [0] * 18}
    for keep, z in certs.items():
        n, low, zt = fi_obstruction(m, s, sec, target, keep, sp.Matrix([z]))
        assert n == 222 and low == 0 and zt == -1


SO10 = (0, 0, 0, 3, 0, 3)     # an order-2 coset: SO(10) x U(1) visible; 3 x LEFT_RIGHT mod 6


def _singlet_vacua(m, an, s, sec):
    """(x_A per copy, number of singlet vertex directions, those F-flat to all orders under
    gauge + Z6 and with no dangerous monomial under the R rules)."""
    import itertools

    from strings4d.z6ii_flat import (
        best_r_degree,
        dangerous_monomials,
        left_handed_with_r,
        left_handed_with_twist,
        vertex_directions,
    )

    b1, g1 = invariant_basis(m, 1)
    xa, _ = fi_target(m, an, sec)
    lh = left_handed_with_twist(sec)
    nonab = [(i, x) for i, (_, _, xs) in enumerate(factor_data(m, s)) for x in xs]
    dirs = vertex_directions(lh, nonab, xa, g1, max_size=6)
    flat = []
    for d in dirs:
        opts = [sorted({t for (q, t), n in lh.items() if q == v and n > 0}) for v in d]
        if any(not dangerous_monomials(d, dict(zip(d, ch, strict=True)), lh, nonab)
               for ch in itertools.product(*opts)):
            flat.append((d, best_r_degree(d, left_handed_with_r(sec), nonab)[0]))
    xl = xa.T * b1
    return [any(xl[6 * c:6 * c + 6]) for c in range(4)], len(dirs), flat


def test_order_two_and_three_cosets_have_singlet_vacua(trin_model):
    """The SO(10) (order 2) and SU(3)^3 (order 3) cosets: the anomalous U(1) lies in hidden copy
    0 only, and exactly one of the 15 singlet vertex directions cancels the FI term with every
    non-abelian factor unbroken and is F-flat to all orders (gauge + Z6; no dangerous monomial
    under the R rules either). SO(10) matter is vector-like: 16_{+1} + 16bar_{-1} + 4 (10, 2)."""
    m, s, sec = trin_model
    an = shift_model(TRINIFICATION)[1]
    copies, ndir, flat = _singlet_vacua(m, an, s, sec)
    assert copies == [True, False, False, False] and ndir == 15
    assert len(flat) == 1 and len(flat[0][0]) == 4 and flat[0][1] == 99
    m2, an2, s2, sec2 = model(SO10)
    copies, ndir, flat = _singlet_vacua(m2, an2, s2, sec2)
    assert copies == [True, False, False, False] and ndir == 15
    assert len(flat) == 1 and len(flat[0][0]) == 4 and flat[0][1] == 99
    facs, mu = multiplets(m2, s2, sec2)
    assert facs[0][0] == "V0" and len(facs[0][2]) == 5            # SO(10)
    assert not net_chirality(mu, facs, [0])
    so10 = Counter(rep_name(facs, lab) for (_, lab, _), n in mu.items() if any(lab[0])
                   for _ in range(n))
    assert so10 == Counter({"V0:16": 2, "V0:10 S2:2": 4})
    # the left-right shift is the sum of its order-2 and order-3 parts
    assert tuple((3 * x) % 6 for x in LEFT_RIGHT) == SO10


def test_left_right_other_colour_and_weak_choices(lr_model):
    """Order-6 coset, other choices of colour and SU(2)_L among the unbroken factors. The
    anomalous U(1) has a visible (copy 1) component. Colour = a copy-3 SU(3), SU(2)_L = V0: 40
    hypercharges give one quark family, none gives the leptons. Colour V1 with SU(2)_L = S4
    (net four quark families): no hypercharge at all."""
    m, s, sec = lr_model
    an = shift_model(LEFT_RIGHT)[1]
    b1, _ = invariant_basis(m, 1)
    xa, _ = fi_target(m, an, sec)
    xl = xa.T * b1
    assert any(xl[0:6]) and any(xl[6:12])
    st = left_handed_states(m, s, sec)
    facs = factor_data(m, s)
    names = [f[0] for f in facs]
    ranks = [f[1] for f in facs]
    res = family_hypercharges(m, s, st, names.index("H7"), 0, 2)
    assert len(res["points"]) == 40 and res["underdetermined"] == 0
    assert not any(charge_net(res["states"], y, [names.index("H7"), 0], ranks) == SM_FAMILY
                   for y in res["points"])
    res4 = family_hypercharges(m, s, st, 1, names.index("S4"), 0, families=4)
    assert res4["points"] == [] and res4["systems"] == 0
