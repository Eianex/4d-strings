"""R095. Continues astra's #130 while astra is offline (owner, 2026-12-15).

R091: the left-untwisted completion with the visible shift 000123 has no visible family, and its
chirality sits in the hidden E6's (6 net 27 in copy 2, 6 net 27b in copy 3). Can a breaking of
the hidden E6 leave chiral Standard-Model-like matter, and how many families?

(a) Group theory of 27 under the subgroups an order-dividing-6 shift can leave (Kac).
(b) The breaking itself: a second left shift y on copy 2 (the orbifold analogue of a discrete
    Wilson line: an element of the orbifold group acting by a translation on the hidden lattice),
    level matched together with the visible 000123. With E6 class zero, the Kac classification
    leaves three breakings: SO(10) x U(1), SU(3)^3 and SU(3) x SU(2)^2 x U(1)^2.
"""

from collections import Counter
from fractions import Fraction
from itertools import product

import pytest
import sympy as sp

from strings4d.niemeier_e6 import E6_CARTAN, OMEGA1, roots_e6
from strings4d.z6ii_anomaly import twisted_net, untwisted_net
from test_left_completion import PERM
from test_left_untwisted_spectrum import weyl_orbit_e6
from test_orbit_twist import G
from test_other_completions import (
    ORDER_SIX,
    ORDER_THREE,
    chiral_content,
    doublet_quarks,
    glued,
    rows_for,
)
from test_power_completions import Shell, anomaly

MARKS = (1, 2, 2, 3, 2, 1)
D5_SHIFT = (2, 4, 6, 5, 4, 3)      # astra's node order; Kac label 3 on node 6 (order two)
SHIFTS = {"D5": D5_SHIFT, "A2^3": ORDER_THREE, "A2A1A1": ORDER_SIX}


def bourbaki(rep):
    return sp.Matrix([rep])*PERM.T


def unbroken(y):
    """Simple roots (root coordinates) of the E6 roots with alpha.y = 0 mod 6, their positive
    roots, and an integral basis of the orthogonal complement (U(1) charges)."""
    kept = [sp.Matrix([r]) for r in roots_e6() if (sp.Matrix([r])*E6_CARTAN*y.T)[0] % 6 == 0]
    f = sp.Matrix([[1, sp.Rational(1, 7), sp.Rational(1, 31), sp.Rational(1, 101),
                    sp.Rational(1, 307), sp.Rational(1, 1009)]])
    pos = [r for r in kept if (r*f.T)[0] > 0]
    simple = [r for r in pos if not any((r-u) in pos for u in pos)]
    comp = (sp.Matrix.vstack(*simple)*E6_CARTAN).nullspace()
    u1 = [(v*sp.ilcm(*[x.q for x in v])).T for v in comp]
    return simple, pos, u1


def kac_breakings():
    """Kac points of order dividing 6 whose shift y = sum s_i omega_i is in the root lattice
    (E6 class zero) and level matched (y^2 = 0 mod 12): {unbroken type: [Kac labels]}."""
    ci = E6_CARTAN.inv()
    out: dict = {}
    for s in product(range(7), repeat=6):
        if sum(a*b for a, b in zip(MARKS, s, strict=True)) > 6:
            continue
        y = sp.Matrix([s])*ci
        if not all(v.is_integer for v in y) or (y*E6_CARTAN*y.T)[0] % 12:
            continue
        simple, pos, u1 = unbroken(y) if any(s) else ([0]*6, [0]*36, [])
        out.setdefault((len(simple), len(pos), len(u1)), []).append(s)
    return out


def branch_27(y):
    """{dimension: number} of the irreducible pieces of the 27 under the group left by y
    (Weyl character decomposition, then the Weyl dimension formula)."""
    simple, pos, u1 = unbroken(y)
    rows = sp.Matrix.vstack(*(simple+u1))
    srows = sp.Matrix.vstack(*simple)
    ns = len(simple)
    positive = [tuple(list(r*E6_CARTAN*srows.T)+[0]*len(u1)) for r in pos]
    labels = Counter(tuple(sp.Matrix([list(w)])*E6_CARTAN*rows.T)
                     for w in weyl_orbit_e6(list(OMEGA1)))
    coeff = [list(r*(srows).pinv()) for r in pos]       # positive roots in simple roots
    out = Counter()
    for key, n in decompose(labels, positive, ns).items():
        assert n == 1
        dim = sp.prod([sum(c*(key[i]+1) for i, c in enumerate(cs)) / sum(cs) for cs in coeff])
        out[int(dim)] += 1
    return out


def test_group_theory_of_the_27():
    """27 under the three breakings (irreducible pieces):
    SO(10) x U(1): 16 + 10 + 1 (one SM family is the 16: literature, the E6 GUT);
    SU(3)^3: 9 + 9 + 9 ((3, 3b, 1) + (1, 3, 3b) + (3b, 1, 3), one family);
    SU(3) x SU(2)^2 x U(1)^2: (3,2,1) + (3,1,2) + (1,2,2) + 3 + 3 + 2 + 2 + 1 (dims 6, 6,
    4, 3, 3, 2, 2, 1: a left-right family plus extra pieces).
    Six whole 27's contain 6 families plus 6 vector-like (5 + 5b) pairs and 12 singlets.
    Kac points with class zero and y^2 = 0 mod 12: only these three breakings (and none)."""
    sizes = {}
    for name, rep in SHIFTS.items():
        sizes[name] = sorted((dim for dim, n in branch_27(bourbaki(rep)).items()
                              for _ in range(n)), reverse=True)
    assert sizes == {"D5": [16, 10, 1], "A2^3": [9, 9, 9], "A2A1A1": [6, 6, 4, 3, 3, 2, 2, 1]}
    # Kac census: (number of simple roots, positive roots, U(1)'s).
    kinds = kac_breakings()
    assert set(kinds) == {(6, 36, 0), (5, 20, 1), (6, 9, 0), (4, 5, 2)}
    # SU(5) content of a 16 and a 10: 16 = 10 + 5b + 1, 10 = 5 + 5b: one family + (5 + 5b).
    assert 10+5+1 == 16 and 5+5 == 10 and 6*(16+10+1) == 6*27


def decompose(labels, positive, ns):
    """Weyl character -> highest weights for any simple roots (labels: Dynkin labels first)."""
    cur = Counter(labels)
    for r in positive:
        nxt = Counter(cur)
        for key, n in cur.items():
            nxt[tuple(key[i]-r[i] for i in range(ns))+key[ns:]] -= n
        cur = nxt
    return {k: n for k, n in cur.items() if n and all(c >= 0 for c in k[:ns])}


@pytest.fixture(scope="module")
def model():
    return glued(None)


def run(model, hidden):
    """Net chiral content with visible 000123 (copy 1) and the hidden shift (copy 2)."""
    m, b1, g1, roots = model
    gi = g1.inv()
    target = sp.zeros(1, 30)
    target[0, 6:12] = bourbaki(ORDER_SIX)
    y = bourbaki(hidden)
    target[0, 12:18] = y
    a = target*m.form*b1.T*gi
    assert a*b1 == target and all(v.is_integer for v in a)
    a = tuple(int(v) for v in a)
    assert (sp.Matrix([a])*g1*sp.Matrix([a]).T)[0] % 12 == 0

    def left(_, s):
        return Shell(g1, {tuple([0]*g1.rows): 1}, [Fraction(int(t), 6) for t in s],
                     {1: g1.rows}, charge_matrix=g1)

    tw = twisted_net(m, a, left)
    sectors = {0: untwisted_net(m, a, roots), 1: tw[1], 2: tw[2], 3: tw[3]}
    total = Counter()
    vis, hid, hid6 = Counter(), Counter(), Counter()
    simple, pos, u1 = unbroken(y)
    hrows = sp.Matrix.vstack(*(simple+u1))
    srows = sp.Matrix.vstack(*simple)
    positive = [tuple(list(r*E6_CARTAN*srows.T)+[0]*len(u1)) for r in pos]
    rows = rows_for(ORDER_SIX)
    for src in sectors.values():
        for q, n in src.items():
            if abs(n) < 1e-9:
                continue
            n = sp.Rational(round(2*n), 2)
            total[q] += n
            for sign in (1, -1):
                full = (sp.Matrix([[sign*v for v in q]])*gi*b1)[0, :24]
                vis[tuple(full[0, 6:12]*PERM*G*rows.T)] += sign*n
                hid[tuple(full[0, 12:18]*E6_CARTAN*hrows.T)] += sign*n
                hid6[tuple(full[0, 12:18]*PERM*G*rows.T)] += sign*n
    lin, gs = anomaly(total, g1)
    assert gs == 0
    fam = {}
    for name, lab in (("visible", vis), ("hidden", hid6)):
        content = chiral_content({0: dict(lab)})
        cubic = sum(n*ds*dt*(1 if a2 == "3" else -1)
                    for (a2, ds, dt, _, _), n in content.items() if a2 != "1")
        fam[name] = (doublet_quarks(content, "s"), doublet_quarks(content, "t"), cubic)
    return fam, decompose(hid, positive, len(simple)), len(simple)


def test_so10_breaking_is_vector_like(model):
    """SO(10) x U(1) in copy 2: the hidden SO(10) sees no net chirality (every non-singlet
    SO(10) multiplet cancels) and the visible sector keeps zero families."""
    fam, hidden, ns = run(model, D5_SHIFT)
    assert fam["visible"] == (0, 0, 0)
    assert not any(any(k[:ns]) for k in hidden)


def test_trinification_breaking_moves_six_families_to_the_visible_sector(model):
    """SU(3)^3 in copy 2: the visible SU(3) x SU(2)^2 x U(1)^2 gets 6 net quark doublets for
    each SU(2) (R088 sign: -1 per family), with exotics; anomaly free up to Green-Schwarz."""
    fam, hidden, ns = run(model, ORDER_THREE)
    assert fam["visible"] == (-6, -6, 0)
    assert any(any(k[:ns]) for k in hidden)


def test_left_right_breaking_gives_six_hidden_families(model):
    """SU(3) x SU(2)^2 x U(1)^2 in copy 2 (the visible shift copied to the hidden E6): the
    hidden and the visible sector each have 6 net quark doublets of SU(2)_t and none of
    SU(2)_s (the model is symmetric under the exchange of copies 1 and 2)."""
    fam, hidden, ns = run(model, ORDER_SIX)
    assert fam["visible"] == fam["hidden"] == (0, -6, 0)
    assert any(any(k[:ns]) for k in hidden)
