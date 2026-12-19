"""Tests for notes/front-a-21.md (R1920-R1926). The fast ones take about one minute with one CPU
(the shift-frame model of front_a18, the Z2 census, the charge identity over every class).
STRINGS4D_SLOW=1 adds the Z3 census of Wilson lines confined to E8_1 (about two minutes) and the
exact SL(2, Z) engine on the showcase Z6 x Z3 model and on two confined lines (about five
minutes)."""
import itertools
import os
from collections import Counter
from fractions import Fraction as Fr

import numpy as np
import pytest
import sympy as sp

from strings4d import front_a3 as fa
from strings4d import front_a9 as a9
from strings4d import front_a16 as F
from strings4d import front_a18 as M
from strings4d import front_a21 as W

SLOW = pytest.mark.skipif(not os.environ.get("STRINGS4D_SLOW"), reason="set STRINGS4D_SLOW=1")
RANK7 = {(("A2", 1), ("A5", 1)), (("A1", 1), ("A6", 1)), (("A1", 1), ("D6", 1)), (("E6", 1),),
         (("E7", 1),)}


@pytest.fixture(scope="module")
def md():
    """front_a18.model(0) without its exact engine: (engine, lift, spectrum, ordered group)."""
    e = F.engine("E8^3/a")
    a = F.chiral_lifts(e, 1)[0]
    s = e.spectrum(a)
    grp = F.Group.of(e, s.roots)
    grp = F.Group(sorted(grp.factors, key=lambda f: (F.block_of(e, f[1]), -len(f[1]))), grp.u1)
    return e, a, s, grp


@pytest.fixture(scope="module")
def frame(md):
    e, a, s, grp = md
    return M.su6_frame(grp)


def _vec(t):
    return np.array([float(x) for x in t])


# ---------------------------------------------------------------- R1920


def test_r1920_order_two_has_two_blocks_only():
    z2, z3 = W.su6_breakings(2), W.su6_breakings(3)
    assert set(z2) == {"SU(5)xU(1)", "SU(4)xSU(2)xU(1)", "SU(3)xSU(3)xU(1)"}
    assert "SU(3)xSU(2)xU(1)^2" in z3
    # inside the A5 root lattice / 3 the three-block pattern never occurs (z = y mod 3)
    assert "SU(3)xSU(2)xU(1)^2" not in W.root_lattice_wilson_lines(3)
    # inside the root lattice / 2 only SU(4) x SU(2) x U(1) passes level matching
    ok2 = {k for k, v in W.root_lattice_wilson_lines(2).items() if any(t[2] for t in v)}
    assert ok2 == {"SU(4)xSU(2)xU(1)"}


def test_r1920_z3_breaking_also_breaks_the_family_su3(md, frame):
    e, a, s, grp = md
    c3 = W.projection_census(e, s, frame, 3)
    sm = {k[0]: v for k, v in c3.items() if k[1] and k[2]}
    assert sm == {(("A1", 2), ("A2", 1)): 54}           # SU(3)_C x SU(2)_L x SU(2)' only
    c2 = W.projection_census(e, s, frame, 2)
    assert not any(k[1] and k[2] for k in c2)             # Z2: never the SM with Y5 commuting


# ---------------------------------------------------------------- R1921


def test_r1921_gamma_a_is_even_self_dual():
    b = fa.e8_basis()
    g = b * b.T
    combos = [sp.Matrix([c]) for c in itertools.product((0, 1), repeat=8) if any(c)]
    c4 = next(c for c in combos if (c * g * c.T)[0] % 4 == 0)          # A = c/2, 2 A^2 even
    p = W.wilson_basis(g, c4 / 2, 2)
    g2 = p * g * p.T
    assert abs(g2.det()) == 1 and all(g2[k, k] % 2 == 0 for k in range(8))
    assert p != sp.eye(8)
    a1 = next(c for c in combos if (c * g * c.T)[0] % 4 == 2) / 2       # 2 A^2 odd
    with pytest.raises(AssertionError):
        W.wilson_basis(g, a1, 2)


def test_r1921_consistency_rule_is_class_invariant(md):
    e, a, s, grp = md
    av = _vec(W.MODEL_A)
    assert W.consistent(av, s.v, 3)
    for r in W.e8_block_basis(e):                            # A -> A + lattice vector
        assert W.consistent(av + r, s.v, 3)
    assert not W.consistent(_vec(W.CONFINED_A), s.v, 3)


# ---------------------------------------------------------------- R1922


def test_r1922_z2_lines_confined_to_e8_1(md, frame):
    e, a, s, grp = md
    c = W.block_census(e, s, frame, 2)
    groups = {k[1] for k in c if k[0]}
    assert groups <= RANK7
    assert not any(k[2] and k[3] for k in c)


@SLOW
def test_r1922_z3_lines_confined_to_e8_1(md, frame):
    e, a, s, grp = md
    c = W.block_census(e, s, frame, 3)
    assert {k[1] for k in c if k[0]} <= RANK7
    sm = Counter({k: v for k, v in c.items() if k[2] and k[3]})
    assert sum(sm.values()) == 36 and not any(k[0] for k in sm)


# ---------------------------------------------------------------- R1923


def test_r1923_showcase_line_gives_exactly_the_sm(md, frame):
    e, a, s, grp = md
    av = _vec(W.MODEL_A)
    lo, hi = e.blocks[1]
    assert abs(av @ av - 8 / 3) < 1e-9 and abs(av[lo:hi] @ av[lo:hi] - 8 / 9) < 1e-9
    rts = W.full_roots(W.left_lattice(e), s.v, av, 3)
    assert a9.gauge_group(rts) == Counter({"A2": 4, "A1": 4})
    assert W.sm_exact(rts, frame)
    # Y5 is the SU(5) hypercharge: k_Y = 2 |y5|^2 = 5/3
    assert abs(2 * frame.y5 @ frame.y5 - 5 / 3) < 1e-9


@SLOW
def test_r1923_exact_model(md, frame):
    e, a, s, grp = md
    m = W.exact_wilson_model(e, a, _vec(W.MODEL_A), 3)
    assert m.orb.closure_defect() < 1e-10
    assert fa.supersymmetries(m.orb, m.spec) == 1 and fa.tachyons(m.orb) == 0
    rts = W.gauge_roots(m)
    assert a9.gauge_group(rts) == Counter({"A2": 4, "A1": 4}) and W.sm_exact(rts, frame)
    net = F.exact_total_net(m)
    an = F.anomalies(net, F.Group.of(e, rts), rts)
    assert max(abs(x) for x in an["cubic"]) < 1e-9
    gs = an["gs"]
    assert abs(gs["trQ/24"] - gs["trQ3/3k"]) < 1e-9
    assert all(abs(x - gs["trQ/24"]) < 1e-9 for x in gs["mixed"])
    # R1925: the families do not survive
    integ = M.sm_net(W.integral_states(net, frame), frame.y5, frame)
    q = integ.get(("3", "2", Fr(1, 6)), 0) - integ.get(("3b", "2", Fr(-1, 6)), 0)
    assert abs(q) <= 1
    full = M.sm_net(net, frame.y5, frame)
    assert full != M.FAMILIES
    assert full.get(("1", "2", Fr(1, 6)), 0) > 0               # chiral colourless, Q = 2/3, -1/3


@SLOW
def test_r1921_exact_engine_confirms_the_rule(md, frame):
    e, a, s, grp = md
    with pytest.raises(AssertionError):
        W.exact_wilson_model(e, a, _vec(W.CONFINED_A), 3)
    a_ps = np.array([-0.5, -0.5, -0.5, 1, 1, -0.5]) @ frame.E      # Z2, SU(4) x SU(2) pattern
    assert W.consistent(a_ps, s.v, 2)
    m = W.exact_wilson_model(e, a, a_ps, 2)
    assert fa.supersymmetries(m.orb, m.spec) == 1
    assert a9.gauge_group(W.gauge_roots(m))["A6"] == 1             # enhanced, not broken


# ---------------------------------------------------------------- R1924


def test_r1924_charge_vector_is_minus_the_leptoquark_mod_colour(frame):
    v = W.charge_vector(frame) + W.leptoquark_root(frame)
    assert np.allclose(v, frame.colour[0] + frame.colour[1])


def test_r1924_breaking_su5_means_fractional_charge(md, frame):
    e, a, s, grp = md
    basis = W.e8_block_basis(e)
    rx, phi = W.leptoquark_root(frame), W.charge_vector(frame)
    seen = Counter()
    for n in (2, 3):
        for av in W.classes_mod(basis, n):
            if not W.commutes_with_sm(frame, av):
                continue
            assert abs(W.quantisation_identity(frame, av)) < 1e-9
            broken = abs(rx @ av - round(rx @ av)) > 1e-9
            frac = abs(phi @ av - round(phi @ av)) > 1e-9
            assert broken == frac
            seen[(n, broken)] += 1
    assert seen == Counter({(2, True): 16, (2, False): 15, (3, True): 162, (3, False): 80})
    assert all(abs(x - round(x)) < 1e-9 for x in basis @ phi)          # phi in E8_1


# ---------------------------------------------------------------- R1926


def test_r1926_front_b_z2_is_gauge_blind(md, frame):
    e, a, s, grp = md
    a3 = 3 * s.v                                                      # theta^3 on the left
    x = s.roots @ a3
    assert np.allclose(x, np.rint(x))
    phi = W.charge_vector(frame)
    assert abs(phi @ a3 - round(phi @ a3)) < 1e-9
