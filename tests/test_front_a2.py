"""Fast tests for front A-2 (notes/front-a-2.md, R1110-R1117)."""
from collections import Counter
from fractions import Fraction as F

from strings4d.front_a2 import (
    NL,
    Model,
    basis_rules,
    centraliser_susy_census,
    chiral_weights,
    complete_K,
    consistent_K,
    front_a1_model,
    gauge_group,
    massless_spectrum,
    modular_check,
    nahe_model,
    one_vector,
    order_six_model,
    order_six_su3_twists,
    s_vector,
    square_has_rule_shape,
    susy_count,
    susy_ns_levels,
    tachyons,
    tf_ok,
    z6ii_level_table,
)


def _key(m):
    st = massless_spectrum(m)
    gg = gauge_group(st, NL)
    return susy_count(st), tuple(gg["factors"]), gg["u1"], sum(chiral_weights(st).values()), \
        len(tachyons(m)), gg["dim"]


def test_r1110_n4_benchmark():
    m = Model(NL, 10, [one_vector(), s_vector()])
    m.K = consistent_K(m, 1)[0]
    assert modular_check(m)["ok"]
    assert _key(m) == (4, ("D22",), 0, 0, 0, 946)  # N = 4, SO(44)


def test_r1110_nahe_benchmark():
    m = nahe_model()
    assert basis_rules(m) == {}
    m.K = complete_K(m, {}, F(0))
    assert modular_check(m)["ok"]
    n, groups, u1, chiral, tach, _ = _key(m)
    # N = 1, SO(10) x SO(6)^3 x E8, 48 generations: 48 x 16 = 768 net chiral weights
    assert (n, sorted(groups), u1, chiral, tach) == (
        1, ["A3", "A3", "A3", "D5", "E8"], 0, 768, 0)


def test_r1111_klt_rules_front_a1():
    m = front_a1_model()
    assert m.N == [2, 2, 12]
    assert [m.dot(m.basis[2], v) for v in m.basis] == [-4, F(-4, 3), 4]
    assert basis_rules(m) == {} and all(tf_ok(v) for v in m.basis)
    Ks = consistent_K(m)
    assert len(Ks) == 16
    m.K = Ks[0]
    assert modular_check(m)["ok"]


def test_r1112_front_a1_spectrum():
    m = front_a1_model()
    Ks = consistent_K(m)
    m.K = Ks[1]
    assert _key(m) == (2, ("A1", "A1", "A3", "A7", "D8"), 2, 0, 0, 206)
    m.K = Ks[3]
    assert _key(m) == (2, ("A3", "A3", "A3", "A3", "A7"), 3, 0, 0, 126)
    m.K = Ks[0]  # the other discrete torsion: N = 0 with tachyons
    n, _, _, chiral, tach, dim = _key(m)
    assert (n, chiral, dim) == (0, 0, 118) and tach > 0
    # extra gauge bosons come only from the 1/2-sectors b^3, b^9
    m.K = Ks[1]
    st = massless_spectrum(m)
    roots = Counter(s.sector[2] for s in st if s.osc == "" and s.sign > 0 and s.QR[0] == 1)
    assert sorted(roots) == [0, 3, 9]


def test_r1113_no_n1_at_free_fermion_point():
    census = centraliser_susy_census()
    assert sum(census.values()) == 36
    assert {n for n, _ in census} == {0, 2}


def test_r1114_z6ii():
    twists = order_six_su3_twists()
    assert twists == [(1, 1, 4), (1, 2, 3)]
    assert [square_has_rule_shape(v) for v in twists] == [False, True]
    rows = z6ii_level_table()
    assert all(r["massless_both"] for r in rows)
    assert [r["E_R"] for r in rows] == [0, F(-1, 6), 0, F(-1, 6), 0]
    # the rule element itself: ground -1/6, first GSO level massless
    assert susy_ns_levels((F(1, 3), F(-1, 3), F(0))) == (F(-1, 6), F(0))


def test_r1115_order_six_free_fermion_tachyonic():
    m = order_six_model()
    m.K = consistent_K(m, 1)[0]
    assert modular_check(m)["ok"]
    n, _, _, chiral, tach, dim = _key(m)
    assert (n, chiral, tach, dim) == (0, 520, 96, 118)
    # the tachyon sits where the right P1 rule fails: first level -1/12 in the g sector
    assert susy_ns_levels((F(1, 6), F(-1, 6), F(1, 2)))[1] == F(-1, 12)


def test_r1116_reflection_incompatible():
    """h = (6A^3 | -1) reflects the fixed plane; with b it generates h' = h - 3b of order 2
    whose overlaps break the KLT rules, so {1, S, b, h} is not modular invariant."""
    from strings4d.front_a2 import red, right_c, six_a_left

    h_right = [F(0), F(1), F(1), F(1), F(1), F(1), F(1), F(0), F(0), F(0)]
    a = six_a_left()
    b = tuple(a + right_c())
    h = tuple([red(3 * x) for x in a] + h_right)
    hp = tuple(red(x - 3 * y) for x, y in zip(h, b, strict=True))
    m = Model(NL, 10, [one_vector(), s_vector(), b, hp])
    m.group()  # independent basis of the same group
    assert m.N[3] == 2 and basis_rules(m) != {}
