"""Fast tests for front A-1 (R1100-R1107): the rule of 4 on the superconformal side.
Note: notes/front-a-1.md."""

from __future__ import annotations

from fractions import Fraction as F

from strings4d import front_a as fa


def test_r1100_cycle_energies():
    """Boson l-cycle and the long-lift complex NS fermion l-cycle both give -1/(24 l); a real NS
    fermion cycle with the T_F-preserving lift gives -1/(48 l) for odd l, +1/(24 l) for even l."""
    for length in range(1, 13):
        assert fa.boson_cycle_energy(length) == F(-1, 24 * length)
        assert fa.long_complex_fermion_energy(length) == F(-1, 24 * length)
        expected = F(-1, 48 * length) if length % 2 else F(1, 24 * length)
        assert fa.real_fermion_cycle_energy(length) == expected
        sup = F(-1, 16 * length) if length % 2 else F(0)
        assert fa.superfield_cycle_energy(length) == sup
    assert fa.superfield_cycle_lowest_mode(3) == F(1, 6)


def test_r1101_four_fields():
    """1/6 - (D-2)(1/24 + 1/48 + 1/72 + 1/144) = 0 at D = 4, field by field: X, psi, boson and NS
    fermion on a triple-length string; 1/6 is the first mode of the last one."""
    terms = [-fa.boson_cycle_energy(1), -fa.real_fermion_cycle_energy(1),
             -fa.boson_cycle_energy(3), -fa.real_fermion_cycle_energy(3)]
    assert terms == [F(1, 24), F(1, 48), F(1, 72), F(1, 144)]
    assert fa.super_shape_first_level(((1, 2), (3, 2))) == F(1, 6)
    assert F(1, 6) - 2 * sum(terms) == 0


def test_r1102_super_rule_classification():
    """Even permutations of 8 superfields with a fixed one and a massless first twisted level:
    1^8 (D=10), 1^2 3^2 (D=4), 1 7 (D=3). The odd 1^4 4 (D=6) is excluded by chirality."""
    assert fa.super_rule_shapes() == [("1 7", 3, F(-1, 14)), ("1^2 3^2", 4, F(-1, 6)),
                                      ("1^8", 10, F(-1, 2))]
    every = {s for s, *_ in fa.super_rule_shapes(require_even=False)}
    odd = every - {s for s, *_ in fa.super_rule_shapes()}
    assert odd == {"1^4 4"}


def test_r1103_heterotic_pairs():
    """Over all 1575 partitions of 24 and 22 of 8: balanced, level-matched pairs. With primes 2, 3:
    only (1^8 2^8 | 1^8), D = 10, and (6A | 1^2 3^2), D = 4."""
    pairs = fa.heterotic_pairs()
    assert {(p["left"], p["right"], p["D"]) for p in pairs} == {
        ("1^8 2^8", "1^8", 10), ("1^2 2^2 3^2 6^2", "1^2 3^2", 4), ("1 2 7 14", "1 7", 3)}
    assert all(p["N_left"] == 2 * p["N_right"] for p in pairs)
    p23 = fa.heterotic_pairs({2, 3})
    assert {(p["left"], p["D"]) for p in p23} == {("1^8 2^8", 10), ("1^2 2^2 3^2 6^2", 4)}
    assert all(fa.sigma(2 * m) == 3 * fa.sigma(m) for m in range(1, 200, 2))


def test_r1104_klt_vector():
    """6A as a KLT boundary vector: 22 complex left phases, E_L = E_R = -1/6, products."""
    lc = fa.left_klt_phases()
    assert len(lc) == 22 and sum(lc) == 0
    assert fa.klt_energy_left(lc) == F(-1, 6)
    _, rc = fa.right_klt_phases()
    assert fa.klt_energy_right(rc) == F(-1, 6)
    pr = fa.klt_products()
    assert pr["b.b"] == 8 and pr["b.1"] == -8 and pr["b.S"] == F(-8, 3)
    assert (pr["order"] * pr["b.b"]) % 8 == 0 and (pr["order"] * pr["b.S"]) % 4 == 0


def test_r1105_level_matching():
    """Every sector g^k: E_L - (E_R + lowest fermion mode) in (1/N_k) Z."""
    rows = fa.level_matching_gso_table()
    assert all(r["ok"] for r in rows)
    assert [r["E_L"] for r in rows] == [F(-1, 6), F(-1, 3), F(-1, 2), F(-1, 3), F(-1, 6)]


def test_r1106_gauge_and_susy():
    """Untwisted left currents: SO(4) x U(8) x U(4)^3, rank 22, dim 118. Right twist: N = 2 and
    4, 4bar with equal phase sets (vector-like untwisted spectrum)."""
    g = fa.untwisted_left_gauge(fa.left_klt_phases())
    assert sorted(g["groups"]) == sorted(["SO(4)", "U(8)", "U(4)", "U(4)", "U(4)"])
    assert g["rank"] == 22 and g["dim"] == 118
    s = fa.right_susy_and_chirality()
    assert s["N"] == 2 and s["vector_like"]
