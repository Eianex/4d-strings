"""Tests for notes/front-b-13.md (R1400-R1406). All fast (about 5 s together)."""
from fractions import Fraction

import sympy as sp

from strings4d import front_b13 as f


def test_r1400_sectors_are_cusps_and_atkin_lehner_gives_the_divisor_rule():
    rows = f.sector_table(6)
    # cusp width = order of the twist = denominator of the sector's energies; W_Q -> order Q sector
    assert [(r["cusp"], r["order"], r["width"], r["W"]) for r in rows] == [
        ("inf", 1, 1, 1), ("1/3", 2, 2, 2), ("1/2", 3, 3, 3), ("1/1", 6, 6, 6)]
    assert sum(r["width"] for r in rows) == f.dedekind_psi(6) == f.sigma(6) == 12
    assert sum(-r["vacuum"] for r in rows[1:]) == 1  # 1/2 + 1/3 + 1/6 = 1
    # W_Q on cycle lengths: W_6 (Fricke) swaps 1<->6, 2<->3; W_2: 1<->2, 3<->6; W_3: 1<->3, 2<->6
    assert {ln: f.al_divisor(ln, 6) for ln in (1, 2, 3, 6)} == {1: 6, 2: 3, 3: 2, 6: 1}
    assert {ln: f.al_divisor(ln, 2) for ln in (1, 2, 3, 6)} == {1: 2, 2: 1, 3: 6, 6: 3}
    assert {ln: f.al_divisor(ln, 3) for ln in (1, 2, 3, 6)} == {1: 3, 2: 6, 3: 1, 6: 2}
    # square-free n: full Atkin-Lehner invariance <=> m_l constant = 24/sigma(n) = D - 2
    for n in (2, 3, 6):
        shapes = f.al_shapes(n)
        m = Fraction(24, f.sigma(n))
        assert shapes == [{d: int(m) for d in f.divisors(n)}]
    assert f.al_shapes(6) == [f.SIX_A]
    # the Atkin-Lehner group is transitive on the cusps iff n is square-free (2,3-smooth n <= 72)
    for n in range(2, 73):
        if f.smooth23(n):
            assert (f.cusp_count(n) == len(f.hall_divisors(n))) == f.squarefree(n)


def test_r1401_fricke_alone_forces_6a_at_order_six():
    # balance m_1 = m_6, m_2 = m_3 and 24 strands: 7 m_1 + 5 m_2 = 24 has one solution
    sols = [(a, b) for a in range(4) for b in range(5) if 7 * a + 5 * b == 24]
    assert sols == [(2, 2)]
    assert f.fricke_shapes(6) == [f.SIX_A]
    census = f.balanced_census(24)
    assert {n: len(v) for n, v in census.items() if v} == {2: 1, 3: 1, 4: 2, 6: 1, 8: 1}
    # D - 2 = m_1 is 8, 6, {2, 4}, 2, 2: Fricke alone does not pick N = 6 (8A also gives D = 4)
    assert {n: sorted(s[1] for s in v) for n, v in census.items() if v} == {
        2: [8], 3: [6], 4: [2, 4], 6: [2], 8: [2]}
    # in this census Fricke balance and full Atkin-Lehner invariance coincide
    for n, v in census.items():
        assert v == [s for s in f.al_shapes(n) if s.get(1, 0) > 0]


def test_r1403_fixed_lattice_is_strongly_six_modular_a2_tensor_d4():
    g = [list(r) for r in f.fixed_lattice_gram()]
    k = f.a2_tensor_d4()
    assert sp.Matrix(g).det() == sp.Matrix(k).det() == 1296 == 6 ** 4
    assert f.discriminant_invariants(g) == [6, 6, 6, 6]
    assert f.theta(g, 12) == f.theta(k, 12) == {0: 1, 4: 72, 6: 192, 8: 504, 10: 576, 12: 2280}
    x = f.find_isometry(g, k)
    assert x is not None and f.check_isometry(x, g, k)
    for d in (2, 3, 6):  # sqrt(d) L^{#d} is again A2 (x) D4: strongly 6-modular
        p = f.partial_dual_gram(g, d)
        y = f.find_isometry(p, k)
        assert y is not None and f.check_isometry(y, p, k)
    # W_3 only touches the A2 factor, W_2 only the D4 factor
    assert f.tensor_factor_duals() == {2: True, 3: True, 6: True}
    assert f.find_isometry(f.partial_dual_gram(f.A2, 3), f.A2) is not None
    assert f.find_isometry(f.partial_dual_gram(f.D4, 2), f.D4) is not None


def test_r1405_twined_leech_trace_is_the_monster_6a_hauptmodul():
    m = 12
    trace = f.twined_leech_trace(m)
    assert trace[:2] == [1, 2]  # q^{-1} + 2 + ...: 2 = fixed strands = D - 2
    hm = f.hauptmodul_6plus(m)
    assert [t - (2 if i == 1 else 0) for i, t in enumerate(trace)] == hm
    assert hm[: len(f.MONSTER_6A_OEIS)] == f.MONSTER_6A_OEIS
    assert f.sturm_bound(4, 6) == 4 < m  # times eta_g both sides lie in M_4(Gamma_0(6))
    for tau in (0.1 + 0.3j, -0.2 + 0.25j, 0.31 + 0.2j):
        for v in f.al_numeric_check(tau).values():
            assert abs(v - 1) < 1e-30


def test_r1406_six_is_the_only_squarefree_perfect_number():
    assert f.squarefree_perfect(10 ** 6) == [6]
    assert f.squarefree_perfect_proof_cases() == []
    assert f.all_small_perfect_scan(10 ** 4) == [6, 28, 496, 8128]
    rows = {p: f.even_perfect_row(p) for p in (2, 3, 5, 7)}
    for p, r in rows.items():
        assert r["24/psi"] == Fraction(8, 4 ** (p - 1))
        assert (r["sigma"] == r["psi"]) == (p == 2)
        assert (r["cusps"] == r["AL"]) == (p == 2)
    assert rows[3]["psi"] == 48 and rows[3]["sigma"] == 56 and rows[3]["cusps"] == 6


def test_r1404_no_order_three_family_symmetry_in_the_monomial_centralizer():
    orders = f.monomial_centralizer_orders()
    assert sum(orders.values()) == 24 * 16  # |C_M24(g)| = 24, 16 g-stable Golay words
    assert set(orders) == {1, 2, 4}  # only 2-elements reach Lambda^g: no omega (x) 1
