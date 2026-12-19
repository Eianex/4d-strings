"""Tests for notes/front-a-28.md (R2220-R2227): Z6-I with the triality lock counted as a whole.
Fast tests take about 5 s (arithmetic, the D_2 table, the uniformity summary, the N(A2^12)
model). STRINGS4D_SLOW=1 adds D_2 on a census model (about 1 min), the level-6 scan of the 233 Z6-I
census models (about 4 min) and the exact-engine read-out of three chiral cosets (about 1 min)."""
import json
import os
from fractions import Fraction as Fr
from pathlib import Path

import pytest

from strings4d import front_a28 as F

SLOW = pytest.mark.skipif(not os.environ.get("STRINGS4D_SLOW"), reason="set STRINGS4D_SLOW=1")
DATA = Path(__file__).parent / "data"


# ---------------------------------------------------------------- R2220: the size of a quark


def test_r2220_sm_norms_and_minimal_level():
    for k in (1, 2, 3, 6):
        n = F.equal_level_norms(k)
        # the 10 of SU(5) costs 6/(5k), the 5bar 4/(5k)
        assert n["Q"] == n["u^c"] == n["e^c"] == Fr(6, 5 * k)
        assert n["d^c"] == n["L"] == Fr(4, 5 * k)
    assert F.min_level_theta1() == Fr(18, 5)
    fits = {k: F.theta1_fits("Q", k, k, Fr(5 * k, 3)) for k in (1, 2, 3, 6)}
    assert fits == {1: False, 2: False, 3: False, 6: True}
    assert [F.theta1_fits("u^c", k, k, Fr(5 * k, 3)) for k in (2, 3, 6)] == [False, False, True]
    # at level 6 the hidden part left to a quark of the 1/6 sector is 2/15
    assert F.THETA1_NORM - F.equal_level_norms(6)["Q"] == Fr(2, 15)
    # theta^2 (|P|^2 = 2/3) could hold a quark from level 2 on, the 1/6 sector cannot
    assert F.sm_norm("Q", 2, 2, Fr(10, 3)) < F.THETA2_NORM
    # mixed levels escape the bound (colour 3, SU(2) 6, kY 10: 2/9 + 1/12 + 1/180 = 14/45 < 1/3);
    # they fail the measured couplings instead (R2186)
    assert F.sm_norm("Q", 3, 6, 10) == Fr(14, 45) and F.theta1_fits("u^c", 3, 6, 10)


# ---------------------------------------------------------------- R2222: D_2 versus D_1

# (lattice, D_L, i, D_1, D_2) for one model of every (D_L, i) type of the Z6-I census
# (front_b19.nsv on front_b22.hit_model), plus the N(A2^12) model of R2226.
D_TABLE = [("E6^4", 3, 3, 3, 9), ("E6^4", 2, 1, 6, 9), ("E6^4", 4, 1, 12, 9),
           ("E6^4", 1, 1, 3, 9), ("E6^4", 12, 1, 36, 27), ("E6^4", 6, 3, 6, 9),
           ("E6^4", 12, 3, 12, 9), ("D10E7^2", 18, 3, 18, 27), ("D10E7^2", 6, 3, 6, 9),
           ("D10E7^2", 2, 3, 2, 9), ("D10E7^2", 3, 3, 3, 9), ("D10E7^2", 2, 1, 6, 9),
           ("D10E7^2", 6, 1, 18, 27), ("D10E7^2", 1, 1, 3, 9)]


def test_r2222_d2_exponent_rule():
    for _, dl, i, d1, d2 in D_TABLE:
        assert Fr(3 * dl, i) == d1 and F.nu(dl, i) == F.v3(d1)
        assert F.v3(d2) in F.d2_exponents(dl, i) and F.v3(d2) > F.v3(d1)
        assert F.c_j_from(dl, i, d2) in (0, 2)
    # c_J = 2 except the non-chiral D_1 = 2 type
    assert {d1 for _, dl, i, d1, d2 in D_TABLE if F.c_j_from(dl, i, d2) == 0} == {2}


@SLOW
def test_r2222_d2_on_a_census_model():
    from strings4d import front_b25 as f25
    from strings4d.front_b19 import nsv
    m = f25.z6_model_on_a2("E6^4", f25.e6_4_from_labels(f25.VIII), 0, "Z6-I")
    assert [int(nsv(m, k)) for k in (1, 2, 3)] == [6, 9, 8]


# ---------------------------------------------------------------- R2223: one net per coset


def test_r2223_every_census_coset_has_one_net():
    d = F.uniformity_summary()
    assert d["n_models"] == 222 and d["n_cosets"] == 21520
    assert d["values_per_coset"] == {"1": 21520} and d["non_uniform"] == []
    tally = {(d1, tuple(v)): n for d1, v, n in d["by_d1"]}
    # the same coset tally as front-b-29 (R1492)
    old = json.loads((DATA / "front_b29_z6i.json").read_text())["tally_cosets"]
    assert {(d1, (v,)): n for d1, v, n in old} == tally


# ---------------------------------------------------------------- R2224: the Z6-I count


def test_r2224_theta1_species_never_pure_fixed_points():
    # with every k = 0 and no theta^2 removal, net 3 needs D_1 = 3 and one weight ...
    assert F.pure_fixed_point_solutions() == [(3, 3, 1), (3, 9, 1), (3, 27, 1)]
    # ... but D_1 = 3 has k = 1 on every charge (J = A2(2)^2, R1760): 3 - 9 = -6
    assert F.theta1_species_net(3, 9, [1]) == -6
    # the smallest balances that do give 3 (D_2 = 9; r in units of D_2/3 = 3)
    assert F.smallest_balances(6, 9) == [(0, 1)]           # 6 - 3
    assert F.smallest_balances(12, 9) == [(0, 3), (1, 0)]  # 12 - 9, 12 - 3 - 3 - 3
    # D_1 = 3: only the pure solution k = 0, which R1760/R1761 forbid (no order-6 shift, k = 1)
    assert F.smallest_balances(3, 9) == [(0, 0)]
    # nu >= 2: D_1 = 0 mod 9 and D_2, D_2/3 = 0 mod 9, never 3
    assert F.smallest_balances(18, 27, 4, 8) == [] and F.smallest_balances(36, 27, 4, 8) == []


# ---------------------------------------------------------------- R2225: level-6 colour


def test_r2225_detector_on_a_six_cycle_of_a2():
    form, w, plane, roots = F.toy_a2_six_cycle()
    ch = F.orbit_charges(form, w, plane, roots)
    assert {k: len(v) for k, v in ch.items()} == {(6, Fr(1, 3)): 6}
    assert F.has_level6_su3(form, ch)


@SLOW
def test_r2225_no_level6_su3_in_the_z6i_census():
    s = F.census_level6_scan()
    assert sum(s.values()) == 233
    assert not any(su3 for (_, _, _, su3) in s)
    # norm-1/3 orbit charges only in D10E7^2 (at most 16: SU(2)_6 factors)
    assert all(n == 0 for (lat, _, n, _) in s if lat == "E6^4")
    assert max(n for (_, _, n, _) in s) == 16


# ---------------------------------------------------------------- R2226: N(A2^12), colour = 6-cycle


def test_r2226_a2_12_z6i_model():
    r = F.a2_12_report()
    assert r["consistent"] and r["D"] == (1, 3, 2)
    # SU(3)_6 (6-cycle), SU(3)_3 (3-cycle), SU(3)_2 (2-cycle): six roots each
    assert r["orbits"] == {"2:1": 6, "3:2/3": 6, "6:1/3": 6} and r["su3_level6"]
    assert r["chiral_cosets"] == 0          # 3 does not divide D_1 = 1 (R1271)


# ---------------------------------------------------------------- engine read-out (R2224)


@SLOW
def test_r2224_engine_nets_are_multiples_of_d2_over_three():
    # model 0: E6^4, D_1 = 3, D_2 = 9; model 1: E6^4, D_1 = 6 (coset 2 has an order-6 shift);
    # model 204: D10E7^2, D_1 = 18, D_2 = 27
    r0 = F.engine_rows(0, 0)
    assert r0[("fam", Fr(1, 3), (0, 3, -9, 0))] == 9
    assert r0[("other", Fr(2, 3), (0, 0, 3, 0))] == 9
    r1 = F.engine_rows(1, 2)
    assert r1[("fam", Fr(1, 3), (0, 6, 0, 0))] == 6
    assert {k[2] for k in r1 if k[0] == "other" and k[1] < 1} == {(0, 0, 9, 0), (0, 0, 3, 0),
                                                                  (0, 0, 6, 0)}
    r204 = F.engine_rows(204, 0)
    assert r204[("fam", Fr(1, 3), (0, 18, -54, 0))] == 1
    for (_tag, n2, row), _ in r204.items():
        if n2 < 1:                                   # every charge a quark could carry
            assert all(x % 9 == 0 for x in row[1:3])
