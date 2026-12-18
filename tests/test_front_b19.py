"""Tests for notes/front-b-19.md (R1430-R1437). The fast ones take about 2 min together on one CPU
(the chiral Leech model, O(A2 (x) D4) and the Co0 lifts take most of it). The full chirality
protection survey of the two Z6-I classes (all 216 + 80 chiral shift cosets, about 10 min) needs
STRINGS4D_SLOW=1."""
import os
from collections import Counter
from fractions import Fraction

import pytest
import sympy as sp

from strings4d import front_b19 as f
from strings4d import z6ii_chirality as zc

SLOW = pytest.mark.skipif(not os.environ.get("STRINGS4D_SLOW"), reason="set STRINGS4D_SLOW=1")

IDENTITY_SHEARS = {((1, 0), (0, 1)), ((1, 0), (1, 1)), ((1, 0), (2, 1))}
MINUS_SHEARS = {((2, 0), (0, 2)), ((2, 0), (1, 2)), ((2, 0), (2, 2))}


# ---------------------------------------------------------------- R1430: what extends to Gamma

def test_r1430_plane_stabiliser_extends_to_gamma():
    assert len(f.plane_stabiliser()) == 576               # 12 x 96 / 2: (O(A2) x Stab(+-alpha))/+-1
    assert len(f.pure_right_symmetries()) == 18          # C0: right-moving only
    assert all(len(f.right_partners(a)) == 18 for a in f.stabiliser_generators())
    n, census = f.pair_group_census()
    assert n == 576 * 18
    # det psi = det(kappa) for every pair: reflections on K need a right reflection
    assert all((d == -1) == (t == "reflection") for (t, _, d) in census)


def test_r1430_census_of_kappa_and_shift():
    c = f.stabiliser_census()
    plus = {k: v for (k, h), v in c.items() if h == "+h"}
    minus = {k: v for (k, h), v in c.items() if h == "-h"}
    assert plus == {"rot1": 6, "rot2": 6, "rot3": 12, "rot6": 12, "reflection": 36}
    assert minus == plus
    assert sum(c.values()) == 576


# ---------------------------------------------------------------- R1431: S3 x S3 on the charges

def test_r1431_symmetries_on_the_charges_are_s3_times_s3():
    sym = f.symmetry_group_on_charges()
    assert len(sym["S"]) == 36
    perm, cen = sym["perm"], sym["centraliser"]
    assert len(perm) == 6 and len(cen) == 6 and sym["product"] == 36
    # S3_perm: all six permutations of the three internal complex lines A2 (x) beta_i
    assert sorted(f.permutes_lines(x) for x in perm) == sorted(
        [(0, 1, 2), (0, 2, 1), (1, 0, 2), (1, 2, 0), (2, 0, 1), (2, 1, 0)])
    # S3' = <Z3_omega, reflections>: keeps every line, non-abelian (orders 1, 2, 2, 2, 3, 3)
    assert all(f.permutes_lines(x) == (0, 1, 2) for x in cen)
    assert sorted(f.order(x) for x in cen) == [1, 2, 2, 2, 3, 3]
    assert any(a * b != b * a for a in cen for b in cen)
    assert any(a * b != b * a for a in perm for b in perm)
    alls = [sp.Matrix(6, 6, list(k)) for k in sym["S"]]
    perms = f.charge_permutations(alls)
    assert len(set(perms)) == 36                          # faithful on the 27 charges
    assert f.charge_orbits(perms) == [3, 6, 18]
    assert f.charge_orbits(f.charge_permutations(perm)) == [1, 1, 1] + [3] * 6 + [6]


# ---------------------------------------------------------------- R1432: types and fixed points

def test_r1432_right_moving_part_of_each_type():
    ne = f.named_elements()
    assert set(ne) == {"perm", "omega", "cp", "s_alpha"}
    ang = {k: {f.theta_eigenangles(p) for p in f.right_partners(a)} for k, a in ne.items()}
    # S3_perm: psi = 1 is allowed (purely left-moving, not an R-symmetry)
    assert (0, 0, (1, 0)) in ang["perm"]
    # Z3_omega and s_alpha need a right-moving rotation (R-type); CP a right reflection
    # the representative of Z3_omega found first depends on set order, so test the class-level
    # claim: a proper right rotation on the 1/2 plane (R-type), never psi = 1 there
    assert all(a[2][0] == 1 and a[2][1] not in (0, None) for a in ang["omega"])
    assert all(a[1] % 2 == 1 for a in ang["s_alpha"])
    assert all(a[2][0] == -1 for a in ang["cp"])


def test_r1432_action_on_the_three_fixed_points():
    assert f.heisenberg_frame()["cuv"] == sp.Rational(1, 3)
    ne = f.named_elements()
    # C0 (right-moving) acts by the shears [[1, 0], [k, 1]] of SL(2, F3)
    shears = {f.on_fixed_points(sp.diag(sp.eye(24), sp.Matrix(p.tolist())))
              for p in f.pure_right_symmetries()}
    assert shears == IDENTITY_SHEARS
    assert f.fixed_point_actions(ne["perm"]) == IDENTITY_SHEARS
    assert f.fixed_point_actions(ne["omega"]) == IDENTITY_SHEARS
    assert f.fixed_point_actions(ne["s_alpha"]) == MINUS_SHEARS
    assert f.fixed_point_actions(ne["cp"]) == MINUS_SHEARS


# ---------------------------------------------------------------- R1435-R1436: Z6-I on N(E6^4)

def test_r1435_z6i_model_element_i():
    assert len(f.a2_planes("I")) == 4
    d = f.z6i_data(f.z6i_model("I"))
    assert d.even_unimodular and d.preserved and d.h1 and d.spin == (True, True, True)
    assert d.d == (12, 9, 8)                              # 3888 / 27 = 144 = 12^2
    assert d.det_i == 27 and d.roots_in_i == 18          # I = A2^3
    assert d.cosets == 252
    assert d.profile == {(0, 0): 9, (4, 0): 27, (3, 3): 216}


def test_r1435_z6i_model_element_iv():
    assert len(f.a2_planes("IV")) == 120
    d = f.z6i_data(f.z6i_model("IV"))
    assert d.even_unimodular and d.preserved and d.h1 and d.spin == (True, True, True)
    assert d.d == (6, 9, 8) and d.det_i == 108            # 3888 / 108 = 36 = 6^2
    assert d.profile == {(6, 0): 1, (4, 0): 9, (6, 6): 72, (9, 9): 8}


def test_r1435_z6i_twist_and_helicities():
    from strings4d.niemeier_e6 import cyclotomic_profile
    assert cyclotomic_profile(f.z6i_twist()) == {3: 1, 6: 2}
    assert f.det_prime(f.z6i_twist()) == 3                # one 1/3 plane: 3 fixed points
    # Z6-I: sectors 1 and 2 chiral (one helicity), sector 3 vector-like
    assert [f.ramond_helicities(f.Z6I_V, k) for k in (1, 2, 3)] == [
        [Fraction(-1, 2)], [Fraction(-1, 2)], [Fraction(-1, 2), Fraction(1, 2)]]
    # Z6-II: only sector 1 chiral
    assert [len(set(f.ramond_helicities(f.Z6II_V, k))) for k in (1, 2, 3)] == [1, 2, 2]


def test_r1436_chirality_protected_sample():
    m = f.z6i_model("I")
    seen = 0
    for a in zc.shift_cosets(m).values():
        unp, clash = f.protected_chirality(m, a)
        if unp:
            assert (unp, clash) == (3, 0)
            seen += 1
        if seen == 2:
            break
    assert seen == 2


@SLOW
def test_r1436_chirality_protected_all_cosets():
    # element I: all 216 chiral cosets protected; element IV: the 72 cosets with 6 unpaired
    # charges are protected, the 8 with 9 are not decided (all 9 charges also occur elsewhere)
    for el, expected in (("I", {(3, 0): 216}), ("IV", {(6, 0): 72, (9, 9): 8})):
        m = f.z6i_model(el)
        seen = Counter()
        for a in zc.shift_cosets(m).values():
            unp, clash = f.protected_chirality(m, a)
            if unp:
                seen[(unp, clash)] += 1
        assert seen == expected
