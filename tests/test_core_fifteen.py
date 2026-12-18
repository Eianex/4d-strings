"""Tests for R335-R339 (notes/core-15.md): the 6D 6A model on a twisted two-torus T^2/Z_k.
Exact arithmetic except the eigen-angles, which are rounded to 1/12 (checked to 1e-6).
The full k = 3 census (4608 candidates, about a minute) runs only with STRINGS4D_SLOW=1."""

import os
from fractions import Fraction as F

import numpy as np
import pytest

from strings4d import core_fifteen as c

SLOW = os.environ.get("STRINGS4D_SLOW") == "1"


def test_r335_z6ii_is_not_6a_on_a_twisted_torus():
    """In Z6-II no element of order 6 fixes a plane; only g^2 (order 3, plane 3 fixed) and g^3
    (order 2, plane 2 fixed) do. On the R302 lattice their left shapes are 1^6 3^6 and 1^8 2^8
    (g itself: 6A), and both invariant lattices split off U + U (Nikulin): the 6D parents of
    R317 are a Z3 and a Z2 K3 model, not the 6A model."""
    els = c.z6ii_elements()
    fixing = [(e["j"], e["order"], e["fixed_planes"]) for e in els if e["fixed_planes"] and e["j"]]
    assert fixing == [(2, 3, [2]), (3, 2, [1]), (4, 3, [2])]
    assert not any(e["order"] == 6 and e["fixed_planes"] for e in els)
    p = c.z6ii_parents()
    assert p[1]["frame24"] == {1: 2, 2: 2, 3: 2, 6: 2} and not p[1]["splits_UU"]
    assert p[2]["frame24"] == {1: 6, 3: 6} and p[2]["splits_UU"]
    assert p[3]["frame24"] == {1: 8, 2: 8} and p[3]["splits_UU"]
    assert (p[2]["invariant_signature"], p[2]["invariant_det"]) == ((10, 2), 729)
    assert (p[3]["invariant_signature"], p[3]["invariant_det"]) == ((14, 2), 64)


def test_r336_n1_needs_the_compensating_k3_phase():
    """g alone keeps N = 2; a bare T^2 rotation with g breaks all supersymmetry; N = 1 exactly
    when h rotates the two K3 right planes by alpha1 - alpha2 = +-1/k (Omega_K3 -> e^{-+2 pi i/k}).
    Modulo g there is one sixth-root class for k = 2 and two for k = 3, 6 (rotate W1 or W2),
    plus classes with twelfth roots of unity."""
    vg = (F(1, 6), F(1, 6), F(0))
    assert c.n_susy([vg]) == 2
    assert c.n_susy([vg, (F(0), F(0), F(1, 3))]) == 0
    assert c.n_susy([c.Z6II]) == 1
    expect = {2: ([F(1, 2)], 1, 2), 3: ([F(1, 3), F(2, 3)], 2, 4), 6: ([F(1, 6), F(5, 6)], 2, 4)}
    for k, (diffs, n_sixth, n_all) in expect.items():
        r = c.right_class_census(k)
        assert r["differences"] == diffs
        assert len(r["sixth_root_classes"]) == n_sixth and len(r["classes_mod_g"]) == n_all


def test_r337_commutant_search():
    """Block-diagonal h commuting with g, rotating T^2 by 1/k and keeping N = 1 (16 G6 forms
    per k; complete commutants on K2, K3, G1): none for k = 2 and k = 6; for k = 3, 8 of the
    16 G6 forms complete in 192 ways each. A k = 3 solution is an integral isometry of the
    even unimodular Gamma^{22,6} commuting with g."""
    for k in (2, 6):
        rows = c.commutant_solutions(k)["choices"]
        assert len(rows) == 16 and sum(r["solutions"] for r in rows) == 0
    rows = c.commutant_solutions(3)["choices"]
    assert len(rows) == 16
    assert sorted(r["solutions"] for r in rows) == [0] * 8 + [192] * 8
    assert all(r["root_trivial"] == 1 for r in rows if r["solutions"])
    ci = next(i for i, r in enumerate(rows) if r["solutions"])
    chk = c.automorphism_checks(3, ci, 0)
    assert chk == {"unimodular": True, "signature": (22, 6), "h_integral": True,
                   "h_isometry": True, "commutes": True, "h_order": chk["h_order"]}
    assert chk["h_order"] in (3, 6)


def test_r338_no_level_matched_twist_fast_subset():
    """Control: the vacuum test passes on all five powers of the R302 Z6-II model and on the
    pure-g elements here. Every root-trivial k = 3 candidate (24) fails, and no gauge shift
    of order 3 in the so(8)_3 Cartan G1 = D4(3) changes the vacuum condition mod 1."""
    assert c.z6ii_vacuum_check() == [True] * 5
    rows = c.commutant_solutions(3)["choices"]
    ci = next(i for i, r in enumerate(rows) if r["solutions"])
    table = c.level_matching_table(3, ci, 0)
    assert all(r["ok"] for r in table if r["b"] == 0)
    assert not all(r["ok"] for r in table)
    census = c.vacuum_census(3, root_trivial_only=True)
    assert census == {"k": 3, "candidates": 24, "h_alone_passes": 0, "passing": 0}
    assert c.shifts_do_not_help(3)


@pytest.mark.skipif(not SLOW, reason="slow; set STRINGS4D_SLOW=1")
def test_r338_no_level_matched_twist_full_census():
    assert c.vacuum_census(3) == {"k": 3, "candidates": 4608, "h_alone_passes": 0, "passing": 0}


def test_r339_z6ii_twists_inside_z6_x_zk():
    """Every Z6 x Z_k (N = 1 twist vectors) contains elements with the Z6-II twist, e.g. g^4 h
    for k = 2 and g^3 h for k = 3: the R302 model is a cyclic, diagonal choice."""
    assert (4, 1) in c.z6ii_like_elements(2)
    assert (3, 1) in c.z6ii_like_elements(3)
    assert c.z6ii_like_elements(6)
    assert np.all([c.element_order(3, a, b) in (1, 2, 3, 6) for a in range(6) for b in range(3)])
