"""Tests for notes/front-b-15.md (R1410-R1417). Fast ones take about 60 s together on one CPU;
the non-chiral half of R1412 is slow (STRINGS4D_SLOW=1, about 30 s more)."""
import os

import numpy as np
import pytest
import sympy as sp

from strings4d import front_b13 as b13
from strings4d import front_b15 as f
from strings4d import leech as lch


def test_r1410_every_automorphism_of_the_fixed_lattice_extends_to_co0():
    c = f.centralizer_6a()
    assert c.n == 6 and c.generators_span_leech()
    assert len(f.leech_min_vectors()) == 196560
    auts = f.fixed_automorphisms(c.gram_fixed)
    assert len(auts) == 6912                       # |O(A2 (x) D4)|
    gens = f.generating_set(auts)
    # each generator of O(Lambda^g) extends, in exactly 6 ways (the kernel is <g>)
    assert [len(c.extensions(g)) for g in gens] == [6] * len(gens)
    kernel = c.extensions(np.eye(8, dtype=np.int64))
    assert len(kernel) == 6
    # |C_Co0(6A)| = 6 * 6912
    assert 6 * len(auts) == 41472
    # one extension, checked as an honest element of Co0 commuting with g
    c.matrix(c.extensions(gens[0], limit=1)[0])


def test_r1411_omega_tensor_one_is_the_eisenstein_structure_of_leech():
    c = f.centralizer_6a()
    w = f.omega_tensor_one()
    assert f.order_of(w) == 3
    # omega (x) 1 has no fixed vector in Lambda^g: (w - 1) invertible over Q
    assert sp.Matrix((w - np.eye(8, dtype=np.int64)).tolist()).det() != 0
    lifts = c.extensions(w)
    assert len(lifts) == 6
    frames = []
    for imgs in lifts:
        h = c.matrix(imgs)
        frames.append(tuple(sorted(f.frame_shape(f.char_poly_factors(h)).items())))
    assert sorted(frames) == sorted([
        ((1, -12), (3, 12)), ((1, -12), (3, 12)),            # fixed-point-free omega of Leech
        ((1, 6), (3, 6)),
        ((1, 2), (2, 2), (3, 2), (6, 2)),                   # another 6A
        ((1, -4), (2, -4), (3, 4), (6, 4)), ((1, -4), (2, -4), (3, 4), (6, 4))])
    # Heisenberg modules: an operator lifting A in SL(2, F3) can have trace 0 only if A fixes a
    # line of F3^2; A without fixed vector always has |tr|^2 = 1
    assert f.heisenberg_trace_table() == {(0, 3), (0, 9), (1, 1), (3, 3), (9, 9)}


def test_r1412_the_family_z3_has_a_left_avatar_glued_to_w_tensor_alpha():
    from strings4d import front_b12 as b12
    r = f.left_avatar(b12.CHIRAL)
    assert r["group"] == 1296                       # (1 - g)^{-1} Lambda_g / Lambda_g
    assert r["image"] == 3 and r["tw_in_image"]     # acts on Gamma_1,2,3 through Z3, like T_w
    assert r["same_action"] == 432
    assert len(r["gauge_equivalent"]) == 1          # T_w = T_{delta_L} x U(1)^6 rotation
    dl = r["gauge_equivalent"][0]
    assert all(x == 0 for x in dl[24:])             # purely left-moving
    assert b12.is_theta_commuting_translation(b12.leech_model(b12.CHIRAL), dl)
    y = f.glue_partner_in_tensor_coords(dl)
    assert all((3 * x).is_integer for x in y)
    # y = w (x) alpha mod A2 (x) D4: w = e1^* = (2 e1 + e2)/3, alpha = f1 (the spacetime root)
    assert f.reduce_mod_tensor(y) == sp.Matrix([[sp.Rational(2, 3), 0, 0, 0],
                                               [sp.Rational(1, 3), 0, 0, 0]])
    g = sp.Matrix(b13.a2_tensor_d4())
    assert (y * g * y.T)[0] % 2 == sp.Rational(4, 3)


@pytest.mark.skipif(os.environ.get("STRINGS4D_SLOW") != "1",
                    reason="about 30 s more (STRINGS4D_SLOW=1)")
def test_r1412_non_chiral_class_left_translations_act_trivially():
    from strings4d import front_b12 as b12
    r = f.left_avatar(b12.NON_CHIRAL)
    assert r["group"] == 1296 and r["image"] == 1 and r["gauge_equivalent"] == []


def test_r1413_chiral_planes_are_the_complex_lines_through_d4_roots():
    assert f.plane_tensor_type(1728) == {"pairs": 144, "tensor_pairs": 144, "tensor_planes": 12,
                                         "omega_stable_pairs": 144}
    assert f.plane_tensor_type(15552) == {"pairs": 576, "tensor_pairs": 0, "tensor_planes": 0,
                                          "omega_stable_pairs": 0}
    # 12 planes = the 24 roots of D4 up to sign; each A2(2) plane holds 12 such pairs
    assert len(f.d4_roots()) == 24
    # A2 (x) alpha^perp = A2 (x) 3 A1 = A2(2)^3, det 12^3 = 1728
    alpha = sp.Matrix([[1, 0, 0, 0]])
    betas = f.frame_of(alpha)
    assert len(betas) == 3
    frame = [alpha, *betas]
    assert all((a * f.D4_GRAM * b.T)[0] == (2 if i == j else 0)
               for i, a in enumerate(frame) for j, b in enumerate(frame))
    perp = sp.Matrix.vstack(*betas)
    assert (sp.kronecker_product(sp.Matrix(b13.A2), perp * f.D4_GRAM * perp.T)).det() == 1728


def test_r1415_the_8a_fixed_lattice():
    assert lch.cycle_shape(f.ELEMENT_8A) == {1: 2, 2: 1, 4: 1, 8: 2}
    assert lch.preserves_code(f.ELEMENT_8A, lch.golay_basis())
    g = f.fixed_lattice_8a()
    assert g.rows == 6 and g.det() == 512
    assert b13.discriminant_invariants(g.tolist()) == [2, 4, 8, 8]
    assert b13.theta(g.tolist(), 8) == {0: 1, 4: 30, 6: 56, 8: 66}
    assert f.is_n_modular(g, 8) and not f.is_n_modular(g, 2)
    assert f.orthogonal_norm4_planes(g) == 21
    # Fricke-balanced, but Gamma_0(8) has 4 cusps and only 2 Atkin-Lehner involutions
    assert b13.fricke_balanced({1: 2, 2: 1, 4: 1, 8: 2}, 8)
    assert b13.cusp_count(8) == 4 and len(b13.hall_divisors(8)) == 2


def test_r1416_no_order_eight_right_twist_glues_to_a_leech_plane():
    # det K >= 12 for a rootless even binary lattice
    assert f.min_det_rootless_binary() == 12
    systems = f.rank6_root_systems()
    with_eight = [(names, det) for names, det, has8 in systems if has8]
    assert sorted(with_eight) == sorted([(("A1", "D5"), 8), (("D6",), 4), (("E6",), 3)])
    assert all(det < 12 for _, det in with_eight)
    # the 6A model's right lattice A2 + D4 passes (det 12, Z6-II = Coxeter(A2) x Coxeter(D4))
    assert (("A2", "D4"), 12, False) in systems
    # Z4 survives: A3 + A3 and A1 + A1 + D4 have det 16 = det <4>^2
    assert (("A3", "A3"), 16, False) in systems and (("A1", "A1", "D4"), 16, False) in systems


def test_r1417_two_power_orders_never_give_a_three():
    left8 = f.phis_of_shape({1: 2, 2: 1, 4: 1, 8: 2})
    assert left8 == {1: 6, 2: 4, 4: 3, 8: 2}
    for right in f.Z8_RIGHT.values():
        tot = dict(left8)
        for n, k in right.items():
            tot[n] = tot.get(n, 0) + k
        assert set(sp.factorint(f.det_prime(tot))) == {2}
    # 6A: the 3 comes from the Phi_3 eigenvalues
    assert sp.factorint(f.det_prime(f.phis_of_shape({1: 2, 2: 2, 3: 2, 6: 2}))) == {2: 4, 3: 4}
    # Phi_n(1) = p for n = p^a and 1 for n with two primes
    t = sp.symbols("t")
    assert [sp.cyclotomic_poly(n, t).subs(t, 1) for n in (2, 3, 4, 6, 8, 9, 12)] == [
        2, 3, 2, 1, 2, 3, 1]
