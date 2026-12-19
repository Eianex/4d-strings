"""Tests for notes/front-b-18.md (R1420-R1426). All fast: about 50 s together on one CPU (the
O(A2 (x) D4) orbits take about 20 s and the chiral Leech model about 16 s)."""
from collections import Counter

import sympy as sp

from strings4d import front_b18 as f


def test_r1420_norm4_vectors_are_pure_tensors():
    vs = f.norm4_vectors()
    assert len(vs) == 72                                   # 3 x 24 = (A2 minimal / +-) x roots
    assert all(f.pure_tensor_factors(sp.Matrix([v])) for v in vs)
    planes = f.a2_2_planes()
    assert len(planes) == 60 and len(planes) * 12 == 720  # the 720 pairs of leech_plane
    kinds = Counter(f.plane_kind(p) for p in planes)
    assert kinds == {"complex": 12, "real": 48}


def test_r1420_orbits_of_the_automorphism_group():
    assert len(f.tensor_automorphisms()) == 6912
    assert sorted(f.plane_orbits()) == [("complex", 12), ("real", 48)]


def test_r1421_complex_line_iff_d1_three():
    g = f.tensor_gram()
    seen = Counter()
    for p in f.a2_2_planes():
        k = f.plane_basis(p)
        assert f.is_primitive(k) and (k * g * k.T).det() == 12
        seen[(f.plane_kind(p), f.d1_of_plane(k), f.glue_index(k), f.glued_part_exponent(k),
              f.omega_stable(k))] += 1
    # complex lines: D_1 = 3, glue index 4 (= 12/3), only the 2-part glued, omega-stable;
    # real planes: D_1 = 1, glue index 12, all of disc K glued, not omega-stable
    assert seen == {("complex", 3, 4, 2, True): 12, ("real", 1, 12, 6, False): 48}
    # 144 = 12 x 12 chiral pairs, 576 = 48 x 12 non-chiral pairs (R1413, leech_plane P5)
    assert 12 * 12 == 144 and 48 * 12 == 576


def test_r1421_complex_lines_through_other_vectors():
    # D_1 = 3 c(v)^2 with c(v) = gcd(v . D4): 3 for a root, 12 for v = f3 + f4 (c = 2)
    assert f.complex_line_d1((1, 0, 0, 0)) == 3
    assert f.complex_line_d1((1, 2, 1, 1)) == 3
    assert f.complex_line_d1((0, 0, 1, 1)) == 12


def test_r1422_the_27_charges_are_three_complex_lines():
    t = f.tensor_internal_lattice(f.d4_roots()[0])
    assert t == {"norm4": 18, "betas": 3, "frame": True}
    r = f.charge_planes()
    assert r["plane_sizes"] == [6, 6, 6] and r["orthogonal"]
    assert r["per_plane"] == [3, 3, 3] and r["triples"] == 27
    assert r["total_norms"] == {sp.Rational(1, 3)}
    assert r["proj_norms"] == {sp.Rational(1, 9)}
    tri = sp.Matrix(3, 3, lambda i, j: sp.Rational(1, 9) if i == j else sp.Rational(-1, 18))
    assert all(gm == tri for gm in r["triangle_grams"])   # equilateral: an omega-orbit


def test_r1423_only_z6_ii_glues_to_leech():
    census = f.right_twist_census()
    got = {c["system"]: (c["det"], frozenset(c["types"]), c["leech_ok"]) for c in census}
    assert got == {(("A", 1), ("A", 5)): (12, frozenset({"Z6-II"}), True),
                   (("A", 2), ("D", 4)): (12, frozenset({"Z6-II"}), True),
                   (("E", 6),): (3, frozenset({"Z6-I", "Z6-II"}), False)}
    assert f.anti_isometric_to_a2_2((("A", 2), ("D", 4)))
    assert not f.anti_isometric_to_a2_2((("A", 5), ("A", 1)))


def test_r1424_e8_complement_of_a2_2_is_a2_plus_d4():
    assert f.e8_complements() == {30: 280}
    _, n4 = f.e8_vectors()
    u = n4[0]
    v = next(x for x in n4 if x @ u == 8)
    assert f.complement_type(u, v) == (30, 12)


def test_r1425_hurwitz_rotation_is_not_a_weyl_element():
    r = f.hurwitz_order6_rotation()
    t = sp.symbols("t")
    assert r["order"] == 6 and r["units"] == 24 and r["weyl_order"] == 192
    assert sp.expand(r["charpoly"] - (t ** 2 - t + 1) ** 2) == 0
    assert not r["in_weyl"]
