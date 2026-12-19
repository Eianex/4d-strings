"""Tests for notes/core-13.md (R320-R323): mass formula, two open D = 4 shapes, equal spectra."""

import sympy as sp

from strings4d import core_eleven as c11
from strings4d import core_nine as c9
from strings4d import core_thirteen as c
from strings4d.core_eleven import disc_invariants
from strings4d.core_h4 import cyclotomic_multiplicities as cm
from strings4d.rootless_six_a import count_short

A2 = [[2, -1], [-1, 2]]
D4 = [[2, -1, 0, 0], [-1, 2, -1, -1], [0, -1, 2, 0], [0, -1, 0, 2]]
E6 = [[2, -1, 0, 0, 0, 0], [-1, 2, -1, 0, 0, 0], [0, -1, 2, -1, 0, -1], [0, 0, -1, 2, -1, 0],
      [0, 0, 0, -1, 2, 0], [0, 0, -1, 0, 0, 2]]
E8 = [[2, -1, 0, 0, 0, 0, 0, 0], [-1, 2, -1, 0, 0, 0, 0, 0], [0, -1, 2, -1, 0, 0, 0, 0],
      [0, 0, -1, 2, -1, 0, 0, 0], [0, 0, 0, -1, 2, -1, 0, -1], [0, 0, 0, 0, -1, 2, -1, 0],
      [0, 0, 0, 0, 0, -1, 2, 0], [0, 0, 0, 0, -1, 0, 0, 2]]


def test_mass_formula_reproduces_known_genera():
    """The mass formula (Conway-Sloane, 2^-n normalisation, cross term p^{+n n'/2}) gives the
    mass of every genus whose classes we already know: one class each for A2, D4, E6, E8, the
    3 classes of the genus of A2^5 (R313) and the 2 + 3 classes of the two det-36 genera of
    R310. Agreement is to 10^-30 relative."""
    singles = [(A2, 12), (D4, 1152), (E6, 103680), (E8, 696729600)]
    for g, aut in singles:
        assert c.mass_check([g], [aut])[2]
    assert c.mass_check(c11.GENUS_A2_5, c11.AUT_A2_5)[2]
    for key, grams in c11.K_CLASSES.items():
        assert c.mass_check(grams, c11.AUT_ORDERS[key])[2]


def test_jordan_signs_match_hand_computations():
    """E6: f_1 at 2 is the 6-dim anisotropic-type form (eps = -); D4: both 2-adic constituents
    have eps = - (the anisotropic plane, Gauss index 4)."""
    assert c.jordan_data(6, 3, 0, 0, 1, 6)[2] == [(0, 6, -1)]
    assert c.jordan_data(4, 4, 2, 4, 0, 0)[2] == [(0, 2, -1), (1, 2, -1)]


def test_r320_genus_of_e6_a2_a2_d4_is_complete_and_has_roots():
    """R320: the stored classes lie in the genus of E6 + A2^2 + D4 (rank 14, det 108, F2^2 even
    with index 4, F3^3 with index 2), sum 1/|Aut| equals the mass, and every class has roots
    containing an A2 (so no index-2 sublattice is rootless either)."""
    data = c.genus_data("g108")
    grams = [cl["gram"] for cl in data["classes"]]
    auts = [cl["aut"] for cl in data["classes"]]
    assert len(grams) == data["n_classes"]
    for g in grams:
        assert c.genus_of(g) == (14, 108, 2, 4, 3, 2)
    assert c.mass_check(grams, auts)[2]
    prof = [c.root_profile(g) for g in grams]
    assert all(n > 0 and a2 for n, a2 in prof)
    assert min(n for n, _ in prof) == data["min_roots"]


def test_r321_shape_minus11_13_1_1_excluded():
    """R321: 1^-11 2^13 3^1 6^1 needs B2 of rank 14 with glue (x, z) = (2, 3) or (4, 3), k2 = 4.
    x = 2: B2 is in the genus of R320. x = 4: the even F2^4 of index 4 is H + A, its isotropic
    vector gives an overlattice in that genus, so B2 is an index-2 sublattice of a class; a
    rootless one needs all roots odd against one functional, impossible with an A2
    (r1.c + r2.c = (r1 + r2).c). Every class of R320 contains an A2."""
    m = cm({1: -11, 2: 13, 3: 1, 6: 1})
    opts = c9.glue_options((m[1], m[2], m[3], m[6]), 4)
    assert sorted(opts) == [(2, 2, 3, 2, 4), (4, 2, 3, 2, 4)]
    e6a2d4 = sp.diag(sp.Matrix(E6), sp.Matrix(A2), sp.Matrix(A2), sp.Matrix(D4))
    assert c.genus_of(e6a2d4) == (14, 108, 2, 4, 3, 2)


def test_r322_rootless_sublattice_search_controls():
    """The search for totally singular C (B = C^perp rootless) agrees with brute force on A2^4
    (216 planes = 648 ordered pairs) and every B it returns is rootless with discriminant
    F2^{2k} even of index 0."""
    a24 = sp.diag(*[sp.Matrix(A2)] * 4).tolist()
    sols = c.rootless_sublattices(a24, 2)
    assert len(sols) == 648
    for cs in sols[:10]:
        b = c.sublattice_gram(a24, cs)
        assert count_short(b, 2) == 0 and b.det() == 81 * 16
        assert disc_invariants(b)[2] == (16, True, 0, 0)
    assert c.rootless_sublattices(a24, 1) == []
    e6 = sp.diag(sp.Matrix(E6), sp.Matrix(E6)).tolist()
    assert c.rootless_sublattices(e6, 1) == []


def test_r323_equal_spectra_pairs_are_different_orbifold_data_with_equal_invariants():
    """R323: in each pair the characteristic polynomial of g on Gamma differs (so no isometry of
    Gamma conjugates <g> to <g'>), while B1 has the same genus (hence is isometric: indefinite,
    rank >= 2 + length, Nikulin 1.13.3) and the untwisted enhancement data agree."""
    for (k1, k2) in c.EQUAL_PAIRS.values():
        assert c.charpoly_on_narain(k1) != c.charpoly_on_narain(k2)
        assert c.b1_genus(k1) == c.b1_genus(k2)
        assert c.block_ranks(k1) != c.block_ranks(k2)
        assert c.enhancement_data(k1) == c.enhancement_data(k2)
    assert c.enhancement_data((1, 7, -3, 3)) != c.enhancement_data((5, -4, 1, 4))


def test_r322_shape_minus5_10_minus1_2_reduces_to_gluing():
    """R322: 1^-5 2^10 3^-1 6^2 (B2 of rank 12, glue (x, z) in {(2, 4), (4, 4), (6, 2), (6, 4)},
    k2 = 0). The even F2^x of index 0 is hyperbolic, so B2 = {x in M : x.c even, c in C} with
    C totally singular of dimension x/2 in M/2M and M in the genus of E6 + A2^3 (det 81, 6
    classes) or, for z = 2, of E6 + E6 (det 9, 3 classes). Both genera are complete (mass).
    No rootless B2 for x = 2 (any class) or z = 2 (det 9, k <= 2 here; k = 3 in the note), but
    rootless B2 exist for x = 4: the class A2^6 + glue has 23328 ordered pairs (c1, c2)."""
    m = cm({1: -5, 2: 10, 3: -1, 6: 2})
    opts = c9.glue_options((m[1], m[2], m[3], m[6]), 4)
    assert {(o[0], o[2], o[4]) for o in opts} == {(2, 4, 0), (4, 4, 0), (6, 2, 0), (6, 4, 0)}
    g81, g9 = c.genus_data("g81"), c.genus_data("g9")
    for d, gen in ((g81, (12, 81, 0, 0, 4, 4)), (g9, (12, 9, 0, 0, 2, 4))):
        grams = [cl["gram"] for cl in d["classes"]]
        assert len(grams) == d["n_classes"]
        assert all(c.genus_of(g) == gen for g in grams)
        assert c.mass_check(grams, [cl["aut"] for cl in d["classes"]])[2]
        assert all(c.root_profile(g)[0] > 0 for g in grams)
    assert (g81["n_classes"], g9["n_classes"]) == (6, 3)
    assert all(c.rootless_sublattices(cl["gram"], 1) == [] for cl in g81["classes"])
    a2_6 = g81["classes"][2]["gram"]
    assert c.root_profile(a2_6)[0] == 36
    sols = c.rootless_sublattices(a2_6, 2)
    assert len(sols) == 23328
    b = c.sublattice_gram(a2_6, sols[0])
    assert count_short(b, 2) == 0 and b.det() == 1296
    assert disc_invariants(b) == {2: (16, True, 0, 0), 3: (81, True, 0, 4)}


def test_r340_n1_order6_right_twists_are_z6i_and_z6ii():
    """R340: order-6 right rotations of three planes preserving exactly 4 supercharges are
    Z6-I (1, 1, -2)/6 and Z6-II (1, 2, -3)/6 only (up to permutation and conjugation). Both
    admit the split 'c = 3 block with dz -> e^{2 pi i/6} dz + K3 block with the inverse phase';
    in Z6-II the split is unique, in Z6-I either 1/6 plane can be the torus."""
    from fractions import Fraction as Fr

    assert c.n1_order6_right_twists() == [(1, 1, 4), (1, 2, 3)]
    z6i = (Fr(1, 6), Fr(1, 6), Fr(-1, 3))
    z6ii = (Fr(1, 6), Fr(1, 3), Fr(-1, 2))
    assert c.supercharges(z6i) == c.supercharges(z6ii) == 4
    assert c.supercharges(c.G6_RIGHT) == 8
    assert c.k3_torus_splits(z6ii) == [0] and c.k3_torus_splits(z6i) == [0, 1]


def test_r341_six_a_lives_rootless_with_both_twists():
    """R341: the 6A left block is realized rootless in D = 4 with Z6-I (new; D = 1, 3, 2, 3, 1)
    as well as with Z6-II (R302; D = 2, 3, 8, 3, 2): even self-dual, char poly, level matching
    in all sectors, integral NSV degeneracies, lambda.g^3 lambda even, rootless."""
    m = c9.build(c.SIX_A_Z6I)
    chk = c9.model_checks(m, c9.SIX_A, 4, "Z6I")
    assert chk["ok"] and chk["D"] == [1, 3, 2, 3, 1]
    m2 = c9.build(c9.REALIZED[("Z6II", 4)][(2, 2, 2, 2)])
    chk2 = c9.model_checks(m2, c9.SIX_A, 4, "Z6II")
    assert chk2["ok"] and chk2["D"] == [2, 3, 8, 3, 2]


def test_r342_extension_group_and_gepner_glue():
    """R342: with g_6A = (1/6, -1/6, 0), every admissible h (Z6-I type, Z6-II type, or the N = 2
    one) generates the same right point group, all v in (Z/6)^3 with sum 0 (order 36), which
    contains elements of both types; and a right-only h at the Gepner point cannot rotate a
    glued A2(-1) by 1/6 or 1/2 (they act as -1 on A2*/A2)."""
    from fractions import Fraction as Fr

    hs = [(Fr(1, 6), Fr(-1, 3), Fr(1, 6)), (Fr(1, 3), Fr(-1, 2), Fr(1, 6)),
          (Fr(0), Fr(-1, 6), Fr(1, 6))]
    groups = [c.extension_group(h) for h in hs]
    assert all(gr == groups[0] for gr in groups) and len(groups[0]) == 36
    assert groups[0] == {(a, b, (-a - b) % 6) for a in range(6) for b in range(6)}
    types = {c._canon(tuple(Fr(x, 6) for x in v)) for v in groups[0]}
    assert {(1, 1, 4), (1, 2, 3)} <= types
    assert c.a2_disc_action() == {"1/6": -1, "1/3": 1, "1/2": -1}


def test_r342_z6i_census_rigid_filter():
    """R342: the Z6-I census in D = 4 has 23 level-matched shapes; the rigid filter excludes the
    7 stored ones (with Z6-II it excludes only 3)."""
    rows = c9.census(4, "Z6I")
    assert len(rows) == 23
    ex = sorted(c9._key(r["frame"]) for r in rows if c9.rigid_excluded(r["mults"], 4, "Z6I"))
    assert ex == sorted(c.Z6I_PACKING)
    keys = {c9._key(r["frame"]) for r in rows}
    assert keys == set(c.Z6I_REALIZED) | set(c.Z6I_PACKING) | set(c.Z6I_OPEN)
    ex2 = [r for r in c9.census(4, "Z6II") if c9.rigid_excluded(r["mults"], 4, "Z6II")]
    assert len(ex2) == c.Z6II_COUNTS["packing"]
