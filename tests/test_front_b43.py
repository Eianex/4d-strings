"""Tests for front-b-43 (R2080-R2089): the 3^3 pattern derived from D_1 = 3, and the four planes."""

import os
from functools import cache

import pytest
import sympy as sp

from strings4d import front_b43 as f

SLOW = pytest.mark.skipif(not os.environ.get("STRINGS4D_SLOW"), reason="slow (STRINGS4D_SLOW=1)")


# ------------------------------------------------------------------ R2080: I = A2(2)^3


def test_r2080_discriminant_forced_by_d1_three():
    """D_1 = 3 gives det I = 1728 = 2^6 3^3; exponent 6 and rank 6 force (Z/2)^6 + (Z/3)^3."""
    assert f.det_from_d1(3) == 1728 == 2**6 * 3**3
    g = f.a2_2_cubed()
    assert f.smith(g) == [2, 2, 2, 6, 6, 6]
    assert f.six_dual_in_lattice(g) and f.half_is_even(g)
    # the other D_1 values with det I integral: the 3-part rank changes
    assert {d: f.det_from_d1(d) for d in (1, 2, 3, 6)} == {1: 15552, 2: 3888, 3: 1728, 6: 432}


def test_r2080_three_adic_form_unique():
    """Milgram: of the 8 diagonal forms on F_3^3, those of signature 6 mod 8 are all isometric
    (same determinant class) to the A2^3 form."""
    assert f.gauss_signature_mod8((1, 1, 1)) == 6
    assert f.three_adic_forms(3, 6) == {1}


def test_r2080_genus_of_a2_cubed_has_one_class():
    """The 27 even 2-neighbours of A2^3 are all A2^3: the genus is a single class."""
    n, ok = f.genus_a2_cubed_closed()
    assert n == 27 and ok


@cache
def _models():
    from strings4d import front_b41 as f41
    return f41.models()


def test_r2080_gauge_lattice_in_d4_6():
    from strings4d import front_b25 as f25
    from strings4d import z6ii_chirality as zc
    _, g1 = zc.invariant_basis(f25.d4_6_model(), 1)
    assert f.smith(g1) == [2, 2, 2, 6, 6, 6]
    assert f.six_dual_in_lattice(g1) and f.half_is_even(g1) and f.is_a2_cubed_like(g1, 4)


@SLOW
def test_r2080_gauge_lattice_in_all_five_models():
    from strings4d import z6ii_chirality as zc
    for name, m in _models().items():
        _, g1 = zc.invariant_basis(m, 1)
        assert f.smith(g1) == [2, 2, 2, 6, 6, 6], name
        assert f.six_dual_in_lattice(g1) and f.half_is_even(g1), name
        assert f.is_a2_cubed_like(g1, 4), name
        assert m.g_cubed_even(), name


# ------------------------------------------------------------------ R2081: families


def test_r2081_shift_orders_and_level_matching():
    """(1/6) I / I* = (Z/3)^3: no shift of order 2 or 6; level matching keeps the 1 + 8 classes
    with 0 or 3 non-zero entries (1728 representatives each), rejects the 18 others."""
    sc = f.shift_classes()
    assert set(sc) == {(1, True), (3, True), (3, False)}
    assert sc[(1, True)] == 1728 and sc[(3, True)] == 8 * 1728 and sc[(3, False)] == 18 * 1728


def test_r2081_chiral_cosets_carry_the_3_cubed_pattern():
    assert f.chiral_shift_summary() == {3: (27, True)}


# ------------------------------------------------------------------ R2083-R2085: the four planes


def test_r2084_a2_tensor_d4_frame():
    """A2 x D4 = D4 x Z[omega] over the Z[omega]-span of a D4 frame (A2 x A1^4 = A2(2)^4): index
    4, repetition glue, all 24 permutations of the four planes, Eisenstein-compatible."""
    g = f.a2_tensor_d4()
    assert g.det() == 1296
    w = f.a2_tensor_frame_glue()
    assert len(w) == 4 and f.glue_type(w) == "repetition"
    assert len(f.plane_permutations(w)) == 24
    assert f.eisenstein_orientations(w)
    assert [f.d1_with_plane(w, i) for i in range(4)] == [3, 3, 3, 3]


def test_r2083_glue_types_abstract():
    """The three 2-glue types on (F4)^4 with K always glued: repetition, one-line, mixed; their
    plane permutations and Eisenstein compatibility."""
    h = sp.Rational(1, 2)
    x, y = (h, 0), (0, h)
    xy = (h, h)

    def word(*parts):
        return tuple(sp.Rational(c) for p in parts for c in p)

    def closure(gens):
        return f.glue_group(sp.Matrix([list(g) for g in gens]))

    zero = (0, 0)
    one_line = closure([word(x, zero, zero, x), word(y, zero, zero, y)])
    mixed = closure([word(x, x, zero, zero), word(y, xy, x, x)])
    assert f.glue_type(one_line) == "one-line" and f.glue_type(mixed) == "mixed"
    assert len(f.plane_permutations(one_line)) == 4
    assert len(f.plane_permutations(mixed)) == 4
    assert f.eisenstein_orientations(one_line) and not f.eisenstein_orientations(mixed)
    assert [f.d1_with_plane(one_line, i) for i in range(4)] == [3, 12, 12, 3]
    assert [f.d1_with_plane(mixed, i) for i in range(4)] == [3, 3, 6, 6]


def test_r2085_glue_in_d4_6():
    from strings4d import front_b25 as f25
    d = f.model_glue(f25.d4_6_model())
    assert (d["det_S"], d["index"], d["type"], d["roots_S"]) == (1296, 4, "repetition", 0)
    assert len(f.plane_permutations(d["words"])) == 24
    assert [f.d1_with_plane(d["words"], i) for i in range(4)] == [3, 3, 3, 3]


@SLOW
def test_r2085_glue_in_all_five_models():
    expect = {"Leech": ("repetition", 4, 0, 24, [3, 3, 3, 3], True),
              "M24 on N(A1^24)": ("mixed", 4, 4, 4, [3, 3, 6, 6], False),
              "N(D4^6)": ("repetition", 4, 0, 24, [3, 3, 3, 3], True),
              "N(A2^12) D_L = 1": ("one-line", 4, 12, 4, [3, 12, 12, 3], True),
              "N(A2^12) D_L = 3": ("mixed", 12, 12, 2, [3, 6, 9, 6], False)}
    for name, m in _models().items():
        d = f.model_glue(m)
        w = d["words"]
        got = (d["type"], d["index"], d["roots_S"], len(f.plane_permutations(w)),
               [f.d1_with_plane(w, i) for i in range(4)], bool(f.eisenstein_orientations(w)))
        assert got == expect[name], (name, got)


# ------------------------------------------------------------------ R2086: swapping the planes


def test_r2086_d4_6_line_as_spacetime_plane():
    """N(D4^6) rebuilt with line L1 as the spacetime plane: H1, D = (3, 3, 8), I = A2(2)^3."""
    from strings4d import front_b25 as f25
    s = f.plane_model_summary(f.plane_model(f25.d4_6_model(), 1))
    assert s["H1"] and s["det_I"] == 1728 and s["D2"] == (9, 9, 64) and s["a2_2_cubed"]
    assert s["admissible"] == 15552


def test_r2086_d4_6_symmetries_permute_spacetime_and_lines():
    """Every permutation of (K, L1, L2, L3) is induced by an automorphism of N(D4^6) commuting
    with w (form, lattice and commutation asserted inside)."""
    from strings4d import front_b25 as f25
    syms = f.d4_6_plane_symmetries()
    assert len(syms) == 24
    pl = f.planes(f25.d4_6_model())
    sig = syms[(1, 0, 2, 3)]
    for i, j in enumerate((1, 0, 2, 3)):
        assert sp.Matrix.vstack(pl[i] * sig, pl[j]).rank() == 2


@SLOW
def test_r2086_leech_monomial_symmetry_exchanges_spacetime_and_a_line():
    assert f.leech_monomial_plane_images() == {(0, 1, 2, 3), (0, 3, 2, 1), (2, 1, 0, 3),
                                               (2, 3, 0, 1)}


@SLOW
def test_r2086_d1_of_every_plane_in_every_model():
    expect = {"Leech": [3, 3, 3, 3], "M24 on N(A1^24)": [3, 3, 6, 6], "N(D4^6)": [3, 3, 3, 3],
              "N(A2^12) D_L = 1": [3, 12, 12, 3], "N(A2^12) D_L = 3": [3, 6, 9, 6]}
    for name, m in _models().items():
        for i in range(4):
            s = f.plane_model_summary(f.plane_model(m, i))
            d1 = sp.sqrt(s["D2"][0])
            assert s["H1"] and d1 == expect[name][i], (name, i, s)
            assert (d1 == 3) == s["a2_2_cubed"], (name, i)


@SLOW
def test_r2086_spectra_equal_when_spacetime_and_line_are_swapped():
    from strings4d import front_b12 as f12
    from strings4d import front_b37 as f37
    for m, pair in ((f12.leech_model(f12.CHIRAL), (0, 2)), (f37.a1_model(), (0, 1))):
        a, b = (f.spectrum_invariant(f.plane_model(m, i)) for i in pair)
        assert a == b and a[0] == 8


@SLOW
def test_r2086_m24_centraliser_exchanges_spacetime_and_flavour_line():
    """In the M24 model the full centraliser of w in Aut(N(A1^24)) = 2^24 : M24 permutes the frame
    as {id, K <-> flavour line L1, L2 <-> L3, both} (None: images outside the frame)."""
    frame = {p for p in f.m24_plane_images() if None not in p}
    assert frame == {(0, 1, 2, 3), (1, 0, 2, 3), (0, 1, 3, 2), (1, 0, 3, 2)}


def test_r2085_m24_spacetime_is_glued_to_the_flavour_line():
    """M24: the glue word of weight 2 joins K and L1, and the massless untwisted roots (the
    SU(2)_L x SU(2)_R of front-b-40) project only on L2 and L3."""
    from strings4d import front_b37 as f37
    m = f37.a1_model()
    d = f.model_glue(m)
    assert {f.support(w) for w in d["words"]} == {(0, 0, 0, 0), (1, 1, 0, 0), (1, 1, 1, 1)}
    third = sp.Rational(1, 3)
    assert {p for _, p in f.untwisted_root_planes(m)} == {(0, 0, 0, 1), (0, 0, 1, 0),
                                                          (0, 0, 0, third), (0, 0, third, 0)}


def test_r2084_d4_6_three_cycles_need_triality():
    """Without triality in the D4 dressings (induced maps fixing the vector class of D4*/D4) only
    the dihedral group of order 8 survives: it keeps the pairing {K, L1}{L2, L3}."""
    perms = set(f.d4_6_plane_symmetries(no_triality=True))
    assert len(perms) == 8
    pairing = {frozenset({0, 1}), frozenset({2, 3})}
    for p in perms:
        assert {frozenset({p[0], p[1]}), frozenset({p[2], p[3]})} == pairing
