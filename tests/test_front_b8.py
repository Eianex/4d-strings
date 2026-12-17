"""Tests for notes/front-b-8.md (R1270-R1276). The fast ones work on the stored 6 x 6 invariant
lattices I (a few seconds); recomputing those lattices and the degeneracies from the eight glued
models needs STRINGS4D_SLOW=1 (about 2 min)."""
import os

import pytest

from strings4d.front_b7 import PLANE_CLASSES
from strings4d.front_b8 import (
    DEGENERACIES,
    I_GRAMS,
    chirality_from_lattice,
    d1_from_lattice,
    disc_invariants,
    e6_dual_inside_a2_cube,
    gram,
    is_scaled_a2_cube,
    is_scaled_e6_dual,
    order3_isotropic_classes,
    plane_deep_hole,
    roots,
    shift_space_dim,
    su3_cubic_anomaly,
    three_plane_anomaly,
    vp,
    z3_coupling_allowed,
)

SLOW = pytest.mark.skipif(not os.environ.get("STRINGS4D_SLOW"), reason="slow")


def test_r1270_discriminant_exponent_divides_six():
    """R1270: 6 I* ⊂ I (orbit-sum lemma), so I*/I = (Z/2)^r2 x (Z/3)^r3 and r_p = v_p(det I)."""
    for key in I_GRAMS:
        g = gram(key)
        inv = disc_invariants(g)
        assert all(x in (2, 3, 6) for x in inv)
        det = abs(g.det())
        assert sum(1 for x in inv if x % 3 == 0) == vp(det, 3)
        assert sum(1 for x in inv if x % 2 == 0) == vp(det, 2)


def test_r1271_shift_space_dimensions():
    """R1271: dim V_3 = 1 + 2 v_3(D_1) and dim V_2 = 2 v_2(D_1); D_1 (from det I) as front-b-7."""
    for key in I_GRAMS:
        g = gram(key)
        d1 = d1_from_lattice(g)
        assert d1 == PLANE_CLASSES[key][1] == DEGENERACIES[key][0]
        assert shift_space_dim(g, 3) == 1 + 2 * vp(d1, 3)
        assert shift_space_dim(g, 2) == 2 * vp(d1, 2)


def test_r1271_order_three_shifts_exist_iff_three_divides_d1():
    """R1271: admissible order-3 classes = non-zero isotropic vectors of V_3: none if dim 1,
    exactly 8 = 3^2 - 1 if dim 3."""
    for key in I_GRAMS:
        g = gram(key)
        n = order3_isotropic_classes(g)
        assert n == (8 if d1_from_lattice(g) % 3 == 0 else 0)


def test_r1272_full_chirality_survey_from_the_invariant_lattice():
    """R1272: the survey of front-b-7 (R1263) from I alone: chiral iff 3 | D_1; every unpaired
    coset has order 3 or 6; the number of unpaired cosets is 8 x (admissible order-2 classes)."""
    for key in I_GRAMS:
        g = gram(key)
        s = chirality_from_lattice(g)
        chiral = any(u for _, u, _ in s.values())
        assert chiral == PLANE_CLASSES[key][4] == (d1_from_lattice(g) % 3 == 0)
        assert all(o % 3 == 0 for _, u, o in s.values() if u)
        assert all(u in (0, n) for n, u, _ in s.values())
        n2 = sum(1 for _, _, o in s.values() if o in (1, 2))
        assert sum(1 for _, u, _ in s.values() if u) == (8 * n2 if chiral else 0)


def test_r1273_the_two_rootless_shapes_of_i():
    """R1273: D_1 = 3 classes have I = A2(2)^3; D_1 = 1 classes have I = E6*(6), which is the
    index-3 'E6-glued' sublattice of A2(2)^3. The single-plane deep hole gives 3 vectors of norm
    1/9, so the three planes give 27 massless states of norm 1/3."""
    for key in I_GRAMS:
        g = gram(key)
        d1 = d1_from_lattice(g)
        assert is_scaled_a2_cube(g) == (d1 == 3)
        assert is_scaled_e6_dual(g) == (d1 == 1)
    assert e6_dual_inside_a2_cube()
    assert plane_deep_hole() == (pytest.approx(1 / 9), 3)
    s = chirality_from_lattice(gram(("Leech", 1728)))
    assert sorted(s.values()) == [(18, 0, 1)] + [(27, 27, 3)] * 8


def test_r1274_what_fixes_b():
    """R1274: D_1 = 3^c 2^b, D_2 = 3^c, D_3 = 2^(1+b); b = 0 iff I is twice an integral lattice
    (all inner products even); in the eight classes b > 0 iff I has roots."""
    for key, (d1, d2, d3) in DEGENERACIES.items():
        g = gram(key)
        b, c = vp(d1, 2), vp(d1, 3)
        assert d1 == 3**c * 2**b and d2 == 3**c and d3 == 2 ** (1 + b)
        assert (b == 0) == all(x % 2 == 0 for x in g)
        assert (b > 0) == (roots(g) > 0)


def test_r1275_the_nine_states_are_ten_bar_corners():
    """R1275: the 9 charges -3u are the corner weights of a 10-bar of each would-be SU(3):
    A(10) = 27 A(3), the corners carry all of it and the other 7 weights none; with 3 x (3,3,3)
    every U(1)^6 anomaly cancels. Z3 rule: X F_a F_b F_c for a = b = c or all different."""
    a = su3_cubic_anomaly()
    assert a == {"10": 27, "corners": 27, "rest": 0, "n_rest": 7}
    assert three_plane_anomaly()
    allowed = {(x, y, z) for x in range(3) for y in range(3) for z in range(3)
               if z3_coupling_allowed(x, y, z)}
    assert len(allowed) == 9
    assert all(len({x, y, z}) in (1, 3) for x, y, z in allowed)


@SLOW
def test_r1270_stored_lattices_match_the_models():
    """Recompute I and (D_1, D_2, D_3) from the eight glued models of front-b-7."""
    from strings4d import niemeier_a1 as na1
    from strings4d import niemeier_a2 as na2
    from strings4d.front_b7 import ground_group
    from strings4d.z6ii_chirality import invariant_basis, model

    models = {("Leech", d): model(d) for d in (1728, 15552)}
    models.update({("A1^24", k): na1.model(*v[0]) for k, v in na1.a2_2_planes().items()})
    models.update({("A2^12", k): na2.GluedModelA2(*v[0])
                   for k, v in na2.a2_2_planes_a2().items()})
    assert set(models) == set(I_GRAMS)
    for key, m in models.items():
        _, g1 = invariant_basis(m, 1)
        g = gram(key)
        assert abs(g1.det()) == abs(g.det()) and disc_invariants(g1) == disc_invariants(g)
        assert sorted(chirality_from_lattice(g1).values()) == sorted(
            chirality_from_lattice(g).values())
        degs = tuple(int(ground_group(m, k)["order"] ** 0.5 + 0.5) for k in (1, 2, 3))
        assert degs == DEGENERACIES[key]
