"""Fast tests for notes/front-b-7.md (R1260-R1266), about 15 s. The survey of all eight plane
classes (Leech, N(A1^24), N(A2^12)) needs STRINGS4D_SLOW=1 (about 2 min)."""
import os

import pytest

from strings4d.front_b7 import (
    DET_LEFT,
    DET_RIGHT,
    PLANE_CLASSES,
    chirality_survey,
    d1_from_glue,
    ground_group,
    torus_fixed_point_groups,
)

SLOW = pytest.mark.skipif(not os.environ.get("STRINGS4D_SLOW"), reason="slow")


def test_r1261_geometric_fixed_points_by_plane():
    """Symmetric Z6-II on A2 + D4: the 1/3-plane (A2) gives Z3 in the 1/6 and 1/3 sectors and
    nothing in the 1/2 sector; the K3 planes (D4) give (Z2)^2, nothing, (Z2)^4. Fixed points (or
    fixed tori) [Lambda_theta : (1 - theta^k)Lambda] = 12, 3, 16."""
    t = torus_fixed_point_groups()
    a2, d4 = "A2 (1/3-plane)", "D4 (1/6- and 1/2-planes)"
    assert t[1][a2] == ([3], 3) and t[1][d4] == ([2, 2], 4)
    assert t[2][a2] == ([3], 3) and t[2][d4] == ([], 1)
    assert t[3][a2] == ([], 1) and t[3][d4] == ([2, 2, 2, 2], 16)
    assert t[1][a2][1] * t[1][d4][1] == DET_RIGHT


@pytest.fixture(scope="module")
def chiral_leech():
    from strings4d.z6ii_chirality import model
    return model(1728)


def test_r1260_leech_ground_states_are_the_third_plane_fixed_points(chiral_leech):
    """R1260: in the chiral Leech plane class the 1/6-sector ground-state group is (Z3)^2 and its
    right image is exactly disc(A2) = Z3 (the three fixed points of the 1/3-plane); the D4 (K3)
    part is glued away. Same in the 1/3 sector; the 1/2 sector has (Z2)^2."""
    g1, g2, g3 = (ground_group(chiral_leech, k) for k in (1, 2, 3))
    assert g1 == {"invariants": [3, 3], "order": 9, "right_image": 3, "a2_image": 3,
                  "d4_image": 1}
    assert g2["invariants"] == [3, 3] and (g2["a2_image"], g2["d4_image"]) == (3, 1)
    assert g3["invariants"] == [2, 2]


def test_r1262_d1_is_the_cokernel_of_the_glue(chiral_leech):
    """R1262: D_1 = D_L [K* : pi_K(N^g)] with D_L = 1 (det N^g = det'(1 - g) = 1296) and
    det K = det(1 - theta_R) = 12, on all eight plane classes; D_1 = 12 / glue index."""
    kp = abs(chiral_leech.invariant_lattice(1).det())
    assert kp == 1728 and abs(chiral_leech.gk.det()) == DET_RIGHT
    for (_, _), (det_kp, d1, a2, d4, _) in PLANE_CLASSES.items():
        r = d1_from_glue(DET_LEFT, DET_RIGHT, det_kp)
        assert r["formula_holds"] and r["DL^2"] == 1
        assert r["D1^2"] == d1 ** 2 and r["cokernel"] == d1 == a2 * d4
        assert r["glue_index"] * d1 == DET_RIGHT


def test_r1263_chirality_needs_the_third_plane():
    """R1263 (table): the 1/6 sector has unpaired states for some shift iff the Z3 of the
    1/3-plane survives (A2 image 3), i.e. iff 3 | D_1."""
    for (_, d1, a2, _, chiral) in PLANE_CLASSES.values():
        assert chiral == (a2 == 3) == (d1 % 3 == 0)


def test_r1263_leech_chiral_cosets_have_order_three(chiral_leech):
    """Leech, chiral class: 9 shift cosets; the 8 non-zero ones have order 3 and 27 unpaired
    states; the zero coset is paired (18 states)."""
    s = chirality_survey(chiral_leech)
    assert sorted(s.values()) == [(18, 0, 1)] + [(27, 27, 3)] * 8


@SLOW
def test_r1263_survey_of_all_plane_classes():
    """Recompute PLANE_CLASSES from the lattices: D_1, the right image and chirality, and check
    that every unpaired coset has order divisible by 3 (order-2 cosets are paired)."""
    from strings4d import niemeier_a1 as na1
    from strings4d import niemeier_a2 as na2
    from strings4d.z6ii_chirality import model

    models = {("Leech", d): model(d) for d in (1728, 15552)}
    pl1 = na1.a2_2_planes()
    models.update({("A1^24", k): na1.model(*v[0]) for k, v in pl1.items()})
    pl2 = na2.a2_2_planes_a2()
    models.update({("A2^12", k): na2.GluedModelA2(*v[0]) for k, v in pl2.items()})
    assert set(models) == set(PLANE_CLASSES)
    for key, m in models.items():
        det_kp, d1, a2, d4, chiral = PLANE_CLASSES[key]
        g = ground_group(m, 1)
        assert abs(m.invariant_lattice(1).det()) == det_kp
        assert (g["order"], g["a2_image"], g["d4_image"]) == (d1 ** 2, a2, d4)
        surv = chirality_survey(m).values()
        assert any(u for _, u, _ in surv) == chiral
        assert all(o % 3 == 0 for _, u, o in surv if u)
