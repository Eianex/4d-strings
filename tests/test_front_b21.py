"""Tests for notes/front-b-21.md (R1360-R1366). All fast (about 45 s together on one CPU).

The labels Z and Z^2 of F_3^2 (front_b20.f3_action) can swap between interpreter runs (hash
order), so the assertions below only use statements that are independent of that choice."""
from collections import defaultdict

import numpy as np
import sympy as sp

from strings4d import front_b20 as b20
from strings4d import front_b21 as f

IDENTITY = ((1, 0), (0, 1))


def _is_x_fixing_transvection(a) -> bool:
    return a[0] == (1, 0) and a[1][1] == 1 and a[1][0] != 0


def test_r1360_theta_factorises_and_the_right_rotation_is_the_family_transvection():
    """theta = g_L r r_rest, three commuting automorphisms of Gamma; r restricts to L_omega as
    (1, omega), an order-3 element of the Leech stabilizer acting on F_3^2 as an X-fixing
    transvection; g_L gives the inverse transvection."""
    c = f.factor_checks()
    assert c["product"]
    assert c["g_left"] == (True, True) and c["r"] == (True, True) and c["r_rest"] == (True, True)
    assert c["r_in_stabilizer"] and c["r_order"] == 3
    assert _is_x_fixing_transvection(c["r_f3"]) and _is_x_fixing_transvection(c["g_left_f3"])
    assert (c["r_f3"][1][0] + c["g_left_f3"][1][0]) % 3 == 0


def test_r1360_internal_elements_are_left_6a_powers_times_a_kernel():
    """On the 288 internal elements: det on the zeta6-block = det on the omega-block = +-omega^c,
    det 1 on the -1 and fixed blocks, and the cube part of the determinant determines the
    transvection (48 elements per (class, sign))."""
    tab = f.internal_leech_block_determinants()
    assert sum(tab.values()) == 288 and set(tab.values()) == {48}
    by_class = defaultdict(set)
    for (a, dz, dw, dm, d1), _ in tab.items():
        assert dz == dw and dm == 0 and d1 == 0
        by_class[a].add(f.cube_part(dw))
    assert all(len(v) == 1 for v in by_class.values())
    assert by_class[IDENTITY] == {0}
    assert len({next(iter(v)) for v in by_class.values()}) == 3


def test_r1361_rotation_character_factors_through_the_family_action():
    """Over the 864 elements of Stab(Leech), the cube part of det_L / g_R depends only on the
    F_3^2 image, is trivial exactly on {+-1}, and takes the two nontrivial values on the two
    transvection classes: no X-fixing transvection acts without rotation."""
    tab = f.psi_table()
    assert sum(tab.values()) == 864
    psi = defaultdict(set)
    for (a, p), _ in tab.items():
        psi[a].add(p)
    assert all(len(v) == 1 for v in psi.values())
    for a, v in psi.items():
        p = next(iter(v))
        assert (p == 0) == (a[1][0] == 0)
    trans = {next(iter(psi[a])) for a in psi if _is_x_fixing_transvection(a)}
    assert trans == {1, 2}
    r = f.restrict_to_omega(f.ambient_factors()["r"])
    dl, gr = f.left_right_determinants(r)
    assert (dl, gr) == (0, 2)            # (1 on W_L, omega on W_R)
    assert next(iter(psi[b20.f3_action(r)])) == f.cube_part((dl - gr) % 6)


def test_r1362_benchmark_su3_point_and_right_rotation():
    """At T0 = rho - 1 the Z3 torus has Gamma^{2,2} ⊃ A2 ⊕ A2(-1) (index 3); the right-only
    rotation is an integral isometry commuting with theta_H and not +-theta_H^k."""
    s = f.benchmark_su3_point()
    assert s["integral"] and s["index"] == 3
    assert s["gram_left"] == sp.Matrix([[2, -1], [-1, 2]])
    assert s["gram_right"] == -sp.Matrix([[2, -1], [-1, 2]])
    r = f.benchmark_rotations()
    assert r["integral"] and r["isometry"] and r["commutes"] and r["not_theta_power"]
    assert r["r"] ** 3 == sp.eye(4)


def test_r1362_benchmark_stabilizer_keeps_the_plane_and_moves_the_line():
    """(cT0 + d) rho(gamma) has eigenvalue 1 on (2, -1, -1) and omega on (1, 1, 1); y(T0) is
    exactly (1, -1/2, -1/2)."""
    a = f.benchmark_stabilizer_action()
    assert a["residual"] < 1e-12
    lam_line, res_line = a["line"]
    lam_plane, res_plane = a["plane"]
    assert res_line < 1e-12 and res_plane < 1e-12
    assert abs(lam_plane - 1) < 1e-12
    assert abs(lam_line - np.exp(2j * np.pi / 3)) < 1e-12
    assert np.allclose(a["y_T0"], [1, -0.5, -0.5], atol=1e-12)


def test_r1365_wilson_line_free_sub_ball_is_a_symmetric_locus():
    """s_H = -1 on the unimodular H preserves Gamma and commutes with theta; 1_H ⊕ -1_K extended
    by +1 does not; -s_H restricted to L_omega is 1_H ⊕ -1_K."""
    s = f.sub_ball_reflection()
    assert s["det_H"] == 1 and s["det_K"] == 432
    assert s["s_H_preserves"] and s["s_H_commutes"]
    assert not s["naive_preserves"]
    h = s["minus_s_H_on_omega"]
    assert (h @ h == np.eye(10, dtype=np.int64)).all()
    assert round(np.trace(h)) == 4 - 6       # +1 on H (rank 4), -1 on K (rank 6)


def test_r1366_circulant_masses_at_the_leech_point():
    assert np.allclose(f.circulant_masses([2, -1, -1]), [0, 3, 3])
    assert np.allclose(f.circulant_masses([1, 1, 1]), [3, 0, 0])
    dy = np.array([0.01, -0.003, 0.002j])
    m = f.circulant_masses(np.array([2, -1, -1]) + dy)
    assert abs(m[0] / 3 - f.leading_light_mass(dy)) < 1e-12
    assert abs(m[1] - 3) < 0.02 and abs(m[2] - 3) < 0.02
