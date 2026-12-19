"""Tests for notes/front-b-23.md (R1370-R1376). All fast (about 60 s together on one CPU).

The labels Z and 'other' of the family lines can swap between interpreter runs (hash order of
F_3^2 labels), so the tests only use statements independent of that choice."""
from collections import Counter

import numpy as np
import pytest
import sympy as sp

from strings4d import front_b16 as b16
from strings4d import front_b20 as b20
from strings4d import front_b23 as f


def test_r1370_kernel_order_three_elements_fix_a_two_dim_sub_ball():
    """48 kernel elements (trivial on F_3^2), 8 of order 3 in 4 inverse pairs; each fixes a rank-6
    lattice of det 432 and signature (4, 2) (a complex 2-dim sub-ball) containing L_R."""
    ker = f.kernel_elements()
    assert len(ker) == 48
    k3 = f.kernel_order_three()
    assert len(k3) == 8
    lattices = {tuple(b20.fixed_lattice(h).rref()[0]) for h in k3}
    assert len(lattices) == 4
    lr = b16.leech_point_splitting()["right"]
    for h in k3:
        d = f.fixed_lattice_data(h)
        assert (d["rank"], d["det"], d["signature"]) == (6, 432, (4, 2))
        assert lr * sp.Matrix(h.tolist()) == lr


def test_r1370_fixed_sub_ball_reaches_family_cusps_of_type_a2_cubed():
    """The cusps of Fix(k) in the window: det 3 with 72 roots (E6, family-blind) and det 27 with
    18 roots on the family lines X (9) and Z/other (3). At every det-27 cusp K = I^perp/I is exactly
    A2 ⊕ A2 ⊕ A2 (three root components of 6 roots, root index 1), theta preserves each copy, k
    fixes I pointwise and permutes the three copies cyclically (fixed rank 2 on K: the diagonal),
    and <I, L_omega> = 2Z."""
    h = f.kernel_order_three()[0]
    cusps = f.kernel_cusps(h, 20)
    types = Counter({t: len(v) for t, v in cusps.items()})
    assert types[(3, 72, "none")] == 6
    assert sum(n for (d, r, line), n in types.items() if d == 27 and r == 18 and line == "X") == 9
    assert sum(n for (d, r, line), n in types.items()
               if d == 27 and r == 18 and line in ("Z", "other")) == 3
    assert set(types) <= {(3, 72, "none"), (27, 18, "X"), (27, 18, "Z"), (27, 18, "other")}
    a2 = sp.Matrix([[2, -1], [-1, 2]])
    for (det, _, _), rows in cusps.items():
        if det != 27:
            continue
        for i_rows in rows:
            s = f.det27_cusp_structure(h, i_rows)
            assert s["det"] == 27 and s["roots"] == 18 and s["components"] == [6, 6, 6]
            assert s["root_index"] == 1
            assert all(g == a2 for g in s["component_grams"])
            assert s["theta_perm"] == [0, 1, 2]
            assert sorted(s["h_perm"]) == [0, 1, 2] and all(s["h_perm"][i] != i for i in range(3))
            assert s["h_fixed_rank_on_K"] == 2 and s["h_fixes_I"]
            assert s["pairing_gcd"] == 2


def test_r1371_leading_coefficient_at_det27_cusps_is_a2_cubed():
    """Along Fix(k) from the Leech point to a det-27 cusp: N_0/Im T -> (2/sqrt3) Theta_{A2}(rho)^3
    = 1.066952 (product of three identical A2 factors), N_1 = N_2, and sqrt(N_1/N_0) decays as
    kappa 3 e^{-2 pi Im T/3}, kappa = 0.60845 in every det-27 frame (1 < Im T < 4; beyond that
    N_1 reaches the double-precision floor)."""
    h = f.kernel_order_three()[0]
    cusps = f.kernel_cusps(h, 20)
    const = f.a2_cube_constant()
    assert abs(const - 1.0669520175) < 1e-9
    for line in ("X", "Z", "other"):
        if (27, 18, line) not in cusps:
            continue
        path = f.path_to_cusp(cusps[(27, 18, line)][0], steps=(0, 4, 8, 16))
        heights = [r[1] for r in path]
        assert heights == sorted(heights)
        _, hgt, n0, n1, n2 = path[-1]
        assert abs(n1 - n2) < 1e-9
        assert abs(n0 / hgt - const) < 1e-5
        kap = [f.kappa_from_path(r) for r in path if 1.0 < r[1] < 4.0]
        assert kap and all(abs(x - 0.60845) < 1e-4 for x in kap)


def test_r1371_leech_point_in_the_det27_frames():
    """At the Leech point the det-27 frames have heights 0.0722 (X) and 0.2165 (Z/other) and the
    family norms are O(1) and nonzero."""
    h = f.kernel_order_three()[0]
    cusps = f.kernel_cusps(h, 20)
    seen = set()
    for (det, _, _line), rows in cusps.items():
        if det != 27:
            continue
        _, hgt, n0, n1, n2 = f.path_to_cusp(rows[0], steps=(0,))[0]
        seen.add(round(hgt, 4))
        assert min(n0, n1, n2) > 0.2
    assert seen <= {0.0722, 0.2165} and len(seen) >= 1


def test_r1373_sl2z_acts_on_the_wilson_line_free_sub_ball():
    """The B-shift and the inversion are integer isometries of Gamma^{2,2} commuting with the
    torus rotation, and realise T -> T + 1 and T -> -1/T; the family norm total is invariant."""
    for t in (complex(0.2, 1.1), complex(-0.4, 0.9)):
        gens = f.narain_duality_generators(t)
        for g in gens.values():
            assert g["isometry"] and g["commutes"] and g["integral"]
            assert g["moduli_map_error"] < 1e-10
    for t in (complex(0.1, 1.3), complex(0.37, 0.95)):
        n = f.family_norm_total(t)
        assert abs(n - f.family_norm_total(-1 / t)) < 1e-10
        assert abs(n - f.family_norm_total(t + 1)) < 1e-10


def test_r1372_family_ratio_is_an_algebraic_function_of_j():
    """j(T) = 27(1 + 8x)^3/(x(1 - x)^3), x = (Theta_{A2+w}/Theta_{A2})^3, at generic T; and the
    PDG heights of R1356 correspond to |j| ≈ 1.3e5 (m_mu/m_tau), 6.7e7 (m_c/m_t)."""
    for t in (1j, complex(0.3, 1.5), complex(-0.2, 1.05), 2.2j):
        j = f.j_invariant(t)
        assert abs(f.j_from_ratio(f.theta_ratio(t)) - j) < 1e-8 * max(1.0, abs(j))
    assert abs(f.ratio_from_j(f.required_j(1.872)) - 0.0595) < 2e-4
    assert 1.2e5 < f.required_j(1.872) < 1.4e5
    assert 6e7 < f.required_j(2.869) < 7.5e7
    assert 1e6 < f.required_j(2.201) < 1.03e6 and 5e8 < f.required_j(3.199) < 5.5e8


def test_r1373_dkl_threshold_extrema_only_at_self_dual_points():
    """E2_hat vanishes at T = i and T = rho and nowhere else in the window (|E2_hat| > 0.02 at
    distance >= 0.08); -log(Im T |eta|^4) has its minimum over the fundamental domain at rho."""
    assert abs(f.e2_hat(1j)) < 1e-12 and abs(f.e2_hat(f.RHO)) < 1e-12
    assert f.e2_hat_away_from_elliptic_points(0.08, 24) > 0.02
    t, v = f.minimum_in_fundamental_domain(f.dkl_threshold, grid=16)
    assert abs(t - f.RHO) < 0.01
    assert v < f.dkl_threshold(1j) < f.dkl_threshold(2j)


@pytest.mark.parametrize("k,expected", [(3, 1.234), (1, 1.309)])
def test_r1374_condensate_minimum_stays_near_self_dual_region(k, expected):
    """W = eta^{-2k}: minimum on the imaginary axis at Im T ≈ 1.23 (k = 3, the Font-Ibanez-Lust-
    Quevedo value) or 1.31 (k = 1); with a dilaton F-term >= 1 it moves to the self-dual points.
    The family ratio there is 0.19-0.23, far from 0.06 and 0.007."""
    t, _ = f.minimum_in_fundamental_domain(lambda x: f.condensate_potential(x, k, 0.0), grid=16)
    assert abs(t.real) < 0.01 and abs(t.imag - expected) < 0.01
    assert 0.18 < abs(f.theta_ratio(t)) < 0.24
    t1, _ = f.minimum_in_fundamental_domain(lambda x: f.condensate_potential(x, k, 2.0), grid=16)
    assert min(abs(t1 - 1j), abs(t1 - f.RHO)) < 0.02
    assert all(abs(f.theta_ratio(x)) > 0.2 for x in (1j, f.RHO))
    assert np.isclose(abs(f.theta_ratio(1j)), (np.sqrt(3) - 1) / 2)
