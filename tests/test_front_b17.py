"""Tests for notes/front-b-17.md (R1340-R1347). All fast (about 90 s on one CPU)."""
from functools import cache

import numpy as np
import pytest
import sympy as sp

from strings4d import front_b16 as b16
from strings4d import front_b17 as c


@cache
def frames() -> dict:
    """One det-432 cusp per (family line class, Leech height): X at 0.0962, Z/other at 0.1237
    and 0.2165, in the reference frame; plus a Z-line cusp at the maximal height."""
    out = {}
    for i_rows, det, _, line in c.cusp_lines(12):
        if det != 432:
            continue
        e = c.frame_basis(i_rows)
        key = ("X" if line == "X" else "Z/other", round(c.cusp_height(e), 4))
        out.setdefault(key, e)
        if line == "Z" and round(c.cusp_height(e), 4) == 0.2165:
            out.setdefault("Z max", e)
    return out


def test_r1340_left_lattice_is_a2_tensor_d4():
    """L_L (pure-left part of L_omega at the Leech point) ≅ A2 (x) D4 with theta = R (x) 1: explicit
    unimodular change of basis, exact Gram kron(A2, D4), equivariance. Its 3-partial dual is
    (1 - theta)^{-1} L_L, and the family glue vector lies in it, with D4 class (0, 0, 1, 2)
    mod 3."""
    assert c.left_is_a2_tensor_d4() == {"gram": True, "unimodular_change": True,
                                        "equivariant": True}
    assert c.three_dual_is_one_minus_theta_inverse()
    y = c.glue_in_tensor_coordinates()
    tens = sp.kronecker_product(c.R_A2, sp.eye(4))
    assert all(e.is_integer for e in y * (sp.eye(8) - tens))
    assert not all(e.is_integer for e in y)
    assert c.glue_d4_class() == (0, 0, 1, 2)
    d = sp.Matrix([[0, 0, 1, 2]])
    assert (d * c.D4 * d.T)[0] % 3 == 1


def test_r1342_det432_cusps_split_into_z3_torus_and_family_blind_k():
    """At the det-432 cusps L_omega = H ⊕ K, H even unimodular (2, 2) with the theta of the
    symmetric Z3 torus, K ≅ A2 ⊕ A2(2) ⊕ A2(2); (1 - theta)^{-1}H reaches the 9 Heisenberg classes
    of the families, (1 - theta)^{-1}K only the radical."""
    hyp = sp.Matrix([[0, 0, 1, 0], [0, 0, 0, 1], [1, 0, 0, 0], [0, 1, 0, 0]])
    for key in (("X", 0.0962), "Z max"):
        s = c.split_cusp(frames()[key])
        assert s["gram_H"] == hyp and abs(s["full"].det()) == 1
        assert s["theta"][:4, 4:].is_zero_matrix and s["theta"][:2, :2] == c.THETA_REF
        assert s["gram_K"].det() == 432 and c.k_is_a2_122(s)
        assert c.heisenberg_reach(s["H"]) == 9 and c.heisenberg_reach(s["K"]) == 1


def test_r1343_family_projector_reproduces_benchmark():
    """Benchmark: the Poisson-dual class c = (1,2).m + (2,1).w mod 3 splits the Siegel theta at rho
    into (2/sqrt3) Im T |Theta_{A2+jw}(T)|^2. With K and A = 0 (the split sub-ball of a cusp of
    the ball) the shifted-twined sums give Theta_K(rho) times the same."""
    for g, bb in ((0.4, 0.3), (0.7, -0.1)):
        assert np.allclose(c.poisson_class_sums(g, bb), c.benchmark_family_norms(g, bb),
                           atol=1e-12)
    s = c.split_cusp(frames()["Z max"])
    m = c.leech_narain_moduli(s)
    gm = 6 * m["G"]
    ql, qr = c.narain_grams(gm, m["B"], 0 * m["A"], m["C"])
    n = c.family_norms(c.family_twined_sums(ql, qr, bound=14))
    t = complex(float(m["B"][0, 1]), float(sp.sqrt(gm.det())))
    thk = b16.coset_theta(m["C"], [0] * 6, c.RHO, 24).real
    pred = [thk * 2 / np.sqrt(3) * t.imag * abs(b16.a2_coset_theta(j, t)) ** 2 for j in range(3)]
    assert np.allclose(n, pred, atol=1e-9)


def test_r1344_leech_point_in_every_cusp_frame():
    """Leech point: height Im T = sqrt(det G) <= sqrt3/8 in every cusp frame of the window; family
    norms N_j sum to the Siegel theta 0.961061 and give |y1/y0| = 1.0828 (X), 0.9511 and 1.2569
    (Z/other at heights 0.1237 and 0.2165): O(1), no hierarchy. The Narain moduli (G, B, A)
    reproduce the same numbers."""
    f = frames()
    expected = {("X", 0.0962): 1.0828296, ("Z/other", 0.1237): 0.9511399,
                ("Z/other", 0.2165): 1.2568740}
    for key, r in expected.items():
        n = c.leech_family_norms(f[key])
        assert sum(n) == pytest.approx(0.9610607132246, abs=1e-9)
        assert n[1] > 0 and c.ratio(n) == pytest.approx(r, abs=1e-6)
    assert max(c.cusp_height(e) for k, e in f.items()) == pytest.approx(np.sqrt(3) / 8)
    s = c.split_cusp(f[("X", 0.0962)])
    m = c.leech_narain_moduli(s)
    assert m["G"] == sp.Matrix([[sp.Rational(1, 9), sp.Rational(1, 18)],
                                [sp.Rational(1, 18), sp.Rational(1, 9)]])
    ql, qr = c.narain_grams(m["G"], m["B"], m["A"], m["C"])
    assert c.ratio(c.family_norms(c.family_twined_sums(ql, qr))) == pytest.approx(1.0828296,
                                                                                  abs=1e-6)


def test_r1345_fourier_jacobi_along_the_geodesic_to_the_cusp():
    """Scaling G -> lambda G at fixed Leech (B, A) (geodesic to the cusp):
    |y1/y0| -> kappa 3 e^{-2 pi t/3} with kappa = 0.5747 (Z/other, h 0.1237) and 0.5773 (X),
    within 0.5 % of 1/sqrt3; the
    ratio 1/300 needs t ≈ 3.0, against t <= 0.22 at the Leech point."""
    for key, kap in ((("Z/other", 0.1237), 0.574698), (("X", 0.0962), 0.577301)):
        s = c.split_cusp(frames()[key])
        m = c.leech_narain_moduli(s)
        gm = 32 * m["G"]
        with_a = c.family_norms(c.family_twined_sums(*c.narain_grams(gm, m["B"], m["A"],
                                                                     m["C"])))
        no_a = c.family_norms(c.family_twined_sums(*c.narain_grams(gm, m["B"], 0 * m["A"],
                                                                   m["C"])))
        t = float(sp.sqrt(gm.det()))
        assert c.ratio(no_a) == pytest.approx(3 * np.exp(-2 * np.pi * t / 3), rel=1e-3)
        assert c.ratio(with_a) / c.ratio(no_a) == pytest.approx(kap, abs=2e-5)
        assert abs(kap - 1 / np.sqrt(3)) < 0.005
    assert c.hierarchy_height(1 / 300, 0.5747) == pytest.approx(2.98, abs=0.01)


def test_r1343_instanton_form_with_wilson_lines():
    """The explicit instanton (Fourier-Jacobi) sum with the Leech Wilson lines A equals the
    shifted-twined lattice sums (Z/other cusp at height 0.1237, G scaled by 8, t = 0.99)."""
    s = c.split_cusp(frames()[("Z/other", 0.1237)])
    m = c.leech_narain_moduli(s)
    gm = 8 * m["G"]
    direct = c.family_norms(c.family_twined_sums(*c.narain_grams(gm, m["B"], m["A"], m["C"]),
                                                 bound=14))
    inst = c.instanton_family_norms(gm, m["B"], m["A"], m["C"], n=6)
    assert np.allclose(inst, direct, atol=1e-8)
    assert direct == pytest.approx([1.1138035, 0.0523912, 0.0523912], abs=1e-6)
