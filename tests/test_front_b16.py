"""Tests for notes/front-b-16.md (R1330-R1337). All fast (about 40 s on one CPU)."""
import numpy as np
import pytest
import sympy as sp

from strings4d import front_b16 as b


def test_r1330_yukawa_norm_is_the_siegel_theta_at_rho():
    """Symmetric Z3 plane: Siegel theta of Gamma^{2,2}(T, rho) at tau = rho equals
    (2/sqrt3) Im T sum_j |Theta_{A2+jw}(T)|^2 at random moduli (relative error < 1e-12)."""
    for g, bb in ((0.7, 0.13), (1.1, -0.3), (0.5, 0.4), (0.45, 0.0)):
        assert abs(b.triality_ratio(g, bb) - 2 / np.sqrt(3)) < 1e-12


def test_r1333_no_coset_refinement_gives_single_couplings():
    """Dead end: the classes of (1 - theta)Gamma (trivial one included) are not combinations of
    Theta_j conj(Theta_k)(T): residual > 1e-3; the full lattice fits to 1e-12."""
    for sub in ((0, 0, 0, 0), (0, 0, 1, 2), (1, 1, 0, 0), (1, 1, 1, 2)):
        assert b.coset_refinement_residual(sub) > 1e-3


def test_r1334_four_higgs_directions_are_the_four_cusps_of_gamma3():
    """Each Heisenberg line (Higgs direction) gives a rank-one texture at exactly one cusp of
    Gamma(3): Z at i infinity, X at 0, XZ2 at 1, XZ at -1. At tau = i the ratios are
    (sqrt3 - 1)/2 (Z, X) and (1, sqrt3 - 1) (XZ, XZ2); at tau = rho three textures give (1/2, 1/2)
    and XZ2 gives (1, 0): one exactly massless family and two degenerate ones."""
    near = {"Z": 4j, "X": 0.03j, "XZ2": 1 + 0.03j, "XZ": -1 + 0.03j}
    for line, tau in near.items():
        tex = b.benchmark_textures(tau)
        for other, (r2, r3) in tex.items():
            if other == line:
                assert r2 < 1e-3 and r3 < 1e-3
            else:
                assert r2 > 0.9
    ti = b.benchmark_textures(1j)
    s = (np.sqrt(3) - 1) / 2
    assert np.allclose(ti["Z"], (s, s)) and np.allclose(ti["X"], (s, s))
    for k in ("XZ", "XZ2"):
        assert np.allclose(ti[k], (1, np.sqrt(3) - 1))
    tr = b.benchmark_textures(b.RHO)
    assert all(np.allclose(tr[k], (0.5, 0.5)) for k in ("Z", "X", "XZ"))
    assert np.allclose(tr["XZ2"], (1, 0), atol=1e-10)
    roots = [float(x) for x in b.dft_eigen_ratios()]
    assert roots == pytest.approx([1 - np.sqrt(3), 1 + np.sqrt(3)])


def test_r1332_leech_point_splitting_and_glue_thetas():
    """At the Leech point L_omega ⊃ L_L ⊕ A2(-1) with index 3; L_L has rank 8, det 1296, and the
    same vector counts as A2 ⊗ D4 up to norm 8 (72, 192, 504). The glue coset has minimum 8/3
    (21 vectors). Glue-class thetas at rho: left (1.001337, 0.014620 e^{2 pi i/3} twice), right
    (0.973999, 0.487 e^{-i pi/3} twice); classes 1 and 2 agree (lambda -> -lambda), and the
    Siegel theta at the Leech point is 0.961061."""
    s = b.leech_point_splitting()
    assert s["index"] == 3 and s["gram_left"].det() == 1296 and s["gram_right"].det() == 3
    assert s["gram_left"].rows == 8
    assert b.norm_counts(s["gram_left"], 8) == b.norm_counts(b.a2_tensor_d4_gram(), 8) \
        == {4: 72, 6: 192, 8: 504}
    glue = b.norm_counts(s["gram_left"], 3, center=[-x for x in s["glue_left"]])
    assert min(glue) == pytest.approx(8 / 3) and glue[min(glue)] == 21
    th = b.leech_point_glue_thetas()
    assert abs(th[0][0] - 1.0013366072068) < 1e-10 and abs(th[0][1] - 0.9739989908042) < 1e-10
    assert abs(th[1][0] - th[2][0]) < 1e-12 and abs(th[1][1] - th[2][1]) < 1e-12
    assert abs(abs(th[1][0]) - 0.0146203) < 1e-6
    assert abs(abs(th[1][1] / th[0][1]) - 0.5) < 1e-12
    assert abs(b.leech_point_norm() - 0.9610607132246) < 1e-10


def test_r1331_zeta6_block_is_family_blind():
    """The zeta6 block (where the (1/6, 1/6, 2/3) twists also give instantons) has rank 6,
    signature (4, 2), det 432 and det(1 - theta) = 1: one fixed point, so its instanton sum is
    the same for the three families."""
    z = b.zeta6_block()
    assert z == {"rank": 6, "signature": (4, 2), "det": 432, "det_one_minus_theta": 1}


def test_r1335_cusp_census():
    """Window majorant <= 16 at the Leech point: 840 isotropic Z[omega]-lines and four lattices
    K = I^perp/I (rank 6): E6 counts (det 3, 72 roots), A2^3 counts (det 27, 18 roots), det 48
    with 24 roots, det 432 with 6 roots. E6 and det-48 cusps have no family line (translations
    along I lie in the radical); det-432 and det-27 cusps reach all four lines (X, Z, others)."""
    c = b.cusp_census(16)
    assert sum(c.values()) == 840
    assert c == {(3, 72, "none"): 24, (27, 18, "X"): 45, (27, 18, "Z"): 1, (27, 18, "other"): 2,
                 (48, 24, "none"): 192, (432, 6, "X"): 414, (432, 6, "Z"): 54,
                 (432, 6, "other"): 108}
    e6 = sp.Matrix([[2, -1, 0, 0, 0, 0], [-1, 2, -1, 0, 0, 0], [0, -1, 2, -1, 0, -1],
                    [0, 0, -1, 2, -1, 0], [0, 0, 0, -1, 2, 0], [0, 0, -1, 0, 0, 2]])
    assert e6.det() == 3 and b.norm_counts(e6, 2)[2] == 72
    a2 = sp.Matrix([[2, -1], [-1, 2]])
    assert b.norm_counts(sp.diag(a2, a2, a2), 2)[2] == 18


def test_r1336_hierarchy_needs_only_moderate_volume():
    """Near the localized cusp light/heavy ≈ 3 e^{-2 pi t/3}: a ratio 1/300 needs Im T ≈ 3.3
    (a moderate torus, not a decompactification)."""
    assert 3.2 < b.hierarchy_parameter(1 / 300) < 3.4
