"""Tests for notes/front-b-20.md (R1350-R1357). All fast (about 50 s together on one CPU)."""
from collections import Counter

import numpy as np
import pytest

from strings4d import front_b20 as f
from test_front_b17 import frames

TRANSVECTIONS = {((1, 0), (0, 1)), ((1, 0), (1, 1)), ((1, 0), (2, 1))}


def test_r1350_leech_stabilizer_fixes_the_x_line_and_permutes_the_others():
    """Stab(Leech) in U(L_omega) has order 864 (3456 unitary automorphisms of L_L x 6 units of
    L_R, glued); acting on F_3^2 through Z6 = <-1, X -> X, Z -> XZ>. The elements of C_Co0(6A)
    fixing the spacetime plane pointwise (48 automorphisms of Lambda^g, x <g>) give 144 of them,
    acting through the Z3 of transvections fixing X."""
    assert len(f.left_unitary_automorphisms()) == 3456
    stab = f.leech_stabilizer()
    assert len(stab) == 864
    image = f.f3_image(stab)
    assert set(image) == TRANSVECTIONS | {((2, 0), (0, 2)), ((2, 0), (1, 2)), ((2, 0), (2, 2))}
    assert set(image.values()) == {144}
    n_fix_k, internal = f.internal_stabilizer()
    assert n_fix_k == 48 and len(internal) == 144
    keys = {h.tobytes() for h in stab}
    assert all(h.tobytes() in keys for h in internal)
    assert f.f3_image(internal) == Counter({t: 48 for t in TRANSVECTIONS})


def test_r1350_transvection_maps_z_cusps_to_other_cusps_of_the_same_height():
    """An internal order-3 element maps Z-line cusps to XZ/XZ^2-line cusps of the same Leech
    height and X-line cusps to X-line cusps (the observation of R1344)."""
    h = f.order_three_transvections()[0]
    summary = f.cusp_permutation_summary(h)
    for (_det, line, img, _ht), _ in summary.items():
        if line == "X":
            assert img == "X"
        if line == "Z":
            assert img == "other"
    assert summary[(432, "Z", "other", 0.1237)] == 48
    assert summary[(432, "other", "Z", 0.1237)] == 48
    assert summary[(432, "X", "X", 0.0962)] == 144


def test_r1351_weil_eigenspaces_on_the_yukawa_vector():
    """The det-1 Weil lift of X -> X, Z -> XZ acts on y with eigenvalue 1 on {y0 + y1 + y2 = 0}
    and omega on (1, 1, 1); the inversion fixes y1 = y2. Symmetric Yukawa vectors: (1, 1, 1)
    (|y1/y0| = 1) and (2, -1, -1) (|y1/y0| = 1/2). The benchmark at the elliptic point rho - 1
    (stabilizer fixing the X cusp) is exactly (1, -1/2, -1/2)."""
    es = f.transvection_eigenspaces()
    assert set(es) == {1 + 0j, complex(np.round(f.OMEGA, 9))}
    one = es[1 + 0j]
    assert one.shape == (3, 2) and np.allclose(one.sum(0), 0)
    assert np.allclose(np.cross(es[complex(np.round(f.OMEGA, 9))][:, 0], [1, 1, 1]), 0)
    u = f.weil_lift(f.HEIS_X, f.HEIS_X @ f.HEIS_Z)
    m = f.action_on_yukawa(u)
    assert np.allclose(m @ np.array([2, -1, -1]), [2, -1, -1])
    assert np.allclose(f.benchmark_elliptic_yukawa(), [1, -0.5, -0.5], atol=1e-12)


def test_r1352_hesse_criterion_and_massless_family_at_the_leech_point():
    """det M = h0h1h2 (sum y^3) - y0y1y2 (sum h^3); every Z3-symmetric vector is on the singular
    Hesse cubic, so symmetric (y, h) always leave a massless family."""
    assert f.hesse_determinant_identity()
    rng = np.random.default_rng(1)
    a = np.array([1, f.OMEGA, f.OMEGA**2])
    for _ in range(5):
        c = rng.normal(size=4) + 1j * rng.normal(size=4)
        y, h = c[0] * a + c[1] * a.conj(), c[2] * a + c[3] * a.conj()
        assert abs(f.hesse_cubic(y)) < 1e-9 and abs(f.hesse_cubic(h)) < 1e-9
        assert f.mass_ratios(y, h)[2] < 1e-9
    assert np.allclose(f.mass_ratios([1, 1, 1], [1, 1, 1]), [1, 0, 0], atol=1e-12)
    assert np.allclose(f.mass_ratios([2, -1, -1], [1, 1, 1]), [1, 1, 0], atol=1e-12)


def test_r1354_kappa_is_one_over_sqrt3_only_to_leading_order():
    """kappa^2 = (1/9) sum of the K factors of the 9 leading instantons: 3 momentum-type ones
    (w = 0) about 1.03-1.04, 6 winding-type ones about -0.02 (fractional Wilson shift):
    kappa = 0.574698, 0.577301, 0.584131 depending on the frame."""
    for key, kap in ((("Z/other", 0.1237), 0.5746981), (("X", 0.0962), 0.5773015),
                     (("Z/other", 0.2165), 0.5841314)):
        r = f.kappa_limit(frames()[key])
        assert r["n"] == 9 and len(r["momentum"]) == 3 and len(r["winding"]) == 6
        assert all(1.02 < k.real < 1.05 and abs(k.imag) < 1e-9 for k in r["momentum"])
        assert all(abs(k) < 0.06 for k in r["winding"])
        assert r["kappa"] == pytest.approx(kap, abs=1e-6)
    assert abs(f.kappa_limit(frames()[("Z/other", 0.2165)])["kappa"] - 1 / np.sqrt(3)) > 0.006


def test_r1355_symmetric_loci_do_not_reach_family_cusps():
    """Internal order-3 transvections fix the Leech point alone (fixed lattice rank 2) or a disc
    (rank 4, det 81, signature (2, 2)) whose cusps are all family-blind (det 48, 24 roots)."""
    ts = f.order_three_transvections()
    ranks = Counter(f.fixed_lattice(h).rows for h in ts)
    assert ranks == Counter({4: 16, 2: 2})
    h = next(h for h in ts if f.fixed_lattice(h).rows == 4)
    fl = f.fixed_lattice(h)
    from strings4d import front_b16 as b16
    gram = fl * b16.reduced_omega()["g"] * fl.T
    assert gram.det() == 81
    assert f.fixed_disc_cusps(h) == Counter({(48, 24, "none"): 6})


def test_r1356_pdg_heights():
    """Z-localized Higgs: one ratio fixes Im T (mu/tau: 1.872, e/tau: 4.418, c/t: 2.869);
    both ratios of a sector need a Higgs admixture eta: leptons (2.201, 0.0296),
    up quarks (3.199, |eta| = 0.0037)."""
    lep, up = f.PDG_LEPTONS, f.PDG_UP
    assert f.height_for_ratio(lep["mu"] / lep["tau"]) == pytest.approx(1.8721, abs=1e-3)
    assert f.height_for_ratio(lep["e"] / lep["tau"]) == pytest.approx(4.4178, abs=1e-3)
    assert f.height_for_ratio(up["c"] / up["t"]) == pytest.approx(2.8686, abs=1e-3)
    t, eta = f.fit_height_and_higgs(lep["e"], lep["mu"], lep["tau"], (2.0, 0.01))
    assert t == pytest.approx(2.2008, abs=1e-3) and eta == pytest.approx(0.02959, abs=1e-4)
    t, eta = f.fit_height_and_higgs(up["u"], up["c"], up["t"], (2.5, 0.001))
    assert t == pytest.approx(3.1988, abs=1e-3) and abs(eta) == pytest.approx(0.00368, abs=1e-4)
