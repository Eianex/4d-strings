"""Tests for strings4d.front_b26 (notes/front-b-26.md, R1460-R1466)."""

import numpy as np

from strings4d import front_b20 as b20
from strings4d import front_b26 as m


def test_r1460_subball_roots_are_d4_five():
    s = m.root_system_summary()
    assert (s["n_roots"], s["rank"], s["det"]) == (120, 20, 4)
    assert s["component_sizes"] == [24] * 5
    assert sorted(s["orbit_sizes"]) == [3] * 8 + [6] * 16
    perm = s["component_perm"]
    assert sum(1 for k, v in perm.items() if k == v) == 1      # one D4 fixed, two swapped pairs


def test_r1460_invariant_gauge_algebra():
    g = m.invariant_gauge_algebra()
    assert g["automorphism_error"] < 1e-12 and g["holonomy_error"] < 1e-9
    assert g["order6_error"] < 1e-9
    assert g["total"] == (30, 12, 25)
    assert sorted(g["blocks"]) == [(10, 4, 8), (10, 4, 8), (10, 4, 9)]
    assert m.identify(*g["total"]) == "su(3)^2 + su(2)^3 + u(1)^5"


def test_r1460_no_massless_vectors_in_twisted_sectors():
    e = m.twisted_sector_vector_masses()
    assert abs(e[0]) < 1e-12
    assert all(e[k] > 0.3 for k in range(1, 6))


def test_r1462_delta54_and_cp_fix_the_yukawa():
    assert m.invariant_yukawa_space(("X", "Z")).shape[1] == 6     # Delta(27): any y
    b = m.invariant_yukawa_space()
    assert b.shape[1] == 4                                         # Delta(54): y1 = y2
    assert np.allclose(b[1], b[2]) and np.allclose(b[4], b[5])
    bc = m.invariant_yukawa_space(cp=True)
    assert bc.shape[1] == 2 and np.allclose(bc[3:], 0)             # + CP: y real
    assert len(m.delta54_group()) == 18 and len(m.higgs_group()) == 18


def test_r1462_theta_yukawas_cp_phase_is_re_t():
    for t in (2.2j, 0.1 + 2.2j, 0.25 + 2.2j, 0.3 + 3.0j):
        y = m.theta_yukawas(t)
        assert abs(y[1] - y[2]) < 1e-12
        assert np.allclose(m.theta_yukawas(-t.conjugate()), y.conj(), atol=1e-12)
        assert abs(m.cp_phase_of_yukawa(t) - 2 * np.pi * t.real / 3) < 1e-5


def test_r1463_alignments():
    y = np.array([1.0, 0.3 + 0.2j, 0.3 + 0.2j])
    for vs in m.heisenberg_vectors().values():
        for v in vs:
            assert len(m.projective_stabilizer(v)) == 6
            s = m.masses(y, v)
            assert min(abs(s[0] - s[1]), abs(s[1] - s[2])) < 1e-10     # degenerate pair
    assert len(m.projective_stabilizer(np.array([1, 0.3, 0.3]))) == 2
    assert len(m.projective_stabilizer(np.array([1, 0.3, 0.5]))) == 1
    rng = np.random.default_rng(2)
    for _ in range(5):
        a, b, h0, h1 = rng.normal(size=4) + 1j * rng.normal(size=4)
        yy, h = np.array([a, b, b]), np.array([h0, h1, h1])
        mm = b20.mass_matrix(yy, h)
        o = np.array([0, 1, -1])
        assert np.allclose(mm @ o, m.p_odd_mass(yy, h) * o)


def test_r1463_p_odd_family_is_lightest_near_cusp():
    y = m.theta_yukawas(2.2j)
    y = y / y[0]
    for eta in (0.01, 0.05):
        u, s = m.left_basis(y, np.array([1.0, eta, eta]))
        assert abs(abs(u[:, 0] @ np.array([0, 1, -1])) / np.sqrt(2) - 1) < 1e-9
        assert abs(s[0] - abs(m.p_odd_mass(y, [1.0, eta, eta]))) < 1e-12


def test_r1464_overlap_catalogue_and_data():
    c = m.overlap_catalogue()
    assert c["n_odd"] == 9 and c["n_singlet"] == 12
    assert c["odd_odd"] == [0.25, 1.0]
    assert c["singlet_singlet"] == [0.0, 0.333333333, 1.0]
    assert c["singlet_odd"] == [0.0, 0.5]
    lo, hi = m.pmns_abs_ranges()
    assert lo.min() > 0.14                         # no PMNS zero at 3 sigma
    assert hi[0, 1] ** 2 < 1 / 3 + 1e-3 and lo[0, 1] ** 2 > 0.25    # |U_e2|^2 not 1/4
    assert m.PDG_CKM_ABS.min() > 0.003             # no CKM zero
    v = m.standard_matrix(0.2, 0.3, 0.1, 1.0)
    assert abs(m.jarlskog(v)) > 0
