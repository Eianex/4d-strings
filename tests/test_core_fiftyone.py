"""core-51 (R860-R865): the P47 superpotential beyond term-by-term flatness. Fast (< 20 s)."""

import math
from functools import cache

import numpy as np

from strings4d import core_fiftyone as m


@cache
def _cat6():
    return m.catalogue(6, False, use_cache=False)


def test_r860_catalogue_and_plane2_r_symmetry():
    cat = _cat6()
    s = m.catalogue_summary(cat)
    assert s["by_degree"] == {5: 54, 6: 1467} and s["min_degree"] == 5
    # every allowed monomial allows (Phi Phibar)^p for p = 0..3, and only those
    assert s["p_sets"] == {(0, 1, 2, 3): 1521}
    # degree 5 = U1 singlet x FI singlet S0 (o or n) x three theta singlets
    b = m.byf()
    for t in s["lowest"]:
        assert 1 in t and len({82, 83} & set(t)) == 1
        assert sorted(b[i].k for i in t) == [0, 1, 1, 1, 3]
    # the plane-2 H-momentum charges sum to exactly 1 on every term: exact R-symmetry
    assert set(m.plane2_r_sums(cat)) == {(1.0, 5), (1.0, 6)}
    assert m.r_symmetry(list(range(43)), cat, dmax=6)["exists"]
    # a hidden-triplet term breaks it at degree 7: U2 triplet x theta^3 antitriplet x ...
    from strings4d import core_fortyeight as c48
    fs = [b[i] for i in (3, 8, 11, 11, 60, 73, 89)]
    assert c48.rules_ok(fs) and sum(f.R[1] for f in fs) == 2


def test_r861_phi_sector_needs_cubic_traces():
    assert m.q_polynomial_degree(2) == 1 and m.q_polynomial_degree(3) == 2
    g2 = m.phi_sector_groebner(2)
    assert g2["no_split"] and g2["n_split"] == 0          # a_3 = a_2 forced: SU(5)_2 unbroken
    g3 = m.phi_sector_groebner(3)
    assert not g3["no_split"] and g3["n_split"] == 2      # Tr (Phi Phibar)^3: the 24 direction


def test_r862_adjoint_mass_formula():
    # W = f2 p2 at a_i = a: m = 4 |f2 a|; W = f3 p3 with split eigenvalues: m_8 / m_3 = |A / B|
    f2, a = 0.3 - 0.1j, 0.02 + 0.01j
    m8, m3 = m.adjoint_masses({2: f2}, a, a)
    assert math.isclose(m8, 4 * abs(f2 * a)) and math.isclose(m3, m8)
    # a vacuum of Q(x) = sum_k k dW/dp_k x^(k-1) = 3 (x - A)(x - B): m_8 = 6 |A| |A - B|
    A, B = 0.05, 0.02
    m8, m3 = m.adjoint_masses({1: A * B, 2: -1.5 * (A + B), 3: 1.0}, A, B)
    assert math.isclose(m8, 6 * A * (A - B)) and math.isclose(m8 / m3, A / B)
    bnd = m.adjoint_mass_bound(v=0.2, f3=0.2**5)
    assert bnd["m8_GeV"] < 1e12


def test_r863_solver_and_nelson_seiberg_obstruction():
    cat = _cat6()
    var = cat["var"]
    vi = {var[i][0]: i for i in range(len(var))}
    # positive control: W = c1 x y + c2 (x y)^2 has no R-symmetry; F = 0 at x y = -c1 / (2 c2)
    W = {"support": [0, 1], "E": np.array([[1, 1, 0, 0], [2, 2, 0, 0]]),
         "C": np.array([1.0 + 0.5j, -0.7 + 0.2j]), "lin": {}}
    from scipy.optimize import least_squares
    f = lambda z: m.residuals(z, W, cat, 1.0)[:-16]  # noqa: E731
    r = least_squares(f, np.array([-1.0, -0.5, 0, 0, 0.3, 0.1, 0, 0, 0.0]), method="trf",
                      xtol=1e-15, ftol=1e-15, gtol=1e-15)
    xy = np.exp(r.x[0] + r.x[1] + 1j * (r.x[4] + r.x[5]))
    assert np.abs(r.fun).max() < 1e-10 and abs(xy + W["C"][0] / (2 * W["C"][1])) < 1e-8
    # an R-symmetric support (four degree-5 terms): no cancellation vacuum
    sup = [vi[i] for i in (1, 12, 16, 20, 25, 28, 31, 82, 83, 89)]
    assert m.r_symmetry(sup, cat)["exists"]
    Wp = m.superpotential(sup, cat, seed=1, pmax=0)
    sols = m.solve(Wp, cat, eps_fi=0.2, seed=0, tries=2, max_nfev=400)
    assert sols == []


def test_r864_doublet_triplet_codimension():
    assert m.hall_surplus(np.ones((23, 20), dtype=bool)) == (20, 3)   # codim 4 for a light doublet
    assert m.hall_surplus(np.eye(5, dtype=bool)) == (5, 0)


def test_r865_one_loop_unification():
    r0 = m.unify_susy()
    assert abs(r0["alpha_s"] - 0.110) < 0.001
    r = m.unify_susy([("G", 1, 3.3e13), ("T", 1, 3.3e13)])
    assert abs(r["alpha_s"] - 0.118) < 0.001 and 1.5e17 < r["M_X"] < 3.5e17
    assert 2e13 < m.adjoint_scale_for(0.118) < 5e13
    r6 = m.unify_susy([("G", 1, 6e15), ("T", 1, 6e15)])
    assert r6["alpha_s"] < 0.112
