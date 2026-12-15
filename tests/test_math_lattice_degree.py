"""Tests for math-tools/lattice_degree.py (part 3 of the one-definition notes, §3-§4).

Exact checks: Arakelov degree data, the `star` inequality in divisibility form, the gluing
equality and twisted-sector degeneracies of a rigid Z6-II model. The Gibbs/permanent bound is
float64 (Sinkhorn) with tolerance 1e-9.
"""

import importlib.util
import itertools
import math
import sys
from pathlib import Path

import numpy as np
import pytest
import sympy as sp

_PATH = Path(__file__).resolve().parent.parent / "math-tools" / "lattice_degree.py"
_spec = importlib.util.spec_from_file_location("lattice_degree", _PATH)
LD = importlib.util.module_from_spec(_spec)
sys.modules["lattice_degree"] = LD
_spec.loader.exec_module(LD)


def _perm(a: np.ndarray) -> int:
    n = a.shape[0]
    return sum(math.prod(int(a[i, s[i]]) for i in range(n))
               for s in itertools.permutations(range(n)))


def test_star_holds_for_true_rank_functionals_on_random_integer_matrices():
    """Σ_l log l (rank_Q - rank_F_l) <= log|det| <= Gibbs bound, i.e. Alpöge's `star` with
    J = rank, Δ_l = rank mod l, for square integer matrices (fixed seed)."""
    rng = np.random.default_rng(191)
    checked = 0
    while checked < 120:
        n = int(rng.integers(2, 5))
        v = rng.integers(-9, 10, size=(n, n))
        d = round(np.linalg.det(v))
        if d == 0:
            continue
        st = LD.star_data(v.tolist())
        assert st["det"] == abs(int(sp.Matrix(v.tolist()).det()))
        assert st["det"] % st["P"] == 0                       # prod l^corank_l divides det
        g = LD.gibbs_bound(v.tolist())
        lp = math.log(_perm(np.abs(v)))
        assert math.log(st["det"]) <= lp + 1e-9               # |det| <= perm|v|
        assert lp <= g + 1e-9                                 # Gibbs variational bound
        assert g + math.log(math.factorial(n) / n ** n) <= lp + 1e-9   # van der Waerden
        checked += 1


@pytest.mark.parametrize("d", [1, 2, 12, 72, 729, 2 * 3 ** 5 * 5 ** 2])
def test_star_on_a_number_is_the_radical(d):
    st = LD.star_data([[d]])
    assert st["P"] == math.prod(sp.primefactors(d))            # rad(d)
    assert st["slack"] == d // st["P"]


def test_root_lattices_degree_and_star_slack():
    cases = {("A", 2): (3, [3], 1), ("A", 8): (9, [9], 3), ("D", 4): (4, [2, 2], 1),
             ("E", 6): (3, [3], 1), ("E", 8): (1, [], 1)}
    for (kind, n), (det, disc, slack) in cases.items():
        from strings4d.rigid_wilson_lines import cartan

        g = cartan(kind, n)
        assert LD.determinant(g) == det
        assert LD.degree(g) == -sp.log(det) / 2
        assert LD.discriminant_group(g) == disc
        assert LD.star_data(g)["slack"] == slack


def test_successive_minima_and_minkowski_for_d4_and_e8():
    from strings4d.rigid_wilson_lines import cartan

    for kind, n in (("D", 4), ("E", 8)):
        g = cartan(kind, n)
        sv = LD.short_vectors_by_norm(g, 2)
        assert len(sv[2]) == {4: 24, 8: 240}[n]
        lam = LD.minima_from_vectors(n, sv)
        assert lam == [2] * n
        lo, mid, hi = LD.minkowski_window(g, lam)
        assert lo <= mid <= hi


def test_niemeier_root_sublattices():
    assert LD.star_data(LD.root_lattice_gram("A8^3"))["slack"] == 27
    assert LD.star_data(LD.root_lattice_gram("E6^4"))["slack"] == 1
    assert LD.determinant(LD.niemeier_gram("E6^4")) == 1


def test_leech_is_semistable_with_all_minima_two():
    g = LD.niemeier_gram("Leech")
    assert LD.determinant(g) == 1
    assert LD.short_vectors_by_norm(g, 2) == {}               # no roots: lambda_1^2 >= 4
    assert set(LD.lll_diagonal(g)) == {4}                     # 24 independent norm-4 vectors


def test_rigid_e6_model_gluing_and_twisted_sectors():
    LD._src()
    import strings4d.rigid_wilson_lines as W
    from strings4d.z6ii_chirality import invariant_basis
    from test_rigid_wilson_lines import _E6_U, _E6_W

    d = LD.rigid_model_data("E6^4", _E6_U, _E6_W)
    assert LD.determinant(d["I"]) == 12 and LD.determinant(d["N"]) == 12
    assert LD.discriminant_group(d["I"]) == [2, 6]
    assert LD.star_data(d["I"])["tight"]
    assert d["index"] == 12
    assert LD.glue_equality(12, 12, d["index"])
    _, th = W.right_lattice()
    got = []
    for k in (1, 2, 3):
        _, gk = invariant_basis(d["model"], k)
        dk = abs(int(gk.det()))
        got.append((dk, LD.lefschetz(th, k), LD.nsv_degeneracy(LD.lefschetz(th, k), dk)))
    assert got == [(12, 12, 1), (9, 9, 1), (4, 16, 4)]
