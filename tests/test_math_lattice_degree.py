"""Tests for math-tools/lattice_degree.py (part 3 of the one-definition notes, §3-§4).

Exact checks: Arakelov degree data, the `star` inequality in divisibility form, the gluing
equality and twisted-sector degeneracies of a rigid Z6-II model. The Gibbs/permanent bound is
float64 (Sinkhorn) with tolerance 1e-9.
"""

import importlib.util
import itertools
import math
import sys
from fractions import Fraction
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


# ------------------------------------------------------------------ part 4: other twists, HN


def test_coxeter_elements_have_the_coxeter_number_as_order():
    for (kind, n), h in {("A", 2): 3, ("A", 3): 4, ("A", 6): 7, ("D", 4): 6, ("E", 6): 12,
                         ("B", 2): 4, ("B", 4): 8, ("G", 2): 6, ("F", 4): 12}.items():
        assert LD.twist_order(LD.coxeter(LD.cartan_gram(kind, n))) == h
    assert LD.twist_order(LD._a2_rot6()) == 6


def test_repo_z6ii_twisted_sectors_from_the_right_lattice_alone():
    """Part 3 §4.3 numbers, now computed from (N, θ) only: det', disc, ratio = NSV^2."""
    g, th = LD.standard_twists()["Z6-II (A2 x D4, repo)"]
    got = [(d["lefschetz"], d["disc"], d["ratio"]) for d in
           (LD.twisted_sector_data(g, th, k) for k in (1, 2, 3))]
    assert got == [(12, 12, 1), (9, 9, 1), (16, 4, 4)]


def test_twisted_sector_slack_is_a_square_for_even_lattices_with_trivial_discriminant_action():
    """Part 4 §3: for every standard twist and sector k, if N is even and θ^k acts trivially on
    N_k*/N_k, then [N_k : (1 - θ^k) N_k*] = det'/disc is a perfect square (NSV^2) and the Smith
    invariants of 1 - θ^k are squarefree (star tight). Odd lattices (B_n = Z^n) can fail."""
    rows = LD.twisted_sector_table()
    even_triv = [d for d in rows if d["trivial_on_disc"]
                 and all(LD.standard_twists()[d["twist"]][0][i, i] % 2 == 0 for i in range(6))]
    assert len(even_triv) == 19
    assert all(d["square"] and d["star_slack"] == 1 for d in even_triv)
    degs = {(d["twist"], d["k"]): d["ratio"] for d in even_triv if d["ratio"] != 1}
    assert degs == {("Z6-II (A2 x D4, repo)", 3): 4, ("Z12-I (E6)", 4): 9, ("Z12-I (E6)", 6): 4,
                    ("Z12-II (F4(2) x A1^2)", 6): 4}
    z8 = {d["k"]: d["ratio"] for d in rows if d["twist"] == "Z8-II (B4 x A1^2)"}
    assert z8[1] == 2 and not next(d for d in rows if d["twist"] == "Z8-II (B4 x A1^2)")["square"]


def test_outer_twists_do_not_act_trivially_on_the_discriminant():
    """The G2 rotation of A2 acts by -1 on A2*/A2 = Z/3: (1 - θ) N* is not inside N."""
    rows = {(d["twist"], d["k"]): d for d in LD.twisted_sector_table()}
    assert not rows[("Z6-I (G2^2 x A2)", 1)]["trivial_on_disc"]
    assert rows[("Z6-I (G2^2 x A2)", 2)]["trivial_on_disc"]


def test_hn_polygon_of_an_orthogonal_sum_and_its_certificate():
    """E8 + D4 + A2: HN filtration E8 ⊂ E8 + D4 ⊂ all, certified by the even-lattice bound."""
    from strings4d.rigid_wilson_lines import cartan

    g = sp.diag(cartan("E", 8), cartan("D", 4), cartan("A", 2))
    comps = [sp.eye(14)[0:8, :], sp.eye(14)[8:12, :], sp.eye(14)[12:14, :]]
    h = LD.hn_polygon(g, comps)
    assert [r for r, _ in h["hull"]] == [0, 8, 12, 14]
    assert h["dets"][8] == 1 and h["dets"][12] == 4 and h["dets"][14] == 12
    assert LD.dual_min_norm(cartan("A", 2)) == Fraction(2, 3)


def test_rigid_hn_polygon_e8_e8_d4_a2_is_certified():
    """E8 E8 D4 A2 (I = its root lattice): HN filtration E8^2 ⊂ E8^2 + D4 ⊂ I, exact at every rank
    (even-lattice bound, and corank 1 from lambda_1(I*)^2 = 2/3)."""
    from test_rigid_wilson_lines import _E8_PLANES

    h = LD.rigid_hn("E8^3", *_E8_PLANES["E8 E8 D4 A2"])
    assert [r for r, _ in h["hull"]] == [0, 16, 20, 22]
    assert h["dual_min"] == Fraction(2, 3)
    assert h["uncertified"] == [21] and h["corank1_ok"]


# ------------------------------------------------- part 5


def test_square_theorem_alternating_form_on_all_even_sectors():
    """Part 5 §3: for N_k even and θ^k trivial on N_k*/N_k, B(x, y) = <x, (1 - θ^k)^{-1} y> is a
    well-defined, nondegenerate, alternating Q/Z-form on M = N_k/(1 - θ^k)N_k*, so |M| is a square
    and M ≅ H ⊕ H (paired invariants). B + B^T = Gram exactly, so B(x, x) = <x, x>/2."""
    rows = LD.square_theorem_table()
    even = [d for d in rows if d["even"]]
    assert len(even) == 172
    for d in rows:
        assert d["sym_part_is_gram"] and d["well_defined"] and d["nondegenerate"]
    for d in even:
        assert d["alternating"] and d["paired"] and d["square"], d
    # odd lattices: B is antisymmetric but not alternating; the square can fail (Z8-II: |M| = 2)
    odd = [d for d in rows if not d["even"]]
    assert odd and not any(d["alternating"] for d in odd)
    assert any(not d["square"] for d in odd if d["twist"].startswith("Z8-II"))
    big = {(d["twist"], d["k"]): d["invariants"] for d in even if d["m_order"] > 16}
    assert big[("Coxeter E8", 15)] == [2] * 8 and big[("Coxeter E8", 10)] == [3] * 4


@pytest.mark.parametrize("dynkin,hull,settled,open_ranks", [
    ("E8 E7 D6", [(0, 1), (8, 1), (15, 2), (21, 8), (22, 12)], [16, 17, 18], [19, 20]),
    ("E7 E7 E7", [(0, 1), (21, 8), (22, 12)], [8, 9, 14], [15, 16, 17, 18, 19, 20]),
    ("E8 E6 E6", [(0, 1), (8, 1), (22, 12)], [15], [16, 17, 18, 19, 20]),
    ("E6 D5 A4 A4", [(0, 1), (22, 12)], [7, 8, 9, 10], [13, 14, 15, 16, 17, 18, 19, 20]),
])
def test_small_determinant_certificate_settles_hn_ranks(dynkin, hull, settled, open_ranks):
    """Part 5 §4: the hand argument (parity, signature mod 8, gluing into E8 / E8^2, D16+ /
    Niemeier, root-system embedding) settles the listed HN ranks; the others stay open (det 4+)."""
    def threshold(r):
        for (r1, d1), (r2, d2) in zip(hull, hull[1:], strict=False):
            if r1 <= r <= r2:
                return math.exp(math.log(d1) + (math.log(d2) - math.log(d1)) * (r - r1) / (r2 - r1))
    for r in settled:
        assert LD.small_det_certificate(dynkin.split(), r, threshold(r)) == []
    for r in open_ranks:
        assert LD.small_det_certificate(dynkin.split(), r, threshold(r)) != []


def test_can_embed_root_systems():
    assert not LD.can_embed(["E8", "E8"], ["E8", "E7", "D6"])
    assert not LD.can_embed(["E7"], ["E6", "D5", "A4", "A4"])
    assert LD.can_embed(["E6", "E6", "E6"], ["E8", "E6", "E6"])
    assert LD.can_embed(["E7", "A1"], ["E8"]) and not LD.can_embed(["E7", "A2"], ["E8"])
