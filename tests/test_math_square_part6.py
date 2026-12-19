"""Tests for part 6 of the one-definition notes (notes/math/one-definition-part6.md).

- the square theorem on the repository's Z6-II models (math-tools/z6ii_square.py, exact);
- E6^3 inside I for E8 E6 E6 (exact saturation determinants);
- the rectangular `star` with general column masses (float64, tolerance 1e-9, seed 191). The Lean
  proof is FourDStrings.Math.RectangularStar.star_rect; this checks the same inequality on random
  integer matrices, with the plan built as in the proof (mixture of permanent marginals).
"""

import importlib.util
import itertools
import math
import random
import sys
from pathlib import Path

import numpy as np
import pytest

_TOOLS = Path(__file__).resolve().parent.parent / "math-tools"


def _load(name: str):
    spec = importlib.util.spec_from_file_location(name, _TOOLS / f"{name}.py")
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


LD = _load("lattice_degree")
Z = _load("z6ii_square")


# ------------------------------------------------------------------ square theorem on Z6-II models


def test_finite_quotient_counts_and_reduces():
    q = Z.FiniteQuotient([[2, 0, 0], [0, 6, 0], [1, 1, 3]])
    assert q.order == 36
    elems = set(q.elements())
    assert len(elems) == 36
    assert q.reduce([2, 6, 3]) == q.reduce([1, 5, 0])


@pytest.mark.parametrize("which,expected", [
    # (D, M, order of g on M, |M^g|) for k = 1, 2, 3
    ("rigid", [(1, [1], 1, 1), (1, [1], 1, 1), (2, [2, 2], 3, 1)]),
    ("leech1728", [(3, [3, 3], 1, 9), (3, [3, 3], 1, 9), (2, [2, 2], 3, 1)]),
])
def test_sector_heisenberg_data(which, expected):
    if which == "rigid":
        m = Z.rigid_models()["rigid E6^4"]
    else:
        m = Z.leech_models()["Leech 6A + Z6-II, plane class 1728"]
    a = m.action_in_basis(1)
    for k, (dk, inv, order, fixed) in zip((1, 2, 3), expected, strict=True):
        d = Z.sector(m.gram, a, k)
        assert d["trivial_on_disc"] and d["square"]
        assert (d["D"], d["M"], d["g_order_on_M"], d["g_fixed_on_M"]) == (dk, inv, order, fixed)
        assert d["star_tight"]                       # M elementary abelian
        assert all(d["parity_ok"].values())
        assert d["D"] ** 2 * d["disc"] == d["det_prime"]


def test_e6_cubed_saturation_has_det_27():
    out = Z.e6_cubed_saturation_det()
    assert out == {"E8": 1, "E6 in E8": 3, "E6+E6": 9, "E6^3": 27}


# ------------------------------------------------------------------ rectangular star


def _perm_marginal(a: np.ndarray) -> tuple[float, np.ndarray]:
    """(perm a, marginals w_rc = P(σ(c) = r)) of the law p(σ) ∝ Π_c a_{σ(c) c}."""
    n = a.shape[0]
    w = np.zeros((n, n))
    total = 0.0
    for s in itertools.permutations(range(n)):
        t = math.prod(a[s[c], c] for c in range(n))
        total += t
        for c in range(n):
            w[s[c], c] += t
    return total, w / total


def _plan_value(v: np.ndarray, w: np.ndarray) -> float:
    out = 0.0
    for x, y in zip(w.ravel(), np.abs(v).ravel(), strict=True):
        if x > 0:
            out += x * math.log(y) - x * math.log(x)
    return out


def _prime_side(v: np.ndarray) -> float:
    rho = v.shape[0]
    g = 0
    for cols in itertools.combinations(range(v.shape[1]), rho):
        g = math.gcd(g, abs(round(np.linalg.det(v[:, cols]))))
    total = 0.0
    for p in range(2, 200):
        if all(p % q for q in range(2, int(p ** 0.5) + 1)):
            total += math.log(p) * (rho - LD.rank_mod(v.tolist(), p))
    assert g == 0 or total <= math.log(g) + 1e-9      # gcd of maximal minors bounds it
    return total


def test_rectangular_star_with_general_column_masses():
    rng = random.Random(191)
    checked = 0
    for _ in range(60):
        rho, kappa = rng.choice([(2, 3), (2, 4), (3, 4), (3, 5)])
        v = np.array([[rng.randint(-6, 6) for _ in range(kappa)] for _ in range(rho)])
        bases = [c for c in itertools.combinations(range(kappa), rho)
                 if round(np.linalg.det(v[:, c])) != 0]
        if not bases:
            continue
        lhs = _prime_side(v)
        lam = np.array([rng.random() for _ in bases])
        lam /= lam.sum()
        w = np.zeros(v.shape)
        for lt, cols in zip(lam, bases, strict=True):
            sub = np.abs(v[:, cols]).astype(float)
            per, wm = _perm_marginal(sub)
            assert per >= abs(round(np.linalg.det(v[:, cols]))) - 1e-9
            # one basis: star_rect_basis
            wb = np.zeros(v.shape)
            wb[:, cols] = wm
            assert lhs <= _plan_value(v, wb) + 1e-9
            w += lt * wb
        sh = sum(lt * np.isin(np.arange(kappa), cols) for lt, cols in zip(lam, bases, strict=True))
        assert np.allclose(w.sum(axis=1), 1.0)
        assert np.allclose(w.sum(axis=0), sh)
        assert np.all((w == 0) | (v != 0))
        assert lhs <= _plan_value(v, w) + 1e-9        # star_rect
        checked += 1
    assert checked >= 50
