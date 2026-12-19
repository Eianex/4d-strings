"""Tests for part 10 of the one-definition notes (notes/math/one-definition-part10.md).

§3 The order-81 family group Δ(27) ⋊ ℤ3 (math-tools/delta81_couplings.py): the group theory and
the action on the coupling invariants are exact/instant; the lattice side builds the class-1728
Leech model, runs `qfauto` on rank 28 and enumerates two class tables (≈ 80 s); it is slow-marked
and needs `cypari2`.
"""

import importlib.util
import os
import sys
from pathlib import Path

import pytest

_TOOLS = Path(__file__).resolve().parent.parent / "math-tools"
SLOW = os.environ.get("STRINGS4D_SLOW") == "1"


def _load(name: str):
    spec = importlib.util.spec_from_file_location(name, _TOOLS / f"{name}.py")
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


M = _load("delta81_couplings")


def test_order_81_group_is_wreath_product():
    """⟨X, Z, D⟩ has order 81, contains every diagonal cube-root phase (ℤ3 ≀ ℤ3); with the Δ(54)
    reflection the order is 162."""
    g = M.group_facts()
    assert g["|Δ(27)|"] == 27
    assert g["|⟨Δ(27), D⟩|"] == 81
    assert g["|⟨Δ(27), D, P⟩|"] == 162
    for k in ("D normalises Δ(27)", "D X D⁻¹ = (centre)·X·Z^k, k ≠ 0", "D Z D⁻¹ = Z", "D ∉ Δ(27)",
              "diagonal subgroup = all (ℤ3)³ phases", "P D P⁻¹ ∈ D·Δ(27)"):
        assert g[k], k


@pytest.mark.parametrize("conj_rep", [False, True])
@pytest.mark.parametrize("fixed", ["Z", "X"])
def test_shear_splits_invariants_one_plus_two(conj_rep, fixed):
    """The 3 Δ(27) invariants of T1T1T4 (3·3·3) and T2T2T2 (3̄·3̄·3̄) split under the shear into a
    singlet and a doublet whose ℤ3 charges differ by one unit, in either basis."""
    r = M.shear_on_invariants(conj_rep, fixed)
    c = r["charges (ω^k)"]
    assert len(set(c)) == 2 and sorted(c.count(x) for x in set(c)) == [1, 2]
    assert r["Y_d eigenvectors"] == (fixed == "Z")


def test_mass_patterns():
    """T4 vacuum value along one family: the singlet gives rank 1 (one massive family), the
    doublet gives two degenerate masses and one massless family."""
    p = M.mass_patterns()
    assert p["singlet Y_0"] == [0.0, 0.0, 1.0]
    assert p["doublet Y_1 + Y_2"] == [0.0, 1.0, 1.0]


def test_r_charge_sums():
    s = M.r_sums()
    assert s[(1, 1, 4)] == (1, 1, 1) and s[(1, 2, 3)] == (1, 1, 1)
    assert s[(2, 2, 2)] == (1, 2, 0)


@pytest.mark.skipif(not SLOW, reason="slow (≈ 80 s): qfauto on the rank-28 Narain lattice")
def test_lattice_orbits_match_part8_and_r_phases():
    pytest.importorskip("cypari2")
    r = M.lattice_side()
    for k in ("M1", "M2"):
        d = r[k]
        assert d["classes"] == 9
        assert d["shear fixes H0 pointwise"]
        assert d["shear orbit sizes"] == [1, 1, 1, 3, 3]
        assert d["⟨shear, −1⟩ orbit sizes"] == [1, 2, 6]
        assert d["data constant on ⟨shear, −1⟩ orbits"]
        assert d["−1 maps class c to −c"]
    assert r["M1"]["orbit data"] == [(1, "0", 1), (2, "2", 3), (6, "2", 12)]
    assert r["M2"]["orbit data"] == [(1, "0", 1), (2, "2", 3), (6, "10/3", 81)]
    assert r["W phases (β6+β3+β2) of −1 elements"] == [60, 180, 300]
    assert r["W phases of elements trivial on M1"] == [0, 120, 240]
    assert (60, 120, 180) in r["angles of elements trivial on M1"]      # g itself
