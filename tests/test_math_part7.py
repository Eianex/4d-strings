"""Tests for part 7 of the one-definition notes (notes/math/one-definition-part7.md).

- §1 the Δ(27) flavour test on the Leech 6A + Z6-II model of class 1728 (math-tools/
  delta27_flavour.py, exact rational arithmetic);
- §2 the g-eigenvalues on the two g³ ground states (math-tools/g3_phases.py; modular traces in
  complex floating point, tolerance 1e-6; slow, set STRINGS4D_SLOW=1);
- §3 determinant 4 at the open HN ranks (math-tools/hn_det4.py; the root-system part is instant,
  the exact search in I for E7³ rank 15 takes about a minute and is slow-marked).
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


LD = _load("lattice_degree")
D27 = _load("delta27_flavour")
H4 = _load("hn_det4")


# ------------------------------------------------------------------ §1 Δ(27)

@pytest.fixture(scope="module")
def flavour():
    from strings4d.z6ii_chirality import model, shift_cosets
    m = model(1728)
    a = next(a for key, a in sorted(shift_cosets(m).items()) if any(key))
    return D27.Flavour(m), a


def test_translation_group_acts_on_families_as_heisenberg_of_order_27(flavour):
    """Q = N₁/(1−g)N₁ = ℤ/2 × (ℤ/6)⁵; its 3-part maps onto M₁ = M₂ = (ℤ/3)² with one common
    kernel and acts trivially on the g³ ground states; the commutator on the g^k sector is
    k times the one on the g sector (centre = Z3 ⊂ sector grading) and nondegenerate on (ℤ/3)²."""
    f, _ = flavour
    s = f.summary()
    assert s["smith"] == [2, 6, 6, 6, 6, 6]
    assert s["Q3_rank"] == 5 and s["Q2_rank"] == 6
    assert s["chi_rank"] == {(1, 2): 0, (1, 3): 2, (2, 2): 0, (2, 3): 2, (3, 2): 0, (3, 3): 0}
    assert s["joint_rank_k12"] == 2 and s["K3_rank"] == 3
    assert s["omega_is_grading"] and s["omega1_rank_mod3"] == 2
    assert s["omega1_values"] == [0, D27.sp.Rational(1, 3), D27.sp.Rational(2, 3)]


def test_kernel_translations_are_gauge_times_grading(flavour):
    """The translations that do not act on the family index act on every massless twisted state
    as a U(1)^6 rotation times a sector constant c_k = k c_1: no new selection rule."""
    f, a = flavour
    out = D27.kernel_is_gauge(f, a)
    assert len(out) == 9 and all(x is not None for x in out)
    for _, c in out:
        assert all((c[k] - k * c[1]) % 1 == 0 for k in (2, 3))


def test_delta27_invariant_counts():
    """3⊗3⊗3 (all centre ω) and 3̄⊗3̄⊗3̄: 3 invariants; 3⊗3̄: 1."""
    assert D27.invariant_count((1, 1, 1)) == 3
    assert D27.invariant_count((2, 2, 2)) == 3
    assert D27.invariant_count((1, 2)) == 1
    assert D27.invariant_count((1, 1)) == 0
    orbits = D27.invariant_cubic_couplings((1, 1, 1))
    assert len(orbits) == 3 and sum(len(o) for o in orbits) == 9


# ------------------------------------------------------------------ §2 g³ phases

@pytest.mark.skipif(not SLOW, reason="slow (~3 min); set STRINGS4D_SLOW=1")
def test_g3_ground_states_carry_two_different_cube_roots():
    G3 = _load("g3_phases")
    from strings4d.z6ii_chirality import model, shift_cosets
    m = model(1728)
    a = next(a for key, a in sorted(shift_cosets(m).items()) if any(key))
    c = G3.check(m, a)
    assert c["fibres"] == 72 and c["dims"] == [2] and c["abs_tr1"] == [1.0]
    assert c["eigen_exponent_pairs"] == {(1, 2): 36, (0, 1): 18, (0, 2): 18}
    assert c["formula_matches"] == 72


# ------------------------------------------------------------------ §3 det 4

def test_det4_partner_forms():
    assert H4.partners(17) == ["D7"] and H4.partners(16) == ["D8", "A1 E7"]
    assert H4.perp_of_d(5, "E8") == ["A3"] and H4.perp_of_d(6, "E6") is None
    assert H4.milgram_ok(5, 18) is False and H4.milgram_ok(6, 20) is False
    assert H4.milgram_ok(7, 18) is True and H4.milgram_ok(7, 20) is False


def test_det4_excluded_at_every_open_rank():
    for dynkin, (_, ranks) in H4.OPEN.items():
        for r in ranks:
            for sv in H4.det4_survivors(dynkin.split(), r, minimal=False):
                assert H4.certify_survivor(dynkin, r, sv), (dynkin, r, sv)


def test_remaining_determinants_after_part7():
    expected = {
        "E8 E7 D6": {19: [], 20: [5]},
        "E7 E7 E7": {15: [], 16: [], 17: [], 18: [], 19: [6], 20: [5]},
        "E8 E6 E6": {16: [], 17: [], 18: [], 19: [6], 20: [5, 8]},
        "E6 D5 A4 A4": {13: [], 14: [], 15: [], 16: [5], 17: [6], 18: [7], 19: [6, 8],
                        20: [5, 8, 9]},
    }
    for dynkin, (hull, ranks) in H4.OPEN.items():
        got = {r: H4.remaining(dynkin, hull, r) for r in ranks}
        assert got == expected[dynkin], dynkin


@pytest.mark.skipif(not SLOW, reason="slow (~1 min); set STRINGS4D_SLOW=1")
def test_e7_cubed_rank15_has_no_det4_sublattice():
    assert H4.e7_rank15_search() == 0
