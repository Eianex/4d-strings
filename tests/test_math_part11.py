"""Tests for part 11 of the one-definition notes (notes/math/one-definition-part11.md).

§1 The cocycle lift of the shear (math-tools/cocycle_lift.py): exact group theory, solved as a
small linear system (instant). §2 The R-phase table: exact fractions (instant). §3 The
equal-action coincidence builds the class-1728 connecting lattice and runs `qfauto` on rank 16
(≈ 20 s); it is slow-marked and needs `cypari2`.
"""

import importlib.util
import os
import sys
from fractions import Fraction
from pathlib import Path

import pytest

_TOOLS = Path(__file__).resolve().parent.parent / "math-tools"
SLOW = os.environ.get("STRINGS4D_SLOW") == "1"


def _load(name: str):
    sys.path.insert(0, str(_TOOLS))
    spec = importlib.util.spec_from_file_location(name, _TOOLS / f"{name}.py")
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


C = _load("cocycle_lift")
H0 = "H0 (Z-line, fixed by the shear)"


def test_only_h0_is_shear_invariant():
    assert C.shear_invariant_lines() == [H0]


@pytest.mark.parametrize("conj", [False, True])
def test_position_line_must_be_h0(conj):
    """With any other position line, (R1)–(R3) have no nonzero solution at all."""
    t = C.lift_table(conj)
    for (line, _chi), r in t.items():
        if line != H0:
            assert r["dim"] == 0


@pytest.mark.parametrize("conj, doublet_chi", [(False, 2), (True, 1)])
def test_unsuppressed_coupling_forces_the_singlet(conj, doublet_chi):
    """χ = 1 is the only lift with a nonzero zero-class (coincident) coupling, and then the total
    coupling is the singlet Y_0 alone. The doublet needs the zero class and H0 to vanish."""
    t = C.lift_table(conj)
    s = t[(H0, 0)]
    assert s["T0 can be nonzero"] and s["rank of the total coupling"] == 1
    assert s["total coupling lives on Y_d, d ∈"] == [0]
    d = t[(H0, doublet_chi)]
    assert not d["T0 can be nonzero"] and d["total coupling lives on Y_d, d ∈"] == [1, 2]
    other = 3 - doublet_chi
    assert t[(H0, other)]["rank of the total coupling"] == 0


def test_trace_form_and_mirror():
    tr = C.traces()
    assert abs(tr["|Tr D|^2"] - 3) < 1e-12                       # √(#fixed classes)
    assert abs(tr["Tr1^2 Tr4"] - 3 * 3 ** 0.5 * 1j) < 1e-9          # (2 + ω)³ = 3√3 i
    m = C.mirror_on_singlet()
    assert m["P Y0 = Y0"] and m["P Y1 = Y2"]


def test_r_charges_of_the_clean_mirror():
    """The mirror element with right angles (60°, 60°, 60°) needs no left-moving phase, and in
    units of 60° gives T1+ = T2 = T3+ = T4 = 1, T1− = T3− = 0, W = 3."""
    r = C.r_phases((60, 60, 60))
    assert all(v == 0 for v in r["λ"].values())
    units = {k: v / 60 for k, v in r.items() if k.startswith("T") or k == "W"}
    assert units == {"W": 3, "T1+": 1, "T1−": 0, "T2": 1, "T3+": 1, "T3−": 0, "T4": 1}
    assert all(C.check_couplings(r).values())


@pytest.mark.parametrize("angles", [(0, 60, 0), (120, 300, 240), (60, 120, 180), (300, 0, 300)])
def test_every_cubic_coupling_carries_w(angles):
    r = C.r_phases(angles)
    assert all(C.check_couplings(r).values())
    assert r["λ"][2] == (Fraction(angles[2]) - angles[1]) / 3 % 360


@pytest.mark.skipif(not SLOW, reason="slow (≈ 20 s): class-1728 connecting lattice + qfauto")
def test_equal_action_is_not_a_symmetry():
    pytest.importorskip("cypari2")
    r = C.action_form_facts()
    assert r["rank R"] == 16 and r["Q == |(1-g)v|^2_+ / 3"] and r["3Q integral"]
    assert r["|Aut(R, 3Q)|"] == 165888
    orbs = r["Aut orbits on Q = 2 (kind: count)"]
    assert sorted(str(o) for o in orbs) == sorted(str(o) for o in (
        [("0", 6)], [("0", 72)], [("6-orbit", 72)], [("H0", 6)]))
    split = dict(r["Q = 2 minimisers (kind, <v,v>, (Φ3 L,R), (Φ6 L,R))"])
    assert split[("H0", -2, (("0", "2"), ("0", "0")))] == 6
    assert split[("6-orbit", 2, (("2/3", "2/3"), ("2", "0")))] == 72
