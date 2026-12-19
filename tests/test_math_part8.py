"""Tests for part 8 of the one-definition notes (notes/math/one-definition-part8.md).

§1 Yukawa selection rules and classical instanton factors in the Leech 6A + Z6-II model of class
1728 (math-tools/yukawa_leech.py). The angle/area bookkeeping is exact and instant. The lattice
part (class minima on M₁ and M₂, the Δ(54) search) builds the model (≈ 10 s) and enumerates short
vectors in floating point on an exact LLL-reduced Gram (tolerance 1e-9); it is slow-marked.
"""

import importlib.util
import os
import sys
from fractions import Fraction
from pathlib import Path

import pytest
import sympy as sp

_TOOLS = Path(__file__).resolve().parent.parent / "math-tools"
SLOW = os.environ.get("STRINGS4D_SLOW") == "1"


def _load(name: str):
    spec = importlib.util.spec_from_file_location(name, _TOOLS / f"{name}.py")
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


Y = _load("yukawa_leech")


def test_twist_angles_close_triangles():
    """Every allowed trilinear (k₁ + k₂ + k₃ ≡ 0 mod 6) has angle triples summing to 0, 1 or 2."""
    for ks in ((1, 1, 4), (1, 2, 3), (2, 2, 2)):
        for d in (2, 3, 6):
            assert sum(Y.angles(ks, d)) in (0, 1)


def test_exact_areas():
    f = Fraction
    # T1 T1 T4: equilateral in the ω-plane, (1/6, 1/6, 2/3) in the Φ6 plane, rule in the −1 plane
    assert Y.angles((1, 1, 4), 3) == (f(1, 3), f(1, 3), f(1, 3))
    assert sp.simplify(Y.exact_area(Y.angles((1, 1, 4), 3)) - sp.sqrt(3) / 4) == 0
    assert sp.simplify(Y.exact_area(Y.angles((1, 1, 4), 6)) - sp.sqrt(3) / 12) == 0
    assert Y.area_coefficient(Y.angles((1, 1, 4), 2)) is None
    # T1 T2 T3: g³ does not twist the ω-plane (selection rule), g² not the −1 plane (no suppression)
    assert Y.area_coefficient(Y.angles((1, 2, 3), 3)) is None
    assert Y.area_coefficient(Y.angles((1, 2, 3), 2)) == 0.0
    assert sp.simplify(Y.exact_area(Y.angles((1, 2, 3), 6)) - sp.sqrt(3) / 8) == 0
    # T2 T2 T2: equilateral in both twisted planes
    assert Y.angles((2, 2, 2), 6) == (f(1, 3), f(1, 3), f(1, 3))


@pytest.mark.skipif(not SLOW, reason="builds the class-1728 model; set STRINGS4D_SLOW=1")
def test_t1t1t4_class_minima():
    inst = Y.Instantons(1)
    assert inst.order_M1 == 9
    res = inst.class_minima((1, 1, 4), bound=2.5)
    cls = res["classes"]
    assert res["rank"] == 16 and len(cls) == 9
    nonzero = [v for c, v in cls.items() if any(c)]
    assert all(v["Q"] == 2 for v in nonzero)                       # S = π√3 for every class
    assert sorted(v["count"] for v in nonzero) == [3, 3] + [12] * 6
    # the two classes with 3 shortest vectors are reached by purely right-moving A2 roots
    for v in nonzero:
        if v["count"] == 3:
            assert v["split"][3] == (0, 2) and v["split"][6] == (0, 0)
        else:
            assert v["split"][3] == (sp.Rational(2, 3), sp.Rational(2, 3))
            assert v["split"][6] == (2, 0)


@pytest.mark.skipif(not SLOW, reason="builds the class-1728 model; set STRINGS4D_SLOW=1")
def test_t2t2t2_class_minima():
    inst = Y.Instantons(2)
    assert inst.order_M1 == 9
    res = inst.class_minima((2, 2, 2), bound=3.5)
    cls = res["classes"]
    assert len(cls) == 9
    nonzero = sorted((v["Q"], v["count"]) for c, v in cls.items() if any(c))
    # the right-moving A2 line at S = π√3, the other six classes at S = 5π√3/3
    assert nonzero == [(2, 3)] * 2 + [(sp.Rational(10, 3), 81)] * 6


@pytest.mark.skipif(not SLOW, reason="builds the class-1728 model; set STRINGS4D_SLOW=1")
def test_shift_has_order_three():
    s = Y.shift_order()
    assert s["order_mod_I*"] == 3 and not s["minus_h_equivalent"]


@pytest.mark.skipif(not SLOW, reason="builds the class-1728 model; set STRINGS4D_SLOW=1")
def test_no_delta54_from_sign_flips():
    r = Y.delta54_search()
    assert r["|O(I)|"] == 10368                                    # I = A2(2)³
    assert r["disc_eps"] == {1: 1, -1: 1}                          # only ±1 act as ±1 on I*/I
    assert r["both"] == {1: 1, -1: 0} and r["witness"] is None
