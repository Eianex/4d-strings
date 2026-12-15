"""Tests for part 9 of the one-definition notes (notes/math/one-definition-part9.md).

§1 The statement-by-statement test of the absolute-штука synthesis (math-tools/shtuka_classify.py):
the bookkeeping is tested on synthetic data (instant); the classification of project-11 reads the
`math/alpoge-arithmetic` submodule and is slow-marked (and skipped when the submodule is absent).

§2 The full centraliser search for Δ(54) (math-tools/delta54_centraliser.py): the PARI wrapper is
tested on A2 (instant); the search itself builds the class-1728 Leech model and runs `qfauto` on
rank 28 (≈ 40 s); it is slow-marked. Both need `cypari2`.
"""

import importlib.util
import os
import sys
from pathlib import Path

import numpy as np
import pytest

_ROOT = Path(__file__).resolve().parent.parent
_TOOLS = _ROOT / "math-tools"
SLOW = os.environ.get("STRINGS4D_SLOW") == "1"


def _load(name: str):
    spec = importlib.util.spec_from_file_location(name, _TOOLS / f"{name}.py")
    mod = importlib.util.module_from_spec(spec)
    sys.modules[name] = mod
    spec.loader.exec_module(mod)
    return mod


C = _load("shtuka_classify")


def test_summary_counts_files_and_statements():
    """A statement fits as well as its best Proved file; files are counted separately."""
    res = {
        "p1:AbcProvedA": {"fit": "partial"},
        "p2:AbcProvedB": {"fit": "full"},
        "p1:SubspaceProved": {"fit": "none"},
    }
    s = C.summary(res)
    assert s["files"] == {"full": 1, "partial": 1, "none": 1}
    assert s["statements"] == {"full": 1, "partial": 0, "none": 1}
    assert s["per_statement"] == {"Abc": "full", "Subspace": "none"}


def test_topics_read_mathlib_names():
    assert "elliptic" in C.topics("def f (E : WeierstrassCurve ℚ) := E.jInv")
    assert "abelian/symplectic" in C.topics("γ ∈ symplecticGroup (Fin g) ℤ")
    assert C.topics("def x := 1") == []


def test_pieces_are_distinct_full_names():
    names = list(C.PIECES.values())
    assert len(set(names)) == len(names)
    assert all("." in n for n in names)


_ALPOGE = _ROOT / "math" / "alpoge-arithmetic" / "Arithmetic" / "project-11" / "src"


@pytest.mark.skipif(not SLOW or not _ALPOGE.exists(), reason="slow; needs the submodule")
def test_project11_classification():
    """project-11: four statements reach the absolute model; EffectiveSubspace does not (it uses
    the Witt-coordinate machinery and Minkowski's bound, but no model, degree or `star`)."""
    res = C.analyse(_ROOT / "math" / "alpoge-arithmetic", ["project-11"])
    sub = res["project-11:EffectiveSubspaceProved"]
    assert sub["fit"] == "none" and sub["have"]["witt_zero"]
    assert not sub["have"]["absolute_model"] and not sub["have"]["star"]
    for k in ("AbcInequalityRationalsProved", "EffectiveRothProved", "MordellPlaneCurvesProved",
              "ClassGroupsAndFieldsProved"):
        assert res[f"project-11:{k}"]["fit"] == "full"


cypari2 = pytest.importorskip("cypari2")
D = _load("delta54_centraliser")


def test_qfauto_centraliser_of_a2_coxeter():
    """O(A2) has order 12; the centraliser of the Coxeter element (order 3) has order 6."""
    g = np.array([[2, -1], [-1, 2]], dtype=object)
    cox = np.array([[0, 1], [-1, -1]], dtype=object)              # row convention
    assert (cox.dot(g).dot(cox.T) == g).all()
    order, _ = D.qfauto_group([g])
    assert order == 12
    order, gens = D.qfauto_group([g, g.dot(cox.T)])
    assert order == 6
    for t in gens:
        assert (t.dot(cox) == cox.dot(t)).all()


@pytest.mark.skipif(not SLOW, reason="slow (≈ 40 s): qfauto on the rank-28 Narain lattice")
def test_delta54_exists_in_full_centraliser():
    """The full centraliser has order 62 208; its image on M₁ is {±1}·(unipotent of order 3), and
    the stabiliser of h contains an element acting as −1: Δ(27) extends to Δ(54)."""
    res = D.run()
    assert res["|C|"] == 62208
    assert res["|M1|"] == 9
    assert res["image of C on M1"] == 6
    assert res["h-orbit size"] == 8
    assert res["-1 in image of Stab(h)"]
    assert not res["-h == h mod I*"]
    w = D.verify_witness(res["witness"])
    for k in ("integral", "preserves G", "preserves G+", "commutes with g",
              "acts as -1 on M1 (part-8 class map)", "fixes h mod I*"):
        assert w[k], k
    assert not w["±g^j on N1"]
    # every Δ(54) element rotates the 4D supercharge (or reverses orientation on R)
    assert res["-1: supercharge-preserving"] == 0
    assert res["-1: supercharge phases (deg)"] == [60, 180, 300]
    assert res["-1: left-only with tau = 1"] == 0
    # an order-3 transvection on M1 is realised by a purely left-moving, gauge-trivial σ
    assert res["transvection: left-only with tau = 1"] > 0
    t = D.verify_witness(res["witness transvection"])
    for k in ("integral", "preserves G", "preserves G+", "commutes with g", "fixes h mod I*",
              "tau = +1 on I", "sigma_R = theta^j"):
        assert t[k], k
    assert t["order on M1"] == 3
