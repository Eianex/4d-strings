"""Tests for math-tools/lean_decls.py on a tiny synthetic Lean project (no submodule)."""

import importlib.util
import sys
from pathlib import Path

_PATH = Path(__file__).resolve().parent.parent / "math-tools" / "lean_decls.py"
_spec = importlib.util.spec_from_file_location("lean_decls", _PATH)
lean_decls = importlib.util.module_from_spec(_spec)
sys.modules["lean_decls"] = lean_decls
_spec.loader.exec_module(lean_decls)

CORE = """module

public import Mathlib

@[expose] public section
noncomputable section
namespace w1
universe u

/-- block comment mentioning w9 -/
structure v10 (R : Type) [CommRing R] where
  W : Type u
  [mod : AddCommGroup W]
  D : ∀ ι : Type, Set (Submodule R (ι → W))

structure v20 (R : Type) [CommRing R] extends v10 R where
  rel : D Unit → D Unit → ℝ  -- relative length

namespace v20
variable {R : Type} [CommRing R] (M : v20 R)
def len (A : M.D Unit) : ℝ := M.rel A A
end v20

end w1
"""

USE = """import P.Core

namespace w2
open w1

def w30 (M : v20 ℤ) : ℝ := M.len ⊥

theorem w40 : True := trivial

theorem w50 (M : v20 ℤ) : w30 M = w30 M := rfl

end w2
"""

PROVED = """import P.Use

theorem s1.main : w2.w30 = w2.w30 := funext fun M => w2.w50 M

open w2 in
theorem s1.other : True := w40
"""

FILES = {"P.Core": CORE, "P.Use": USE, "Statements.FooProved": PROVED}


def _proj():
    return lean_decls.build_project("synthetic", files=FILES)


def test_declarations_and_fields():
    p = _proj()
    for name in ["w1.v10", "w1.v10.W", "w1.v10.D", "w1.v20", "w1.v20.rel", "w1.v20.len",
                 "w2.w30", "w2.w40", "w2.w50", "s1.main", "s1.other"]:
        assert name in p.decls, name
    assert p.decls["w1.v20"].kind == "structure"
    assert p.decls["w1.v20.rel"].kind == "field"
    assert p.decls["w1.v20.rel"].parent == "w1.v20"
    assert p.imports["P.Use"] == ["P.Core"]
    assert p.imports["P.Core"] == ["Mathlib"]


def test_resolution_and_comments():
    p = _proj()
    # ``extends v10 R`` resolves inside namespace w1
    assert "w1.v10" in p.decls["w1.v20"].refs
    # ``open w1`` makes ``v20`` resolve to ``w1.v20``; ``M.len`` resolves by suffix
    assert {"w1.v20", "w1.v20.len"} <= p.decls["w2.w30"].refs
    # comments are ignored: nothing named w9 is referenced
    assert not any("w9" in r for d in p.decls.values() for r in d.refs)


def test_cones_and_common_core():
    p = _proj()
    roots = p.statement_roots()
    assert set(roots) == {"Statements.FooProved"}
    cone_main = p.cone(["s1.main"])
    assert {"w2.w50", "w2.w30", "w1.v20", "w1.v10"} <= cone_main
    assert "w2.w40" not in cone_main
    # one-shot ``open w2 in`` resolves ``w40``
    assert p.cone(["s1.other"]) == {"s1.other", "w2.w40"}
    path = p.path("s1.main", "w1.v10")
    assert path[0] == "s1.main" and path[-1] == "w1.v10"
    common, cones = lean_decls.common_cone(p)
    assert common == cones["Statements.FooProved"]


def test_head_of_field_projection_is_resolved():
    files = {
        "P.A": (
            "namespace n\nstructure S where\n  degree : True\n"
            "theorem h : S := ⟨trivial⟩\nend n\n"
        ),
        "Statements.XProved": "import P.A\ntheorem x.main : True := n.h.degree\n",
    }
    p = lean_decls.build_project("synthetic", files=files)
    assert "n.h" in p.decls["x.main"].refs
