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


def test_import_filter_drops_invisible_suffix_matches():
    # ``h.injective`` in P.B is resolved by suffix to ``far.F.injective``, but P.B does not
    # import P.Far, so Lean could not mean it: the import filter must drop the reference.
    files = {
        "P.Far": "namespace far\nstructure F where\n  injective : True\nend far\n",
        "P.Near": "namespace near\ndef g : Nat := 0\nend near\n",
        "P.B": (
            "import P.Near\nnamespace b\n"
            "theorem t (h : Function.Injective id) : near.g = 0 := h.injective\nend b\n"
        ),
    }
    p = lean_decls.build_project("synthetic", files=files)
    refs = p.decls["b.t"].refs
    assert "near.g" in refs
    assert "far.F.injective" not in refs
    assert p.dropped >= 1
    masks = lean_decls.import_masks(p)
    assert masks["P.B"] != masks["P.Far"]


def test_strict_cone_ignores_suffix_guesses():
    files = {
        "P.Lib": (
            "namespace lib\nstructure Big where\n  summable : True\n"
            "def small : Nat := 1\nend lib\n"
        ),
        "Statements.YProved": (
            "import P.Lib\ntheorem y.main (h : True) : lib.small = 1 := h.summable\n"
        ),
    }
    p = lean_decls.build_project("synthetic", files=files)
    d = p.decls["y.main"]
    assert "lib.Big.summable" in d.refs and "lib.Big.summable" in d.weak
    assert "lib.Big" in p.cone(["y.main"])
    assert "lib.Big" not in p.cone(["y.main"], strict=True)
    assert "lib.small" in p.cone(["y.main"], strict=True)


_CLT = Path(__file__).resolve().parent.parent / "math-tools" / "clt_check.py"
_cspec = importlib.util.spec_from_file_location("clt_check", _CLT)
clt_check = importlib.util.module_from_spec(_cspec)
_cspec.loader.exec_module(clt_check)


def test_pair_value_closed_form():
    import math

    # E[max(dZ, 0)] = d / sqrt(2π); E[max(dZ − ϑ, 0)] − E[max(ϑ − dZ, 0)] = −ϑ.
    assert abs(clt_check.pair_value(2.0, 0.0) - 2.0 / math.sqrt(2 * math.pi)) < 1e-12
    for d, t in [(1.0, 0.3), (0.7, -1.2), (2.5, 2.0)]:
        assert abs(clt_check.pair_value(d, t) - clt_check.pair_value(d, -t) + t) < 1e-12


def test_weighted_sums_converge_to_the_gaussian_pair_law():
    # D = X − Y with P(±2) = 1/8, P(0) = 3/4, so d = 1; tolerance 1e-3 at n = 256.
    rows = clt_check.convergence_table([-2, 0, 2], [0.125, 0.75, 0.125], 1.0, ns=(4, 64, 256))
    errs = [r[3] for r in rows]
    assert errs[0] > errs[1] > errs[2]
    assert errs[2] < 1e-3


def test_root_prefixed_declaration_name():
    files = {
        "P.A": "namespace a.b\ntheorem _root_.c.d : True := trivial\nend a.b\n",
        "P.B": "import P.A\nnamespace e\ntheorem f : True := c.d\nend e\n",
    }
    p = lean_decls.build_project("synthetic", files=files)
    assert "c.d" in p.decls
    assert "c.d" in p.decls["e.f"].refs and "c.d" not in p.decls["e.f"].weak
