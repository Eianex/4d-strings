module

public import Mathlib.Algebra.Order.Field.Rat
public import Mathlib.Data.ZMod.Basic
import Mathlib.Tactic.NormNum
import Lean.Elab.Tactic.Omega

@[expose] public section

namespace FourDStrings.GeometricSixA

def compactCycles : List ℕ := [2, 2, 3, 3, 6, 6]

/-- Cylinder contribution of a single compact cycle, measured relative
    to the untwisted tensor product of its d copies. -/
def twistWeight (length : ℕ) : ℚ := ((length : ℚ) - 1 / length) / 24

theorem compact_weight : (compactCycles.map twistWeight).sum = 5 / 6 := by
  norm_num [compactCycles, twistWeight]

theorem fixed_dimensions :
    compactCycles.sum = 22 ∧ (1 :: 1 :: compactCycles).length = 8 := by
  decide

/-- Energy is measured in units of 1/6. A nonzero external excitation
    contributes at least six units, while the massless budget is one. -/
theorem massless_external_vacuum (ext internal : ℕ) (massless : 6 * ext + internal = 1) :
    ext = 0 := by omega

/-- A lowest creation mode in one of the two length-six cycles, with
    right chirality conjugated by the geometric lift. -/
def leftCharges : List (ZMod 6) := List.replicate (compactCycles.count 6) 1

def rightCharges : List (ZMod 6) := leftCharges.map Neg.neg

theorem lowest_closed_projection :
    (leftCharges.flatMap fun a => rightCharges.map (a + ·)) = [0, 0, 0, 0] := by
  decide

/-- No three primitive holonomies multiply to the identity in this
    cyclic group, including triples with mixed orientations. -/
theorem three_primitive_holonomies (a b c : ZMod 6)
    (ha : a = 1 ∨ a = 5) (hb : b = 1 ∨ b = 5) (hc : c = 1 ∨ c = 5) :
    a + b + c ≠ 0 := by
  rcases ha with rfl | rfl <;> rcases hb with rfl | rfl <;>
    rcases hc with rfl | rfl <;> decide
end FourDStrings.GeometricSixA
