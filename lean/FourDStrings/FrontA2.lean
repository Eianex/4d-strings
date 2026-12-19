import Mathlib

/-!
# FourDStrings.FrontA2

The order-6 completion of the front-a-1 rule element, `notes/front-a-2.md` (R1110–R1117).

A twist of the three internal complex planes is written `v = (a, b, c)/6` with `a, b, c` in
`ZMod 6`. It preserves at least one 4D supersymmetry (`v` in SU(3)) when `a + b + c = 0`, and it
leaves no internal plane fixed when `a, b, c ≠ 0`.

* `square_fixes_plane_iff_z6ii`: if, moreover, the square `2v` fixes a plane (as the front-a-1
  rule element `c = (123)(456)` does), then `v` is `(3, 1, 2)` up to order and sign: the Z6-II
  twist `(1/2, 1/6, 1/3)`. In words: `1/6 + 1/3 = 1/2` is the supersymmetry condition.
* `z6ii_one_susy`, `rule_two_susy`: counting the spinor weights of the internal `4` of SU(4)
  that the twist leaves invariant gives `N = 1` for Z6-II and `N = 2` for the rule element.
* `z6ii_massless_first_sector`: the twisted NS level `(p + v)^2/2 - 1/2 + Σ t(1-t)/2` vanishes
  for `p = (0, 0, 1)`, `v = (1/6, 1/3, -1/2)`.
-/

namespace FourDStrings.FrontA2

/-- An order-6 SU(3) twist with no fixed plane whose square fixes a plane is Z6-II. -/
theorem square_fixes_plane_iff_z6ii :
    ∀ a b c : ZMod 6, a + b + c = 0 → a ≠ 0 → b ≠ 0 → c ≠ 0 → 2 * a = 0 →
      a = 3 ∧ ((b = 1 ∧ c = 2) ∨ (b = 2 ∧ c = 1) ∨ (b = 4 ∧ c = 5) ∨ (b = 5 ∧ c = 4)) := by
  decide

/-- Z6-I `(1, 1, 4)/6` is SU(3) with no fixed plane, but its square fixes no plane. -/
theorem z6i_square_no_fixed_plane :
    (2 * (1 : ZMod 6) ≠ 0) ∧ (2 * (4 : ZMod 6) ≠ 0) ∧ ((1 : ZMod 6) + 1 + 4 = 0) := by
  decide

/-- Signs `(ε₁, ε₂, ε₃)` with an even number of minus signs: the weights of the internal `4`. -/
def fourWeights : List (ℤ × ℤ × ℤ) := [(1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)]

/-- Number of weights `ε/2` of the `4` invariant under the twist `(a, b, c)/m`:
`(ε₁ a + ε₂ b + ε₃ c)/(2m)` must be an integer. -/
def invariantWeights (a b c m : ℤ) : ℕ :=
  (fourWeights.filter fun e => (e.1 * a + e.2.1 * b + e.2.2 * c) % (2 * m) = 0).length

/-- Z6-II `(1, 2, -3)/6` keeps exactly one supercharge: N = 1. -/
theorem z6ii_one_susy : invariantWeights 1 2 (-3) 6 = 1 := by decide

/-- The rule element `c`, rotation `(1/3, -1/3, 0)`, keeps two: N = 2. -/
theorem rule_two_susy : invariantWeights 2 (-2) 0 6 = 2 := by decide

/-- The square of Z6-II is the rule element: `2 (1, 2, -3) = (2, 4, -6) ≡ (2, -2, 0) mod 6`. -/
theorem z6ii_square_is_rule : (2 * 1 : ℤ) % 6 = 2 ∧ (2 * 2 : ℤ) % 6 = (-2) % 6 ∧
    (2 * (-3) : ℤ) % 6 = 0 := by decide

/-- Massless right-moving state in the first Z6-II sector. -/
theorem z6ii_massless_first_sector :
    ((1 / 6 : ℚ) ^ 2 + (1 / 3) ^ 2 + (1 - 1 / 2) ^ 2) / 2 - 1 / 2 +
      ((1 / 6) * (5 / 6) + (1 / 3) * (2 / 3) + (1 / 2) * (1 / 2)) / 2 = 0 := by
  norm_num

/-- The owner's sum, read as the supersymmetry condition of the Z6-II twist. -/
theorem owner_sum_is_su3 : (1 / 6 : ℚ) + 1 / 3 - 1 / 2 = 0 := by norm_num

end FourDStrings.FrontA2
