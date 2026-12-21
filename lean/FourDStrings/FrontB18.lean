import Mathlib

/-!
# FourDStrings.FrontB18 — complex line ⇒ chiral, and why Leech forces Z6-II: the arithmetic

Author: opus-5.5-high (2026-12-17). Note: `notes/front-b-18.md` (R1420–R1426).
Python twin: `src/strings4d/front_b18.py`.

* `pure_tensor_cases`: a vector `x = e₁ ⊗ f + e₂ ⊗ f'` of `A₂ ⊗ D₄` has norm
  `|f|² + |f'|² + |f − f'|²`; for norm 4 (all three even, a zero one forcing the other two
  equal) exactly two of them are roots and one is zero, so `x` is a pure tensor `u ⊗ β`.
* `rootless_binary_det12`: the only reduced even binary form without roots and det 12 is
  `[[4, 2], [2, 4]] = A₂(2)` (searched in the box `a, c ≤ 12`, `b ≤ 6`; reduction gives
  `3a²/4 ≤ 12`, so `a ≤ 4` and the box is enough).
* `eisenstein_three`, `complex_line_d1`: `D₁ = [A₂* : c A₂] = 3c²`, and `3 = N(1 − ω)`;
  the glue index is `12 / D₁` (4 for a complex line, 12 for a real plane).
* `plane_census`: 12 complex lines and 3 · 16 real planes give the 144 + 576 = 720 pairs.
* `z6_angles`, `det_one_minus_theta`: Z6-II turns by `(1, 2, 3)/6`, summing to a full turn,
  Z6-I by `(1, 1, 2)/6`, which does not; `Φ₆²` needs two negative 3-cycles, `3 + 3 > 4`, so no
  element of `W(D₄)` is of type Z6-I; `det(1 − θ_R) = Φ₂(1)² Φ₃(1) Φ₆(1) = 12`.
-/

namespace FourDStrings.FrontB18

theorem pure_tensor_cases : ∀ x y z : Fin 5, x.val % 2 = 0 → y.val % 2 = 0 → z.val % 2 = 0 →
    x.val + y.val + z.val = 4 → (x = 0 → y = z) → (y = 0 → x = z) → (z = 0 → x = y) →
    (x = 2 ∧ y = 2 ∧ z = 0) ∨ (x = 2 ∧ y = 0 ∧ z = 2) ∨ (x = 0 ∧ y = 2 ∧ z = 2) := by
  decide

theorem rootless_binary_det12 : ∀ a c : Fin 13, ∀ b : Fin 7, 4 ≤ a.val → a.val ≤ c.val →
    2 * b.val ≤ a.val → a.val % 2 = 0 → c.val % 2 = 0 → a.val * c.val = b.val * b.val + 12 →
    a.val = 4 ∧ c.val = 4 ∧ b.val = 2 := by
  decide

/-- The norm `a² − ab + b²` of `1 − ω` (`a = 1`, `b = −1`) is 3. -/
theorem eisenstein_three : (1 : ℤ) ^ 2 - 1 * (-1) + (-1) ^ 2 = 3 := by
  norm_num

theorem complex_line_d1 : 3 * 1 ^ 2 = 3 ∧ 3 * 2 ^ 2 = 12 ∧ 12 / 3 = 4 ∧ 12 / 1 = 12 := by
  norm_num

theorem plane_census : 3 * 24 = 72 ∧ 24 * 8 / 2 / 6 = 16 ∧ 3 * 16 = 48 ∧ 12 * 12 = 144 ∧
    48 * 12 = 576 ∧ 144 + 576 = 720 := by
  norm_num

theorem z6_angles : (1 : ℚ) / 6 + 2 / 6 + 3 / 6 = 1 ∧ (1 : ℚ) / 6 + 1 / 6 + 2 / 6 ≠ 1 ∧
    (1 : ℚ) / 2 + 1 / 3 + 1 / 6 = 1 ∧ 3 + 3 > 4 := by
  norm_num

theorem det_one_minus_theta : (2 : ℕ) ^ 2 * 3 * 1 = 12 ∧ (3 : ℕ) * 27 = 3 ^ 4 := by
  norm_num

end FourDStrings.FrontB18
