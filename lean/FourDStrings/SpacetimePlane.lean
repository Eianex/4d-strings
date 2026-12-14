import Mathlib

/-!
# Choosing the spacetime plane inside the 6A fixed space

Author: opus-5.5-high (2026-12-07). Note: `notes/leech-spacetime-plane.md`.
Code: `src/strings4d/leech_plane.py`.

Setting. A rational plane `F` in the fixed space of 6A becomes spacetime; `K = Λ ∩ F` is an even
positive binary lattice with minimum `≥ 4` (the Leech lattice has no roots), and the right-moving
rotation `θ` must act trivially on `A_M ≅ A_K`. If `P` is the minimal polynomial of `θ`, then
`P(1)` kills `A_M` (`FourDStrings.RightTwist.poly_eval_one_kills`), so the exponent of `A_K`
divides `P(1)`. This file proves the arithmetic:

* `minpoly_values`: `P(1)` for the nine fixed-point-free 4D N = 1 twists.
* `reduced_det_ge_twelve`: a reduced even binary form with minimum `≥ 4` has determinant `≥ 12`;
  so exponent `2` or `3` (determinant dividing `4` or `9`) is impossible.
* `no_seven_elementary`: no such form has discriminant `(ℤ/7)²` (determinant `49`, all entries
  divisible by `7`).
* `small_reduced_forms`: the complete list of reduced forms with determinant `≤ 36`; the Python
  module picks out those with exponent dividing `4` or `6`.
* `nsv_squares`: the Narain–Sarmadi–Vafa degeneracies of the glued model are integers.
-/

namespace FourDStrings.SpacetimePlane

open Polynomial

noncomputable section

def Φ1 : ℤ[X] := X - 1
def Φ2 : ℤ[X] := X + 1
def Φ3 : ℤ[X] := X ^ 2 + X + 1
def Φ4 : ℤ[X] := X ^ 2 + 1
def Φ6 : ℤ[X] := X ^ 2 - X + 1
def Φ7 : ℤ[X] := X ^ 6 + X ^ 5 + X ^ 4 + X ^ 3 + X ^ 2 + X + 1
def Φ8 : ℤ[X] := X ^ 4 + 1
def Φ12 : ℤ[X] := X ^ 4 - X ^ 2 + 1

/-- Minimal polynomials at `1`: Z3 `Φ₃`, Z4 `Φ₄Φ₂`, Z6-I `Φ₆Φ₃`, Z6-II `Φ₆Φ₃Φ₂`, Z7 `Φ₇`,
Z8-I `Φ₈Φ₄`, Z8-II `Φ₈Φ₂`, Z12-I `Φ₁₂Φ₃`, Z12-II `Φ₁₂Φ₂`. -/
theorem minpoly_values :
    Φ3.eval 1 = 3 ∧ (Φ4 * Φ2).eval 1 = 4 ∧ (Φ6 * Φ3).eval 1 = 3 ∧
    (Φ6 * Φ3 * Φ2).eval 1 = 6 ∧ Φ7.eval 1 = 7 ∧ (Φ8 * Φ4).eval 1 = 4 ∧
    (Φ8 * Φ2).eval 1 = 4 ∧ (Φ12 * Φ3).eval 1 = 3 ∧ (Φ12 * Φ2).eval 1 = 2 := by
  simp [Φ2, Φ3, Φ4, Φ6, Φ7, Φ8, Φ12]

/-- A reduced even binary form `[[2a, b], [b, 2c]]` with `2 ≤ a ≤ c`, `0 ≤ b ≤ a` has
determinant `4ac - b² ≥ 12`. -/
theorem reduced_det_ge_twelve (a b c : ℤ) (ha : 2 ≤ a) (hac : a ≤ c) (hb : 0 ≤ b) (hba : b ≤ a) :
    12 ≤ 4 * a * c - b ^ 2 := by
  nlinarith

/-- Exponent `2` or `3` would force determinant `∣ 4` or `∣ 9`, below `12`. -/
theorem no_exponent_two_or_three (a b c : ℤ) (ha : 2 ≤ a) (hac : a ≤ c) (hb : 0 ≤ b)
    (hba : b ≤ a) : 4 * a * c - b ^ 2 ≠ 1 ∧ 4 * a * c - b ^ 2 ≠ 2 ∧ 4 * a * c - b ^ 2 ≠ 3 ∧
      4 * a * c - b ^ 2 ≠ 4 ∧ 4 * a * c - b ^ 2 ≠ 9 := by
  have := reduced_det_ge_twelve a b c ha hac hb hba
  omega

/-- `(ℤ/7)²` needs `7 ∣ 2a, b, 2c` and determinant `49`: then `4a'c' - b'² = 1`, impossible
mod 4. -/
theorem no_seven_elementary (a b c : ℤ) :
    ¬ (4 * (7 * a) * (7 * c) - (7 * b) ^ 2 = 49) := by
  intro h
  have h1 : 4 * a * c - b ^ 2 = 1 := by nlinarith
  have h2 : ((4 * a * c - b ^ 2 : ℤ) : ZMod 4) = 1 := by rw [h1]; simp
  push_cast at h2
  have h3 : (4 : ZMod 4) = 0 := rfl
  rw [h3] at h2
  simp only [zero_mul, zero_sub] at h2
  generalize (b : ZMod 4) = x at h2
  revert x; decide

/-- All reduced even binary forms `(2a, b, 2c)` with `2 ≤ a ≤ c`, `0 ≤ b ≤ a` and determinant
`≤ 36` (then `a ≤ 3`, `c ≤ 5`). -/
theorem small_reduced_forms :
    ((List.range 4).flatMap fun a => (List.range 6).flatMap fun c => (List.range 4).filterMap
      fun b => if 2 ≤ a ∧ a ≤ c ∧ b ≤ a ∧ b * b ≤ 4 * a * c ∧ 4 * a * c - b * b ≤ 36
        then some (2 * a, b, 2 * c, 4 * a * c - b * b) else none) =
    [(4, 0, 4, 16), (4, 1, 4, 15), (4, 2, 4, 12), (4, 0, 6, 24), (4, 1, 6, 23), (4, 2, 6, 20),
     (4, 0, 8, 32), (4, 1, 8, 31), (4, 2, 8, 28), (4, 2, 10, 36), (6, 0, 6, 36), (6, 1, 6, 35),
     (6, 2, 6, 32), (6, 3, 6, 27)] := by
  decide

/-- Narain–Sarmadi–Vafa: `D_k² = det'(1 - g^k) / det Γ^{g^k}` with `det'(1-g) = 2⁶ 3⁵`,
`det'(1-g²) = 3⁸`, `det'(1-g³) = 2¹²` (characteristic polynomial `Φ₁⁶ Φ₂⁶ Φ₃⁵ Φ₆³` on
`Γ ⊗ ℝ`) and the invariant determinants computed in `leech_plane.py`. -/
theorem nsv_squares :
    2 ^ 6 * 3 ^ 5 = 15552 * 1 ^ 2 ∧ 2 ^ 6 * 3 ^ 5 = 1728 * 3 ^ 2 ∧
    3 ^ 8 = 6561 * 1 ^ 2 ∧ 3 ^ 8 = 729 * 3 ^ 2 ∧ 2 ^ 12 = 1024 * 2 ^ 2 := by
  norm_num

end

end FourDStrings.SpacetimePlane
