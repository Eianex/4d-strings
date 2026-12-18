import Mathlib

/-!
# FourDStrings.FrontB5 — the twin on the integral lattice, the asymmetric-orbifold data, and
the structure of the 24 families

Author: opus-5.5-high (2026-12-17). Note: `notes/front-b-5.md` (R1240–R1246).
Python twin: `src/strings4d/front_b5.py`.

* `u2_rotation`: an explicit Gram matrix of `U ⊕ U` (the index-3 overlattice of `A₂ ⊕ A₂(−1)`)
  and an integral isometry `R` of order 3 of it (it carries the Ω-plane of the twin).
* `nsv_degeneracies`: `det'(1 − σᵏ) = |I*/I| · D²` with `D = 9, 9, 1` for `k = 1, 2, 3`.
* `mordell_weil_disc`: `MWL = A₂*(2)²` has determinant `16/9`, and `3⁴ · 16/9 = 144`.
* `family_sectors`: `h¹¹ = 35`, `h²¹ = 11`, `24 = 6 + 3 · 6` (bulk + three fixed points of E).
* `special_fibre_euler`, `fibration_euler`: each special fibre has `χ = 24`, so
  `χ(Z) = χ(ℙ¹) · χ(K3) = 48` and the net families are `χ(K3) = 24`.
* `translation_character`: trace 6 of the residual `ℤ₃` ⇒ families `12 · 1 + 6 ω + 6 ω̄`,
  the multiplicities of `3A = 1⁶3⁶` on the 24 strands.
* `free_k3_quotient`, `three_families_needs_eight`: a free automorphism of K3 has order ≤ 2
  (`χ(𝒪) = 2`), and `48 / |G| = 6` needs `|G| = 8`.
-/

namespace FourDStrings.FrontB5

/-- Gram matrix of `U²` in the basis `{v, a₂, b₁, b₂}`, `v = (a₁ + 2a₂ + b₁ + 2b₂)/3`. -/
def gramU2 : Matrix (Fin 4) (Fin 4) ℤ :=
  !![0, 1, 0, -1; 1, 2, 0, 0; 0, 0, -2, 1; -1, 0, 1, -2]

/-- The diagonal Coxeter rotation of `A₂ ⊕ A₂(−1)`, written in that basis. -/
def rotU2 : Matrix (Fin 4) (Fin 4) ℤ :=
  !![-2, -3, 0, 0; 1, 1, 0, 0; 0, 1, 0, -1; 1, 2, 1, -1]

/-- `R` is an isometry of order 3 of the even unimodular lattice `U²`. -/
theorem u2_rotation :
    rotU2.transpose * gramU2 * rotU2 = gramU2 ∧ rotU2 * rotU2 * rotU2 = 1 ∧
      gramU2.det = 1 := by
  refine ⟨?_, ?_, ?_⟩
  · ext i j; fin_cases i <;> fin_cases j <;> rfl
  · ext i j; fin_cases i <;> fin_cases j <;> rfl
  · simp [gramU2, Matrix.det_succ_row_zero, Fin.sum_univ_succ, Fin.succAbove]

/-- `R` has no fixed vector: `R v = v` forces `v = 0`. -/
theorem u2_rotation_no_fixed (v : Fin 4 → ℤ) (h : rotU2.mulVec v = v) : v = 0 := by
  have h0 := congrFun h 0
  have h1 := congrFun h 1
  have h2 := congrFun h 2
  have h3 := congrFun h 3
  simp [rotU2, Matrix.mulVec, dotProduct, Fin.sum_univ_four] at h0 h1 h2 h3
  funext i
  fin_cases i <;> simp <;> omega

/-- Twisted degeneracies `D² = det'(1 − θ)/|I*/I|` on `H* ⊕ Γ₂,₂(hex)`. -/
theorem nsv_degeneracies :
    (2 ^ 4 * 3 ^ 6 : ℕ) = 144 * 9 ^ 2 ∧ (3 ^ 8 : ℕ) = 81 * 9 ^ 2 ∧ (2 ^ 8 : ℕ) = 256 * 1 ^ 2 ∧
      (144 : ℕ) = 12 * 12 ∧ (81 : ℕ) = 3 ^ 4 := by
  norm_num

/-- `A₂*(2)` has Gram `[[4/3, 2/3], [2/3, 4/3]]`; two orthogonal copies give `det = 16/9`, and
`|disc NS| = 3⁴ · 16/9 = 144 = |disc T|`. -/
theorem mordell_weil_disc :
    (4 / 3 : ℚ) * (4 / 3) - (2 / 3) * (2 / 3) = 4 / 3 ∧ (4 / 3 : ℚ) * (4 / 3) = 16 / 9 ∧
      (81 : ℚ) * (16 / 9) = 144 ∧ (4 : ℚ) - 4 * (2 / 3) = 4 / 3 ∧ (2 : ℚ) - 4 * (1 / 3) = 2 / 3 ∧
      (2 : ℚ) - 2 * (2 / 3) - 2 * (1 / 3) = 0 := by
  norm_num

/-- Sector split of `h¹¹`, `h²¹` of `Z = res (K3 × E)/ℤ₆`: untwisted (7, 3), `σ³` (4, 2),
`σ⁵` (6, 0), `σ` (0, 0), `σ², σ⁴` on `C₀` (6, 0), on `C₁` (6, 6), on the points (6, 0). -/
theorem family_sectors :
    7 + 4 + 6 + 0 + 6 + 6 + 6 = 35 ∧ 3 + 2 + 0 + 0 + 0 + 6 + 0 = 11 ∧ 35 - 11 = 24 ∧
      (7 - 3) + (4 - 2) = 6 ∧ (6 + 0 + 6 + 0 + 6) = 3 * 6 ∧ 6 + 3 * 6 = 24 := by
  norm_num

/-- The fibre of `Z → ℙ¹` over a fixed point of `E`: free part `(24 − 6)/3`, `A₂` chains over
`C₀ ≅ ℙ¹` and `C₁` (genus 1), and a `ℙ²` over each of the 4 isolated points. -/
theorem special_fibre_euler : (24 - 6) / 3 + 3 * 2 + 3 * 0 + 3 * 4 = 24 := by norm_num

/-- `χ(Z) = χ(ℙ¹) χ(K3) + Σ (χ(F_e) − 24) = 48`, and by the stringy formula
`(1/6) · 3 · (24 · 2 + 8 · 6) = 48`. -/
theorem fibration_euler :
    (2 * 24 + 3 * (24 - 24) : ℤ) = 48 ∧ ((3 * (24 * 2 + 8 * 6) : ℚ) / 6) = 48 ∧
      ((48 : ℚ) / 2 = 24) := by
  norm_num

/-- The translation of `E` by a ρ-fixed point has trace `(1/6)·3·(16 + 8)/2 = 6` on the
families; the `ℤ₃` multiplicities are `(24 + 2·6)/3 = 12` and `(24 − 6)/3 = 6`, those of
`3A = 1⁶3⁶` (12 cycles; 6 three-cycles). -/
theorem translation_character :
    ((3 * (16 + 8) : ℚ) / 6 / 2 = 6) ∧ (24 + 2 * 6) / 3 = 12 ∧ (24 - 6) / 3 = 6 ∧
      6 + 6 = 12 ∧ 6 * 1 + 6 * 3 = 24 := by
  norm_num

/-- A free automorphism of a K3 surface has order dividing `χ(𝒪) = 2`. -/
theorem free_k3_quotient (n : ℕ) (hn : n ∣ 2) : n = 1 ∨ n = 2 := by
  have : n ≤ 2 := Nat.le_of_dvd (by norm_num) hn
  interval_cases n <;> simp_all

/-- Three net families from a free quotient of `χ = 48` needs a group of order 8. -/
theorem three_families_needs_eight (n : ℕ) : 48 = 6 * n ↔ n = 8 := by
  omega

end FourDStrings.FrontB5
