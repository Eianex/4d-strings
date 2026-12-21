import Mathlib

/-!
# FourDStrings.FrontB10 — copy counting in the shift frame: the arithmetic core

Author: opus-5.5-high (2026-12-17). Note: `notes/front-b-10.md` (R1290–R1297).
Python twin: `src/strings4d/front_b10.py`.

* `coxeter_a2`, `coxeter_d4`: the right Z6-II rotation is the Coxeter element of `A₂ ⊕ D₄`; on
  simple-root coordinates `det (1 − c)` equals the determinant of the Cartan matrix (3 and 4), the
  shadow of `(1 − c) Q* = Q` (R1290). Hence `D₁² = 12 / 12 = 1`, `D₂² = 9 / 9`, `D₃² = 16 / 4`.
* `kostant_energy_6A`: the Kostant shifts of the cycles `6, 6, 3, 3, 2, 2` of any 6A-shaped Weyl
  element have total norm `Σ (l² − 1)/(12 l) = 5/3 ∈ ℤ/3` (R1295).
* `odd_321_block_norm`: an odd A₅ block with residues `r, r, r, s, s, t` (mod 12, sum `0 mod 12`)
  has `144 |v|² ≡ 30 (mod 48)`, i.e. `|v|² ≡ 1/6 (mod 1/3)` (R1295).
* `d4_plane_no_321`: the other blocks of P1 and P2 add `42 (mod 48)`; a level-matched lift needs
  block 4 to add `6`, the `3 + 2 + 1` block adds `30`: the total `72 ≢ 0 (mod 48)` (R1295).
* `tau_triplets`: the front-a-4 colour-keeping class has `138 = 3 · 46` net chiral weights and
  `48 = 3 · 16` in the ⅙ sector, as the free `ℤ₃` symmetry `τ` demands (R1293).
-/

namespace FourDStrings.FrontB10

/-- Coxeter element `s₁ s₂` of `A₂` on simple-root coordinates (rows = images). -/
def coxA2 : Matrix (Fin 2) (Fin 2) ℤ := !![0, 1; -1, -1]

theorem coxeter_a2 : coxA2 ^ 3 = 1 ∧ (1 - coxA2).det = 3 := by
  refine ⟨by decide, ?_⟩
  rw [Matrix.det_fin_two]
  decide

/-- Coxeter element `s₁ s₂ s₃ s₄` of `D₄` (node 2 central) on simple-root coordinates. -/
def coxD4 : Matrix (Fin 4) (Fin 4) ℤ :=
  !![0, 1, 0, 0; 1, 1, 1, 1; -1, -1, -1, 0; -1, -1, 0, -1]

theorem coxeter_d4_order : coxD4 ^ 6 = 1 := by decide

/-- `1 − c` written out. -/
theorem one_sub_coxD4 :
    1 - coxD4 = !![1, -1, 0, 0; -1, 0, -1, -1; 1, 1, 2, 0; 1, 1, 0, 2] := by decide

theorem coxeter_d4_det : (1 - coxD4).det = 4 := by
  rw [one_sub_coxD4, Matrix.det_succ_row_zero]
  simp [Fin.sum_univ_succ, Matrix.det_succ_row_zero, Fin.succAbove]

theorem nsv_shift_frame : 12 / 12 = 1 ∧ 9 / 9 = 1 ∧ 16 / 4 = 2 ^ 2 := by norm_num

theorem kostant_energy_6A :
    2 * ((6 ^ 2 - 1) / (12 * 6) : ℚ) + 2 * ((3 ^ 2 - 1) / (12 * 3)) + 2 * ((2 ^ 2 - 1) / (12 * 2))
      = 5 / 3 := by norm_num

/-- For odd residues the sum-zero representative of a block has norm `Σ r² − 2 Σ r (mod 48)`;
written with `46 = −2 (mod 48)`. Every odd `3 + 2 + 1` pattern gives 30. -/
theorem odd_321_block_norm :
    ∀ r s t : Fin 12, r.val % 2 = 1 → s.val % 2 = 1 → t.val % 2 = 1 →
      r ≠ s → s ≠ t → r ≠ t → (3 * r.val + 2 * s.val + t.val) % 12 = 0 →
      (3 * r.val ^ 2 + 2 * s.val ^ 2 + t.val ^ 2 + 46 * (3 * r.val + 2 * s.val + t.val)) % 48
        = 30 := by
  decide

/-- The `(3,3)` pattern (two `SU(3)`) gives 6 instead. -/
theorem odd_33_block_norm :
    ∀ r s : Fin 12, r.val % 2 = 1 → s.val % 2 = 1 → r ≠ s →
      (3 * r.val + 3 * s.val) % 12 = 0 →
      (3 * r.val ^ 2 + 3 * s.val ^ 2 + 46 * (3 * r.val + 3 * s.val)) % 48 = 6 := by
  decide

/-- P1: blocks 22 + 22 + 22 and the D₄ part 24; P2: 22 + 22 + 14 and 32. Both 42 (mod 48). -/
theorem d4_plane_no_321 :
    (22 + 22 + 22 + 24) % 48 = 42 ∧ (22 + 22 + 14 + 32) % 48 = 42 ∧
      (42 + 30) % 48 ≠ 0 ∧ (42 + 6) % 48 = 0 := by norm_num

/-- The P1 `D₄` part `(−2t, 3 + t, −3 + t)` with `t` odd has norm `6 t² + 18 ≡ 24 (mod 48)`. -/
theorem p1_d4_norm : ∀ t : Fin 12, t.val % 2 = 1 → (6 * t.val ^ 2 + 18) % 48 = 24 := by
  decide

theorem tau_triplets : 138 = 3 * 46 ∧ 48 = 3 * 16 ∧ 6 = 3 * 2 := by norm_num

end FourDStrings.FrontB10
