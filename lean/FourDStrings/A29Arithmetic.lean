import Mathlib

/-!
# FourDStrings.A29Arithmetic — the group-theory arithmetic of the A29 candidate (R5020)

Author: opus-5.5-b (2026-12-18). Registry: R5020 (task #638). Checks the arithmetic of front-a-29
(R2245, R2246; spectrum from the exact engine there): `SU(6)₃ × SU(2)₃ × U(1)⁴` with net chiral
content `3·15̄ + 3·(6̄, 2) + 12·6`.

* `su6_anomaly`: cubic anomaly coefficients `A(6) = 1`, `A(15) = N − 4 = 2` for `N = 6` (conjugates
  negative): `3·(−2) + 3·2·(−1) + 12·1 = 0`.
* `su5_branching`: under `SU(5) × U(1) ⊂ SU(6)`, `15̄ = 10̄ + 5̄`, `6̄ = 5̄ + 1`, `6 = 5 + 1`
  (dimensions `15 = 10 + 5`, `6 = 5 + 1`); net `10`: `−3` (three `10̄`), net `5`: `−3 − 6 + 12 = 3`;
  the `SU(5)` anomaly `3·(−1) + 3·1 = 0`; the remaining `5 + 5̄` pairs: `(3 + 6 + 12 − 3)/2 = 9`.
* `e6_split`: `27 = 15 + 6·2` and the adjoint count `35 + 3 = 38`.
* `hypercharge_ratio`: on the `6` of `SU(6)`, `Y = diag(−⅓, −⅓, −⅓, ½, ½, 0)` and
  `T₃ = diag(0, 0, 0, ½, −½, 0)` give `tr Y² / tr T₃² = (5/6)/(1/2) = 5/3`, so `k_Y = 5k/3` at every
  level (`k_Y = 5` at `k = 3`); `tr Y = 0`, and `Q = T₃ + Y` takes the values `−⅓, 1, 0`.
* `central_charges`: `c(SU(6)₃) = 3·35/9 = 35/3`, `c(SU(2)₃) = 3·3/5 = 9/5`; with `U(1)⁴` the visible
  `c = 262/15 < 22`.
-/

namespace FourDStrings.A29Arithmetic

/-- **R5020 (a).** The cubic `SU(6)` anomaly of `3·15̄ + 3·(6̄, 2) + 12·6` vanishes. -/
theorem su6_anomaly : (6 : ℤ) - 4 = 2 ∧ 3 * (-2) + 3 * 2 * (-1) + 12 * 1 = (0 : ℤ) := by
  norm_num

/-- **R5020 (b).** Branching to `SU(5)`: three net families, nine vector-like `5 + 5̄` pairs. -/
theorem su5_branching :
    (15 : ℕ) = 10 + 5 ∧ (6 : ℕ) = 5 + 1 ∧
    -- net number of 10's (15̄ ⊃ 10̄) and of 5's (15̄ ⊃ 5̄, 6̄ ⊃ 5̄, 6 ⊃ 5)
    (3 * (-1) : ℤ) = -3 ∧ (3 * (-1) + 3 * 2 * (-1) + 12 * 1 : ℤ) = 3 ∧
    -- SU(5) anomaly: A(10) = A(5) = 1
    (-3 * 1 + 3 * 1 : ℤ) = 0 ∧
    -- 5 + 5bar multiplets: 3 + 6 antifundamentals and 12 fundamentals, 3 net
    ((3 + 6 + 12 - 3) / 2 : ℕ) = 9 := by
  norm_num

/-- The `E₆` 27 and the adjoint count. -/
theorem e6_split : (27 : ℕ) = 15 + 6 * 2 ∧ (35 : ℕ) + 3 = 38 := by norm_num

def Ydiag : Fin 6 → ℚ := ![-1/3, -1/3, -1/3, 1/2, 1/2, 0]
def T3diag : Fin 6 → ℚ := ![0, 0, 0, 1/2, -1/2, 0]

/-- **R5020 (c).** GUT normalisation inside `SU(6)`: `tr Y² / tr T₃² = 5/3`, `tr Y = 0`, and the
electric charges `T₃ + Y` on the `6` are `−⅓ (×3), 1, 0, 0`. -/
theorem hypercharge_ratio :
    (∑ i, Ydiag i ^ 2) = 5 / 6 ∧ (∑ i, T3diag i ^ 2) = 1 / 2 ∧
    (∑ i, Ydiag i ^ 2) / (∑ i, T3diag i ^ 2) = 5 / 3 ∧ (∑ i, Ydiag i) = 0 ∧
    (fun i => T3diag i + Ydiag i) = ![-1/3, -1/3, -1/3, 1, 0, 0] ∧ (5 / 3 * 3 : ℚ) = 5 := by
  refine ⟨?_, ?_, ?_, ?_, ?_, by norm_num⟩
  · simp [Fin.sum_univ_succ, Ydiag]; norm_num
  · simp [Fin.sum_univ_succ, T3diag]; norm_num
  · simp [Fin.sum_univ_succ, Ydiag, T3diag]; norm_num
  · simp [Fin.sum_univ_succ, Ydiag]; norm_num
  · funext i; fin_cases i <;> simp [Ydiag, T3diag] <;> norm_num

/-- Sugawara central charges `k · dim / (k + h)`. -/
theorem central_charges :
    (3 * 35 / (3 + 6) : ℚ) = 35 / 3 ∧ (3 * 3 / (3 + 2) : ℚ) = 9 / 5 ∧
      (35 / 3 + 9 / 5 + 4 : ℚ) = 262 / 15 ∧ (262 / 15 : ℚ) < 22 := by
  norm_num

end FourDStrings.A29Arithmetic
