import Mathlib

/-!
# FourDStrings.FrontA

The rule of 4 on the superconformal (right-moving) side of the light-cone heterotic string,
`notes/front-a-1.md` (R1100–R1107).

* `long_cycle_energy`: `d` NS fermions permuted cyclically, with the lift whose `d`-th power is
  `-1`, have Fourier offsets `(2k+1)/(2d)` and total vacuum energy `-1/(24 d)` — the same as a
  `d`-cycle of bosons. One complex NS fermion on a `d` times longer string.
* `four_terms` / `intercept_product`: `1/24 + 1/48 + 1/72 + 1/144 = 1/12` and `1/6 = (1/2)(1/3)`:
  the boson `X`, its NS partner `ψ`, a boson and an NS fermion on a triple-length string, and the
  lowest mode of the last one.
* `super_rule`: `m` fixed superfields, each with one 3-cycle of internal superfields, fill the 8
  transverse superfields and have a massless first twisted level iff `m = 2` (so `D = 4`).
* `sigma_two_mul_odd`, `heterotic_uniform`: for odd `M`, `σ(2M) = 3 σ(M)`, so the bosonic rule
  `m σ(2M) = 24` and the superconformal rule `m σ(M) = 8` are the same equation. `24 = 3 · 8`
  and `σ(2) = 3`: the prime 2 the left side needs is supplied on the right by supersymmetry.
-/

namespace FourDStrings.FrontA

open Finset
open scoped ArithmeticFunction.sigma

lemma sum_odd (d : ℕ) : ∑ k ∈ range d, ((2 * k + 1 : ℚ)) = (d : ℚ) ^ 2 := by
  induction d with
  | zero => simp
  | succ n ih => rw [sum_range_succ, ih]; push_cast; ring

lemma sum_odd_sq (d : ℕ) :
    ∑ k ∈ range d, ((2 * k + 1 : ℚ)) ^ 2 = (d : ℚ) * (4 * (d : ℚ) ^ 2 - 1) / 3 := by
  induction d with
  | zero => simp
  | succ n ih => rw [sum_range_succ, ih]; push_cast; ring

/-- Vacuum energy of a complex fermion with modes in `a + ℤ`: `1/12 - a(1-a)/2`. -/
def fermionEnergy (a : ℚ) : ℚ := 1 / 12 - a * (1 - a) / 2

theorem long_cycle_energy (d : ℕ) (hd : 0 < d) :
    ∑ k ∈ range d, fermionEnergy ((2 * k + 1 : ℚ) / (2 * d)) = -1 / (24 * d) := by
  have hd' : (d : ℚ) ≠ 0 := by exact_mod_cast hd.ne'
  have h : ∀ k ∈ range d, fermionEnergy ((2 * k + 1 : ℚ) / (2 * d)) =
      1 / 12 - (2 * k + 1 : ℚ) / (4 * d) + (2 * k + 1 : ℚ) ^ 2 / (8 * (d : ℚ) ^ 2) := by
    intro k _
    unfold fermionEnergy
    field_simp
    ring
  rw [sum_congr rfl h, sum_add_distrib, sum_sub_distrib, ← sum_div, ← sum_div, ← sum_div,
    sum_odd, sum_odd_sq]
  simp only [sum_const, card_range, nsmul_eq_mul]
  field_simp
  ring

theorem four_terms : (1 : ℚ) / 24 + 1 / 48 + 1 / 72 + 1 / 144 = 1 / 12 := by norm_num

theorem intercept_product : (1 : ℚ) / 6 = (1 / 2) * (1 / 3) := by norm_num

/-- Superfield cycles: odd length `l` contributes `-(1/24 + 1/48)/l = -1/(16 l)`. -/
theorem superfield_odd_cycle (l : ℚ) (hl : l ≠ 0) : -(1 / 24 + 1 / 48) / l = -1 / (16 * l) := by
  field_simp
  ring

/-- `m` copies of (fixed superfield + 3-cycle of superfields): they use `4 m` of the 8
transverse superfields; the twisted vacuum `-(m/16)(1 + 1/3)` is cancelled by the first mode
`1/6` of the triple-length NS fermion iff `m = 2`. -/
theorem super_rule (m : ℕ) :
    ((m : ℚ) / 16 * (1 + 1 / 3) = 1 / 6 ↔ m = 2) ∧ (4 * m = 8 ↔ m = 2) := by
  constructor
  · constructor
    · intro h
      have : (m : ℚ) = 2 := by linarith
      exact_mod_cast this
    · rintro rfl; norm_num
  · omega

theorem sigma_two_mul_odd (M : ℕ) (hM : Odd M) : σ 1 (2 * M) = 3 * σ 1 M := by
  have hc : Nat.Coprime 2 M := Nat.coprime_two_left.mpr hM
  rw [ArithmeticFunction.isMultiplicative_sigma.map_mul_of_coprime hc]
  congr 1

theorem heterotic_uniform (M m : ℕ) (hM : Odd M) : m * σ 1 (2 * M) = 24 ↔ m * σ 1 M = 8 := by
  rw [sigma_two_mul_odd M hM, ← mul_assoc, mul_comm m 3, mul_assoc]
  omega

/-- With only the primes 2 and 3 and an odd right-moving order, `M ∈ {1, 3}`; `M = 3` gives
`m = 2` (D = 4) and the left order `2M = 6`. -/
theorem heterotic_six_a : 2 * σ 1 3 = 8 ∧ 2 * σ 1 6 = 24 := by
  constructor <;> decide

end FourDStrings.FrontA
