import Mathlib

/-!
# FourDStrings.DivisorRule

The prime / divisor intercept rule from `docs/origin/conversacion-original.md`, analysed in
`notes/prime-intercept-rule.md`.

For `N ≥ 1` take the intercept `1/N` and one vacuum term `(D - 2)/(24 d)` for each divisor `d`
of `N`. The condition `1/N - (D - 2) * Σ_{d ∣ N} 1/(24 d) = 0` has the unique solution
`D = 2 + 24 / σ(N)`, where `σ(N) = σ 1 N` is the sum of divisors.

Main results:
* `critical_dim_iff` : the condition holds iff `D = 2 + 24 / σ(N)`.
* `dim_isInt_iff`    : `2 + 24 / σ(N)` is an integer iff `σ(N) ∣ 24`.
* `sigma_dvd_24_iff` : `σ(N) ∣ 24` iff `N ∈ {1, 2, 3, 5, 6, 7, 11, 14, 15, 23}`.
* `zero_point_*`     : the four vacuum energies `-1/24, -1/48, -1/72, -1/144` from `∓B₂(a)/4`.
-/

namespace FourDStrings.DivisorRule

open ArithmeticFunction
open scoped ArithmeticFunction.sigma

/-- `Σ_{d ∣ N} 1/(24 d)`: the vacuum-energy coefficient multiplying `(D - 2)`. -/
def termSum (N : ℕ) : ℚ := ∑ d ∈ N.divisors, (1 : ℚ) / (24 * d)

/-- `Σ_{d ∣ N} 1/d = σ(N)/N`. -/
theorem sum_inv_divisors (N : ℕ) (hN : 0 < N) :
    ∑ d ∈ N.divisors, (1 : ℚ) / d = (σ 1 N : ℚ) / N := by
  have hN' : (N : ℚ) ≠ 0 := by exact_mod_cast hN.ne'
  have step : ∀ d ∈ N.divisors, (1 : ℚ) / d = ((N / d : ℕ) : ℚ) / N := by
    intro d hd
    have hdvd : d ∣ N := Nat.dvd_of_mem_divisors hd
    have hd0 : (d : ℚ) ≠ 0 := by
      exact_mod_cast (Nat.pos_of_mem_divisors hd).ne'
    rw [Nat.cast_div hdvd hd0]
    field_simp
  rw [Finset.sum_congr rfl step, ← Finset.sum_div,
    Nat.sum_div_divisors N (fun k => (k : ℚ)), sigma_one_apply]
  push_cast
  rfl

theorem termSum_eq (N : ℕ) (hN : 0 < N) : termSum N = (σ 1 N : ℚ) / (24 * N) := by
  have h : termSum N = (1 / 24 : ℚ) * ∑ d ∈ N.divisors, (1 : ℚ) / d := by
    rw [termSum, Finset.mul_sum]
    refine Finset.sum_congr rfl fun d _ => ?_
    rw [one_div_mul_one_div]
  rw [h, sum_inv_divisors N hN]
  ring

theorem sigma_pos' (N : ℕ) (hN : 0 < N) : 0 < σ 1 N := by
  rw [sigma_one_apply]
  exact Finset.sum_pos (fun d hd => Nat.pos_of_mem_divisors hd)
    ⟨1, Nat.one_mem_divisors.mpr hN.ne'⟩

/-- The massless-intercept condition fixes `D = 2 + 24/σ(N)`. -/
theorem critical_dim_iff (N : ℕ) (hN : 0 < N) (D : ℚ) :
    (1 : ℚ) / N - (D - 2) * termSum N = 0 ↔ D = 2 + 24 / (σ 1 N : ℚ) := by
  have hN' : (N : ℚ) ≠ 0 := by exact_mod_cast hN.ne'
  have hs : (σ 1 N : ℚ) ≠ 0 := by exact_mod_cast (sigma_pos' N hN).ne'
  rw [termSum_eq N hN]
  constructor
  · intro h
    field_simp at h ⊢
    linarith
  · intro h
    subst h
    field_simp
    ring

/-- `2 + 24/σ(N)` is an integer exactly when `σ(N)` divides `24`. -/
theorem dim_isInt_iff (N : ℕ) (hN : 0 < N) :
    (∃ k : ℤ, (2 : ℚ) + 24 / (σ 1 N : ℚ) = k) ↔ σ 1 N ∣ 24 := by
  have hs : (σ 1 N : ℚ) ≠ 0 := by exact_mod_cast (sigma_pos' N hN).ne'
  constructor
  · rintro ⟨k, hk⟩
    have h24 : (24 : ℚ) = ((k - 2 : ℤ) : ℚ) * (σ 1 N : ℚ) := by
      push_cast
      field_simp at hk
      linarith
    have : ((σ 1 N : ℕ) : ℤ) ∣ (24 : ℤ) := ⟨k - 2, by exact_mod_cast (by linarith [h24] :
      (24 : ℚ) = (σ 1 N : ℚ) * ((k - 2 : ℤ) : ℚ))⟩
    exact_mod_cast this
  · rintro ⟨m, hm⟩
    refine ⟨2 + m, ?_⟩
    have : (24 : ℚ) = (σ 1 N : ℚ) * m := by exact_mod_cast hm
    push_cast
    rw [this]
    field_simp

/-- For `N ≥ 2` the divisors `1` and `N` give `σ(N) ≥ N + 1`. -/
theorem sigma_ge_succ (N : ℕ) (hN : 2 ≤ N) : N + 1 ≤ σ 1 N := by
  rw [sigma_one_apply]
  have hsub : ({1, N} : Finset ℕ) ⊆ N.divisors := by
    intro d hd
    simp only [Finset.mem_insert, Finset.mem_singleton] at hd
    rcases hd with rfl | rfl
    · exact Nat.one_mem_divisors.mpr (by omega)
    · exact Nat.mem_divisors_self _ (by omega)
  have h1N : (1 : ℕ) ≠ N := by omega
  calc N + 1 = ∑ d ∈ ({1, N} : Finset ℕ), d := by
        rw [Finset.sum_pair h1N]; omega
    _ ≤ ∑ d ∈ N.divisors, d := Finset.sum_le_sum_of_subset hsub

/-- Complete list of `N ≥ 1` for which the rule gives an integer dimension. -/
theorem sigma_dvd_24_iff (N : ℕ) (hN : 0 < N) :
    σ 1 N ∣ 24 ↔ N ∈ ({1, 2, 3, 5, 6, 7, 11, 14, 15, 23} : Finset ℕ) := by
  by_cases hbig : 24 ≤ N
  · have hge := sigma_ge_succ N (by omega)
    constructor
    · intro h
      have := Nat.le_of_dvd (by norm_num) h
      omega
    · intro h
      simp only [Finset.mem_insert, Finset.mem_singleton] at h
      omega
  · have small : ∀ n < 24, 0 < n →
        (σ 1 n ∣ 24 ↔ n ∈ ({1, 2, 3, 5, 6, 7, 11, 14, 15, 23} : Finset ℕ)) := by
      decide +kernel
    exact small N (by omega) hN

/-- The dimensions themselves for the ten admissible `N`. -/
theorem integer_dims :
    ((({1, 2, 3, 5, 6, 7, 11, 14, 15, 23} : Finset ℕ).val.map
      (fun N => 2 + 24 / σ 1 N)) : Multiset ℕ) = {26, 10, 8, 6, 4, 5, 4, 3, 3, 3} := by
  decide +kernel

/-- `B₂(a) = a² - a + 1/6`, the second Bernoulli polynomial. -/
def bernoulli2 (a : ℚ) : ℚ := a ^ 2 - a + 1 / 6

/-- Zero-point energy per real boson with modes in `ℤ + a`. -/
def bosonZeroPoint (a : ℚ) : ℚ := -bernoulli2 a / 4

/-- Zero-point energy per real fermion with modes in `ℤ + a`. -/
def fermionZeroPoint (a : ℚ) : ℚ := bernoulli2 a / 4

theorem zero_point_boson_periodic : bosonZeroPoint 0 = -1 / 24 := by
  norm_num [bosonZeroPoint, bernoulli2]

theorem zero_point_fermion_NS : fermionZeroPoint (1 / 2) = -1 / 48 := by
  norm_num [fermionZeroPoint, bernoulli2]

theorem zero_point_fermion_third : fermionZeroPoint (1 / 3) = -1 / 72 := by
  norm_num [fermionZeroPoint, bernoulli2]

theorem zero_point_boson_sixth : bosonZeroPoint (1 / 6) = -1 / 144 := by
  norm_num [bosonZeroPoint, bernoulli2]

theorem divisors_six : Nat.divisors 6 = {1, 2, 3, 6} := by decide +kernel

/-- For `N = 6` the four zero-point energies are exactly the four rule terms `-1/(24 d)`,
`d ∈ {1, 2, 3, 6}`. -/
theorem six_terms_are_fields :
    (bosonZeroPoint 0, fermionZeroPoint (1 / 2), fermionZeroPoint (1 / 3), bosonZeroPoint (1 / 6))
      = (-1 / (24 * 1), -1 / (24 * 2), -1 / (24 * 3), -1 / (24 * 6)) := by
  rw [zero_point_boson_periodic, zero_point_fermion_NS, zero_point_fermion_third,
    zero_point_boson_sixth]
  norm_num

end FourDStrings.DivisorRule
