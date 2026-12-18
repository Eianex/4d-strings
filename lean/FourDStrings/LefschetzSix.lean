import Mathlib
import FourDStrings.K3Census

/-!
# The sixty-degree point: `|1 - e^{iπ/3}| = 1` and the holomorphic Lefschetz sum of 6A (R213)

Author: opus-5.5-high (2026-12-16). Note: `notes/core-iia.md` (R213). Registry: R290, R291.

In the holomorphic Lefschetz formula for a symplectic automorphism `g` of order `N` of K3, a fixed
point where `g` acts as `diag(ζ, ζ⁻¹)` contributes `1/((1 - ζ)(1 - ζ⁻¹)) = 1/|1 - ζ|²`.

* `normSq_one_sub_exp` : `|1 - e^{iθ}|² = 2 - 2 cos θ`.
* `normSq_zeta_values` (R290): `|1 - ζ_N|² = 4, 3, 2, 1, 2 - √2` for `N = 2, 3, 4, 6, 8`, with
  `ζ_N = e^{2πi/N}`; `abs_one_sub_exp_pi_div_three`: `|1 - e^{iπ/3}| = 1`.
* `unit_contribution_iff` (R291): over `N ∈ {2, 3, 4, 6, 8}`, the per-point contribution
  `1/|1 - ζ_N|²` is `1` iff `N = 6`.
* `count_eq_sum_iff` (R291): over the same orders, the fixed-point count `24/ψ(N)` equals the
  uniform-type Lefschetz sum `(24/ψ(N))/|1 - ζ_N|²` iff `N = 6` (then both are `2 = χ(O_K3)`).
* `uniform_sum_values`: that uniform-type sum is `2` for `N = 2, 3, 4, 6` but `2 + √2` for `N = 8`.
  So the literal statement "`(24/ψ(N))/|1 - ζ_N|² = 2` iff `N = 6`" is **false** (it holds for
  `N = 2, 3, 4, 6`); for `N = 8` the fixed points are not all of type `(ζ_8, ζ_8⁻¹)` (Nikulin) and
  the true sum is still 2. What singles out `N = 6` is the unit contribution per point.
-/

namespace FourDStrings.LefschetzSix

open Complex Real FourDStrings.K3Census

/-- `ζ_N = e^{2πi/N}`. -/
noncomputable def zeta (N : ℕ) : ℂ := Complex.exp ((2 * π / N : ℝ) * I)

/-- `|1 - e^{iθ}|² = 2 - 2 cos θ`. -/
theorem normSq_one_sub_exp (θ : ℝ) :
    Complex.normSq (1 - Complex.exp (θ * I)) = 2 - 2 * Real.cos θ := by
  rw [Complex.exp_mul_I, ← Complex.ofReal_cos, ← Complex.ofReal_sin]
  have h : (1 : ℂ) - (↑(Real.cos θ) + ↑(Real.sin θ) * I) =
      ⟨1 - Real.cos θ, -Real.sin θ⟩ := by
    apply Complex.ext <;> simp [← Complex.ofReal_cos, ← Complex.ofReal_sin]
  rw [h, Complex.normSq_mk]
  nlinarith [Real.sin_sq_add_cos_sq θ]

lemma normSq_zeta (N : ℕ) : Complex.normSq (1 - zeta N) = 2 - 2 * Real.cos (2 * π / N) :=
  normSq_one_sub_exp _

lemma cos_two_pi_div_three : Real.cos (2 * π / 3) = -1 / 2 := by
  rw [show 2 * π / 3 = π - π / 3 by ring, Real.cos_pi_sub, Real.cos_pi_div_three]; norm_num

/-- **R290.** `|1 - ζ_N|²` for `N = 2, 3, 4, 6, 8`: `4, 3, 2, 1, 2 - √2`. -/
theorem normSq_zeta_values :
    Complex.normSq (1 - zeta 2) = 4 ∧ Complex.normSq (1 - zeta 3) = 3 ∧
    Complex.normSq (1 - zeta 4) = 2 ∧ Complex.normSq (1 - zeta 6) = 1 ∧
    Complex.normSq (1 - zeta 8) = 2 - Real.sqrt 2 := by
  simp only [normSq_zeta]
  refine ⟨?_, ?_, ?_, ?_, ?_⟩
  · rw [show 2 * π / ((2 : ℕ) : ℝ) = π by push_cast; ring, Real.cos_pi]; norm_num
  · rw [show 2 * π / ((3 : ℕ) : ℝ) = 2 * π / 3 by push_cast; ring, cos_two_pi_div_three]
    norm_num
  · rw [show 2 * π / ((4 : ℕ) : ℝ) = π / 2 by push_cast; ring, Real.cos_pi_div_two]; norm_num
  · rw [show 2 * π / ((6 : ℕ) : ℝ) = π / 3 by push_cast; ring, Real.cos_pi_div_three]
    norm_num
  · rw [show 2 * π / ((8 : ℕ) : ℝ) = π / 4 by push_cast; ring, Real.cos_pi_div_four]; ring

/-- **R290.** `|1 - e^{iπ/3}|² = 1`. -/
theorem normSq_one_sub_exp_pi_div_three :
    Complex.normSq (1 - Complex.exp ((π / 3 : ℝ) * I)) = 1 := by
  rw [normSq_one_sub_exp, Real.cos_pi_div_three]; norm_num

/-- **R290.** `|1 - e^{iπ/3}| = 1` (complex modulus `‖·‖`). -/
theorem abs_one_sub_exp_pi_div_three :
    ‖1 - Complex.exp ((π / 3 : ℝ) * I)‖ = 1 := by
  have h := Complex.normSq_eq_norm_sq (1 - Complex.exp ((π / 3 : ℝ) * I))
  rw [normSq_one_sub_exp_pi_div_three] at h
  have h0 := norm_nonneg (1 - Complex.exp ((π / 3 : ℝ) * I))
  nlinarith

/-- The five orders of symplectic automorphisms considered. -/
def Orders : Finset ℕ := {2, 3, 4, 6, 8}

lemma sqrt2_bounds : 1 < Real.sqrt 2 ∧ Real.sqrt 2 < 2 := by
  constructor
  · rw [show (1 : ℝ) = Real.sqrt 1 by simp]
    exact Real.sqrt_lt_sqrt (by norm_num) (by norm_num)
  · rw [show (2 : ℝ) = Real.sqrt 4 by
      rw [show (4 : ℝ) = 2 ^ 2 by norm_num, Real.sqrt_sq (by norm_num)]]
    exact Real.sqrt_lt_sqrt (by norm_num) (by norm_num)

/-- **R291.** Over `N ∈ {2, 3, 4, 6, 8}`, the per-point contribution `1/|1 - ζ_N|²` is `1` iff
`N = 6`. -/
theorem unit_contribution_iff (N : ℕ) (hN : N ∈ Orders) :
    1 / Complex.normSq (1 - zeta N) = 1 ↔ N = 6 := by
  obtain ⟨h2, h3, h4, h6, h8⟩ := normSq_zeta_values
  obtain ⟨s1, s2⟩ := sqrt2_bounds
  simp only [Orders, Finset.mem_insert, Finset.mem_singleton] at hN
  rcases hN with rfl | rfl | rfl | rfl | rfl
  · rw [h2]; norm_num
  · rw [h3]; norm_num
  · rw [h4]; norm_num
  · rw [h6]; norm_num
  · rw [h8]
    simp only [show (8 : ℕ) ≠ 6 by norm_num, iff_false]
    rw [div_eq_one_iff_eq (by linarith)]
    intro h; linarith

lemma counts_real :
    ((24 / psi 2 : ℚ) : ℝ) = 8 ∧ ((24 / psi 3 : ℚ) : ℝ) = 6 ∧ ((24 / psi 4 : ℚ) : ℝ) = 4 ∧
    ((24 / psi 6 : ℚ) : ℝ) = 2 ∧ ((24 / psi 8 : ℚ) : ℝ) = 2 := by
  obtain ⟨a, b, c, d, e⟩ := fixed_point_counts
  rw [a, b, c, d, e]; norm_num

/-- The uniform-type Lefschetz sum `(24/ψ(N)) / |1 - ζ_N|²` (every fixed point of type
`(ζ_N, ζ_N⁻¹)`). -/
noncomputable def uniformSum (N : ℕ) : ℝ := ((24 / psi N : ℚ) : ℝ) / Complex.normSq (1 - zeta N)

/-- The uniform-type sum is `2` for `N = 2, 3, 4, 6` and `2 + √2` for `N = 8`. -/
theorem uniform_sum_values :
    uniformSum 2 = 2 ∧ uniformSum 3 = 2 ∧ uniformSum 4 = 2 ∧ uniformSum 6 = 2 ∧
    uniformSum 8 = 2 + Real.sqrt 2 := by
  obtain ⟨h2, h3, h4, h6, h8⟩ := normSq_zeta_values
  obtain ⟨c2, c3, c4, c6, c8⟩ := counts_real
  obtain ⟨s1, s2⟩ := sqrt2_bounds
  unfold uniformSum
  rw [h2, h3, h4, h6, h8, c2, c3, c4, c6, c8]
  refine ⟨by norm_num, by norm_num, by norm_num, by norm_num, ?_⟩
  rw [div_eq_iff (by linarith)]
  nlinarith [Real.sq_sqrt (show (0 : ℝ) ≤ 2 by norm_num)]

/-- **R291.** Over `N ∈ {2, 3, 4, 6, 8}`, the fixed-point count `24/ψ(N)` equals the Lefschetz
sum `(24/ψ(N))/|1 - ζ_N|²` iff `N = 6`; then both are `2`. -/
theorem count_eq_sum_iff (N : ℕ) (hN : N ∈ Orders) :
    ((24 / psi N : ℚ) : ℝ) = uniformSum N ↔ N = 6 := by
  obtain ⟨u2, u3, u4, u6, u8⟩ := uniform_sum_values
  obtain ⟨c2, c3, c4, c6, c8⟩ := counts_real
  obtain ⟨s1, s2⟩ := sqrt2_bounds
  simp only [Orders, Finset.mem_insert, Finset.mem_singleton] at hN
  rcases hN with rfl | rfl | rfl | rfl | rfl
  · rw [u2, c2]; norm_num
  · rw [u3, c3]; norm_num
  · rw [u4, c4]; norm_num
  · rw [u6, c6]; norm_num
  · rw [u8, c8]; constructor
    · intro h; linarith
    · intro h; norm_num at h

/-- **R291.** For `N = 6`: two fixed points, each contributing `1`, summing to `2 = χ(O_K3)`. -/
theorem sixA_lefschetz :
    ((24 / psi 6 : ℚ) : ℝ) = 2 ∧ 1 / Complex.normSq (1 - zeta 6) = 1 ∧ uniformSum 6 = 2 := by
  refine ⟨counts_real.2.2.2.1, ?_, uniform_sum_values.2.2.2.1⟩
  rw [normSq_zeta_values.2.2.2.1]; norm_num

end FourDStrings.LefschetzSix
