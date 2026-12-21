import Mathlib

/-!
# FourDStrings.LevelGap — the hypercharge gap at level k (arithmetic core of R2100, R2143, R2180)

Author: opus-5.5-b (2026-12-18). Registry: R5006–R5008 (task #638).
Formalises the arithmetic of front-a-24 (R2100), front-a-25 (R2143) and front-a-27 (R2180), proved
there on paper and checked by code. The lattice inputs are hypotheses.

* `schellekens` (R5006): if `k_Y = 2 n − k₂ − 4 k₃ / 3` with `n = |φ_Y|²` even (the hypercharge
  vector `φ_Y = Y + T₃ + ω_C` in an even lattice), then `3 k_Y + 3 k₂ + 4 k₃ ≡ 0 (mod 12)`.
  `equal_level_values`: at equal levels `k₃ = k₂ = k` the possible values are `4 m − 7k/3`, and
  `5k/3` is the value at `|φ_Y|² = 2k` (R2180).
* `gap` (R5007): with colour, `SU(2)_L` and `Y` on the diagonal of a `k`-block orbit,
  `φ_Y = (x, …, x) + z` with `|x|² = 2a`, `|z|² = 2b` (both even) and `a ≥ 1` (`x` carries
  `T₃ + ω_C`, of norm `7/6 > 0`), `r = k_Y / k₂ = 4a − 7/3 + 4b/k`. Then `r ≥ 5/3`, with equality iff
  `a = 1` and `b = 0` (`x` a root, no hidden part: the diagonal `X` boson of `SU(5)_k`); otherwise
  `r ≥ 5/3 + 4/k`.
* `gap_values` (R5008): the floors `5/3 + 4/k` are `17/3, 11/3, 3, 7/3` at `k = 1, 2, 3, 6` (the
  divisors of 6, the cycle lengths of the 6A shape), and they are attained (`a = 1`, `b = 1`).
* `five_thirds_iff_equal_levels` (R5012): for a trinification-type hypercharge,
  `k_Y = k_L/3 + 4 k_R/3`, so `k_Y / k_L = 5/3` (and `sin²θ_W = 3/8`) iff `k_R = k_L`.
-/

namespace FourDStrings.LevelGap

/-- **R5006.** Schellekens' congruence from the norm formula with `|φ_Y|²` even. -/
theorem schellekens (kY k₂ k₃ : ℚ) (n : ℤ) (hn : Even n) (h : kY = 2 * n - k₂ - 4 * k₃ / 3) :
    ∃ m : ℤ, 3 * kY + 3 * k₂ + 4 * k₃ = 12 * m := by
  obtain ⟨t, rfl⟩ := hn
  exact ⟨t, by rw [h]; push_cast; ring⟩

/-- At equal levels `k₃ = k₂ = k` the norm formula gives `k_Y = 4 m − 7k/3` (`|φ_Y|² = 2m`), and
`|φ_Y|² = 2k` gives `k_Y = 5k/3`, i.e. `k_Y / k₂ = 5/3` at every level. -/
theorem equal_level_values (k : ℚ) (m : ℤ) :
    2 * (2 * m : ℚ) - k - 4 * k / 3 = 4 * m - 7 * k / 3 ∧ 2 * (2 * k) - k - 4 * k / 3 = 5 * k / 3 := by
  constructor <;> ring

/-- The ratio `k_Y / k₂` for a diagonal hypercharge on a `k`-block orbit. -/
def ratio (a b : ℕ) (k : ℕ) : ℚ := 4 * a - 7 / 3 + 4 * b / k

/-- **R5007.** The level-`k` gap. -/
theorem gap (a b k : ℕ) (ha : 1 ≤ a) (hk : 1 ≤ k) :
    5 / 3 ≤ ratio a b k ∧ (ratio a b k = 5 / 3 ↔ a = 1 ∧ b = 0) ∧
      (¬ (a = 1 ∧ b = 0) → 5 / 3 + 4 / k ≤ ratio a b k) := by
  have hk' : (0 : ℚ) < k := by exact_mod_cast hk
  have hk1 : (1 : ℚ) ≤ k := by exact_mod_cast hk
  have ha' : (1 : ℚ) ≤ a := by exact_mod_cast ha
  have hb0 : (0 : ℚ) ≤ 4 * b / k := by positivity
  have h4k : 4 / (k : ℚ) ≤ 4 := by
    rw [div_le_iff₀ hk']; nlinarith
  unfold ratio
  refine ⟨by linarith, ⟨fun h => ?_, fun ⟨h1, h2⟩ => ?_⟩, fun hne => ?_⟩
  · have hb : 4 * (b : ℚ) / k = 0 := by
      have : (4 : ℚ) * a = 4 := by linarith
      linarith
    have hb' : (b : ℚ) = 0 := by
      rcases (div_eq_zero_iff.mp hb) with h | h
      · linarith
      · linarith
    have ha1 : (a : ℚ) = 1 := by
      rw [hb'] at h; simp at h; linarith
    exact ⟨by exact_mod_cast ha1, by exact_mod_cast hb'⟩
  · subst h1; subst h2; norm_num
  · by_cases h1 : a = 1
    · have hb : 1 ≤ b := by
        rcases Nat.eq_zero_or_pos b with h0 | h0
        · exact absurd ⟨h1, h0⟩ hne
        · exact h0
      have hb' : (1 : ℚ) ≤ b := by exact_mod_cast hb
      have : 4 / (k : ℚ) ≤ 4 * b / k := by
        apply div_le_div_of_nonneg_right _ hk'.le; linarith
      subst h1; push_cast; linarith
    · have ha2 : (2 : ℚ) ≤ a := by
        have : 2 ≤ a := by omega
        exact_mod_cast this
      linarith

/-- **R5008.** The floors at the levels `1, 2, 3, 6` (the cycle lengths of 6A), attained at
`a = 1`, `b = 1`. -/
theorem gap_values :
    ratio 1 1 1 = 17 / 3 ∧ ratio 1 1 2 = 11 / 3 ∧ ratio 1 1 3 = 3 ∧ ratio 1 1 6 = 7 / 3 ∧
      (∀ k ∈ ({1, 2, 3, 6} : Finset ℕ), ratio 1 1 k = 5 / 3 + 4 / k) := by
  refine ⟨by norm_num [ratio], by norm_num [ratio], by norm_num [ratio], by norm_num [ratio], ?_⟩
  intro k hk
  simp only [Finset.mem_insert, Finset.mem_singleton] at hk
  rcases hk with rfl | rfl | rfl | rfl <;> norm_num [ratio]

/-- **R5012.** Trinification-type hypercharge `Y = a T₈ᴸ + b T₃ᴿ + c T₈ᴿ` with `a² = c² = ⅓`,
`b² = 1` (fixed by the measured charges, `opus_b_trinification.py`): `k_Y = k_L/3 + 4 k_R/3`, so
`k_Y / k_L = 5/3` and `sin²θ_W = k_L / (k_L + k_Y) = 3/8` each hold iff the two lines have equal
level. The `5/3` is level democracy between the left and right lines. -/
theorem five_thirds_iff_equal_levels (kL kR : ℚ) (hL : 0 < kL) (hR : 0 < kR) :
    let kY := kL / 3 + 4 * kR / 3
    (kY / kL = 5 / 3 ↔ kR = kL) ∧ (kL / (kL + kY) = 3 / 8 ↔ kR = kL) := by
  intro kY
  have hY : 0 < kL + kY := by simp only [kY]; positivity
  constructor
  · rw [div_eq_iff hL.ne']; simp only [kY]; constructor <;> intro h <;> linarith
  · rw [div_eq_iff hY.ne']; simp only [kY]; constructor <;> intro h <;> linarith

end FourDStrings.LevelGap
