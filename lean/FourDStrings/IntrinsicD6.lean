import Mathlib

/-!
# The intrinsic-4D chain: the inequality `D - 2 ≤ m₁`, "P1 for the whole twist", and the
# rank-3 parity lemma

Author: opus-5.5-high (2026-12-15). Notes: `notes/intrinsic-core-principle.md` (R130, R133),
`notes/intrinsic-core-d6.md` (R165-R168).

* `internal_perm_iff` / `sixA_forces_four` (R130, R131): with the light-cone factorisation, the
  internal twist has frame shape `m` with `m₁` lowered by `D - 2`; it is a genuine permutation
  (all multiplicities `≥ 0`) iff `D - 2 ≤ m₁`. For 6A (`m₁ = 2`), `D` even and `D ≥ 3` give
  `D = 4`.
* `p1_total_*` (R165): "P1 for the whole twist" (twisted vacuum `-1/lcm(N_L, 6)`) has no
  solution for the left orders `N_L = 2, 3, 4`, the P1 shapes that violate fidelity `F`. Vacuum
  `-(1/24) Σ m_d/d`; each case is a linear Diophantine system.
* `rank3_two_adic` (R133): no nonzero integers `x, y` and odd `a, b` with `2 a y² = b x²`
  (2-adic valuation odd on the left, even on the right). Consequence `rank3_no_strong_channel`:
  `s₁²/n` odd and `2 s₂²/n` odd cannot hold together, which is the rank-3 obstruction to the
  strong channel.
-/

namespace FourDStrings.IntrinsicD6

/-- R130: lowering `m₁` by `D - 2` keeps every multiplicity non-negative iff `D - 2 ≤ m₁`. -/
theorem internal_perm_iff (m : ℕ → ℤ) (hm : ∀ d, 0 ≤ m d) (t : ℤ) :
    (∀ d, 0 ≤ m d - if d = 1 then t else 0) ↔ t ≤ m 1 := by
  constructor
  · intro h
    have := h 1
    simpa using this
  · intro h d
    by_cases hd : d = 1
    · subst hd; simp; omega
    · simp [hd, hm d]

/-- R131: 6A has `m₁ = 2`; with `D - 2 ≤ 2`, `D` even (spectral-flow GSO) and `D ≥ 3`, `D = 4`. -/
theorem sixA_forces_four (D : ℕ) (hle : D - 2 ≤ 2) (hev : Even D) (h3 : 3 ≤ D) : D = 4 := by
  obtain ⟨k, hk⟩ := hev
  omega

/-- R165, `N_L = 2`: shapes `1^{m₁} 2^{m₂}` of 24 points with vacuum `-1/6`
(`m₁ + m₂/2 = 4`) do not exist. -/
theorem p1_total_order_two (m₁ m₂ : ℕ) (h : m₁ + 2 * m₂ = 24) (hv : 2 * m₁ + m₂ = 8) : False := by
  omega

/-- R165, `N_L = 3`: `1^{m₁} 3^{m₃}` with vacuum `-1/6` (`3 m₁ + m₃ = 12`) do not exist. -/
theorem p1_total_order_three (m₁ m₃ : ℕ) (h : m₁ + 3 * m₃ = 24) (hv : 3 * m₁ + m₃ = 12) :
    False := by
  omega

/-- R165, `N_L = 4` (full order 12): `1^{m₁} 2^{m₂} 4^{m₄}` with vacuum `-1/12`
(`4 m₁ + 2 m₂ + m₄ = 8`) do not exist. -/
theorem p1_total_order_four (m₁ m₂ m₄ : ℕ) (h : m₁ + 2 * m₂ + 4 * m₄ = 24)
    (hv : 4 * m₁ + 2 * m₂ + m₄ = 8) : False := by
  omega

/-- R133, the 2-adic core: `2 a y² = b x²` has no solution with `x, y ≠ 0` and `a, b` odd. -/
theorem rank3_two_adic (x y a b : ℤ) (hx : x ≠ 0) (hy : y ≠ 0) (ha : Odd a) (hb : Odd b)
    (h : 2 * a * y ^ 2 = b * x ^ 2) : False := by
  have : Fact (Nat.Prime 2) := ⟨Nat.prime_two⟩
  have ha0 : a ≠ 0 := by rintro rfl; simp at ha
  have hb0 : b ≠ 0 := by rintro rfl; simp at hb
  have hna : ¬ ((2 : ℕ) : ℤ) ∣ a := by
    rw [← Int.not_even_iff_odd, even_iff_two_dvd] at ha; exact_mod_cast ha
  have hnb : ¬ ((2 : ℕ) : ℤ) ∣ b := by
    rw [← Int.not_even_iff_odd, even_iff_two_dvd] at hb; exact_mod_cast hb
  have hva : padicValInt 2 a = 0 := padicValInt.eq_zero_of_not_dvd hna
  have hvb : padicValInt 2 b = 0 := padicValInt.eq_zero_of_not_dvd hnb
  have hv2 : padicValInt 2 2 = 1 := padicValInt.self (by norm_num)
  have h2 : (2 : ℤ) ≠ 0 := by norm_num
  have lhs : padicValInt 2 (2 * a * y ^ 2) = 1 + 2 * padicValInt 2 y := by
    rw [pow_two, padicValInt.mul (mul_ne_zero h2 ha0) (mul_ne_zero hy hy),
      padicValInt.mul h2 ha0, padicValInt.mul hy hy, hv2, hva]
    ring
  have rhs : padicValInt 2 (b * x ^ 2) = 2 * padicValInt 2 x := by
    rw [pow_two, padicValInt.mul hb0 (mul_ne_zero hx hx), padicValInt.mul hx hx, hvb]
    ring
  rw [h, rhs] at lhs
  omega

/-- R133, rank 3: with `N = ℤ(n y)` of norm `n > 0` and `ζᵢ = sᵢ y`, the glue conditions need
`s₁² = n a` with `a` odd and `2 s₂² = n b` with `b` odd (`≡ 1 mod 4` in the note); impossible. -/
theorem rank3_no_strong_channel (n s₁ s₂ a b : ℤ) (hn : 0 < n) (h1 : s₁ ^ 2 = n * a)
    (ha : Odd a) (h2 : 2 * s₂ ^ 2 = n * b) (hb : Odd b) : False := by
  have ha0 : a ≠ 0 := by rintro rfl; simp at ha
  have hb0 : b ≠ 0 := by rintro rfl; simp at hb
  have hs₁ : s₁ ≠ 0 := by
    rintro rfl; simp at h1; rcases h1 with h | h <;> [omega; exact ha0 h]
  have hs₂ : s₂ ≠ 0 := by
    rintro rfl; simp at h2; rcases h2 with h | h <;> [omega; exact hb0 h]
  apply rank3_two_adic s₁ s₂ a b hs₁ hs₂ ha hb
  have : n * (2 * a * s₂ ^ 2) = n * (b * s₁ ^ 2) := by
    calc n * (2 * a * s₂ ^ 2) = a * (2 * s₂ ^ 2) * n := by ring
      _ = a * (n * b) * n := by rw [h2]
      _ = b * (n * a) * n := by ring
      _ = b * s₁ ^ 2 * n := by rw [h1]
      _ = n * (b * s₁ ^ 2) := by ring
  exact mul_left_cancel₀ hn.ne' this

end FourDStrings.IntrinsicD6
