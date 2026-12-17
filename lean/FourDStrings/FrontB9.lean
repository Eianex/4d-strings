import Mathlib

/-!
# FourDStrings.FrontB9 — the 2ᵇ is the parity of I: the arithmetic core

Author: opus-5.5-high (2026-12-17). Note: `notes/front-b-9.md` (R1280–R1286).
Python twin: `src/strings4d/front_b9.py`.

* `half_sum_integral`: if `a + b` and `a − b` are even integers then `a` is an integer. With
  `a = w²`, `b = u²` (the two projections of a vector `x` of `Γ^{θ²}`, on which `θ` is an
  involution), `x² = a + b` and `x·θx = a − b`: this is the parity lemma R1280.
* `four_dvd_not_two`, `odd_level_coroot`: if every norm of `I` is divisible by 4 there is no root;
  a coroot of level `k` has norm `2k`, which is `2 mod 4` when `k` is odd (R1281).
* `sum_norm_two_mod_four`: an odd inner product between two vectors of norms `0 mod 4` gives a
  sum of norm `2 mod 4` (R1281, the converse direction).
* `f2_plane_has_odd_value`: equivalently, every quadratic form `a x² + x y + c y²` on `𝔽₂²` (non-degenerate
  polar form) takes the value 1: when `b > 0` the order-2 shift space contains a vector of
  norm `2 mod 4` (R1281, the converse direction).
* `b_zero_dets`: with `D₁ ∣ 12` odd and `D₁² · 2⁶ · det J = 15552`, `(D₁, det J)` is `(1, 243)` or
  `(3, 27)` (R1282).
* `a2_cube_count`: `3³ = 27` family states and `(3,3,3)` has 9 colour triplets per plane choice.
-/

namespace FourDStrings.FrontB9

theorem half_sum_integral (a b : ℚ) (m n : ℤ) (h1 : a + b = 2 * m) (h2 : a - b = 2 * n) :
    a = (m + n : ℤ) := by
  push_cast
  linarith

theorem four_dvd_not_two (n : ℤ) (h : 4 ∣ n) : n ≠ 2 := by
  omega

theorem odd_level_coroot (k : ℕ) (h : k % 2 = 1) : (2 * k) % 4 = 2 := by
  omega

/-- If `x·y` is odd and `x², y²` are both `0 mod 4`, then `(x + y)² = x² + y² + 2 x·y` is
`2 mod 4`: when `b > 0` (some odd inner product in `I`) there is a vector of norm `2 mod 4`. -/
theorem sum_norm_two_mod_four (a c m : ℤ) (ha : 4 ∣ a) (hc : 4 ∣ c) (hm : m % 2 = 1) :
    (a + c + 2 * m) % 4 = 2 := by
  omega

theorem f2_plane_has_odd_value : ∀ a c : ZMod 2,
    ∃ x y : ZMod 2, a * x ^ 2 + x * y + c * y ^ 2 = 1 := by
  decide

theorem b_zero_dets (d j : ℕ) (hd : d ∣ 12) (hodd : ¬ 2 ∣ d)
    (h : d ^ 2 * (64 * j) = 15552) : (d = 1 ∧ j = 243) ∨ (d = 3 ∧ j = 27) := by
  have hle : d ≤ 12 := Nat.le_of_dvd (by norm_num) hd
  interval_cases d <;> omega

theorem a2_cube_count : 3 ^ 3 = 27 ∧ 27 / 3 = 9 := by
  norm_num

end FourDStrings.FrontB9
