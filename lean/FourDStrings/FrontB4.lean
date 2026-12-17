import Mathlib

/-!
# FourDStrings.FrontB4 — `½ + ⅓ + ⅙ = 1` on `K3/ℤ₆`, the non-symplectic twin of 6A, level matching

Author: opus-5.5-high (2026-12-17). Note: `notes/front-b-4.md` (R1230–R1236).
Python twin: `src/strings4d/front_b4.py`.

* `orbit_types_six`: with the Nikulin–Mukai fixed-point numbers `F(1,2,3,6) = 24, 8, 6, 2`, the points
  with stabiliser exactly `ℤ_k` number `12, 6, 4, 2`, i.e. exactly two orbits of each type.
* `half_third_sixth_balance`: the orbifold Euler number `χ^orb = 2(1 + ½ + ⅓ + ⅙) = 4 = 24/6`, and the
  singular strata carry `2(½ + ⅓ + ⅙) = 2`, the same as the free stratum.
* `twin_rational_class`: traces `(24, 2, 6, 8)` of `σ⁰, σ, σ², σ³` force the multiplicities
  `(8, 4, 4, 2)` of (trivial, sign, ρ₃, ρ₆): the rational class of 6A.
* `twin_fixed_points`: the holomorphic Lefschetz equation `b = 2a + 2` with `a + b = 2` gives
  `a = 0, b = 2`.
* `weierstrass_twin`: on `y² = x³ + p(t)` (p even, degree 12) `L(σ²) = 3·n_IV − 6`, so `L(σ²) = 6`
  iff there are four type IV fibres.
* `twin_level_matching_d4`, `twin_level_mismatch_d6`: left and right twisted vacua of the twin.
* `borcea_voisin_hodge`: `h¹¹ = 35`, `h²¹ = 11`, `χ = 48 = 8 · 6`.
-/

namespace FourDStrings.FrontB4

/-- Möbius inversion for `ℤ₆` and the orbit count `s(k)·k/6`. -/
theorem orbit_types_six :
    let s6 : ℚ := 2
    let s3 : ℚ := 6 - s6
    let s2 : ℚ := 8 - s6
    let s1 : ℚ := 24 - s2 - s3 - s6
    (s1, s2, s3, s6) = (12, 6, 4, 2) ∧
      (s1 * 1 / 6, s2 * 2 / 6, s3 * 3 / 6, s6 * 6 / 6) = (2, 2, 2, 2) := by
  norm_num

/-- `½ + ⅓ + ⅙ = 1` as the balance of orbifold Euler numbers of `K3/ℤ₆`. -/
theorem half_third_sixth_balance :
    (2 : ℚ) * (1 + 1 / 2 + 1 / 3 + 1 / 6) = 24 / 6 ∧
      (2 : ℚ) * (1 / 2 + 1 / 3 + 1 / 6) = 2 * 1 ∧
      (2 : ℚ) * (1 + 2 + 3 + 6) = 24 ∧ (2 : ℚ) * 4 = 8 ∧
      (2 : ℚ) * ((1 - 1) + (2 - 1) + (3 - 1) + (6 - 1)) = 16 := by
  norm_num

/-- The traces of the twin determine the rational class of 6A. -/
theorem twin_rational_class (a b c d : ℚ)
    (h0 : a + b + 2 * c + 2 * d = 24) (h1 : a - b - c + d = 2)
    (h2 : a + b - c - d = 6) (h3 : a - b + 2 * c - 2 * d = 8) :
    a = 8 ∧ b = 4 ∧ c = 4 ∧ d = 2 := by
  refine ⟨by linarith, by linarith, by linarith, by linarith⟩

/-- 6A as a permutation `1²2²3²6²` has the same multiplicities: trivial = cycles, sign = even
cycles, ρ₃ = cycles of length divisible by 3, ρ₆ = 6-cycles. -/
theorem six_a_multiplicities : (2 + 2 + 2 + 2, 2 + 2, 2 + 2, 2) = (8, 4, 4, 2) := by norm_num

/-- Fixed points of the twin: `a` of weight `(ζ, ζ)` and `b` of weight `(ζ³, ζ⁵)`. -/
theorem twin_fixed_points (a b : ℕ) (hab : a + b = 2) (hAB : b = 2 * a + 2) : a = 0 ∧ b = 2 := by
  omega

/-- `L(σ²) = 2 + (4 − r) + n_IV` with `r + 2 n_IV = 12` simple and double roots. -/
theorem weierstrass_twin (nIV r : ℤ) (hdeg : r + 2 * nIV = 12) :
    2 + (4 - r) + nIV = 3 * nIV - 6 ∧ (2 + (4 - r) + nIV = 6 ↔ nIV = 4) := by
  constructor <;> [omega; constructor <;> intro h <;> omega]

/-- D = 4 (one torus plane turned by ⅓): left vacuum `−1/6`; the lowest GSO-allowed right level
is `0`; `E_L − E_R = −1/6 ∈ ℤ/6`. -/
theorem twin_level_matching_d4 :
    (-1 : ℚ) + 2 * (1 / 2 * (1 / 2) / 2) + 3 * (1 / 3 * (2 / 3) / 2) + 2 * (1 / 6 * (5 / 6) / 2)
        + (1 / 3 * (2 / 3) / 2) = -1 / 6 ∧
      (((-1 + 1 / 3 : ℚ) ^ 2 + (1 / 3) ^ 2) / 2 + 2 * (1 / 3 * (2 / 3) / 2) - 1 / 2) = 0 ∧
      (6 : ℚ) * (-1 / 6 - 0) = -1 := by
  norm_num

/-- D = 6 (no torus plane): `E_L = −5/18`, `E_R = −1/6`, so `6 (E_L − E_R) = −2/3 ∉ ℤ`. -/
theorem twin_level_mismatch_d6 :
    (-1 : ℚ) + 2 * (1 / 2 * (1 / 2) / 2) + 3 * (1 / 3 * (2 / 3) / 2) + 2 * (1 / 6 * (5 / 6) / 2)
        = -5 / 18 ∧
      ((-1 + 1 / 3 : ℚ) ^ 2 / 2 + (1 / 3 * (2 / 3) / 2) - 1 / 2) = -1 / 6 ∧
      (6 : ℚ) * (-5 / 18 - (-1 / 6)) = -2 / 3 := by
  norm_num

/-- Hodge numbers of the resolved `(Y × E)/ℤ₃` and the orbifold Euler formula. -/
theorem borcea_voisin_hodge :
    (10 + 1 + 3 * (2 * 2 + 4) : ℤ) = 35 ∧ ((6 - 1) + 3 * (2 * 1) : ℤ) = 11 ∧
      2 * ((35 : ℤ) - 11) = 48 ∧ (8 : ℤ) * (4 + 2 + 0) = 48 := by
  norm_num

end FourDStrings.FrontB4
