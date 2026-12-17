import Mathlib

/-!
# Hypercharge glue with colour and su(2)_L at level > 1 (R770–R771)

Author: opus-5.5-high (2026-12-17). Note: `notes/core-42.md`.
Code: `src/strings4d/core_fortytwo.py`. Generalises `FourDStrings.HyperchargeGlue` (R720) and
`FourDStrings.HyperchargeGlueHidden` (R730).

Setting. `Γ` is even and self-dual. Colour is an su(3) at level `k₃` and su(2)_L an su(2) at
level `k₂`: their coroots lie in `Γ` with norm `2k`. Charge quantisation on all of `Γ`
(`Y · x + t/3 + d/2 ∈ ℤ`, optionally plus a hidden centre phase of weight `h_c`) gives, by
self-duality, `v = Y + √k₃ s₃ + √k₂ s₂ (+ hidden part) ∈ Γ` with `s₃` a 3̄ weight (norm 2/3)
and `s₂` a doublet weight (norm 1/2). Evenness of `|v|² = 2k₃/3 + k₂/2 + 2h_c + |Y|²` gives

  `h_J = k₃/3 + k₂/4 + h_c + k_Y/4 ∈ ℤ`   (`k_Y = 2|Y|²`).

Integer units: `K = 6 k_Y`, `H = 24 h_c`, `24 h_J = 8 k₃ + 6 k₂ + H + K = 24 N`.

* `ladder`: `K = kmin6 k₃ k₂ + 24 m` (no hidden glue);
* `table`: `kmin6` for `k₃, k₂ ∈ {1, 2, 3, 4, 6}`;
* `raw_window`: with levels in `{1, 2, 3, 4, 6}` the literal window `1.26 ≤ k_Y ≤ 1.7` is reached
  only at `(1, 1)` and `(4, 1)` (`k_Y = 5/3`) and `(2, 4)` (`k_Y = 4/3`);
* `equal_level`: for `k₃ = k₂ = k ≤ 9` the normalised window `1.26 ≤ k_Y / k ≤ 1.7` forces
  `k_Y = 5k/3` (`sin²θ_W = 3/8`);
* `no_root`: the saturating vector is a gauge boson (`N = 1`) only if `8k₃ + 6k₂ < 24`.
-/

namespace FourDStrings.HyperchargeGlueLevel

/-- `6 k_min` at levels `(k₃, k₂)` with no hidden glue. -/
def kmin6 (k₃ k₂ : ℕ) : ℕ := 24 - (8 * k₃ + 6 * k₂) % 24

/-- The ladder: `K` is at least `kmin6` and congruent to it modulo 24. -/
theorem ladder (K k₃ k₂ N : ℤ) (hJ : 8 * k₃ + 6 * k₂ + K = 24 * N) (hK : 0 < K) :
    24 - (8 * k₃ + 6 * k₂) % 24 ≤ K ∧ (K - (24 - (8 * k₃ + 6 * k₂) % 24)) % 24 = 0 := by
  omega

/-- Level 1 reproduces R720 (`k_Y = 5/3`). -/
theorem level_one : kmin6 1 1 = 10 := by decide

/-- `6 k_min` per level pair (rows `k₃ = 1, 2, 3, 4, 6`; columns `k₂ = 1, 2, 3, 4, 6`):
`k_min` = 5/3, 2/3, 11/3, 8/3, 2/3 | 1/3, 10/3, 7/3, 4/3, 10/3 | 3, 2, 1, 4, 2 |
5/3, 2/3, 11/3, 8/3, 2/3 | 3, 2, 1, 4, 2. -/
theorem table :
    (kmin6 1 1, kmin6 1 2, kmin6 1 3, kmin6 1 4, kmin6 1 6) = (10, 4, 22, 16, 4) ∧
    (kmin6 2 1, kmin6 2 2, kmin6 2 3, kmin6 2 4, kmin6 2 6) = (2, 20, 14, 8, 20) ∧
    (kmin6 3 1, kmin6 3 2, kmin6 3 3, kmin6 3 4, kmin6 3 6) = (18, 12, 6, 24, 12) ∧
    (kmin6 4 1, kmin6 4 2, kmin6 4 3, kmin6 4 4, kmin6 4 6) = (10, 4, 22, 16, 4) ∧
    (kmin6 6 1, kmin6 6 2, kmin6 6 3, kmin6 6 4, kmin6 6 6) = (18, 12, 6, 24, 12) := by
  decide

/-- The literal window `756 ≤ 100 K ≤ 1020` with levels in `{1, 2, 3, 4, 6}`: only `(1, 1)`,
`(4, 1)` with `K = 10` and `(2, 4)` with `K = 8`. -/
theorem raw_window :
    ∀ k₃ ∈ [1, 2, 3, 4, 6], ∀ k₂ ∈ [1, 2, 3, 4, 6],
      756 ≤ 100 * kmin6 k₃ k₂ → 100 * kmin6 k₃ k₂ ≤ 1020 →
        (k₃ = 1 ∧ k₂ = 1) ∨ (k₃ = 4 ∧ k₂ = 1) ∨ (k₃ = 2 ∧ k₂ = 4) := by
  decide

/-- The window holds no higher rung: every rung above `kmin6` is `≥ 24 + 1`, beyond `1020/100`. -/
theorem raw_window_rung (K k₃ k₂ N : ℤ) (hJ : 8 * k₃ + 6 * k₂ + K = 24 * N) (hK : 0 < K)
    (h2 : 100 * K ≤ 1020) : K = 24 - (8 * k₃ + 6 * k₂) % 24 := by
  omega

/-- Equal levels `k₃ = k₂ = k ≤ 9`: the normalised window `1.26 ≤ k_Y / k ≤ 1.7` forces
`k_Y = 5k/3`, i.e. `K = 10 k`. -/
theorem equal_level (K k N : ℤ) (hk1 : 1 ≤ k) (hk2 : k ≤ 9) (hJ : 14 * k + K = 24 * N)
    (h1 : 756 * k ≤ 100 * K) (h2 : 100 * K ≤ 1020 * k) : K = 10 * k := by
  omega

/-- The vector saturating the floor is a root (`N = 1`) only if `8 k₃ + 6 k₂ < 24`
(levels `(1, 1)`, `(1, 2)`, `(2, 1)`); with hidden glue `H`, only if `8 k₃ + 6 k₂ + H < 24`. -/
theorem no_root (K k₃ k₂ H N : ℤ) (hJ : 8 * k₃ + 6 * k₂ + H + K = 24 * N) (hK : 0 < K)
    (hbig : 24 ≤ 8 * k₃ + 6 * k₂ + H) : 2 ≤ N := by
  omega

/-- The two normalised-window values other than 5/3 (levels up to 6): `(2, 4)` gives
`k_Y / k₂ = 4/3` and `(1, 6)`, `(4, 6)` give `13/9`. -/
theorem norm_window_exceptions :
    (16 + 24 + 32 : ℕ) % 24 = 0 ∧ (8 + 36 + 52 : ℕ) % 24 = 0 ∧ (32 + 36 + 52 : ℕ) % 24 = 0 ∧
      ((32 : ℚ) / 6) / 4 = 4 / 3 ∧ ((52 : ℚ) / 6) / 6 = 13 / 9 := by
  norm_num

end FourDStrings.HyperchargeGlueLevel
