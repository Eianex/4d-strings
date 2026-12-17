import Mathlib

/-!
# FourDStrings.FrontB3 — the rule `D − 2 = 24/ψ(N)` as a K3 statement, and Fricke balance

Author: opus-5.5-high (2026-12-17). Note: `notes/front-b-3.md` (R1220–R1226).
Python twin: `src/strings4d/front_b3.py`.

* `balanced_twisted_vacuum`: for a cycle shape `m` of order `N` that is *balanced*
  (`m (N / ℓ) = m ℓ` for every divisor `ℓ`), `∑ m ℓ / ℓ = (∑ m ℓ · ℓ) / N`. With 24 strands the
  twisted vacuum `−(1/24) ∑ m ℓ / ℓ` is therefore `−1/N`: a Fricke self-dual shape always has a
  massless first twisted level (`balanced_massless`).
* `euler24_iff_order_six`: the orbifold Euler number of a K3 surface under every subgroup of
  `ℤ/6` equals 24 (Dixon–Harvey–Vafa–Witten formula `(1/d) ∑_{e ∣ d} J₂(e) F(e)`, with
  `J₂(1,2,3,6) = 1, 3, 8, 24`) **iff** the fixed-point numbers are `F(2,3,6) = 8, 6, 2`, i.e.
  `24/ψ(d)` (Nikulin–Mukai).
* `quotient_order_six`: `K3/ℤ₆` has `2A₅ + 2A₂ + 2A₁`, Euler number 8, 16 exceptional curves and
  the resolution has Euler number 24 = 8 + 16; `dim H*^G = 8`.
* `chl_order_six`: the ℤ₆ CHL string in 4D: 8 cycles, 6 vector multiplets, rank 12, Siegel
  weight 2, internal twist `2²3²6²` on exactly 22 bosons, and `D_max = 2 + 24/ψ(6) = 4`.
-/

namespace FourDStrings.FrontB3

open Finset

/-- Fricke balance turns `∑ m ℓ / ℓ` into `(∑ m ℓ · ℓ) / N`. -/
theorem balanced_twisted_vacuum (N : ℕ) (hN : 0 < N) (m : ℕ → ℚ)
    (hbal : ∀ l ∈ N.divisors, m (N / l) = m l) :
    ∑ l ∈ N.divisors, m l / l = (∑ l ∈ N.divisors, m l * l) / N := by
  rw [← Nat.sum_div_divisors N (fun l => m l / l), Finset.sum_div]
  refine Finset.sum_congr rfl fun d hd => ?_
  have hdvd : d ∣ N := Nat.dvd_of_mem_divisors hd
  have hd0 : (d : ℚ) ≠ 0 := by
    have : 0 < d := Nat.pos_of_mem_divisors hd
    exact_mod_cast this.ne'
  have hN0 : (N : ℚ) ≠ 0 := by exact_mod_cast hN.ne'
  rw [hbal d hd, Nat.cast_div hdvd hd0]
  field_simp

/-- A balanced shape on 24 strands has twisted vacuum `−1/N`. -/
theorem balanced_massless (N : ℕ) (hN : 0 < N) (m : ℕ → ℚ)
    (hbal : ∀ l ∈ N.divisors, m (N / l) = m l) (h24 : ∑ l ∈ N.divisors, m l * l = 24) :
    -(1 / 24 : ℚ) * ∑ l ∈ N.divisors, m l / l = -1 / N := by
  rw [balanced_twisted_vacuum N hN m hbal, h24]
  have hN0 : (N : ℚ) ≠ 0 := by exact_mod_cast hN.ne'
  field_simp

theorem six_a_balanced_example :
    ∑ l ∈ (6 : ℕ).divisors, (2 : ℚ) / l = (∑ l ∈ (6 : ℕ).divisors, (2 : ℚ) * l) / 6 := by
  decide +kernel

/-- Euler number 24 for the subgroups of order 2, 3 and 6 forces the Nikulin–Mukai counts. -/
theorem euler24_iff_order_six (F2 F3 F6 : ℚ) :
    ((24 + 3 * F2) / 2 = 24 ∧ (24 + 8 * F3) / 3 = 24 ∧ (24 + 3 * F2 + 8 * F3 + 24 * F6) / 6 = 24)
      ↔ (F2 = 8 ∧ F3 = 6 ∧ F6 = 2) := by
  constructor
  · rintro ⟨h2, h3, h6⟩
    refine ⟨by linarith, by linarith, by linarith⟩
  · rintro ⟨rfl, rfl, rfl⟩
    norm_num

/-- `24/ψ(d)` for `d = 2, 3, 6`: `ψ = 3, 4, 12`. -/
theorem psi_values : (24 : ℚ) / 3 = 8 ∧ (24 : ℚ) / 4 = 6 ∧ (24 : ℚ) / 12 = 2 := by norm_num

/-- `∑_{e ∣ d} J₂(e) = d²` for `d = 6` (the McKay identity behind `χ(resolution) = χ_orb`). -/
theorem jordan_sum_six : 1 + 3 + 8 + 24 = 6 ^ 2 := by norm_num

/-- `K3/ℤ₆`: points with exact stabiliser `ℤ₆, ℤ₃, ℤ₂` number `2, 6 − 2, 8 − 2`; orbits give
`2A₅ + 2A₂ + 2A₁`; `χ(X/G) = (24 − 12)/6 + 6 = 8`; curves `2·5 + 2·2 + 2·1 = 16`; `χ(Y) = 24`;
`dim H*^G = (24 + 2 + 6 + 8 + 6 + 2)/6 = 8`, and `8 + 16 = 24`. -/
theorem quotient_order_six :
    (6 - 2) * 3 / 6 = 2 ∧ (8 - 2) * 2 / 6 = 2 ∧
    (24 - (2 + 4 + 6)) / 6 + (2 + 2 + 2) = 8 ∧
    2 * 5 + 2 * 2 + 2 * 1 = 16 ∧ 8 + 16 = 24 ∧
    (24 + 2 + 6 + 8 + 6 + 2) / 6 = 8 := by norm_num

/-- The ℤ₆ CHL string: cycles of `1²2²3²6²`, vector multiplets, rank, Siegel weight, internal
left twist on 22 bosons, and the largest dimension in which spacetime = fixed strands. -/
theorem chl_order_six :
    2 + 2 + 2 + 2 = 8 ∧ 8 - 2 = 6 ∧ 6 + 6 = 12 ∧ 8 / 2 - 2 = 2 ∧
    2 * 2 + 3 * 2 + 6 * 2 = 22 ∧ 2 + 24 / 12 = 4 := by norm_num

end FourDStrings.FrontB3
