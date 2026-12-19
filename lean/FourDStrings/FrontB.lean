import Mathlib

/-!
# FourDStrings.FrontB — why 6A: every power massless, and a perfect order

Author: opus-5.5-high (2026-12-17). Note: `notes/front-b-1.md` (R1200–R1203).
Python twin: `src/strings4d/front_b.py`.

A permutation `g` of the 24 transverse bosons, of order `N`. Asking that every power `g^a` has a
massless first twisted level fixes the number of fixed strands of an element of order `d` to
`F d = 24 / ψ d`, with `ψ d = d ∏_{p ∣ d} (1 + 1/p)` (Dedekind psi, the index of `Γ₀(d)`), and a
Möbius inversion fixes the whole cycle shape. This file checks the arithmetic:

* `forced_six`: for `N = 6` the four multiplicities are forced to `(2, 2, 2, 2)`, the class 6A.
* `psi_six`, `psi_eight`: `ψ 6 = ψ 8 = 12`, so `D − 2 = 24 / 12 = 2` for both.
* `smooth_solutions`: among orders `N ≤ 40` built only from the primes 2 and 3, the forced shape
  exists exactly for `N = 1, 2, 3, 4, 6, 8`.
* `perfect_unique`: among all `N ≤ 40` with a forced shape, `N = 6` is the only one with
  `σ(N) = 2N`, i.e. `Σ_{d ∣ N, d > 1} 1/d = 1`: the twisted vacua `−1/d` add up to the untwisted
  vacuum `−1` only for `N = 6`.
-/

namespace FourDStrings.FrontB

def divs (n : ℕ) : List ℕ := (List.range (n + 1)).filter fun d => 0 < d ∧ n % d = 0

def isPrimeB (p : ℕ) : Bool := 2 ≤ p && (List.range p).all fun q => q < 2 || p % q != 0

def primeDivs (n : ℕ) : List ℕ := (divs n).filter isPrimeB

/-- Dedekind psi: `n ∏_{p ∣ n} (p + 1) / p`. -/
def psi (n : ℕ) : ℕ := n / (primeDivs n).prod * ((primeDivs n).map (· + 1)).prod

def mu (n : ℕ) : ℤ :=
  if (primeDivs n).any (fun p => n % (p * p) == 0) then 0 else (-1) ^ (primeDivs n).length

def sigma (n : ℕ) : ℕ := (divs n).sum

/-- Forced number of fixed points of an element of order `d` (0 if `ψ d ∤ 24`). -/
def F (d : ℕ) : ℕ := 24 / psi d

/-- `ℓ m_ℓ` by Möbius inversion of `fix(g^a) = F(n / a) = Σ_{ℓ ∣ a} ℓ m_ℓ`. -/
def lm (n l : ℕ) : ℤ := ((divs l).map fun a => mu (l / a) * (F (n / a) : ℤ)).sum

/-- The forced shape exists: every `ψ d` divides 24, every `ℓ m_ℓ` is a non-negative multiple of
`ℓ`, and the cycle lengths that occur have lcm `n`. -/
def valid (n : ℕ) : Bool :=
  (divs n).all (fun d => 24 % psi d == 0) &&
  (divs n).all (fun l => decide (0 ≤ lm n l) && (lm n l) % (l : ℤ) == 0) &&
  ((divs n).filter (fun l => lm n l != 0)).foldl Nat.lcm 1 == n

def smooth23 (n : ℕ) : Bool := (primeDivs n).all fun p => p == 2 || p == 3

theorem psi_six : psi 6 = 12 := by decide
theorem psi_eight : psi 8 = 12 := by decide

theorem forced_six (m1 m2 m3 m6 : ℕ) (h1 : m1 = 24 / psi 6) (h3 : m1 + 2 * m2 = 24 / psi 3)
    (h2 : m1 + 3 * m3 = 24 / psi 2) (h : m1 + 2 * m2 + 3 * m3 + 6 * m6 = 24) :
    m1 = 2 ∧ m2 = 2 ∧ m3 = 2 ∧ m6 = 2 := by
  have e6 : psi 6 = 12 := by decide
  have e3 : psi 3 = 4 := by decide
  have e2 : psi 2 = 3 := by decide
  rw [e6] at h1; rw [e3] at h3; rw [e2] at h2
  norm_num at h1 h2 h3
  omega

theorem lm_six : (divs 6).map (lm 6) = [2, 4, 6, 12] := by decide +kernel

theorem smooth_solutions :
    (List.range 41).filter (fun n => 0 < n && smooth23 n && valid n) = [1, 2, 3, 4, 6, 8] := by
  decide +kernel

theorem perfect_unique :
    (List.range 41).filter (fun n => 0 < n && valid n && sigma n == 2 * n) = [6] := by
  decide +kernel

theorem fractions_six : (1 : ℚ) / 2 + 1 / 3 + 1 / 6 = 1 := by norm_num

end FourDStrings.FrontB
