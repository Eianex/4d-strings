import Mathlib

/-!
# FourDStrings.MaximalBound

The Möller–Scheithauer dimension bound for the uniform ("rule") cycle shapes.

For a cyclic orbifold of the Leech lattice theory `V_Λ` by a type-0 lift of `g ∈ Co₀` of order `N`,
the second dimension formula (Möller–Scheithauer, arXiv:1910.04947, Thm 5.3) bounds
`dim V₁ ≤ 24 + Σ_{k ∣ N} c_N(k) · dim (V_Λ)₁^{g^k}`, where the coefficients satisfy
`Σ_{k ∣ N} c_N(k) gcd(t, k) = N / t` for every `t ∣ N`, and `dim (V_Λ)₁^{g^k}` is the number of
cycles of `g^k` (an `ℓ`-cycle of `g` splits into `gcd(ℓ, k)` cycles of `g^k`).

`weighted_cycles_uniform`: for the uniform shape `∏_{d ∣ N} d^m` (every divisor `m` times), the
sum is `m σ(N)` — whatever the `c_N(k)` are, as long as they solve the system. Hence
`maximal_bound_uniform`: the bound is `24 + m σ(N)`, which is `48` exactly when `m σ(N) = 24`,
the masslessness condition of the divisor rule (`DivisorRule.lean`, `PermutationTwist.lean`).
See `notes/leech-6a-orbifold.md` §4.
-/

namespace FourDStrings.MaximalBound

open ArithmeticFunction
open scoped ArithmeticFunction.sigma

/-- Number of cycles of `g^k` for the uniform shape `∏_{d ∣ N} d^m`. -/
def cyclesUniform (N m k : ℕ) : ℕ := ∑ d ∈ N.divisors, m * Nat.gcd d k

/-- `Σ_{k ∣ N} c(k) · #cycles(g^k) = m σ(N)` for any solution `c` of the Möller–Scheithauer
system `Σ_{k ∣ N} c(k) gcd(t, k) = N / t` (`t ∣ N`). -/
theorem weighted_cycles_uniform (N m : ℕ) (c : ℕ → ℤ)
    (hc : ∀ t ∈ N.divisors, ∑ k ∈ N.divisors, c k * (Nat.gcd t k : ℤ) = ((N / t : ℕ) : ℤ)) :
    ∑ k ∈ N.divisors, c k * (cyclesUniform N m k : ℤ) = (m : ℤ) * (σ 1 N : ℤ) := by
  simp only [cyclesUniform, Nat.cast_sum, Nat.cast_mul, Finset.mul_sum]
  rw [Finset.sum_comm]
  have step : ∀ d ∈ N.divisors,
      ∑ k ∈ N.divisors, c k * ((m : ℤ) * (Nat.gcd d k : ℤ)) = (m : ℤ) * ((N / d : ℕ) : ℤ) := by
    intro d hd
    rw [← hc d hd, Finset.mul_sum]
    refine Finset.sum_congr rfl fun k _ => ?_
    ring
  rw [Finset.sum_congr rfl step, ← Finset.mul_sum, sigma_one_apply]
  congr 1
  have := Nat.sum_div_divisors N (fun k => (k : ℤ))
  simpa using this

/-- The Möller–Scheithauer bound for a uniform shape. -/
def boundUniform (N m : ℕ) (c : ℕ → ℤ) : ℤ :=
  24 + ∑ k ∈ N.divisors, c k * (cyclesUniform N m k : ℤ)

theorem maximal_bound_uniform (N m : ℕ) (c : ℕ → ℤ)
    (hc : ∀ t ∈ N.divisors, ∑ k ∈ N.divisors, c k * (Nat.gcd t k : ℤ) = ((N / t : ℕ) : ℤ)) :
    boundUniform N m c = 24 + (m : ℤ) * (σ 1 N : ℤ) := by
  rw [boundUniform, weighted_cycles_uniform N m c hc]

/-- The bound is `48` exactly when the divisor rule's masslessness condition `m σ(N) = 24`
holds. -/
theorem bound_eq_48_iff (N m : ℕ) (c : ℕ → ℤ)
    (hc : ∀ t ∈ N.divisors, ∑ k ∈ N.divisors, c k * (Nat.gcd t k : ℤ) = ((N / t : ℕ) : ℤ)) :
    boundUniform N m c = 48 ↔ m * σ 1 N = 24 := by
  rw [maximal_bound_uniform N m c hc]
  constructor
  · intro h; exact_mod_cast (by linarith : (m : ℤ) * (σ 1 N : ℤ) = 24)
  · intro h; have : (m : ℤ) * (σ 1 N : ℤ) = 24 := by exact_mod_cast h
    linarith

/-- Sanity check: for `N = 6`, `m = 2` (shape 6A) the coefficients `c₆ = (12, -4, -3, 1)` solve
the system and the bound is `48`. -/
def c6 (k : ℕ) : ℤ := if k = 1 then 12 else if k = 2 then -4 else if k = 3 then -3 else
  if k = 6 then 1 else 0

theorem c6_solves :
    ∀ t ∈ (6 : ℕ).divisors, ∑ k ∈ (6 : ℕ).divisors, c6 k * (Nat.gcd t k : ℤ) = ((6 / t : ℕ) : ℤ) := by
  decide

theorem bound_6A : boundUniform 6 2 c6 = 48 := (bound_eq_48_iff 6 2 c6 c6_solves).mpr (by decide)

end FourDStrings.MaximalBound
