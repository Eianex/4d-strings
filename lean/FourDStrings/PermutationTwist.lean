import Mathlib
import FourDStrings.DivisorRule

/-!
# FourDStrings.PermutationTwist

Where the `1/3` and `1/6` terms come from: permutation-twisted bosons ("long strings").
See `notes/permutation-twist-mechanism.md`.

A cycle of `d` strands of a free boson, twisted by the cyclic permutation, splits into Fourier
modes with twists `k/d`, `k = 0, …, d-1`; together they behave as one boson on a circle `d` times
longer: modes in steps of `1/d` and total zero-point energy `-1/(24 d)` (`cycle_zero_point`).

For a permutation `π` of the 24 light-cone transverse bosons with cycle shape `s`
(list of cycle lengths), the `π`-twisted vacuum energy is `-(1/24) Σ_{ℓ ∈ s} 1/ℓ` and the lowest
excitation is `1/N`, `N` the order of `π`.

Main results:
* `cycle_zero_point`     : `Σ_{k<d} -B₂(k/d)/4 = -1/(24 d)` for every `d ≥ 1`.
* `uniform_massless`     : for the uniform shape `∏_{d ∣ N} d^m` with `m σ(N) = 24`, the vacuum
                           energy is `-1/N`, so the level-`1/N` states are massless.
* `lowest_mode`          : `1/N` is the smallest positive mode among the cycles `d ∣ N`.
* `m24_massless_iff_fixed`, `m24_dim_four`, `rule_shapes_in_m24`, `rule_dim_eq_fixed` : finite
  checks against the 21 cycle shapes of the Mathieu group `M24` (ATLAS data, `m24Shapes`).
-/

namespace FourDStrings.PermutationTwist

open FourDStrings.DivisorRule (bernoulli2 bosonZeroPoint sum_inv_divisors sigma_pos')
open ArithmeticFunction
open scoped ArithmeticFunction.sigma

/-! ## One cycle of `d` strands -/

lemma sum_range_id_q (n : ℕ) : ∑ k ∈ Finset.range n, (k : ℚ) = n * (n - 1) / 2 := by
  induction n with
  | zero => simp
  | succ n ih => rw [Finset.sum_range_succ, ih]; push_cast; ring

lemma sum_range_sq_q (n : ℕ) :
    ∑ k ∈ Finset.range n, (k : ℚ) ^ 2 = n * (n - 1) * (2 * n - 1) / 6 := by
  induction n with
  | zero => simp
  | succ n ih => rw [Finset.sum_range_succ, ih]; push_cast; ring

/-- A `d`-cycle of bosons = twists `k/d`, `k < d`; total zero-point energy `-1/(24 d)`. -/
theorem cycle_zero_point (d : ℕ) (hd : 0 < d) :
    ∑ k ∈ Finset.range d, bosonZeroPoint ((k : ℚ) / d) = -1 / (24 * d) := by
  have hd' : (d : ℚ) ≠ 0 := by exact_mod_cast hd.ne'
  have h : ∀ k ∈ Finset.range d, bosonZeroPoint ((k : ℚ) / d)
      = -(1 / (4 * (d : ℚ) ^ 2)) * (k : ℚ) ^ 2 + (1 / (4 * (d : ℚ))) * (k : ℚ) - 1 / 24 := by
    intro k _
    simp only [bosonZeroPoint, bernoulli2]
    field_simp
    ring
  rw [Finset.sum_congr rfl h, Finset.sum_sub_distrib, Finset.sum_add_distrib,
    ← Finset.mul_sum, ← Finset.mul_sum, sum_range_sq_q, sum_range_id_q]
  simp only [Finset.sum_const, Finset.card_range, nsmul_eq_mul]
  field_simp
  ring

/-! ## Uniform shapes `∏_{d ∣ N} d^m` (the divisor rule) -/

/-- Twisted vacuum energy of the uniform shape: `-(m/24) Σ_{d ∣ N} 1/d`. -/
def uniformVacuum (N m : ℕ) : ℚ := -((m : ℚ) / 24) * ∑ d ∈ N.divisors, (1 : ℚ) / d

/-- Number of strands of the uniform shape: `m σ(N)`. -/
theorem uniform_strands (N m : ℕ) : ∑ d ∈ N.divisors, m * d = m * σ 1 N := by
  rw [← Finset.mul_sum, sigma_one_apply]

/-- With `m σ(N) = 24` (all 24 transverse bosons used) the twisted vacuum energy is `-1/N`:
the first excited level `1/N` is massless. -/
theorem uniform_massless (N m : ℕ) (hN : 0 < N) (h24 : m * σ 1 N = 24) :
    uniformVacuum N m + 1 / N = 0 := by
  have hN' : (N : ℚ) ≠ 0 := by exact_mod_cast hN.ne'
  have h24' : (m : ℚ) * (σ 1 N : ℚ) = 24 := by exact_mod_cast h24
  rw [uniformVacuum, sum_inv_divisors N hN]
  field_simp
  linarith

/-- The smallest positive mode `1/d` over the cycles `d ∣ N` is `1/N`. -/
theorem lowest_mode (N : ℕ) :
    ∀ d ∈ N.divisors, (1 : ℚ) / N ≤ 1 / d := by
  intro d hd
  have hd0 : (0 : ℚ) < d := by exact_mod_cast Nat.pos_of_mem_divisors hd
  have hle : (d : ℚ) ≤ N := by exact_mod_cast Nat.divisor_le hd
  exact one_div_le_one_div_of_le hd0 hle

/-! ## Finite checks against the cycle shapes of `M24`

`Shape` = list of cycle lengths (ascending, with repetition) of a permutation of 24 points. -/

abbrev Shape := List ℕ

/-- Twisted vacuum energy `-(1/24) Σ 1/ℓ`. -/
def vacuum (s : Shape) : ℚ := -(1 / 24) * (s.map fun ℓ => (1 : ℚ) / ℓ).sum

/-- Order of the permutation: lcm of the cycle lengths. -/
def order (s : Shape) : ℕ := s.foldr Nat.lcm 1

def fixedPoints (s : Shape) : ℕ := s.count 1

/-- The 21 cycle shapes of the 26 conjugacy classes of `M24` (ATLAS of Finite Groups).
Classes 7AB, 14AB, 15AB, 21AB, 23AB share a shape. -/
def m24Shapes : List (String × Shape) :=
  [("1A", List.replicate 24 1),
   ("2A", List.replicate 8 1 ++ List.replicate 8 2),
   ("2B", List.replicate 12 2),
   ("3A", List.replicate 6 1 ++ List.replicate 6 3),
   ("3B", List.replicate 8 3),
   ("4A", List.replicate 4 2 ++ List.replicate 4 4),
   ("4B", List.replicate 4 1 ++ List.replicate 2 2 ++ List.replicate 4 4),
   ("4C", List.replicate 6 4),
   ("5A", List.replicate 4 1 ++ List.replicate 4 5),
   ("6A", [1, 1, 2, 2, 3, 3, 6, 6]),
   ("6B", List.replicate 4 6),
   ("7AB", List.replicate 3 1 ++ List.replicate 3 7),
   ("8A", [1, 1, 2, 4, 8, 8]),
   ("10A", [2, 2, 10, 10]),
   ("11A", [1, 1, 11, 11]),
   ("12A", [2, 4, 6, 12]),
   ("12B", [12, 12]),
   ("14AB", [1, 2, 7, 14]),
   ("15AB", [1, 3, 5, 15]),
   ("21AB", [3, 21]),
   ("23AB", [1, 23])]

theorem m24_shapes_have_24_points : ∀ c ∈ m24Shapes, c.2.sum = 24 := by decide +kernel

/-- In `M24` the first twisted level `1/N` is massless exactly for the shapes with a fixed point. -/
theorem m24_massless_iff_fixed :
    ∀ c ∈ m24Shapes, (vacuum c.2 + 1 / (order c.2 : ℚ) = 0 ↔ 0 < fixedPoints c.2) := by
  decide +kernel

/-- The massless shapes with exactly two fixed points (`D = 2 + 2 = 4`): 6A, 8A, 11A. -/
theorem m24_dim_four :
    (m24Shapes.filter fun c => vacuum c.2 + 1 / (order c.2 : ℚ) = 0 ∧ fixedPoints c.2 = 2).map
      Prod.fst = ["6A", "8A", "11A"] := by
  decide +kernel

/-- The uniform shape of the divisor rule: each divisor `d ∣ N`, ascending, repeated `m` times. -/
def ruleShape (N m : ℕ) : Shape :=
  ((List.range (N + 1)).filter fun d => 0 < d ∧ d ∣ N).flatMap fun d => List.replicate m d

/-- The ten integer cases of the divisor rule (`m = 24/σ(N) = D - 2`). -/
def ruleCases : List (ℕ × ℕ) :=
  [(1, 24), (2, 8), (3, 6), (5, 4), (6, 2), (7, 3), (11, 2), (14, 1), (15, 1), (23, 1)]

/-- Every integer case of the divisor rule is the cycle shape of an element of `M24`. -/
theorem rule_shapes_in_m24 : ∀ p ∈ ruleCases, ruleShape p.1 p.2 ∈ m24Shapes.map Prod.snd := by
  decide +kernel

/-- In each case the multiplicity `m = D - 2` is the number of fixed points of the permutation. -/
theorem rule_dim_eq_fixed : ∀ p ∈ ruleCases, fixedPoints (ruleShape p.1 p.2) = p.2 := by
  decide +kernel

end FourDStrings.PermutationTwist
