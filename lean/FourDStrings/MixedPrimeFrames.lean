module

public import Mathlib.Data.Nat.Prime.Defs
public import Mathlib.NumberTheory.Divisors
import Mathlib.Tactic

@[expose] public section
namespace FourDStrings.MixedPrimeFrames

/-- Strand count and vanishing mass at the first mode of a full cycle.
    The variables count cycles of lengths 1, p, q and pq, respectively. -/
def FundamentalBalance (p q fixed byP byQ full : ℕ) : Prop :=
  fixed + p * byP + q * byQ + p * q * full = 24 ∧
    p * q * fixed + q * byP + p * byQ + full = 24

/-- For a mixed order that is the product of two distinct primes,
    no uniform multiplicity assumption is needed. -/
theorem mixed_prime_shapes (p q fixed byP byQ full : ℕ)
    (hp : p.Prime) (hq : q.Prime) (ordered : p < q)
    (hFixed : 0 < fixed) (hFull : 0 < full)
    (balance : FundamentalBalance p q fixed byP byQ full) :
    (p = 2 ∧ q = 3 ∧ fixed = 2 ∧ byP = 2 ∧ byQ = 2 ∧ full = 2) ∨
    (p = 2 ∧ q = 7 ∧ fixed = 1 ∧ byP = 1 ∧ byQ = 1 ∧ full = 1) ∨
    (p = 3 ∧ q = 5 ∧ fixed = 1 ∧ byP = 1 ∧ byQ = 1 ∧ full = 1) := by
  obtain ⟨strands, reciprocal⟩ := balance
  have limit : p * q ≤ 23 := by
    have covered := Nat.le_mul_of_pos_right (p * q) hFull
    omega
  have pLower : 2 ≤ p := hp.two_le
  have qUpper : q ≤ 11 := by
    have h := Nat.mul_le_mul_right q pLower
    omega
  have pUpper : p ≤ 4 := by
    by_contra! h
    have six : 6 ≤ q := by omega
    have tooMany := Nat.mul_le_mul (show 5 ≤ p by omega) six
    omega
  interval_cases p <;> interval_cases q <;>
    norm_num [Nat.prime_def_lt] at hp <;> norm_num [Nat.prime_def_lt] at hq <;>
    norm_num at ordered <;> norm_num at limit <;>
    norm_num at strands reciprocal ⊢ <;> try omega
  all_goals
    have fixedUpper : fixed ≤ 4 := by omega
    have fullUpper : full ≤ 4 := by omega
    interval_cases fixed <;> interval_cases full <;> omega

/-- Sum of strand lengths and the reciprocal sum scaled by the order. -/
def FrameBalance (n : ℕ) (count : ℕ → ℕ) : Prop :=
  (∑ d ∈ n.divisors, d * count d) = 24 ∧
    (∑ d ∈ n.divisors, n / d * count d) = 24

private theorem bounded_order (n : ℕ) (count : ℕ → ℕ)
    (order : 1 < n) (fixed : 0 < count 1) (full : 0 < count n)
    (balance : FrameBalance n count) : n ≤ 23 := by
  have subset : ({1, n} : Finset ℕ) ⊆ n.divisors := by
    simp [Finset.insert_subset_iff, Nat.mem_divisors, show n ≠ 0 by omega]
  have mass := Finset.sum_le_sum_of_subset (f := fun d => d * count d) subset
  rw [balance.1, Finset.sum_pair (show 1 ≠ n by omega), one_mul] at mass
  have covers := Nat.le_mul_of_pos_right n full
  omega

private theorem mixed_order_candidates (n p q : ℕ) (hp : p.Prime) (hq : q.Prime)
    (ordered : p < q) (fiveOrMore : 1 < n) (limit : n ≤ 23)
    (dp : p ∣ n) (dq : q ∣ n) :
    n = 6 ∨ n = 10 ∨ n = 12 ∨ n = 14 ∨ n = 15 ∨ n = 18 ∨
      n = 20 ∨ n = 21 ∨ n = 22 := by
  have coprime := (Nat.coprime_primes hp hq).2 (ne_of_lt ordered)
  have product := coprime.mul_dvd_of_dvd_of_dvd dp dq
  have pLower : 2 ≤ p := hp.two_le
  have qLower : 3 ≤ q := by omega
  have productLimit : p * q ≤ 23 := (Nat.le_of_dvd (by omega) product).trans limit
  have qUpper : q ≤ 11 := by
    have h := Nat.mul_le_mul_right q pLower
    omega
  have pUpper : p ≤ 4 := by
    by_contra! h
    have six : 6 ≤ q := by omega
    have tooMany := Nat.mul_le_mul (show 5 ≤ p by omega) six
    omega
  obtain ⟨multiple, rfl⟩ := product
  have multipleLower : 0 < multiple := by
    by_contra! h
    simp [show multiple = 0 by omega] at fiveOrMore
  have multipleUpper : multiple ≤ 3 := by
    by_contra! h
    have hprod := Nat.mul_le_mul pLower qLower
    have tooMany := Nat.mul_le_mul hprod (show 4 ≤ multiple by omega)
    omega
  interval_cases p <;> interval_cases q <;> interval_cases multiple <;>
    norm_num [Nat.prime_def_lt] at hp <;> norm_num [Nat.prime_def_lt] at hq <;>
    norm_num at ordered <;> norm_num at limit <;> norm_num

/-- Even without assuming a squarefree order, the two budgets leave
    only the three uniform mixed-prime frames. -/
theorem all_mixed_prime_frames (n p q : ℕ) (count : ℕ → ℕ)
    (hp : p.Prime) (hq : q.Prime) (ordered : p < q) (order : 1 < n)
    (dp : p ∣ n) (dq : q ∣ n) (fixed : 0 < count 1) (full : 0 < count n)
    (balance : FrameBalance n count) :
    (n = 6 ∧ count 1 = 2 ∧ count 2 = 2 ∧ count 3 = 2 ∧ count 6 = 2) ∨
    (n = 14 ∧ count 1 = 1 ∧ count 2 = 1 ∧ count 7 = 1 ∧ count 14 = 1) ∨
    (n = 15 ∧ count 1 = 1 ∧ count 3 = 1 ∧ count 5 = 1 ∧ count 15 = 1) := by
  have limit := bounded_order n count order fixed full balance
  obtain ⟨strands, reciprocal⟩ := balance
  have positiveCases := (mixed_order_candidates n p q hp hq ordered order limit dp dq)
  rcases positiveCases with (rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl)
  · have divisors : (6 : ℕ).divisors = {1, 2, 3, 6} := by decide
    rw [divisors] at strands reciprocal
    norm_num [Finset.sum_insert] at strands reciprocal ⊢
    have shape := mixed_prime_shapes 2 3 (count 1) (count 2) (count 3) (count 6)
      (by decide) (by decide) (by decide) fixed full ⟨by omega, by omega⟩
    simpa using shape
  · have divisors : (10 : ℕ).divisors = {1, 2, 5, 10} := by decide
    rw [divisors] at strands reciprocal
    norm_num [Finset.sum_insert] at strands reciprocal ⊢
    have shape := mixed_prime_shapes 2 5 (count 1) (count 2) (count 5) (count 10)
      (by decide) (by decide) (by decide) fixed full ⟨by omega, by omega⟩
    simp at shape
  · have divisors : (12 : ℕ).divisors = {1, 2, 3, 4, 6, 12} := by decide
    rw [divisors] at strands reciprocal
    norm_num [Finset.sum_insert] at strands reciprocal ⊢
    have endpoints : count 1 = 1 ∧ count 12 = 1 := by omega
    rw [endpoints.1, endpoints.2] at strands reciprocal
    have pair : count 2 + count 6 = 1 := by omega
    have middle : count 3 + count 4 = 2 := by omega
    omega
  · have divisors : (14 : ℕ).divisors = {1, 2, 7, 14} := by decide
    rw [divisors] at strands reciprocal
    norm_num [Finset.sum_insert] at strands reciprocal ⊢
    omega
  · have divisors : (15 : ℕ).divisors = {1, 3, 5, 15} := by decide
    rw [divisors] at strands reciprocal
    norm_num [Finset.sum_insert] at strands reciprocal ⊢
    omega
  · have divisors : (18 : ℕ).divisors = {1, 2, 3, 6, 9, 18} := by decide
    rw [divisors] at strands reciprocal
    norm_num [Finset.sum_insert] at strands reciprocal ⊢
    have endpoints : count 1 = 1 ∧ count 18 = 1 := by omega
    rw [endpoints.1, endpoints.2] at strands reciprocal
    omega
  · have divisors : (20 : ℕ).divisors = {1, 2, 4, 5, 10, 20} := by decide
    rw [divisors] at strands reciprocal
    norm_num [Finset.sum_insert] at strands reciprocal ⊢
    omega
  · have divisors : (21 : ℕ).divisors = {1, 3, 7, 21} := by decide
    rw [divisors] at strands reciprocal
    norm_num [Finset.sum_insert] at strands reciprocal ⊢
    omega
  · have divisors : (22 : ℕ).divisors = {1, 2, 11, 22} := by decide
    rw [divisors] at strands reciprocal
    norm_num [Finset.sum_insert] at strands reciprocal ⊢
    omega

theorem maximal_mixed_dimension (n p q : ℕ) (count : ℕ → ℕ)
    (hp : p.Prime) (hq : q.Prime) (ordered : p < q) (order : 1 < n)
    (dp : p ∣ n) (dq : q ∣ n) (fixed : 0 < count 1) (full : 0 < count n)
    (balance : FrameBalance n count) :
    count 1 + 2 ≤ 4 ∧ (count 1 + 2 = 4 ↔ n = 6) := by
  rcases all_mixed_prime_frames n p q count hp hq ordered order dp dq fixed full balance with
    (⟨rfl, h, _⟩ | ⟨rfl, h, _⟩ | ⟨rfl, h, _⟩) <;> simp [h]

end FourDStrings.MixedPrimeFrames
