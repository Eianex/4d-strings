module

public import Mathlib.Algebra.Order.Field.Rat
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.IntervalCases
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring

@[expose] public section

/-!
# Affine star diagrams: 1/p + 1/q + 1/r = 1

See `notes/niemeier-e6-z6ii.md` §3j. A star-shaped Dynkin diagram T(p,q,r) (three arms with
p, q, r nodes counting the centre) is affine exactly when 1/p + 1/q + 1/r = 1 (standard; e.g.
Kac, *Infinite-dimensional Lie algebras*, ch. 4 and §8). The solutions are the extended diagrams
of E6 = T(3,3,3), E7 = T(2,4,4) and E8 = T(2,3,6). The centre of T(2,3,6) is the only node of
mark 6 in any extended Dynkin diagram, which is why only E8 has an order-6 automorphism with a
semisimple fixed algebra (SU(2) × SU(3) × SU(6), the three arms).

Here we prove the arithmetic: the three solutions, and that (2,3,6) is the only one with
pairwise distinct arms, i.e. the owner's 1/2 + 1/3 + 1/6 = 1. Multiplying out, the equation is
pq + qr + rp = pqr over ℕ.
-/

namespace FourDStrings.AffineStars

/-- The three affine stars, cleared of denominators. -/
theorem affine_star (p q r : ℕ) (hp : 2 ≤ p) (hpq : p ≤ q) (hqr : q ≤ r)
    (h : p * q + q * r + r * p = p * q * r) :
    (p, q, r) = (3, 3, 3) ∨ (p, q, r) = (2, 4, 4) ∨ (p, q, r) = (2, 3, 6) := by
  have hq0 : 0 < q * r := Nat.mul_pos (by omega) (by omega)
  have h1 : p * q ≤ q * r := by nlinarith
  have h2 : r * p ≤ q * r := by nlinarith
  have hp3 : p ≤ 3 := by
    by_contra hc
    have : 4 * (q * r) ≤ p * q * r := by
      have : 4 ≤ p := by omega
      calc 4 * (q * r) ≤ p * (q * r) := Nat.mul_le_mul_right _ this
        _ = p * q * r := by ring
    omega
  interval_cases p
  · -- p = 2: q r = 2 q + 2 r ≤ 4 r, so q ≤ 4
    have hq4 : q ≤ 4 := by
      by_contra hc
      have : 5 * r ≤ q * r := Nat.mul_le_mul_right _ (by omega)
      nlinarith
    interval_cases q <;> norm_num <;> omega
  · -- p = 3: 2 q r = 3 q + 3 r ≤ 6 r, so q ≤ 3
    have hq3 : q ≤ 3 := by
      by_contra hc
      have : 4 * r ≤ q * r := Nat.mul_le_mul_right _ (by omega)
      nlinarith
    interval_cases q
    norm_num
    omega

/-- Pairwise distinct arms force T(2,3,6), the affine E8 diagram. -/
theorem distinct_arms (p q r : ℕ) (hp : 2 ≤ p) (hpq : p < q) (hqr : q < r)
    (h : p * q + q * r + r * p = p * q * r) : (p, q, r) = (2, 3, 6) := by
  rcases affine_star p q r hp hpq.le hqr.le h with h' | h' | h' <;>
    simp only [Prod.mk.injEq] at h' ⊢ <;> omega

/-- The rational form for (2,3,6): the owner's identity. -/
theorem half_third_sixth : (1 / 2 + 1 / 3 + 1 / 6 : ℚ) = 1 := by norm_num

/-- Marks (highest-root coefficients) of E8 in Bourbaki order 1..8 and of E6: the largest mark
is 6 for E8 (node 4, the trivalent node) and 3 for E6. Data from Bourbaki, Planches. -/
def marksE8 : List ℕ := [2, 3, 4, 6, 5, 4, 3, 2]
def marksE6 : List ℕ := [1, 2, 2, 3, 2, 1]

theorem e8_has_mark_six : 6 ∈ marksE8 := by decide
theorem e6_marks_le_three : ∀ a ∈ marksE6, a ≤ 3 := by decide

end FourDStrings.AffineStars
