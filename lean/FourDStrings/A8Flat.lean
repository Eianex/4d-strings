module

import Mathlib.Tactic.Linarith

@[expose] public section

namespace FourDStrings.A8Flat

/-- Three times the squared length of a sum of the four singlet charges.
Across the bipartition (a,c) versus (b,d) each inner product is -2/3. -/
def tripleNorm (a b c d : ℤ) : ℤ :=
  6 * (a^2 + b^2 + c^2 + d^2) - 4 * (a+c) * (b+d)

private theorem square_bound (n : ℤ) : n ≤ n^2 := by
  by_cases h : n ≤ 0
  · nlinarith [sq_nonneg n]
  · have h' : 1 ≤ n := by omega
    nlinarith

/-- A source with at least two insertions needs more than the massless
left-moving budget (three times squared norm at most six). -/
theorem source_gap (a b c d : ℤ) (deg : 2 ≤ a+b+c+d) :
    8 ≤ tripleNorm a b c d := by
  unfold tripleNorm
  by_cases h : a+b+c+d ≤ 3
  · have t : 0 ≤ (a+b+c+d-2)*(3-(a+b+c+d)) :=
      mul_nonneg (by omega) (by omega)
    nlinarith [square_bound a, square_bound b, square_bound c, square_bound d,
      sq_nonneg (a+c-b-d)]
  · have h' : 4 ≤ a+b+c+d := by omega
    nlinarith [sq_nonneg (a-c), sq_nonneg (b-d), sq_nonneg (a+c-b-d),
      mul_nonneg (show 0 ≤ a+b+c+d-4 by omega) (show 0 ≤ a+b+c+d+4 by omega)]

theorem saturated : tripleNorm 1 1 0 0 = 8 := by decide

end FourDStrings.A8Flat
