module

public import Mathlib.Algebra.Order.Field.Rat
import Mathlib.Tactic.Linarith

@[expose] public section

namespace FourDStrings.CycleColour

/-- After sorting, the first j entries lie at least j/c below the next.
Moving the new entry away from their mean cannot lower the variance.
Here s is the old sum, q the old sum of squares, x the next entry,
and b a lower bound for the old centred sum of squares. -/
theorem extend (s q x b j d : ℚ) (hj : 0 < j) (hd : 0 ≤ d)
    (old : j * q - s^2 ≥ j * b) (gap : j * x - s ≥ d) :
    j * ((j+1) * (q+x^2) - (s+x)^2) ≥ j * (j+1) * b + d^2 := by
  have h := mul_nonneg (sub_nonneg.mpr old) (show 0 ≤ j + 1 by linarith)
  have h' := mul_nonneg (sub_nonneg.mpr gap) (show 0 ≤ j*x-s+d by linarith)
  linarith

/-- Two length-six cycles, two triples and at least one unused pair.
x and y are selected on a singleton and another singleton or pair.
Their integral difference is assumed nonzero. -/
theorem gap (x y rest : ℚ) (charged : 1 ≤ (x-y)^2)
    (unused : 2*(35/72) + 2*(2/9) + 1/8 ≤ rest) :
    49/24 ≤ x^2 + y^2 + rest := by
  nlinarith [sq_nonneg (x+y)]

theorem next_shell (n : ℤ) (h : (49:ℚ)/24 ≤ 2 + (n:ℚ)/3) :
    (7:ℚ)/3 ≤ 2 + (n:ℚ)/3 := by
  have hpos : (0:ℚ) < n := by linarith
  have hi : (0:ℤ) < n := by exact_mod_cast hpos
  have hi' : (1:ℚ) ≤ n := by exact_mod_cast (show (1:ℤ) ≤ n by omega)
  linarith

/-- Among three isolated positions on a six-cycle two have difference
neither zero nor three modulo six. -/
theorem isolated_pair (a b c : ℤ) (ha : 0 ≤ a) (hab : a < b) (hbc : b < c)
    (hc : c < 6) : (b-a) % 3 ≠ 0 ∨ (c-a) % 3 ≠ 0 := by
  omega

/-- Charges in sixths with a common non-self-inverse residue cannot pair. -/
theorem unpaired (d m n : ℤ) (hd : d % 3 ≠ 0) :
    6*m + d ≠ -(6*n + d) := by
  omega

end FourDStrings.CycleColour
