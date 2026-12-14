module

public import FourDStrings.HeteroticSixA
import Mathlib.Tactic.NormNum

@[expose] public section

open scoped BigOperators

namespace FourDStrings.HeteroticTorusPhases

/-- Twice the modular S matrix in the O,V,S,C order. -/
def doubledSpinS : Fin 4 → Fin 4 → ℤ :=
  ![![1, 1, 1, 1], ![1, 1, -1, -1], ![1, -1, 1, -1], ![1, -1, -1, 1]]

def gsoVector : Fin 4 → ℤ := ![0, 1, -1, 0]

theorem gso_s_invariant :
    ∀ j : Fin 4, (∑ i, gsoVector i * doubledSpinS i j) = 2 * gsoVector j := by
  decide +kernel

/-- Modular T eigenvalues of spin characters in units of one sixth of
    a turn. The gauge character contributes a common two units. -/
def spinTCoefficient : Fin 4 → ℤ := ![-1, 2, 2, 2]

theorem gso_t_cancels_gauge :
    ∀ j : Fin 4, gsoVector j ≠ 0 → (2 - spinTCoefficient j) % 6 = 0 := by
  decide +kernel

/-- Changing representatives a and b by multiples of six produces
    a relative phase exp(πi n), with V²-v²=1 and this n. -/
theorem relative_phase_periodic (a b m n : ℤ) :
    (6 * n * a - 6 * m * b - 36 * m * n) % 2 = 0 := by
  have multiple : 2 * (3 * n * a - 3 * m * b - 18 * m * n) =
      6 * n * a - 6 * m * b - 36 * m * n := by grind
  rw [← multiple]
  simp

/-- Reflection in (−1,1,1,1)/2 fixes the geometric twist numerator. -/
def doubledTrialityNormal : Fin 4 → ℤ := ![-1, 1, 1, 1]

theorem triality_fixes_twist :
    HeteroticSixA.inner doubledTrialityNormal HeteroticSixA.twist = 0 := by decide +kernel

end FourDStrings.HeteroticTorusPhases
