module

public import Mathlib.Algebra.Order.Field.Rat
public import Mathlib.LinearAlgebra.Matrix.Notation
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum

@[expose] public section

namespace FourDStrings.HeteroticMirrorCubic

/-- Sums of quantized Q, Q^3, and Q in one SO(10) vector weight of each
    E6 multiplet. Charges in the enumeration are in sixths. -/
def linearAnomaly (w₁ w₂ w₃ w₆ : ℚ) : ℚ :=
  -162 * w₁ - 81 * w₂ + 18 * w₃ + 225 * w₆

def cubicAnomaly (w₁ w₂ w₃ w₆ : ℚ) : ℚ :=
  -40824 * w₁ - 729 * w₂ + 20088 * w₃ + 21465 * w₆

def mixedE6Anomaly (w₁ w₂ w₃ w₆ : ℚ) : ℚ :=
  -6 * w₁ - 3 * w₂ + 0 * w₃ + 9 * w₆

theorem unweighted_anomalies :
    linearAnomaly 1 1 1 1 = 0 ∧ cubicAnomaly 1 1 1 1 = 0 ∧
      mixedE6Anomaly 1 1 1 1 = 0 := by
  norm_num [linearAnomaly, cubicAnomaly, mixedE6Anomaly]

/-- A common reweighting within each order preserves all three anomaly sums
    only if it is the same in all four orders. -/
theorem equal_weights_of_anomaly_cancellation (w₁ w₂ w₃ w₆ : ℚ)
    (linearZero : linearAnomaly w₁ w₂ w₃ w₆ = 0)
    (cubicZero : cubicAnomaly w₁ w₂ w₃ w₆ = 0)
    (mixedZero : mixedE6Anomaly w₁ w₂ w₃ w₆ = 0) :
    w₁ = w₆ ∧ w₂ = w₆ ∧ w₃ = w₆ := by
  unfold linearAnomaly at linearZero
  unfold cubicAnomaly at cubicZero
  unfold mixedE6Anomaly at mixedZero
  exact ⟨by linarith, by linarith, by linarith⟩

theorem reciprocal_weights_leave_mixed_anomaly :
    mixedE6Anomaly 1 (1 / 2) (1 / 3) (1 / 6) = -6 := by
  norm_num [mixedE6Anomaly]

/-- In doubled SO(10) charge units, a vector and two same-chirality
    spinor weights can be chosen to sum to zero. -/
def vectorWeight : Fin 5 → ℤ := ![2, 0, 0, 0, 0]

def evenSpinWeight : Fin 2 → Fin 5 → ℤ :=
  ![![-1, -1, 1, 1, 1], ![-1, 1, -1, -1, -1]]

def oddSpinWeight : Fin 2 → Fin 5 → ℤ :=
  ![![-1, 1, 1, 1, 1], ![-1, -1, -1, -1, -1]]

theorem so10_gauge_factor :
    (∀ i, vectorWeight i + evenSpinWeight 0 i + evenSpinWeight 1 i = 0) ∧
      (∀ i, vectorWeight i + oddSpinWeight 0 i + oddSpinWeight 1 i = 0) := by
  decide +kernel

theorem heterotic_left_weights :
    (1 / 2 : ℚ) + 1 / 2 = 1 ∧ (3 / 8 : ℚ) + 5 / 8 = 1 := by norm_num

end FourDStrings.HeteroticMirrorCubic
