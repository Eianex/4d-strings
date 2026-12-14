module

public import Mathlib.Data.ZMod.Basic
public import Mathlib.Analysis.Complex.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Tactic.NormNum

@[expose] public section

namespace FourDStrings.CubicDeformation

/-- Coefficient equations for a square in the span of the directional derivatives
    of 2 ∑ xᵢ³ + t ∑ xᵢ² xᵢ₊₁ force the linear form to vanish. -/
theorem loop_cubic_square_obstruction {K : Type*} [Field K] [CharZero K]
    (t : K) (nonzero : t ≠ 0) (v a : ZMod 5 → K)
    (diag : ∀ i, 6 * v i + t * v (i + 1) = a i ^ 2)
    (edge : ∀ i, 2 * t * v i = 2 * a i * a (i + 1))
    (off : ∀ i, a (i - 1) * a (i + 1) = 0) :
    a = 0 := by
  have twoT : 2 * t ≠ 0 := mul_ne_zero (by norm_num) nonzero
  have vzero : ∀ i, v i = 0 := by
    intro i
    by_contra ht
    have right : a (i + 1) ≠ 0 := by
      intro h
      have e := edge i
      rw [h, mul_zero] at e
      exact mul_ne_zero twoT ht e
    have prev : a (i - 1) = 0 := (mul_eq_zero.mp (off i)).resolve_right right
    have ep := edge (i - 1)
    rw [prev, mul_zero, zero_mul] at ep
    have prevV : v (i - 1) = 0 := (mul_eq_zero.mp ep).resolve_left twoT
    have d := diag (i - 1)
    rw [sub_add_cancel, prevV, prev, mul_zero, zero_add, zero_pow (by decide)] at d
    exact mul_ne_zero nonzero ht d
  ext i
  have d := diag i
  rw [vzero, vzero, mul_zero, mul_zero, zero_add] at d
  rw [pow_two] at d
  exact (mul_eq_zero.mp d.symm).elim id id

/-- The derivative at a maximal coordinate is nonzero for |t| < 2.
    Setting some neighboring coordinates to zero gives the same estimate
    on every coordinate restriction. -/
theorem loop_cubic_max_derivative (t x prev next : ℂ)
    (coupling : ‖t‖ < 2) (hx : x ≠ 0)
    (left : ‖prev‖ ≤ ‖x‖) (right : ‖next‖ ≤ ‖x‖) :
    6 * x ^ 2 + t * (2 * x * next + prev ^ 2) ≠ 0 := by
  have px : 0 < ‖x‖ := norm_pos_iff.mpr hx
  have bound : ‖2 * x * next + prev ^ 2‖ ≤ 3 * ‖x‖ ^ 2 := by
    calc
      _ ≤ ‖2 * x * next‖ + ‖prev ^ 2‖ := norm_add_le _ _
      _ = 2 * ‖x‖ * ‖next‖ + ‖prev‖ ^ 2 := by
        rw [norm_mul, norm_mul, norm_pow]
        norm_num
      _ ≤ _ := by
        nlinarith only [mul_nonneg (norm_nonneg prev) (sub_nonneg.mpr left),
          mul_nonneg (norm_nonneg x) (sub_nonneg.mpr left),
          mul_nonneg (norm_nonneg x) (sub_nonneg.mpr right)]
  have strict : ‖t * (2 * x * next + prev ^ 2)‖ < ‖6 * x ^ 2‖ := by
    rw [norm_mul, norm_mul, norm_pow]
    norm_num
    calc
      _ ≤ ‖t‖ * (3 * ‖x‖ ^ 2) := mul_le_mul_of_nonneg_left bound (norm_nonneg t)
      _ < 2 * (3 * ‖x‖ ^ 2) := mul_lt_mul_of_pos_right coupling (by positivity)
      _ = _ := by ring
  intro zero
  have opposite : 6 * x ^ 2 = -(t * (2 * x * next + prev ^ 2)) := eq_neg_of_add_eq_zero_left zero
  exact (ne_of_lt strict) (by rw [opposite, norm_neg])

end FourDStrings.CubicDeformation
