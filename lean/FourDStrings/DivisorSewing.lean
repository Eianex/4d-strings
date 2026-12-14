module

public import Mathlib.Data.Fintype.Prod
public import Mathlib.Data.Fintype.Sets
public import Mathlib.LinearAlgebra.Matrix.Rank
import Mathlib.Tactic.NormNum

@[expose] public section

namespace FourDStrings.DivisorSewing

/-- In the shear on `(ℤ/N)²`, the element with exponent `k = N/d` fixes a
pair exactly when its second coordinate is a multiple of `d`. -/
theorem shear_fixed_iff (d k y : Nat) (positive : 0 < k) :
    d * k ∣ k * y ↔ d ∣ y := by
  rw [Nat.mul_comm k y, Nat.mul_dvd_mul_iff_right positive]

/-- Parameterize a fixed point by its first coordinate and the quotient of
its second coordinate by the order of the subgroup. -/
def fixedPointsEquiv (d k : Nat) (hd : 0 < d) (hk : 0 < k) :
    {p : Fin (d * k) × Fin (d * k) // d * k ∣ k * p.2.val} ≃ Fin (d * k) × Fin k where
  toFun p := (p.val.1, ⟨p.val.2.val / d, Nat.div_lt_of_lt_mul p.val.2.isLt⟩)
  invFun p := ⟨(p.1, ⟨d * p.2.val, Nat.mul_lt_mul_of_pos_left p.2.isLt hd⟩),
    (shear_fixed_iff d k (d * p.2.val) hk).2 ⟨p.2.val, rfl⟩⟩
  left_inv p := by
    apply Subtype.ext
    apply Prod.ext
    · rfl
    · apply Fin.ext
      exact (Nat.mul_comm d _).trans
        (Nat.div_mul_cancel ((shear_fixed_iff d k p.val.2.val hk).1 p.property))
  right_inv p := by
    apply Prod.ext
    · rfl
    · apply Fin.ext
      exact Nat.mul_div_right p.2.val hd

theorem fixed_point_count (d k : Nat) (hd : 0 < d) (hk : 0 < k) :
    Fintype.card {p : Fin (d * k) × Fin (d * k) // d * k ∣ k * p.2.val} = d * k * k := by
  rw [Fintype.card_congr (fixedPointsEquiv d k hd hk), Fintype.card_prod,
    Fintype.card_fin, Fintype.card_fin]

def divisor (i : Fin 4) : Nat := ([1, 2, 3, 6] : List Nat).get i

/-- Joint weights for two handles with subgroups of the specified orders. -/
def sewing : Matrix (Fin 4) (Fin 4) ℚ :=
  fun i j => 1 / (Nat.lcm (divisor i) (divisor j) : ℚ)

theorem sewing_determinant : sewing.det = 1 / 324 := by
  rw [Matrix.det_succ_row_zero]
  simp only [Fin.sum_univ_succ, Fin.sum_univ_zero, Matrix.det_fin_three, Matrix.submatrix_apply]
  unfold sewing divisor
  decide +kernel

/-- Any sewing factorization through a common neck space needs at least four
independent basis states. This remains true over complex coefficients. -/
theorem sewing_requires_four_states {K : Type*} [Field K] [CharZero K] {states : Nat}
    (outgoing : Matrix (Fin 4) (Fin states) K) (incoming : Matrix (Fin states) (Fin 4) K)
    (factorization : outgoing * incoming = (Rat.castHom K).mapMatrix sewing) : 4 ≤ states := by
  have determinant : ((Rat.castHom K).mapMatrix sewing).det ≠ 0 := by
    rw [← RingHom.map_det, sewing_determinant]
    simp
  have rank : ((Rat.castHom K).mapMatrix sewing).rank = 4 := by
    simpa using Matrix.rank_of_det_ne_zero determinant
  calc
    4 = (outgoing * incoming).rank := by rw [factorization, rank]
    _ ≤ outgoing.rank := Matrix.rank_mul_le_left outgoing incoming
    _ ≤ states := Matrix.rank_le_width outgoing

/-- Orbit counts by stabilizer order and their fixed-point profile |S|/d. -/
def HasDivisorProfile (countOne countTwo countThree countSix size : Nat) : Prop :=
  6 * countOne + 3 * countTwo + 2 * countThree + countSix = size ∧
  2 * (3 * countTwo + countSix) = size ∧
  3 * (2 * countThree + countSix) = size ∧
  6 * countSix = size

theorem orbit_profile_solution : HasDivisorProfile 2 4 3 6 36 := by
  norm_num [HasDivisorProfile]

theorem orbit_profile_multiple {countOne countTwo countThree countSix size : Nat}
    (profile : HasDivisorProfile countOne countTwo countThree countSix size) :
    ∃ copies : Nat, countOne = 2 * copies ∧ countTwo = 4 * copies ∧
      countThree = 3 * copies ∧ countSix = 6 * copies ∧ size = 36 * copies := by
  obtain ⟨ordOne, ordTwo, ordThree, ordSix⟩ := profile
  refine ⟨countSix / 6, ?_, ?_, ?_, ?_, ?_⟩ <;> omega

theorem orbit_profile_minimum {countOne countTwo countThree countSix size : Nat}
    (profile : HasDivisorProfile countOne countTwo countThree countSix size)
    (nonempty : 0 < size) :
    36 ≤ size ∧ 15 ≤ countOne + countTwo + countThree + countSix := by
  obtain ⟨copies, rfl, rfl, rfl, rfl, rfl⟩ := orbit_profile_multiple profile
  omega

end FourDStrings.DivisorSewing
