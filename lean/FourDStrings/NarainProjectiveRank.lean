module

public import Mathlib.Data.Nat.Prime.Pow
public import Mathlib.LinearAlgebra.Determinant
public import Mathlib.GroupTheory.OrderOfElement

@[expose] public section

namespace FourDStrings.NarainProjectiveRank

section
variable {K W : Type*} [Field K] [AddCommGroup W] [Module K W]

/-- A projective pair with primitive cubic commutator acts in dimension divisible by three. -/
theorem cubic_commutator_dvd_finrank
    (X Y : W ≃ₗ[K] W) (ω : K) (primitive : orderOf ω = 3)
    (commute : X.toLinearMap.comp Y.toLinearMap =
      ω • Y.toLinearMap.comp X.toLinearMap) :
    3 ∣ Module.finrank K W := by
  have detEq := congrArg LinearMap.det commute
  rw [LinearMap.det_smul, LinearMap.det_comp, LinearMap.det_comp, mul_comm
    (LinearMap.det X.toLinearMap) (LinearMap.det Y.toLinearMap)] at detEq
  have nonzero : LinearMap.det Y.toLinearMap * LinearMap.det X.toLinearMap ≠ 0 :=
    mul_ne_zero Y.isUnit_det'.ne_zero X.isUnit_det'.ne_zero
  have powEq : ω ^ Module.finrank K W = 1 := by
    exact mul_right_cancel₀ nonzero (detEq.symm.trans (one_mul _).symm)
  rw [← primitive]
  exact orderOf_dvd_iff_pow_eq_one.mpr powEq

end


abbrev Angles := ℕ × ℕ × ℕ

/-- Angles of one chirality, in sixths and in sorted order. -/
def supersymmetricAngles : List Angles :=
  ((List.range 6).flatMap fun a =>
    (List.range 6).flatMap fun b =>
      (List.range 6).map fun c => (a, b, c)).filter
        fun (a, b, c) => a ≤ b ∧ b ≤ c ∧ (a + b + c) % 6 = 0

def ageSixths (angles : Angles) (power : ℕ) : ℕ :=
  (power * angles.1) % 6 + (power * angles.2.1) % 6 + (power * angles.2.2) % 6

def planeSumSixths (angle : ℕ) : ℕ := angle + (2 * angle) % 6 + (3 * angle) % 6

/-- Each precursor has charge one. No plane can already exceed its sphere charge. -/
def allowedAngles : List Angles :=
  supersymmetricAngles.filter fun (a, b, c) =>
    ([1, 2, 3].all fun k => ageSixths (a, b, c) k ≤ 6) &&
      ([a, b, c].all fun t => planeSumSixths t ≤ 6)

theorem allowed_angle_classification :
    allowedAngles = [(0, 0, 0), (0, 2, 4), (0, 3, 3), (1, 1, 4), (1, 2, 3)] := by
  decide +kernel

/-- Number of complex planes rotated by the square of the generator. -/
def orderThreePlanes (angles : Angles) : ℕ :=
  ([angles.1, angles.2.1, angles.2.2].filter fun t => (2 * t) % 6 ≠ 0).length

theorem order_three_plane_counts :
    allowedAngles.map orderThreePlanes = [0, 2, 0, 3, 2] := by decide +kernel

theorem square_divisor_bound (planes cutoff groundDim : ℕ)
    (divides : groundDim ^ 2 ∣ 3 ^ planes) (bound : planes ≤ 2 * cutoff + 1) :
    groundDim ≤ 3 ^ cutoff := by
  have hd : groundDim ∣ 3 ^ planes := by
    exact (dvd_pow_self groundDim (by decide : 2 ≠ 0)).trans divides
  obtain ⟨k, _, rfl⟩ := (Nat.dvd_prime_pow (by decide : Nat.Prime 3)).mp hd
  rw [← pow_mul] at divides
  have exponentBound := (Nat.pow_dvd_pow_iff_le_right (by decide : 1 < 3)).mp divides
  exact Nat.pow_le_pow_right (by decide) (by omega)

/-- Outside the pair of three-plane chiral twists, the NS leg supplies at most nine states.
    If one chirality has no order-three rotation, it may supply three fermion choices. -/
theorem order_three_ns_bound (left right groundDim : ℕ)
    (leftBound : left ≤ 3) (rightBound : right ≤ 3) (notBothThree : left + right < 6)
    (divides : groundDim ^ 2 ∣ 3 ^ (left + right)) :
    (if left = 0 ∨ right = 0 then 3 else 1) * groundDim ≤ 9 := by
  split_ifs with fixed
  · have planes : left + right ≤ 2 * 1 + 1 := by omega
    have low := square_divisor_bound (left + right) 1 groundDim divides planes
    omega
  · have low := square_divisor_bound (left + right) 2 groundDim divides (by omega)
    simpa using low

end FourDStrings.NarainProjectiveRank
