module

public import FourDStrings.HeteroticRightCharges
public import Mathlib.Algebra.Group.Basic
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring

@[expose] public section

namespace FourDStrings.MixedOrderDimension

/-- All three massless vertices have the same formula for the active-plane charge
    difference, irrespective of which leg is NS. Charge conservation is impossible. -/
theorem faithful_chirality_forbids_sphere (difference : Fin 3 → ℤ)
    (value : ∀ k, difference k = 2 * HeteroticRightCharges.step k - 6) :
    difference 0 + difference 1 + difference 2 ≠ 0 := by
  have total := HeteroticRightCharges.three_sector_h_charge_obstruction
    (difference 0) (difference 1) (difference 2) (value 0) (value 1) (value 2)
  omega

/-- Active-plane H-charge difference in sixths for a hypermultiplet.
    At zero twist the scalar can be polarized in either active plane, and
    the corresponding Ramond weights have opposite active signs. -/
def hyperDifference (k : Fin 6) (difference : ℤ) : Prop :=
  if k.val = 0 then difference = -6 ∨ difference = 6
  else difference = 2 * (k.val : ℤ) - 6

private theorem hyperDifference_mod_twelve (k : Fin 6) (difference : ℤ)
    (h : hyperDifference k difference) : (difference - 2 * (k.val : ℤ)) % 12 = 6 := by
  unfold hyperDifference at h
  split at h
  · rcases h with h | h <;> omega
  · omega

/-- Three hyper legs leave a half-turn H-charge residue in any closed
    product of sixth-turn right rotations. -/
theorem three_hypers_forbid_sphere (a b c : Fin 6) (x y z : ℤ)
    (productOne : (a.val + b.val + c.val) % 6 = 0)
    (hx : hyperDifference a x) (hy : hyperDifference b y) (hz : hyperDifference c z) :
    (x + y + z) % 12 = 6 := by
  have ha := hyperDifference_mod_twelve a x hx
  have hb := hyperDifference_mod_twelve b y hy
  have hc := hyperDifference_mod_twelve c z hz
  omega

/-- The images of the order-three and order-two legs need not have
    their original orders. This is the full mixed-order list in C6. -/
theorem mixed_right_rotation_triples (a b c : Fin 6) :
    (3 * b.val) % 6 = 0 → (2 * c.val) % 6 = 0 → (a.val + b.val + c.val) % 6 = 0 →
    (a, b, c) = (0, 0, 0) ∨ (a, b, c) = (3, 0, 3) ∨
    (a, b, c) = (4, 2, 0) ∨ (a, b, c) = (1, 2, 3) ∨
    (a, b, c) = (2, 4, 0) ∨ (a, b, c) = (5, 4, 3) := by
  revert a b c
  decide +kernel

/-- Replacing the order-two hyper leg by an untwisted vector of
    zero active-plane difference removes this obstruction. -/
theorem untwisted_vector_allows_mixed_h_charge :
    hyperDifference 2 (-2) ∧ hyperDifference 4 2 ∧ ((-2 : ℤ) + 2 + 0 = 0) := by
  norm_num [hyperDifference]

/-- The nonzero primary discriminant exponents are bounded by the fixed
    rank two. Both mobile quotient orders are squares. -/
theorem discriminants_in_signature_five (twoPower threePower : ℕ)
    (twoSize : 0 < twoPower ∧ twoPower ≤ 2)
    (threeSize : 0 < threePower ∧ threePower ≤ 2)
    (squareTwo : (4 - twoPower) % 2 = 0)
    (squareThree : (2 - threePower) % 2 = 0) :
    twoPower = 2 ∧ threePower = 2 ∧ 2 ^ twoPower * 3 ^ threePower = 36 := by
  have h₂ : twoPower = 2 := by omega
  have h₃ : threePower = 2 := by omega
  norm_num [h₂, h₃]

def binaryNorm (a b c x y : ℤ) : ℤ := a * x ^ 2 + 2 * b * x * y + c * y ^ 2

theorem isotropic_binary (a b c d : ℤ) (determinant : a * c - b ^ 2 = -(d ^ 2)) :
    ∃ x y : ℤ, (x ≠ 0 ∨ y ≠ 0) ∧ binaryNorm a b c x y = 0 := by
  by_cases aZero : a = 0
  · exact ⟨1, 0, Or.inl (by decide), by simp [binaryNorm, aZero]⟩
  · refine ⟨d - b, a, Or.inr aZero, ?_⟩
    unfold binaryNorm
    linear_combination a * determinant

/-- Divide a null vector by three until its reduction modulo three is nonzero. -/
theorem isotropic_not_divisible_by_three (a b c d : ℤ)
    (determinant : a * c - b ^ 2 = -(d ^ 2)) :
    ∃ x y : ℤ, ¬ ((3 : ℤ) ∣ x ∧ (3 : ℤ) ∣ y) ∧ binaryNorm a b c x y = 0 := by
  classical
  let HasVector (n : ℕ) :=
    ∃ x y : ℤ, x.natAbs + y.natAbs = n ∧ (x ≠ 0 ∨ y ≠ 0) ∧ binaryNorm a b c x y = 0
  have existsVector : ∃ n, HasVector n := by
    obtain ⟨x, y, nonzero, normZero⟩ := isotropic_binary a b c d determinant
    exact ⟨_, x, y, rfl, nonzero, normZero⟩
  obtain ⟨x, y, minimalSize, nonzero, normZero⟩ := Nat.find_spec existsVector
  refine ⟨x, y, ?_, normZero⟩
  rintro ⟨⟨u, rfl⟩, ⟨v, rfl⟩⟩
  have uvNorm : binaryNorm a b c u v = 0 := by
    have scale : binaryNorm a b c (3 * u) (3 * v) = 9 * binaryNorm a b c u v := by
      unfold binaryNorm
      ring
    rw [scale] at normZero
    omega
  have uvNonzero : u ≠ 0 ∨ v ≠ 0 := by
    simpa using nonzero
  have positive : 0 < u.natAbs + v.natAbs := by
    rcases uvNonzero with h | h <;> omega
  have small : u.natAbs + v.natAbs < (3 * u).natAbs + (3 * v).natAbs := by
    norm_num [Int.natAbs_mul]
    omega
  have minimal := Nat.find_min' existsVector
    (show HasVector (u.natAbs + v.natAbs) from ⟨u, v, rfl, uvNonzero, uvNorm⟩)
  omega

/-- An image of the nonabelian order-three generator is trivial if the
    reflection becomes central, as happens in SU(2). -/
theorem central_reflection_kills_order_three {G : Type*} [Group G]
    (rotation reflection : G) (orderThree : rotation ^ 3 = 1)
    (central : reflection * rotation = rotation * reflection)
    (inverts : reflection * rotation * reflection⁻¹ = rotation⁻¹) :
    rotation = 1 := by
  have same : rotation = rotation⁻¹ := by
    simpa [central, mul_assoc] using inverts
  have square : rotation ^ 2 = 1 := by
    rw [pow_two]
    calc
      rotation * rotation = rotation * rotation⁻¹ := congrArg (rotation * ·) same
      _ = 1 := mul_inv_cancel _
  rw [show (3 : ℕ) = 2 + 1 by decide, pow_succ, square, one_mul] at orderThree
  exact orderThree

end FourDStrings.MixedOrderDimension
