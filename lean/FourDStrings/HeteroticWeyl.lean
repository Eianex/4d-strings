module

public import FourDStrings.HeteroticSixA
import Mathlib.Tactic.NormNum
import Lean.Elab.Tactic.Omega

@[expose] public section

namespace FourDStrings.HeteroticWeyl

open FourDStrings.HeteroticSixA
open scoped BigOperators

/-- The order-three shift in the A8 realization of the second E8. -/
def gaugeA8 : Fin 9 → ℤ := ![0, 2, -2, 0, 2, -2, 0, 2, -2]

def faithfulTwistSix : Fin 4 → ℤ := ![0, 0, 1, -1]

theorem faithful_six_dimensional_matching :
    (∑ i, gaugeA8 i) = 0 ∧ (∀ i, gaugeA8 i % 2 = 0) ∧
      intNorm gaugeFirst + intNorm gaugeA8 - intNorm faithfulTwistSix = 48 := by
  decide +kernel

/-- In sixths, the centered residue used for the three common-third
    cosets of A8 in E8. -/
def shiftedA8Residue (coset : Fin 3) (i : Fin 9) : ℤ :=
  (gaugeA8 i + 2 * coset.val + 3) % 6 - 3

theorem a8_shift_minimum (coset : Fin 3) (p : Fin 9 → ℤ) :
    24 ≤ intNorm (fun i => 6 * p i + 2 * coset.val + gaugeA8 i) := by
  have bounded : ∀ i, -3 ≤ shiftedA8Residue coset i ∧ shiftedA8Residue coset i ≤ 3 := by
    intro i
    unfold shiftedA8Residue
    have nonneg := Int.emod_nonneg (gaugeA8 i + 2 * coset.val + 3) (by decide : (6 : ℤ) ≠ 0)
    have lt := Int.emod_lt_of_pos (gaugeA8 i + 2 * coset.val + 3) (by decide : (0 : ℤ) < 6)
    omega
  have norms : ∀ c, intNorm (shiftedA8Residue c) = 24 := by decide +kernel
  have h := integer_coset_minimum (shiftedA8Residue coset)
    (fun i => p i + (gaugeA8 i + 2 * coset.val + 3) / 6) bounded
  rw [norms] at h
  convert h using 3
  unfold shiftedA8Residue
  omega

def faithfulSixExponents : List ℕ :=
  [0, 0, 0, 0] ++ [1, 5, 1, 5] ++ [3, 3, 3, 3, 0, 2, 4, 0] ++
    [0, 2, 4, 0, 2, 4, 2, 4]

theorem faithful_six_dimensional_frame :
    ∀ k : Fin 6, faithfulSixExponents.count k.val = geometricFrameExponents.count k.val := by
  decide +kernel

theorem faithful_six_dimensional_massless :
    let vacuumGeom : ℚ := 5 / 36
    ((intNorm gaugeFirst + intNorm gaugeA8 : ℤ) : ℚ) / 72 + vacuumGeom + 1 / 6 = 1 ∧
      (intNorm (fun i => 6 * rightVector i + faithfulTwistSix i) : ℚ) / 72 + vacuumGeom =
        1 / 2 ∧
      (1 / 6 : ℚ) - (inner rightVector faithfulTwistSix : ℚ) / 6 +
        (((intNorm gaugeFirst + intNorm gaugeA8 - intNorm faithfulTwistSix : ℤ) : ℚ) / 72) =
        1 := by
  dsimp only
  have gaugeNorm : intNorm gaugeFirst + intNorm gaugeA8 = 50 := by decide +kernel
  have rightNorm : intNorm (fun i => 6 * rightVector i + faithfulTwistSix i) = 26 := by
    decide +kernel
  have phase : inner rightVector faithfulTwistSix = -1 := by decide +kernel
  rw [faithful_six_dimensional_matching.2.2, gaugeNorm, rightNorm, phase]
  norm_num


/-- Pure-gauge lift of the product of four A2 Coxeter elements. The
    coordinate denominator is 18 in the nine-coordinate A8 chart. -/
def pureGaugeA8 : Fin 9 → ℤ := ![10, -2, 4, 4, -8, -2, 4, -8, -2]

/-- In the D8 chart two negative triplets and two negative singletons
    give this shift, with denominator 6. -/
def pureGaugeD8 : Fin 8 → ℤ := ![3, 3, 2, -2, 1, -1, 0, 0]

def pureGaugeExponents : List ℕ :=
  List.replicate 8 0 ++ [2, 4, 2, 4, 2, 4, 2, 4] ++ [1, 5, 1, 5, 3, 3, 3, 3]

theorem pure_gauge_frame :
    ∀ k : Fin 6, pureGaugeExponents.count k.val = geometricFrameExponents.count k.val := by
  decide +kernel

theorem pure_gauge_quantization_and_level :
    (∑ i, pureGaugeA8 i) = 0 ∧
      (∀ i, pureGaugeA8 i % 3 = 1) ∧ (∑ i, pureGaugeD8 i) % 2 = 0 ∧
      intNorm pureGaugeA8 + 9 * intNorm pureGaugeD8 = 540 := by
  decide +kernel

/-- A root-lattice momentum in the second factor raises the shifted
    ground by a sixth and makes the projection phase integral. -/
theorem pure_gauge_primitive_state :
    let p : Fin 8 → ℤ := ![-1, 0, -1, 0, 0, 0, 0, 0]
    (∑ i, p i) % 2 = 0 ∧ intNorm p = 2 ∧ inner p pureGaugeD8 = -5 ∧
      intNorm pureGaugeA8 + 9 * intNorm (fun i => 6 * p i + pureGaugeD8 i) = 648 := by
  decide +kernel

end FourDStrings.HeteroticWeyl
