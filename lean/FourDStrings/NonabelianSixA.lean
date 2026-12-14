module

public import FourDStrings.HeteroticSixA
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring

@[expose] public section

namespace FourDStrings.NonabelianSixA

open HeteroticSixA

def reflectionShift : Fin 8 → ℤ := ![3, 0, 3, 0, 0, 0, 0, 0]

def centralShift : Fin 8 → ℤ := ![-2, -2, 4, 0, 0, 0, 0, 0]

/-- Every commuting pair in the order-three subgroup has matching gauge
and tangent pairings, since the norm forms match over the rationals. -/
theorem order_three_embedding_matches (a b : ℚ) :
    2 * (a / 3) ^ 2 + 6 * (b / 3) ^ 2 =
      ((a + b) / 3) ^ 2 + ((-a + b) / 3) ^ 2 + (-2 * b / 3) ^ 2 := by
  ring

theorem cyclic_level :
    intNorm reflectionShift + intNorm centralShift - intNorm twist = 36 := by
  decide +kernel

def wilsonShift : Fin 8 → ℤ := ![0, 0, 0, 0, -2, -2, 4, 0]

/-- In sixths, the additional order-three shift has matched pure parity
and no mixed pairing with the original central shift. -/
theorem wilson_sixths_norm_and_mixed_pairing :
    intNorm wilsonShift = 24 ∧ inner centralShift wilsonShift = 0 := by
  decide +kernel

def firstWeight : Fin 3 → Fin 8 → ℤ :=
  ![reflectionShift, fun _ => 0, fun i => -reflectionShift i]

def secondWeight : Fin 3 → Fin 8 → ℤ :=
  ![centralShift, fun i => -centralShift i, fun _ => 0]

theorem excited_yukawa_wilson_neutral :
    ∀ k : Fin 3, inner (secondWeight k) wilsonShift = 0 := by
  decide +kernel

/-- The nonstandard embedding has a neutral triple at the same levels
and with the same fixed-point characters as the split-cycle example. -/
theorem excited_yukawa_phases :
    (∀ k : Fin 3,
      integralGaugeMomentum reflectionShift (firstWeight k) (k.val + 1) ∧
      integralGaugeMomentum centralShift (secondWeight k) (k.val + 1)) ∧
    (∀ i, (∑ k, firstWeight k i) = 0 ∧ (∑ k, secondWeight k i) = 0) ∧
    ((List.finRange 3).map (fun k => intNorm (firstWeight k) + intNorm (secondWeight k))) =
      [42, 24, 18] ∧
    ((List.finRange 3).map (fun k =>
      (inner (firstWeight k) reflectionShift + inner (secondWeight k) centralShift -
        inner (yukawaRight k) twist - 18 * (k.val + 1) + excitedOscillatorPhase k) % 36)) =
      [0, 18, 24] := by
  unfold integralGaugeMomentum
  decide +kernel

/-- The Cartan-neutral monomials on the six mirror VEV weights are
products of the two quartics. Four independent charges suffice. -/
theorem six_vev_neutral_powers (a₁ a₂ b c₁ c₂ s : ℕ)
    (hL : a₁ + a₂ = b) (hR₁ : a₂ + c₂ = a₁ + c₁) (hR₂ : c₁ = a₂)
    (hD₁ : b = s) :
    c₁ = a₂ ∧ c₂ = a₁ ∧ b = a₁ + a₂ ∧ s = a₁ + a₂ ∧
      a₁ + a₂ + b + c₁ + c₂ + s = 4 * (a₁ + a₂) := by
  omega

/-- Leading coefficient for the current at infinity on the double cover. -/
def coverLeading (z : ℚ) : ℚ := z^2 - 1 / 3

def coverNumerator (z w : ℚ) : ℚ := coverLeading z * w - 2 * z / 3

theorem covering_current_polynomial (z w : ℚ) :
    coverNumerator w w = w^3 - w ∧
    coverNumerator z w - (w^3 - w) =
      (z - w) * ((2 / 3) * (3 * w^2 - 1) + (z - w) * w) := by
  constructor <;> unfold coverNumerator coverLeading <;> ring

theorem covering_excited_coefficient : coverLeading 0 = -1 / 3 := by
  norm_num [coverLeading]

end FourDStrings.NonabelianSixA
