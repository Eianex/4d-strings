module

public import Mathlib.Algebra.BigOperators.Group.Finset.Basic
public import Mathlib.Algebra.Order.Field.Rat
public import Mathlib.Data.Fin.VecNotation
public import Mathlib.Data.Fintype.Fin
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Lean.Elab.Tactic.Omega

@[expose] public section

open scoped BigOperators

namespace FourDStrings.HeteroticSixA

def gaugeFirst : Fin 8 → ℤ := ![3, 3, 0, 0, 2, -2, 0, 0]

def gaugeSecond : Fin 8 → ℤ := ![2, -2, 0, 2, -2, 0, 0, 0]

def twist : Fin 4 → ℤ := ![0, 1, 1, -2]

def rightVector : Fin 4 → ℤ := ![0, 0, 0, 1]

def intNorm {n : ℕ} (p : Fin n → ℤ) : ℤ := ∑ i, p i ^ 2

def inner {n : ℕ} (p q : Fin n → ℤ) : ℤ := ∑ i, p i * q i

/-- Adding half of a lattice unit amounts to adding 3 in sixths.
    Use the equivalent residues closest to zero coordinate by coordinate. -/
def halfResidue (offset : ℤ) : ℤ := (offset + 6) % 6 - 3

private theorem residue_square_lower_bound (n residue : ℤ)
    (lo : -3 ≤ residue) (hi : residue ≤ 3) :
    residue ^ 2 ≤ (6 * n + residue) ^ 2 := by
  by_cases zero : n = 0
  · simp [zero]
  · have side : 1 ≤ n ∨ n ≤ -1 := by omega
    rcases side with pos | neg
    · have h₁ : 0 ≤ 6 * n := by linarith
      have h₂ : 0 ≤ 6 * n + 2 * residue := by linarith
      nlinarith [mul_nonneg h₁ h₂]
    · have h₁ : 6 * n ≤ 0 := by linarith
      have h₂ : 6 * n + 2 * residue ≤ 0 := by linarith
      nlinarith [mul_nonneg_of_nonpos_of_nonpos h₁ h₂]

theorem integer_coset_minimum {n : ℕ} (offset lattice : Fin n → ℤ)
    (bounded : ∀ i, -3 ≤ offset i ∧ offset i ≤ 3) :
    intNorm offset ≤ intNorm (fun i => 6 * lattice i + offset i) := by
  exact Finset.sum_le_sum fun i _ =>
    residue_square_lower_bound _ _ (bounded i).1 (bounded i).2

theorem half_integer_coset_lower_bound {n : ℕ} (offset lattice : Fin n → ℤ) :
    intNorm (fun i => halfResidue (offset i)) ≤
      intNorm (fun i => 6 * lattice i + 3 + offset i) := by
  apply Finset.sum_le_sum
  intro i _
  have bound : 0 ≤ (offset i + 6) % 6 ∧ (offset i + 6) % 6 < 6 :=
    ⟨Int.emod_nonneg _ (by decide), Int.emod_lt_of_pos _ (by decide)⟩
  have shift : 6 * (lattice i + (offset i + 6) / 6) + halfResidue (offset i) =
      6 * lattice i + 3 + offset i := by
    unfold halfResidue
    omega
  change halfResidue (offset i) ^ 2 ≤ (6 * lattice i + 3 + offset i) ^ 2
  rw [← shift]
  apply residue_square_lower_bound <;> unfold halfResidue <;> omega

theorem gauge_norms :
    intNorm gaugeFirst = 26 ∧ intNorm gaugeSecond = 16 ∧
    intNorm (fun i => halfResidue (gaugeFirst i)) = 38 ∧
    intNorm (fun i => halfResidue (gaugeSecond i)) = 40 := by decide +kernel

/-- For either component of E8, the parity constraint selects a
    subset of one of these two componentwise comparison lattices.
    Zero momentum attains the stated integer minima in both factors. -/
theorem shifted_gauge_minima (p q : Fin 8 → ℤ) :
    26 ≤ intNorm (fun i => 6 * p i + gaugeFirst i) ∧
    16 ≤ intNorm (fun i => 6 * q i + gaugeSecond i) ∧
    38 ≤ intNorm (fun i => 6 * p i + 3 + gaugeFirst i) ∧
    40 ≤ intNorm (fun i => 6 * q i + 3 + gaugeSecond i) := by
  obtain ⟨norm₁, norm₂, half₁, half₂⟩ := gauge_norms
  have bound₁ : ∀ i, -3 ≤ gaugeFirst i ∧ gaugeFirst i ≤ 3 := by decide +kernel
  have bound₂ : ∀ i, -3 ≤ gaugeSecond i ∧ gaugeSecond i ≤ 3 := by decide +kernel
  exact ⟨norm₁ ▸ integer_coset_minimum gaugeFirst p bound₁,
    norm₂ ▸ integer_coset_minimum gaugeSecond q bound₂,
    half₁ ▸ half_integer_coset_lower_bound gaugeFirst p,
    half₂ ▸ half_integer_coset_lower_bound gaugeSecond q⟩
/-- The order-six multiple of each shift lies in the even-sum
    integer component of the E8 lattice. -/
theorem order_and_even_sums :
    (∑ i, gaugeFirst i) % 2 = 0 ∧ (∑ i, gaugeSecond i) % 2 = 0 ∧
    (∑ i, twist i) = 0 := by decide +kernel

theorem cyclic_level_matching :
    intNorm twist = 6 ∧
    intNorm gaugeFirst + intNorm gaugeSecond - intNorm twist = 36 := by decide +kernel

/-- Cylinder weight shift on the three complex planes with twists
    1/6, 1/6, 2/3, using positive fractional parts. -/
def twistedVacuum : ℚ := ((1 / 6 : ℚ) * (5 / 6) + (1 / 6) * (5 / 6) +
    (2 / 3) * (1 / 3)) / 2

theorem primitive_massless_levels :
    twistedVacuum = 1 / 4 ∧
      ((intNorm gaugeFirst + intNorm gaugeSecond : ℤ) : ℚ) / 72 + twistedVacuum = 5 / 6 ∧
      (5 / 6 : ℚ) + 1 / 6 = 1 ∧
      (intNorm (fun i => 6 * rightVector i + twist i) : ℚ) / 72 + twistedVacuum = 1 / 2 := by
  have gaugeNorm : intNorm gaugeFirst + intNorm gaugeSecond = 42 := by decide +kernel
  have rightNorm : intNorm (fun i => 6 * rightVector i + twist i) = 18 := by decide +kernel
  rw [gaugeNorm, rightNorm]
  norm_num [twistedVacuum]

theorem primitive_projection :
    (1 / 6 : ℚ) - (inner rightVector twist : ℚ) / 6 +
      (((intNorm gaugeFirst + intNorm gaugeSecond - intNorm twist : ℤ) : ℚ) / 36) / 2 = 1 := by
  have phase : inner rightVector twist = -2 := by decide +kernel
  have difference : intNorm gaugeFirst + intNorm gaugeSecond - intNorm twist = 36 := by
    decide +kernel
  rw [phase, difference]
  norm_num

/-- Rotation eigenvalues as exponents of a primitive sixth root in the
    transverse external, geometrical, and gauge coordinates. -/
def heteroticExponents : List ℕ :=
  [0, 0] ++ [1, 5, 1, 5, 2, 4] ++ [3, 3, 3, 3, 0, 2, 4, 0] ++
    [0, 2, 4, 0, 2, 4, 0, 0]

def geometricFrameExponents : List ℕ :=
  ([1, 1, 2, 2, 3, 3, 6, 6] : List ℕ).flatMap (fun d =>
    (List.range d).map (fun j => (6 / d) * j))

theorem heterotic_left_frame :
    ∀ k : Fin 6, heteroticExponents.count k.val = geometricFrameExponents.count k.val := by
  decide +kernel

/-- This second momentum changes both half-entries to their opposite
    representatives and changes the projection phase by an integer. -/
def secondMinimum : Fin 8 → ℤ := ![-1, -1, 0, 0, 0, 0, 0, 0]

theorem second_minimum_same_phase :
    (∑ i, secondMinimum i) % 2 = 0 ∧
    intNorm (fun i => 6 * secondMinimum i + gaugeFirst i) = 26 ∧
    inner secondMinimum gaugeFirst = -6 := by decide +kernel

/-- Numerators of the gauge weights in the sectors g, g² and g³ for
    the oscillator-free triple at the origin. -/
def yukawaFirst : Fin 3 → Fin 8 → ℤ :=
  ![![-3, 3, 0, 0, -4, -2, 0, 0], ![0, 0, 0, 0, 4, -4, 0, 0],
    ![3, -3, 0, 0, 0, 6, 0, 0]]

def yukawaSecond : Fin 3 → Fin 8 → ℤ :=
  ![![2, -2, 0, 2, -2, 0, 0, 0], ![-2, 2, 0, -2, 2, 0, 0, 0],
    ![0, 0, 0, 0, 0, 0, 0, 0]]

/-- Internal H charges and one external light-cone spin component.
    Only the internal charges enter the twist projection. -/
def yukawaRight : Fin 3 → Fin 4 → ℤ :=
  ![![0, 1, 1, 4], ![3, -1, -1, -1], ![3, 0, 0, -3]]

theorem yukawa_neutrality :
    (∀ i, (∑ k, yukawaFirst k i) = 0 ∧ (∑ k, yukawaSecond k i) = 0) ∧
      ∀ i : Fin 4, i ≠ 0 → (∑ k, yukawaRight k i) = 0 := by
  decide +kernel

/-- Sixth-units for the unshifted gauge momenta: divisibility by 6
    and even coordinate sum after dividing by 6. -/
def integralGaugeMomentum (shift weight : Fin 8 → ℤ) (sector : ℤ) : Prop :=
  (∀ i, (weight i - sector * shift i) % 6 = 0) ∧
  (∑ i, (weight i - sector * shift i)) % 12 = 0

theorem yukawa_mass_and_projection :
    (∀ k : Fin 3,
      integralGaugeMomentum gaugeFirst (yukawaFirst k) (k.val + 1) ∧
      integralGaugeMomentum gaugeSecond (yukawaSecond k) (k.val + 1) ∧
      (inner (yukawaFirst k) gaugeFirst + inner (yukawaSecond k) gaugeSecond -
        inner (yukawaRight k) twist - 18 * (k.val + 1)) % 36 = 0) ∧
    ((List.finRange 3).map (fun k => intNorm (yukawaFirst k) + intNorm (yukawaSecond k))) =
      [54, 48, 54] ∧
    ((List.finRange 3).map (fun k => intNorm (yukawaRight k))) = [18, 12, 18] := by
  unfold integralGaugeMomentum
  decide +kernel

/-- The alternate triple uses the primitive massless oscillator. Its
    charge in the projection is measured in units of 1/36. -/
def excitedGaugeFirst : Fin 3 → Fin 8 → ℤ :=
  ![gaugeFirst, ![0, 0, 0, 0, -2, 2, 0, 0], ![-3, -3, 0, 0, 0, 0, 0, 0]]

def excitedGaugeSecond : Fin 3 → Fin 8 → ℤ :=
  ![gaugeSecond, fun i => -gaugeSecond i, fun _ => 0]

def excitedOscillatorPhase : Fin 3 → ℤ := ![6, 6, -6]

theorem excited_yukawa_phases :
    (∀ k : Fin 3,
      integralGaugeMomentum gaugeFirst (excitedGaugeFirst k) (k.val + 1) ∧
      integralGaugeMomentum gaugeSecond (excitedGaugeSecond k) (k.val + 1)) ∧
    (∀ i, (∑ k, excitedGaugeFirst k i) = 0 ∧ (∑ k, excitedGaugeSecond k i) = 0) ∧
    ((List.finRange 3).map (fun k => intNorm (excitedGaugeFirst k) +
      intNorm (excitedGaugeSecond k))) = [42, 24, 18] ∧
    ((List.finRange 3).map (fun k =>
      (inner (excitedGaugeFirst k) gaugeFirst + inner (excitedGaugeSecond k) gaugeSecond -
        inner (yukawaRight k) twist - 18 * (k.val + 1) + excitedOscillatorPhase k) % 36)) =
      [0, 18, 24] := by
  unfold integralGaugeMomentum
  decide +kernel

/-- In units of a sixth-turn, the two forward branch weights are
    3 and 2, while rotation of the classical coefficient contributes 1. -/
theorem excited_yukawa_orbit :
    ∀ s : Fin 6, (s.val + 3 * (s.val % 2) + 2 * (s.val % 3)) % 6 = 0 := by
  decide +kernel

def gaugeSixDimensions : Fin 8 → ℤ := ![1, 2, 3, 0, 0, 2, -2, 0]

def twistSixDimensions : Fin 4 → ℤ := ![0, 0, 2, -2]

theorem six_dimensional_level_matching :
    (∑ i, gaugeSixDimensions i) % 2 = 0 ∧ intNorm gaugeSixDimensions = 22 ∧
      2 * intNorm gaugeSixDimensions - intNorm twistSixDimensions = 36 := by
  decide +kernel

theorem six_dimensional_massless_weight :
    let p : Fin 8 → ℤ := ![0, -1, -1, 0, 0, 0, 0, 0]
    (∑ i, p i) % 2 = 0 ∧
      intNorm (fun i => 6 * p i + gaugeSixDimensions i) = 34 ∧
      inner p gaugeSixDimensions = -5 ∧
      intNorm (fun i => 6 * rightVector i + twistSixDimensions i) = 20 ∧
      (-5 + 2 + 3 : ℤ) % 6 = 0 := by
  decide +kernel

/-- In the geometrically faithful six-dimensional case each gauge
    factor has two reflections and two positively oriented triplets.
    In sixths, their squared residues are 9, then 8 or 11 for each.
    Exactly one triplet in each factor has odd residues. -/
theorem faithful_six_dimensional_level_mismatch :
    (2 * (9 + 8 + 11) - 2 : ℤ) % 12 = 6 := by decide

end FourDStrings.HeteroticSixA
