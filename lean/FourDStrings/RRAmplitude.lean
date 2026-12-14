import FourDStrings.CubicCouplings
import Mathlib.Tactic.NormNum

namespace FourDStrings.RRAmplitude

open CubicCouplings (untwistedTriples topCoefficient)

/-- Charges in sixths on a two-cycle cover, followed by the singleton charge.
The chosen coordinate dresses the twisted field with one cubic generator. -/
def nsCharge (dressing coordinate : Nat) : Int :=
  (if coordinate < 4 then 1 else 0) + (if dressing == coordinate then 2 else 0)

/-- The negative half-flow on the base shifts a pair charge by 2/6 and
the singleton charge by 1/6. -/
def rrCharge (dressing coordinate : Nat) : Int :=
  nsCharge dressing coordinate - (if coordinate < 4 then 2 else 1)

def neutralCover (first second : Nat) (triple : List Nat) : Bool :=
  (List.range 5).all fun i =>
    rrCharge first i + rrCharge second i + 2 * Int.ofNat (triple.count i) == 0

theorem rr_charge_patterns : ((List.range 5).map fun dressing =>
    (List.range 5).map (rrCharge dressing)) =
      [[1, -1, -1, -1, -1], [-1, 1, -1, -1, -1], [-1, -1, 1, -1, -1],
       [-1, -1, -1, 1, -1], [-1, -1, -1, -1, 1]] := by decide

theorem scalar_flavor_projection : ∀ i : Fin 5,
    let charges := List.range 5
    ((charges.map (fun p => 2 * nsCharge i.val p)).sum % 3 = 0) ∧
      ((charges.map (fun p => 2 * rrCharge i.val p)).sum % 3 = 0) := by decide

/-- Check the charge selection separately on all four covers and the singleton. -/
theorem cover_selection_matches_residue : ∀ i j : Fin 5, i < j →
    untwistedTriples.all (fun triple =>
      neutralCover i.val j.val triple == (topCoefficient 9 i.val j.val triple == 16)) =
      true := by decide

theorem repeated_rr_fields_are_excluded : ∀ i : Fin 5,
    untwistedTriples.all (fun triple => !neutralCover i.val i.val triple) = true := by
  decide

/-- A sheet sum contributes two lifts and one Jacobian of magnitude 2^(-1/3).
Count the resulting powers of two in thirds, including the normalization of
the two RR states inherited from their NS chiral products. -/
def sheetPowerNumerator (coordinates : List Nat) : Nat :=
  2 * (coordinates.filter (· < 4)).length

theorem complementary_channels_have_common_sheet_factor :
    ∀ i j : Fin 5, i < j → untwistedTriples.all (fun triple =>
      !neutralCover i.val j.val triple || sheetPowerNumerator ([i.val, j.val] ++ triple) == 8) =
      true := by decide

/-- Chiral exponents on the pairs (12,13,23) from the neutral, R-current,
spacetime spin, superghost and c-ghost correlators. -/
theorem position_exponents_cancel :
    (-1 / 3 + 1 / 12 - 1 / 2 - 1 / 4 + 1 : ℚ) = 0 ∧
      (-1 / 3 - 1 / 6 - 1 / 2 + 1 : ℚ) = 0 := by norm_num

theorem transverse_vertex_weights :
    ((1 : ℚ) / 2 + 1 / 2 = 1) ∧ (3 / 8 + 1 / 4 + 3 / 8 : ℚ) = 1 := by
  norm_num

/-- Twice the exponents entering the IIB mutual-locality condition:
twice the picture, twice the internal charge, and twice the external spin sum. -/
theorem gso_locality :
    (-2 + 2 : Int) % 4 = 0 ∧ (-1 - 1 + 2 : Int) % 4 = 0 ∧
      (-1 - 1 - 2 : Int) % 4 = 0 := by decide

abbrev Spinor := Int × Int

def spinorBracket (left right : Spinor) : Int := left.1 * right.2 - left.2 * right.1

/-- Specify a common dotted spinor (1,0) for all three outgoing legs. Their
rank-one momentum matrices then have second column zero. -/
theorem complex_three_point_example :
    let first : Spinor := (1, 0)
    let second : Spinor := (0, 1)
    let third : Spinor := (-1, -1)
    first.1 + second.1 + third.1 = 0 ∧ first.2 + second.2 + third.2 = 0 ∧
      spinorBracket first first = 0 ∧ spinorBracket second second = 0 ∧
      spinorBracket first second ^ 2 = 1 := by decide

end FourDStrings.RRAmplitude
