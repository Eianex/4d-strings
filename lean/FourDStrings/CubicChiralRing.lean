import Lean

namespace FourDStrings.CubicChiralRing

/-- A set bit represents one variable present in a squarefree monomial. -/
def degree (variables mask : Nat) : Nat :=
  ((List.range variables).filter (fun index => mask.testBit index)).length

/-- In the quotient by the variable squares, repeated variables yield zero. -/
def multiply (left right : Nat) : Option Nat :=
  if left &&& right == 0 then some (left ||| right) else none

theorem common_variable_zero (left right : Nat) (shared : left &&& right ≠ 0) :
    multiply left right = none := by
  simp [multiply, shared]

/-- The first variable squares to zero in the cubic Jacobian ring. -/
theorem first_square_zero : multiply 1 1 = none := by decide

/-- A degree-two factor times a disjoint degree-one factor has degree three,
so the corresponding conformal weights add as 2/6 + 1/6 = 3/6. -/
theorem degree_two_times_one :
    multiply 1 2 = some 3 ∧ multiply 3 4 = some 7 ∧
      degree 3 3 = 2 ∧ degree 3 4 = 1 ∧ degree 3 7 = 3 := by decide

/-- The product with all three variables therefore has weight 3/6 on each side.
Two disjoint products of this form in six variables have combined weight 6/6. -/
theorem two_degree_three_factors :
    multiply 24 32 = some 56 ∧ multiply 7 56 = some 63 ∧
      degree 6 7 = 3 ∧ degree 6 24 = 2 ∧ degree 6 32 = 1 ∧
      degree 6 56 = 3 ∧ degree 6 63 = 6 := by decide

/-- The diagonal cubic phase acts on a monomial of degree d by a third root of unity to d. -/
def invariantDegrees (variables : Nat) : List Nat :=
  ((List.range (2 ^ variables)).map (degree variables)).filter (fun d => d % 3 == 0)

theorem phase_invariants_three : invariantDegrees 3 = [0, 3] := by decide

set_option maxRecDepth 4096 in
theorem phase_invariants_nine :
    let grades := invariantDegrees 9
    grades.length = 170 ∧ grades.count 0 = 1 ∧ grades.count 3 = 84 ∧
      grades.count 6 = 84 ∧ grades.count 9 = 1 := by
  decide

/-- Central-charge balance in conventional four-dimensional RNS, doubled to use
integers: four external supercoordinates contribute 12, each cubic factor contributes
2, and the ghosts contribute -30. This checks only the central-charge condition. -/
theorem rns_charge_balance (cubicFactors : Nat) :
    12 + 2 * cubicFactors = 30 ↔ cubicFactors = 9 := by omega

end FourDStrings.CubicChiralRing
