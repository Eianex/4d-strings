module

public import FourDStrings.ModularDivisors
public import Mathlib.Data.Nat.Choose.Basic

@[expose] public section

namespace FourDStrings.CubicOrbifold

/-- Twist phases in sixths for nine cubics. One direction per exchanged pair
picks up an extra minus sign under the generator. -/
def twistAngles (power : Nat) (pairs : Nat := 2) : List Nat :=
  List.replicate (9 - pairs) (2 * power % 6) ++ List.replicate pairs (5 * power % 6)

/-- Chiral vacuum charge numerators in sixths, with variable charge one third. -/
def vacuumCharges (angles : List Nat) : Int × Int :=
  let twisted := angles.filter (· != 0)
  ((twisted.map (fun angle => Int.ofNat angle - 2)).sum,
    (twisted.map (fun angle => 4 - Int.ofNat angle)).sum)

/-- Count exchange-fixed degree-d monomials by selecting entire exchanged pairs
and then selecting singleton variables. -/
def exchangeFixedMonomials (pairs d : Nat) : Nat :=
  ((List.range (pairs + 1)).map fun selected =>
    if 2 * selected ≤ d then
      Nat.choose pairs selected * Nat.choose (9 - 2 * pairs) (d - 2 * selected)
    else 0).sum

/-- Burnside averaging in the identity sector; the exchange acts trivially on
the fixed directions in its own sector. -/
def exchangeInvariants (pairs fixed d : Nat) : Nat :=
  if fixed == 9 then (Nat.choose 9 d + exchangeFixedMonomials pairs d) / 2 else Nat.choose fixed d

/-- Charge numerators (left, right) and multiplicity after the group projection.
The form on the fixed subspace contributes its determinant to the cubic phase. -/
def sector (power : Nat) (pairs : Nat := 2) : List (Int × Int × Nat) :=
  let angles := twistAngles power pairs
  let fixed := angles.count 0
  let (left, right) := vacuumCharges angles
  let degrees := (List.range (fixed + 1)).filter (fun d => (fixed + d) % 3 == 0)
  degrees.map fun d =>
    (left + 2 * Int.ofNat d, right + 2 * Int.ofNat d, exchangeInvariants pairs fixed d)

theorem fixed_dimensions : ((List.range 6).map fun a => (twistAngles a).count 0) =
    [9, 0, 0, 7, 0, 0] := by decide

theorem projected_chiral_sectors : ((List.range 6).map fun a => sector a) =
    [[(0, 0, 1), (6, 6, 52), (12, 12, 52), (18, 18, 1)],
     [(6, 12, 1)], [(18, 0, 1)], [(6, 6, 21), (12, 12, 21)], [(0, 18, 1)], [(12, 6, 1)]] := by
  decide

theorem projected_chiral_count :
    (((List.range 6).flatMap fun a => sector a).map fun entry => entry.2.2).sum = 152 := by decide

/-- For a (c,c) primary of weights (1/6,1/6), each charge numerator would be two. -/
theorem no_equal_one_sixth_chiral_weights :
    ((List.range 6).flatMap fun a => sector a).all (fun entry => !(entry.1 == 2 && entry.2.1 == 2)) =
      true := by decide

theorem four_pair_order_two_chiral_sector : sector 3 4 = [(6, 6, 5), (12, 12, 5)] := by
  decide

/-- In the nine-variable cubic B-model, invariance under the scalar cubic phase
makes the form degree integral. Determinant-one twists have integral ages. The two
charge numerators in thirds are then multiples of three. -/
theorem scalar_phase_integral_charges (fixed degree age inverseAge : Int)
    (phaseInvariant : (fixed + degree) % 3 = 0) :
    (3 ∣ fixed + degree + 3 * (age - 3)) ∧
      (3 ∣ fixed + degree + 3 * (inverseAge - 3)) := by
  omega

open FourDStrings.ModularDivisors (BoundaryPair jointOrder)

/-- Common fixed directions give one factor of -2 each in the signed Ramond trace. -/
def indexTerm (pair : BoundaryPair) : Int :=
  let angles := (twistAngles pair.1.val).zip (twistAngles pair.2.val)
  (-2) ^ angles.count (0, 0)

def boundaryPairs : List BoundaryPair :=
  (List.finRange 6).flatMap (fun a => (List.finRange 6).map (fun b => (a, b)))

theorem index_orbit_sums :
    [1, 2, 3, 6].map (fun d =>
      ((boundaryPairs.filter (fun pair => jointOrder pair == d)).map indexTerm).sum) =
    [-512, -384, 8, 24] := by decide

theorem uniform_ramond_index : (boundaryPairs.map indexTerm).sum = 6 * (-144) := by decide

theorem signed_chiral_count :
    (((List.range 6).flatMap fun a => sector a).map fun (left, right, count) =>
      if (left / 6 + right / 6) % 2 == 0 then Int.ofNat count else -Int.ofNat count).sum = 144 := by
  decide

/-- The divisor weights normalized at the untwisted vacuum use denominator 15.
Their signed Ramond trace has fractional value -4184/15. -/
theorem divisor_ramond_index_numerator :
    (boundaryPairs.map (fun p => Int.ofNat (6 / jointOrder p) * indexTerm p)).sum = -4184 ∧
      ¬ (15 : Int) ∣ -4184 := by decide

end FourDStrings.CubicOrbifold
