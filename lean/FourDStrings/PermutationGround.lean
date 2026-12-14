module

public import Mathlib.Algebra.Order.Field.Rat
public import Mathlib.Data.Nat.Choose.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum

@[expose] public section

namespace FourDStrings.PermutationGround

/-- In the order-two spatial sector, the cover is Ramond in space. A temporal
exchange changes the temporal spin sign from antiperiodic to periodic. For one
cubic seed, the two Ramond ground states have cubic characters ω and ω². -/
def pairTrace (insertion : Nat) : Int :=
  let character : Int := if insertion % 3 == 0 then 2 else -1
  if insertion % 2 == 0 then character else -character

def groundTraces (pairs : Nat) : List Int :=
  (List.range 6).map (fun b => pairTrace b ^ pairs)

/-- Project the ground states of an even number of exchange pairs. The two
ground states have charges ±1/6 and phase exponents 1 and 2, respectively. -/
def projectedGrounds (pairs : Nat) : List (Int × Nat) :=
  let plusCounts := (List.range (pairs + 1)).filter (fun j => (pairs + j) % 3 == 0)
  plusCounts.map (fun j => (2 * Int.ofNat j - Int.ofNat pairs, Nat.choose pairs j))

theorem two_pair_ground_traces : groundTraces 2 = [4, 1, 1, 4, 1, 1] := by decide

theorem four_pair_ground_traces : groundTraces 4 = [16, 1, 1, 16, 1, 1] := by decide

theorem projected_ground_charges :
    [2, 4].map projectedGrounds = [[(0, 2)], [(0, 6)]] := by decide

theorem ground_count_agrees_with_traces :
    ∀ pairs : Fin 2, let exchanges := 2 + 2 * pairs.val
      (groundTraces exchanges).sum =
        6 * Int.ofNat (((projectedGrounds exchanges).map Prod.snd).sum) := by decide

/-- Conformal weight of an n-cycle from the seed weight on the cover. -/
def cycleWeight (centralCharge length coverWeight : ℚ) : ℚ :=
  coverWeight / length + centralCharge / 24 * (length - 1 / length)

theorem two_cycle_cubic_ground : cycleWeight 1 2 (1 / 24) = 1 / 12 := by
  norm_num [cycleWeight]

theorem four_pair_ns_vacuum_exponent :
    4 * cycleWeight 1 2 (1 / 24) - (12 : ℚ) / 24 = -1 / 6 := by
  norm_num [cycleWeight]

theorem four_pair_gap_to_massless_weight :
    (1 / 2 : ℚ) - 4 * cycleWeight 1 2 (1 / 24) = 1 / 6 := by
  norm_num [cycleWeight]

/-- With the external NS vacuum, the standard odd-charge GSO test is
Q_internal ≡ 1 mod 2, or charge numerators congruent to six modulo twelve. -/
theorem standard_gso_excludes_these_grounds :
    ((projectedGrounds 4).filter (fun entry => entry.1 % 12 == 6)) = [] := by decide

/-- If both sectors obey their NS charge bounds, an odd total GSO charge implies
a nonnegative exponent at total transverse central charge twelve. -/
theorem gso_ns_exponent_nonnegative (internalWeight externalWeight internalCharge externalCharge : ℚ)
    (internalBound : |internalCharge| ≤ 2 * internalWeight)
    (externalBound : |externalCharge| ≤ 2 * externalWeight)
    (chargeBound : 1 ≤ |internalCharge + externalCharge|) :
    0 ≤ internalWeight + externalWeight - 12 / 24 := by
  have total := abs_add_le internalCharge externalCharge
  linarith

/-- Four pairs need at least eight internal cubics. With D at least two, the
conventional RNS central-charge balance leaves two possibilities. -/
theorem critical_dimensions_with_four_pairs (dimension cubics : Nat)
    (spacetime : 2 ≤ dimension) (roomForPairs : 8 ≤ cubics)
    (balance : 3 * dimension + 2 * cubics = 30) :
    (dimension = 2 ∧ cubics = 12) ∨ (dimension = 4 ∧ cubics = 9) := by
  omega

end FourDStrings.PermutationGround
