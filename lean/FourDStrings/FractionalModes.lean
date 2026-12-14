module

public import Mathlib.Algebra.BigOperators.Group.List.Basic
public import Mathlib.Algebra.Order.Field.Rat
import Mathlib.Tactic.IntervalCases
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring

@[expose] public section

namespace FourDStrings.FractionalModes

/-- Each matching removal is paired with the number of creators crossed. -/
def deletions (mode : Bool) : List Bool → List (ℕ × List Bool)
  | [] => []
  | first :: rest =>
    (if mode == first then [(0, rest)] else []) ++
      (deletions mode rest).map (fun (crossings, remaining) =>
        (crossings + 1, first :: remaining))

/-- The order of the annihilator list is the order of application to the ket.
    Each result is one path with exponent equal to its total crossings. -/
def crossingPowers : List Bool → List Bool → List ℕ
  | [], word => if word.isEmpty then [0] else []
  | mode :: modes, word =>
    (deletions mode word).flatMap (fun (crossings, remaining) =>
      (crossingPowers modes remaining).map (crossings + ·))

def separatedWord (order : ℕ) : List Bool :=
  [false, true] ++ List.replicate (order - 1) false

def applicationOrder (order : ℕ) : List Bool :=
  List.replicate (order - 1) false ++ [true, false]

def separatedPowers (order : ℕ) : List ℕ :=
  crossingPowers (applicationOrder order) (separatedWord order)


def contraction {R : Type*} [Semiring R] (q : R) (powers : List ℕ) : R :=
  (powers.map (q ^ ·)).sum

private theorem contract_mod {R : Type*} [Semiring R] (q : R) (period : ℕ)
    (periodic : q ^ period = 1) (powers : List ℕ) :
    contraction q powers = contraction q (powers.map (· % period)) := by
  induction powers with
  | nil => rfl
  | cons exponent powers ih =>
    have power : q ^ exponent = q ^ (exponent % period) := by
      conv_lhs => rw [← Nat.mod_add_div exponent period]
      rw [pow_add, pow_mul, periodic, one_pow, mul_one]
    simp only [contraction, List.map_cons, List.sum_cons] at ih ⊢
    rw [power, ih]

private theorem six_contract_counts {R : Type*} [CommRing R] (q : R) (powers : List ℕ)
    (bound : ∀ n ∈ powers, n < 6) :
    contraction q powers =
      (powers.count 0 : R) + powers.count 1 * q + powers.count 2 * q ^ 2 +
      powers.count 3 * q ^ 3 + powers.count 4 * q ^ 4 + powers.count 5 * q ^ 5 := by
  induction powers with
  | nil => simp [contraction]
  | cons n rest ih =>
    have hn := bound n (by simp)
    have ht : ∀ m ∈ rest, m < 6 := fun m hm => bound m (by simp [hm])
    simp only [contraction, List.map_cons, List.sum_cons] at ih ⊢
    rw [ih ht]
    interval_cases n <;> simp [Nat.cast_add] <;> ring

private def sixResidues : List ℕ := (separatedPowers 6).map (· % 6)

set_option maxRecDepth 8192 in
private theorem six_counts :
    sixResidues.count 0 = 120 ∧ sixResidues.count 1 = 117 ∧ sixResidues.count 2 = 117 ∧
      sixResidues.count 3 = 120 ∧ sixResidues.count 4 = 123 ∧ sixResidues.count 5 = 123 := by
  decide +kernel

private theorem three_powers :
    (separatedPowers 3).map (· % 3) = [1, 2, 2, 2, 0, 0] := by decide

theorem six_separated_contraction {R : Type*} [CommRing R] (q : R)
    (root : q ^ 2 - q + 1 = 0) :
    contraction q (separatedPowers 6) = 6 - 12 * q := by
  have periodic : q ^ 6 = 1 := by
    linear_combination (q ^ 4 + q ^ 3 - q - 1) * root
  rw [contract_mod q 6 periodic, six_contract_counts]
  · change (sixResidues.count 0 : R) + sixResidues.count 1 * q +
      sixResidues.count 2 * q ^ 2 + sixResidues.count 3 * q ^ 3 +
      sixResidues.count 4 * q ^ 4 + sixResidues.count 5 * q ^ 5 = 6 - 12 * q
    rcases six_counts with ⟨c0, c1, c2, c3, c4, c5⟩
    rw [c0, c1, c2, c3, c4, c5]
    push_cast
    linear_combination (123 * q ^ 3 + 246 * q ^ 2 + 243 * q + 114) * root
  · intro n hn
    obtain ⟨k, _, rfl⟩ := List.mem_map.mp hn
    exact Nat.mod_lt _ (by decide)

theorem three_separated_contraction {R : Type*} [CommRing R] (q : R)
    (root : q ^ 2 + q + 1 = 0) :
    contraction q (separatedPowers 3) = -1 - 2 * q := by
  have periodic : q ^ 3 = 1 := by linear_combination (q - 1) * root
  rw [contract_mod q 3 periodic, three_powers]
  simp only [contraction, List.map_cons, List.map_nil, List.sum_cons, List.sum_nil]
  linear_combination 3 * root

theorem two_separated_contraction :
    contraction (-1 : ℤ) (separatedPowers 2) = 0 := by decide

theorem six_separated_nonzero {R : Type*} [CommRing R] [CharZero R] (q : R)
    (root : q ^ 2 - q + 1 = 0) :
    contraction q (separatedPowers 6) ≠ 0 := by
  rw [six_separated_contraction q root]
  intro vanishes
  have impossible : (36 : R) = 0 := by
    linear_combination 48 * root + (4 * q - 2) * vanishes
  exact (by norm_num : (36 : R) ≠ 0) impossible

theorem three_separated_nonzero {R : Type*} [CommRing R] [CharZero R] (q : R)
    (root : q ^ 2 + q + 1 = 0) :
    contraction q (separatedPowers 3) ≠ 0 := by
  rw [three_separated_contraction q root]
  intro vanishes
  have impossible : (3 : R) = 0 := by
    linear_combination 4 * root + (2 * q + 1) * vanishes
  exact (by norm_num : (3 : R) ≠ 0) impossible

/-- Contribution of one paired sector to the even-order stress tensor
    central charge in Rausch de Traubenberg and Simon. -/
def pairCharge (weight cosine : ℚ) : ℚ :=
  2 * cosine * (weight ^ 2 + (1 - weight) ^ 2 - 4 * weight * (1 - weight))

theorem six_even_stress_tensor :
    pairCharge (1 / 6) (1 / 2) = 1 / 6 ∧
    pairCharge (1 / 3) (-1 / 2) = 1 / 3 ∧
    1 + (1 / 2 : ℚ) + pairCharge (1 / 6) (1 / 2) +
      pairCharge (1 / 3) (-1 / 2) = 2 := by
  norm_num [pairCharge]

/-- Plane L₁ Ward residual of a normalized first-order propagator for
    primary fields of complementary weights. -/
def firstOrderWardResidual (firstWeight : ℚ) : ℚ := 2 * firstWeight - 1

theorem six_unequal_pair_residues :
    firstOrderWardResidual (1 / 6) = -2 / 3 ∧
    firstOrderWardResidual (1 / 3) = -1 / 3 := by
  norm_num [firstOrderWardResidual]

/-- A homogeneous six-step charge whose sixth step is translation has
    increment 1/6. A common shift of the chain preserves these differences. -/
theorem homogeneous_chain_weight_difference (base increment : ℚ)
    (translation : 6 * increment = 1) :
    (base + increment) - (base + 5 * increment) = -2 / 3 ∧
    (base + 2 * increment) - (base + 4 * increment) = -1 / 3 := by
  constructor <;> linarith

end FourDStrings.FractionalModes
