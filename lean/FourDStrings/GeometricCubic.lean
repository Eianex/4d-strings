module

public import Mathlib.LinearAlgebra.Matrix.Rank
import Mathlib.Tactic.NormNum

@[expose] public section

namespace FourDStrings.GeometricCubic

/-- Labels 0,1,2,3 stand for A,A; A,B; B,A; B,B in the primitive sector. -/
def primitivePair (i : Fin 4) : List (ℕ × ℤ) := [(i.val / 2, 1), (i.val % 2, -1)]

/-- Lexicographic basis of the symmetric product. -/
def pairOfStates (i : Fin 10) : Fin 4 × Fin 4 :=
  ([(0, 0), (0, 1), (0, 2), (0, 3), (1, 1), (1, 2), (1, 3),
    (2, 2), (2, 3), (3, 3)] : List (Fin 4 × Fin 4)).get i

/-- List the six oscillator eigenstates A+, A−, B+, B−, C, D
    in the conjugate order-three sector by block and phase exponent. -/
def cubicMode (i : Fin 6) : ℕ × ℤ :=
  ([(0, 2), (0, -1), (1, 2), (1, -1), (2, 2), (3, 2)] : List (ℕ × ℤ)).get i

def neutralColumns (left right : Fin 6) : Bool :=
  (cubicMode left).2 == (cubicMode right).2

def allowed (row : Fin 10) (left right : Fin 6) : Bool :=
  let (i, j) := pairOfStates row
  let l := cubicMode left
  let r := cubicMode right
  let charges := primitivePair i ++ primitivePair j ++ [l, (r.1, -r.2)]
  neutralColumns left right && (List.range 4).all fun block =>
    let inBlock := charges.filterMap (fun entry =>
      if entry.1 == block then some entry.2 else none)
    inBlock.length % 2 == 0 && inBlock.sum % 6 == 0

def evenRows : List (Fin 10) := [0, 3, 5, 9]

def oddColumns : List (Fin 6 × Fin 6) := [(1, 3), (3, 1)]

theorem projected_third_dimension :
    ((List.finRange 6).flatMap fun l => (List.finRange 6).filter (neutralColumns l)).length = 20 := by
  decide +kernel

theorem support_bound :
    ∀ row : Fin 10, ∀ left right : Fin 6,
      allowed row left right = true → row ∈ evenRows ∨ (left, right) ∈ oddColumns := by
  decide +kernel

/-- If the two residual off-diagonal channels vanish, symmetry confines
    the rank to the four diagonal-support rows. The continuous Wick
    argument for the off-diagonal hypothesis is separate. -/
theorem sphere_rank_bound {K : Type*} [Field K]
    (amplitude : Matrix (Fin 10) (Fin 6 × Fin 6) K)
    (forbidden : ∀ i l r, allowed i l r = false → amplitude i (l, r) = 0)
    (offDiagonal : ∀ i l r, (l, r) ∈ oddColumns → amplitude i (l, r) = 0) :
    amplitude.rank ≤ 4 := by
  let rows := evenRows.toFinset
  have supported : Function.support amplitude.row ⊆ rows := by
    intro i hi
    by_contra outside
    apply hi
    funext j
    rcases j with ⟨l, r⟩
    change amplitude i (l, r) = 0
    cases decision : allowed i l r with
    | false => exact forbidden i l r decision
    | true =>
      rcases support_bound i l r decision with inside | off
      · exact False.elim (outside (List.mem_toFinset.mpr inside))
      · exact offDiagonal i l r off
  have bound := Matrix.rank_le_card_of_support_subset amplitude rows supported
  have card : rows.card = 4 := by decide
  exact card ▸ bound
end FourDStrings.GeometricCubic
