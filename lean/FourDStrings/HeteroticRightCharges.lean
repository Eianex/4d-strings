module

public import Mathlib.Algebra.Order.Ring.Int
public import Mathlib.Data.Fin.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Lean.Elab.Tactic.Omega

@[expose] public section

namespace FourDStrings.HeteroticRightCharges

/-- Twice the geometric vacuum shift subtracted from the right mass
    budget, with charge components in sixths. k=1,2,3 is input as 0,1,2. -/
def budget (k : Fin 3) : ℤ :=
  let step : ℤ := k.val + 1
  36 - 12 * step + 2 * step ^ 2

def step (k : Fin 3) : ℤ := k.val + 1

private theorem budget_le (k : Fin 3) : budget k ≤ 26 := by
  revert k
  decide +kernel

private theorem small_coordinate (x : ℤ) (hs : x ^ 2 ≤ 26) : -5 ≤ x ∧ x ≤ 5 := by
  constructor
  · by_contra! contra
    have le : 6 ≤ -x := by omega
    nlinarith [sq_nonneg (-x - 6)]
  · by_contra! contra
    have le : 6 ≤ x := by omega
    nlinarith [sq_nonneg (x - 6)]

private theorem ns_small (k : Fin 3) (x y : Fin 11) :
    let a : ℤ := (x.val : ℤ) - 5
    let b : ℤ := (y.val : ℤ) - 5
    (a - step k) % 6 = 0 →
    (b + step k) % 6 = 0 →
    (a + b) % 12 = 6 →
    a ^ 2 + b ^ 2 ≤ budget k →
    a - b = 2 * step k - 6 := by
  revert k x y
  decide +kernel

private theorem r_small (k : Fin 3) (x y : Fin 11) :
    let a : ℤ := (x.val : ℤ) - 5
    let b : ℤ := (y.val : ℤ) - 5
    (a - step k) % 6 = 3 →
    (b + step k) % 6 = 3 →
    18 + a ^ 2 + b ^ 2 ≤ budget k →
    a - b = 2 * step k - 6 := by
  revert k x y
  decide +kernel

private def smallIndex (v : ℤ) (bounded : -5 ≤ v ∧ v ≤ 5) : Fin 11 :=
  ⟨(v + 5).toNat, by omega⟩

private theorem smallIndex_value (v : ℤ) (bounded : -5 ≤ v ∧ v ≤ 5) :
    ((smallIndex v bounded).val : ℤ) - 5 = v := by
  unfold smallIndex
  dsimp
  omega

/-- The GSO vector class has integral bare entries and odd coordinate sum.
    The two unaffected components cost at least one full unit if excited,
    which exceeds the right mass budget in a nontrivial twisted sector. -/
theorem ns_internal_difference (k : Fin 3) (u v x y : ℤ)
    (uInt : u % 6 = 0) (vInt : v % 6 = 0)
    (xInt : (x - step k) % 6 = 0) (yInt : (y + step k) % 6 = 0)
    (gso : (u + v + x + y) % 12 = 6)
    (mass : u ^ 2 + v ^ 2 + x ^ 2 + y ^ 2 ≤ budget k) :
    x - y = 2 * step k - 6 := by
  have cap := budget_le k
  have ub := small_coordinate u (by nlinarith [sq_nonneg v, sq_nonneg x, sq_nonneg y])
  have vb := small_coordinate v (by nlinarith [sq_nonneg u, sq_nonneg x, sq_nonneg y])
  have xb := small_coordinate x (by nlinarith [sq_nonneg u, sq_nonneg v, sq_nonneg y])
  have yb := small_coordinate y (by nlinarith [sq_nonneg u, sq_nonneg v, sq_nonneg x])
  have uZero : u = 0 := by omega
  have vZero : v = 0 := by omega
  subst u
  subst v
  have restricted := ns_small k (smallIndex x xb) (smallIndex y yb)
  simp only [smallIndex_value] at restricted
  exact restricted xInt yInt (by omega) (by linarith)

/-- In an R spin class, the two unaffected half-integral charges each
    have squared numerator nine. The remaining mass budget fixes the
    difference in the active planes, regardless of spacetime chirality. -/
theorem r_internal_difference (k : Fin 3) (u v x y : ℤ)
    (uHalf : u % 6 = 3) (vHalf : v % 6 = 3)
    (xHalf : (x - step k) % 6 = 3) (yHalf : (y + step k) % 6 = 3)
    (mass : u ^ 2 + v ^ 2 + x ^ 2 + y ^ 2 ≤ budget k) :
    x - y = 2 * step k - 6 := by
  have cap := budget_le k
  have ub := small_coordinate u (by nlinarith [sq_nonneg v, sq_nonneg x, sq_nonneg y])
  have vb := small_coordinate v (by nlinarith [sq_nonneg u, sq_nonneg x, sq_nonneg y])
  have xb := small_coordinate x (by nlinarith [sq_nonneg u, sq_nonneg v, sq_nonneg y])
  have yb := small_coordinate y (by nlinarith [sq_nonneg u, sq_nonneg v, sq_nonneg x])
  have hu : u ^ 2 = 9 := by
    have cases : u = -3 ∨ u = 3 := by omega
    rcases cases with h | h <;> norm_num [h]
  have hv : v ^ 2 = 9 := by
    have cases : v = -3 ∨ v = 3 := by omega
    rcases cases with h | h <;> norm_num [h]
  have smallMass : 18 + x ^ 2 + y ^ 2 ≤ budget k := by linarith
  have restricted := r_small k (smallIndex x xb) (smallIndex y yb)
  simp only [smallIndex_value] at restricted
  exact restricted xHalf yHalf smallMass

theorem three_sector_h_charge_obstruction (ns r₁ r₂ : ℤ)
    (first : ns = 2 * step 0 - 6)
    (second : r₁ = 2 * step 1 - 6)
    (third : r₂ = 2 * step 2 - 6) : ns + r₁ + r₂ = -6 := by
  rw [first, second, third]
  decide

end FourDStrings.HeteroticRightCharges
