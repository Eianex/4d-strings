module

public import Mathlib.LinearAlgebra.Matrix.Rank
public import Mathlib.Basic.Real.Basic
public import Mathlib.Data.Fintype.Fin
public import Mathlib.LinearAlgebra.Matrix.Notation
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring

@[expose] public section

namespace FourDStrings.MixedOrderTypeII

def angles (k : ℤ) : Fin 3 → ℤ := ![k % 6, k % 6, (-2 * k) % 6]

theorem ages_and_cover_balance :
    ((∑ i, angles 1 i) = 6) ∧ ((∑ i, angles 2 i) = 6) ∧ ((∑ i, angles 3 i) = 6) ∧
    ∀ i, angles 1 i + angles 2 i + angles 3 i = 6 := by decide +kernel

/-- After half-flow on the mirror B side each RR charge in sixths
    is the angular numerator minus three. -/
theorem sphere_mirror_neutrality :
    ∀ i : Fin 3, (angles 1 i - 3) + angles 2 i + (angles 3 i - 3) = 0 := by
  decide +kernel

/-- The cocycle-compatible conjugation on the momentum/winding lattice
    is an integral isometry of the split pairing. -/
def geometricAction : Matrix (Fin 4) (Fin 4) ℤ :=
  !![0, -1, 0, 0; 1, 1, 0, 0; 0, 0, 1, -1; 0, 0, 1, 0]

def duality : Matrix (Fin 4) (Fin 4) ℤ :=
  !![0, 0, 1, 0; 0, 1, 0, 0; 1, 0, 0, 0; 0, 0, 0, 1]

def pairing : Matrix (Fin 4) (Fin 4) ℤ :=
  !![0, 0, 1, 0; 0, 0, 0, 1; 1, 0, 0, 0; 0, 1, 0, 0]

theorem t_duality_pairing :
    ∀ i j : Fin 4, (Matrix.transpose duality * pairing * duality) i j = pairing i j := by
  intro i j
  fin_cases i <;> fin_cases j <;> norm_num [duality, pairing, Matrix.mul_apply, Fin.sum_univ_succ]

theorem conjugate_action :
    ∀ i j : Fin 4, (duality * geometricAction * duality) i j =
      (!![1, 0, 0, -1; 0, 1, 1, 0; 0, -1, 0, 0; 1, 0, 0, 0] :
        Matrix (Fin 4) (Fin 4) ℤ) i j := by
  intro i j
  fin_cases i <;> fin_cases j <;> 
    norm_num [duality, geometricAction, Matrix.mul_apply, Fin.sum_univ_succ]

/-- The two relevant fixed-point orbits in one active plane, before
    projecting both planes by their common diagonal action. -/
def thetaBlock (p0 ph q0 qh qs qt : ℝ) : Matrix (Fin 2) (Fin 2) ℝ :=
  !![p0 * q0 + ph * qh, ph * q0 + p0 * qh;
     ph * qs + p0 * qt, p0 * qs + ph * qt]

theorem theta_determinant (p0 ph q0 qh qs qt : ℝ) :
    (thetaBlock p0 ph q0 qh qs qt).det =
      (p0 ^ 2 - ph ^ 2) * (q0 * qs - qh * qt) := by
  simp [thetaBlock, Matrix.det_fin_two]
  ring

theorem theta_block_rank (p0 ph q0 qh qs qt : ℝ)
    (hp : ph < p0) (pPos : 0 < ph)
    (hq0 : qh < q0) (hq1 : qt < qs) (qPos0 : 0 < qh) (qPos1 : 0 < qt) :
    (thetaBlock p0 ph q0 qh qs qt).rank = 2 := by
  have h₁ : 0 < p0 ^ 2 - ph ^ 2 := by nlinarith [mul_pos (sub_pos.mpr hp) pPos]
  have h₂ : 0 < q0 * qs - qh * qt := by
    have mid : qh * qs < q0 * qs := mul_lt_mul_of_pos_right hq0 (lt_trans qPos1 hq1)
    have lower : qh * qt < qh * qs := mul_lt_mul_of_pos_left hq1 qPos0
    exact sub_pos.mpr (lt_trans lower mid)
  have nonzero : (thetaBlock p0 ph q0 qh qs qt).det ≠ 0 := by
    rw [theta_determinant]
    exact (mul_pos h₁ h₂).ne'
  simpa using Matrix.rank_of_det_ne_zero nonzero

/-- Coarsen the grades by parity but retain the fine selection rule
    that forces the two RR insertions into different summands. -/
theorem parity_coarsening :
    (3 * 2 : ℕ) % 6 = 0 ∧ (3 * 1 : ℕ) % 6 = 3 ∧ (3 * 3 : ℕ) % 6 = 3 ∧
      (2 + 1 + 1 : ℕ) % 6 ≠ 0 ∧ (2 + 3 + 3 : ℕ) % 6 ≠ 0 ∧
      (2 + 1 + 3 : ℕ) % 6 = 0 := by decide

/-- After removing the common nonzero residue factor, the self-coupling
    vanishes exactly when all distinct coordinate products vanish. -/
def squareCouplingZero {K : Type*} [Field K] (x : Fin 5 → K) : Prop :=
  ∀ i j, i ≠ j → x i * x j = 0

/-- The five-flavor complement tensor has no two-dimensional linear
    subspace on which every self-coupling vanishes. -/
theorem no_square_zero_plane {K : Type*} [Field K] (x y : Fin 5 → K)
    (xNonzero : x ≠ 0) (independent : ∀ c : K, y ≠ c • x)
    (xNull : squareCouplingZero x) (yNull : squareCouplingZero y) :
    ¬ squareCouplingZero (x + y) := by
  classical
  have yNonzero : y ≠ 0 := by simpa using independent (0 : K)
  obtain ⟨i, xi⟩ : ∃ i, x i ≠ 0 := by
    by_contra! all
    exact xNonzero (funext all)
  obtain ⟨j, yj⟩ : ∃ j, y j ≠ 0 := by
    by_contra! all
    exact yNonzero (funext all)
  have different : i ≠ j := by
    intro same
    subst j
    apply independent (y i / x i)
    funext k
    by_cases sameIndex : i = k
    · subst k
      simp [Pi.smul_apply, smul_eq_mul, div_mul_cancel₀ _ xi]
    · have xk := (mul_eq_zero.mp (xNull i k sameIndex)).resolve_left xi
      have yk := (mul_eq_zero.mp (yNull i k sameIndex)).resolve_left yj
      simp [Pi.smul_apply, smul_eq_mul, xk, yk]
  have xj := (mul_eq_zero.mp (xNull i j different)).resolve_left xi
  have yi := (mul_eq_zero.mp (yNull j i different.symm)).resolve_left yj
  intro sumNull
  have vanishes : x i * y j = 0 := by simpa [Pi.add_apply, yi, xj] using sumNull i j different
  exact (mul_ne_zero xi yj) vanishes
end FourDStrings.MixedOrderTypeII
