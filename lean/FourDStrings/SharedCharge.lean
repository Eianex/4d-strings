import Mathlib.Basic.Complex.Basic
import Mathlib.LinearAlgebra.Matrix.Kronecker
import Mathlib.LinearAlgebra.Matrix.Adjugate
import Mathlib.LinearAlgebra.Matrix.ToLin
import Mathlib.LinearAlgebra.Trace
import Mathlib.Algebra.BigOperators.Field
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.FinCases

/-!
# FourDStrings.SharedCharge — if every turn keeps some charge, all of them keep a common one (R15727)

Author: opus-5.5-high (2026-12-31). Reports: `agents/opus-5.5-high/reports/core-flat.md` section 2.1
(R15620, proof by hand) and `agents/opus-5.5-high/reports/core-lean2.md`.

`G` is a finite group acting on the four charges of a side of 12 by matrices of determinant 1. An element
leaves some charge still exactly when `det (1 - g) = 0`. The average over the group of
`det (1 - g) = 2 - tr g - tr g⁻¹ + (tr² g - tr g²)/2` is `2 - 2 n₄ + n₆`, where `n₄` counts the charges
that nobody moves and `n₆` the unmoved antisymmetric pairs. If it is zero, `n₄ = 1 + n₆/2 ≥ 1`.

This is a statement about matrices. That a term of the one-loop sum vanishes when a charge is left still is
argued by hand in core-flat. The lemma is not used by `CoreLaw`.
-/

namespace FourDStrings.SharedCharge

open Matrix Kronecker

abbrev M4 := Matrix (Fin 4) (Fin 4) ℂ

/-- `det (1 - X)` for four charges and determinant 1. -/
theorem det_one_sub_four (X : M4) (h : X.det = 1) :
    (1 - X).det = 2 - X.trace - X.adjugate.trace + (X.trace ^ 2 - (X * X).trace) / 2 := by
  have e : (1 - X).det = 1 - X.trace - X.adjugate.trace + (X.trace ^ 2 - (X * X).trace) / 2 + X.det := by
    simp only [Matrix.trace, Matrix.diag, Matrix.adjugate_fin_succ_eq_det_submatrix,
      Matrix.det_succ_row_zero (n := 3), Matrix.det_fin_three, Matrix.mul_apply, Fin.sum_univ_four,
      Matrix.sub_apply, Matrix.submatrix_apply]
    simp [Fin.succAbove, Fin.lt_def, Matrix.one_apply]
    ring
  rw [e, h]; ring

/-- An idempotent matrix has trace a natural number: its rank. -/
theorem trace_idem {n : Type*} [Fintype n] [DecidableEq n] {P : Matrix n n ℂ} (h : P * P = P) :
    ∃ r : ℕ, P.trace = r := by
  have hi : IsIdempotentElem (Matrix.toLinAlgEquiv' P) := by
    change _ * _ = _
    rw [← map_mul, h]
  have hp := LinearMap.IsIdempotentElem.isProj_range _ hi
  exact ⟨_, (Matrix.trace_mulVecLin_eq P).symm.trans hp.trace⟩

/-- Exchange of the two members of a pair. -/
def swap : Matrix (Fin 4 × Fin 4) (Fin 4 × Fin 4) ℂ := fun p q => if p = q.swap then 1 else 0

theorem swap_mul (Z : Matrix (Fin 4 × Fin 4) (Fin 4 × Fin 4) ℂ) (p q) :
    (swap * Z) p q = Z p.swap q := by
  rw [Matrix.mul_apply, Finset.sum_eq_single p.swap] <;> simp +contextual [swap]
  intro a b h1 h2
  exact absurd (by rw [h2]; rfl) h1

theorem mul_swap (Z : Matrix (Fin 4 × Fin 4) (Fin 4 × Fin 4) ℂ) (p q) :
    (Z * swap) p q = Z p q.swap := by
  rw [Matrix.mul_apply, Finset.sum_eq_single q.swap] <;> simp +contextual [swap]

theorem swap_sq : swap * swap = 1 := by
  ext p q
  rw [swap_mul]
  simp [swap, Matrix.one_apply, Prod.swap_inj]

theorem swap_comm (X : M4) : swap * (X ⊗ₖ X) = (X ⊗ₖ X) * swap := by
  ext p q
  rw [swap_mul, mul_swap]
  simp [Matrix.kroneckerMap_apply, mul_comm]

theorem trace_pair_swap (X : M4) : ((X ⊗ₖ X) * swap).trace = (X * X).trace := by
  have e (p : Fin 4 × Fin 4) : ((X ⊗ₖ X) * swap) p p = X p.1 p.2 * X p.2 p.1 := by
    rw [mul_swap]; rfl
  simp only [Matrix.trace, Matrix.diag, e, Fintype.sum_prod_type, Matrix.mul_apply]

variable {G : Type*} [Group G] [Fintype G]

/-- The average of a homomorphism into matrices is idempotent. -/
theorem average_idem {n : Type*} [Fintype n] [DecidableEq n] (ρ : G →* Matrix n n ℂ) :
    let A := (Fintype.card G : ℂ)⁻¹ • ∑ g, ρ g
    (∀ g, ρ g * A = A) ∧ A * A = A := by
  intro A
  have hK : (Fintype.card G : ℂ) ≠ 0 := by exact_mod_cast Fintype.card_ne_zero
  have h (g : G) : ρ g * A = A := by
    simp only [A, Matrix.mul_smul, Matrix.mul_sum, ← map_mul]
    congr 1
    exact Fintype.sum_equiv (Equiv.mulLeft g) _ _ fun _ => rfl
  refine ⟨h, ?_⟩
  calc A * A = (Fintype.card G : ℂ)⁻¹ • ∑ g, ρ g * A := by
        simp only [A, Matrix.smul_mul, Matrix.sum_mul]
    _ = A := by
        simp only [h, Finset.sum_const, Finset.card_univ]
        rw [← Nat.cast_smul_eq_nsmul ℂ, smul_smul, inv_mul_cancel₀ hK, one_smul]

/-- `ρ ⊗ ρ` as a homomorphism. -/
def pairs (ρ : G →* M4) : G →* Matrix (Fin 4 × Fin 4) (Fin 4 × Fin 4) ℂ where
  toFun g := ρ g ⊗ₖ ρ g
  map_one' := by simp
  map_mul' a b := by simp [Matrix.mul_kronecker_mul]

/-- **The average of `det (1 - g)` is `2 - 2 n₄ + n₆`** for two natural numbers: the ranks of the averages of
the group on charges and on antisymmetric pairs. And `n₄ = 0` if the average of the
group is zero. -/
theorem average_det (ρ : G →* M4) (hdet : ∀ g, (ρ g).det = 1) :
    ∃ n4 n6 : ℕ, (Fintype.card G : ℂ)⁻¹ * ∑ g, (1 - ρ g).det = 2 - 2 * n4 + n6 ∧
      ((Fintype.card G : ℂ)⁻¹ • ∑ g, ρ g = 0 → n4 = 0) := by
  have hK : (Fintype.card G : ℂ) ≠ 0 := by exact_mod_cast Fintype.card_ne_zero
  obtain ⟨-, hA⟩ := average_idem ρ
  obtain ⟨n4, h4⟩ := trace_idem hA
  obtain ⟨-, hB⟩ := average_idem (pairs ρ)
  set B := (Fintype.card G : ℂ)⁻¹ • ∑ g, pairs ρ g with hBdef
  have hBs : swap * B = B * swap := by
    simp only [hBdef, Matrix.mul_smul, Matrix.smul_mul, Matrix.mul_sum, Matrix.sum_mul]
    congr 1
    exact Finset.sum_congr rfl fun g _ => swap_comm (ρ g)
  have hP : ((2 : ℂ)⁻¹ • (B - B * swap)) * ((2 : ℂ)⁻¹ • (B - B * swap)) =
      (2 : ℂ)⁻¹ • (B - B * swap) := by
    have e1 : B * (B * swap) = B * swap := by rw [← Matrix.mul_assoc, hB]
    have e2 : B * swap * B = B * swap := by rw [Matrix.mul_assoc, hBs, e1]
    have e3 : B * swap * (B * swap) = B := by
      rw [← Matrix.mul_assoc, e2, Matrix.mul_assoc, swap_sq, Matrix.mul_one]
    rw [Matrix.smul_mul, Matrix.mul_smul, Matrix.sub_mul, Matrix.mul_sub, Matrix.mul_sub, hB, e1, e2, e3,
      smul_smul]
    ext p q
    simp only [Matrix.smul_apply, Matrix.sub_apply, smul_eq_mul]
    ring
  obtain ⟨n6, h6⟩ := trace_idem hP
  refine ⟨n4, n6, ?_, fun h => by
    rw [h, Matrix.trace_zero] at h4
    exact_mod_cast h4.symm⟩
  have inv (g : G) : (ρ g).adjugate = ρ g⁻¹ := by
    have h1 : ρ g⁻¹ * ρ g = 1 := by rw [← map_mul, inv_mul_cancel, map_one]
    calc (ρ g).adjugate = ρ g⁻¹ * ρ g * (ρ g).adjugate := by rw [h1, Matrix.one_mul]
      _ = ρ g⁻¹ := by rw [Matrix.mul_assoc, Matrix.mul_adjugate, hdet, one_smul, Matrix.mul_one]
  have hsum : ∑ g, (ρ g⁻¹).trace = ∑ g, (ρ g).trace :=
    Fintype.sum_equiv (Equiv.inv G) _ _ fun _ => rfl
  have t4 : (Fintype.card G : ℂ)⁻¹ * ∑ g, (ρ g).trace = n4 := by
    rw [← h4, Matrix.trace_smul, Matrix.trace_sum, smul_eq_mul]
  have tB : B.trace = (Fintype.card G : ℂ)⁻¹ * ∑ g, (ρ g).trace ^ 2 := by
    rw [hBdef, Matrix.trace_smul, Matrix.trace_sum, smul_eq_mul]
    congr 1
    exact Finset.sum_congr rfl fun g _ => by
      change (ρ g ⊗ₖ ρ g).trace = _
      rw [Matrix.trace_kronecker, sq]
  have tBs : (B * swap).trace = (Fintype.card G : ℂ)⁻¹ * ∑ g, (ρ g * ρ g).trace := by
    rw [hBdef, Matrix.smul_mul, Matrix.sum_mul, Matrix.trace_smul, Matrix.trace_sum, smul_eq_mul]
    congr 1
    exact Finset.sum_congr rfl fun g _ => trace_pair_swap (ρ g)
  rw [Matrix.trace_smul, Matrix.trace_sub, tB, tBs, smul_eq_mul] at h6
  have hs : ∑ g, (1 - ρ g).det = 2 * (Fintype.card G : ℂ) - 2 * ∑ g, (ρ g).trace +
      2⁻¹ * (∑ g, (ρ g).trace ^ 2 - ∑ g, (ρ g * ρ g).trace) := by
    calc ∑ g, (1 - ρ g).det = ∑ g, (2 - (ρ g).trace - (ρ g⁻¹).trace +
          ((ρ g).trace ^ 2 - (ρ g * ρ g).trace) / 2) :=
          Finset.sum_congr rfl fun g _ => by rw [det_one_sub_four _ (hdet g), inv]
      _ = _ := by
          rw [Finset.sum_add_distrib, Finset.sum_sub_distrib, Finset.sum_sub_distrib, hsum,
            ← Finset.sum_div, Finset.sum_sub_distrib]
          simp only [Finset.sum_const, Finset.card_univ, nsmul_eq_mul]
          ring
  rw [hs]
  linear_combination -2 * t4 + h6 + 2 * inv_mul_cancel₀ hK

/-- **Lemma of core-flat 2.1.** If each element of the group keeps some charge, one charge is kept by all. -/
theorem shared_charge (ρ : G →* M4) (hdet : ∀ g, (ρ g).det = 1) (h : ∀ g, (1 - ρ g).det = 0) :
    ∃ v : Fin 4 → ℂ, v ≠ 0 ∧ ∀ g, (ρ g).mulVec v = v := by
  obtain ⟨n4, n6, h1, h0⟩ := average_det ρ hdet
  simp only [h, Finset.sum_const_zero, mul_zero] at h1
  have hn : n4 ≠ 0 := by
    rintro rfl
    have : ((2 + n6 : ℕ) : ℂ) = 0 := by push_cast; linear_combination -h1
    have := Nat.cast_eq_zero.1 this
    omega
  obtain ⟨hA, -⟩ := average_idem ρ
  set A := (Fintype.card G : ℂ)⁻¹ • ∑ g, ρ g
  have hne : A ≠ 0 := fun hz => hn (h0 hz)
  obtain ⟨u, hu⟩ : ∃ u, A.mulVec u ≠ 0 := by
    by_contra hc
    push Not at hc
    exact hne (Matrix.ext_of_mulVec_single fun i => by rw [hc, Matrix.zero_mulVec])
  exact ⟨_, hu, fun g => by rw [Matrix.mulVec_mulVec, hA]⟩

end FourDStrings.SharedCharge
