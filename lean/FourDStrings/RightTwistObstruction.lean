import Mathlib

/-!
# Right-moving twists for a heterotic completion of the Leech 6A theory

Author: opus-5.5-high (2026-12-07). Note: `notes/leech-spacetime-test.md`.

Setting. The two strands fixed by the 6A permutation span a plane `F` with `Λ ∩ F ≅ ⟨4⟩ ⊕ ⟨4⟩`
(computed in `src/strings4d/leech_spacetime.py`), so the left-moving internal lattice
`L = Λ ∩ F⊥` has discriminant group `ℤ/4 × ℤ/4`. A heterotic Narain lattice `Γ ⊇ L ⊕ M` with the
6A permutation on `L` and a right-moving rotation `θ` on `M` needs `θ` to act trivially on the
discriminant group `A_M ≅ A_L` (the permutation fixes `F` pointwise, so it acts trivially on `A_L`).

This file proves the algebraic core:

* `poly_eval_one_kills`: if an endomorphism `T` of an abelian group is the identity and
  `P(T) = 0`, then `P(1)` kills the group. Applied to `A_M` with `T = θ`.
* the values of the relevant cyclotomic polynomials at `1` and `-1`;
* `ZMod 4` has an element not killed by `2` or by `3`, so neither the `-1` eigenspace
  (`θ = -1` acts trivially only on groups of exponent 2) nor the `Φ₃ Φ₆` part (`P(1) = 3`) can
  carry `ℤ/4`.
-/

namespace FourDStrings.RightTwist

noncomputable section

open Polynomial

/-- If `T = 1` and `P(T) = 0` then `P(1) • a = 0` for every `a`. -/
theorem poly_eval_one_kills {A : Type*} [AddCommGroup A] (P : ℤ[X])
    (h : aeval (1 : Module.End ℤ A) P = 0) (a : A) : (P.eval 1) • a = 0 := by
  have h1 : aeval (1 : Module.End ℤ A) P = algebraMap ℤ (Module.End ℤ A) (P.eval 1) := by
    have e : (1 : Module.End ℤ A) = algebraMap ℤ (Module.End ℤ A) 1 := (map_one _).symm
    rw [e, Polynomial.aeval_algebraMap_apply_eq_algebraMap_eval]
  rw [h1] at h
  have := congrArg (fun f : Module.End ℤ A => f a) h
  simpa [Module.algebraMap_end_apply] using this

/-- The cyclotomic factors that occur for twists of order dividing 6, written out. -/
def Φ1 : ℤ[X] := X - 1
def Φ2 : ℤ[X] := X + 1
def Φ3 : ℤ[X] := X ^ 2 + X + 1
def Φ6 : ℤ[X] := X ^ 2 - X + 1

theorem eval_one : Φ2.eval 1 = 2 ∧ Φ3.eval 1 = 3 ∧ Φ6.eval 1 = 1 := by
  simp [Φ2, Φ3, Φ6]

/-- `Φ₃ Φ₆` at `-1` is `3`: the glue between the `-1` eigenspace and the `Φ₃ Φ₆` part is a
`3`-group, so the `2`-parts of the discriminant split. -/
theorem eval_neg_one : (Φ3 * Φ6).eval (-1) = 3 := by
  simp [Φ3, Φ6]

/-- Z6-I, `v = (1,1,-2)/6`: characteristic polynomial `Φ₆² Φ₃`, value `3` at `1`. -/
theorem z6I_eval : (Φ6 ^ 2 * Φ3).eval 1 = 3 := by simp [Φ3, Φ6]

/-- Z6-II, `v = (1,2,-3)/6`: `Φ₆ Φ₃ Φ₂²`, value `12` at `1`. -/
theorem z6II_eval : (Φ6 * Φ3 * Φ2 ^ 2).eval 1 = 12 := by simp [Φ2, Φ3, Φ6]

/-- Z3, `v = (1,1,-2)/3`: `Φ₃³`, value `27` at `1`. -/
theorem z3_eval : (Φ3 ^ 3).eval 1 = 27 := by simp [Φ3]

/-- `ℤ/4` has an element that neither `2` nor `3` kills. -/
theorem zmod4_witness : (2 : ℤ) • (1 : ZMod 4) ≠ 0 ∧ (3 : ℤ) • (1 : ZMod 4) ≠ 0 := by decide

/-- On a group where `-1` acts as the identity, every element has order dividing 2. -/
theorem neg_trivial_exponent_two {A : Type*} [AddCommGroup A] (h : ∀ a : A, -a = a) (a : A) :
    (2 : ℤ) • a = 0 := by
  have := h a
  rw [two_zsmul]
  calc a + a = -a + a := by rw [this]
    _ = 0 := neg_add_cancel a

/-- Hence `ℤ/4` cannot be a group on which `-1` acts trivially. -/
theorem zmod4_not_neg_trivial : ¬ ∀ a : ZMod 4, -a = a := by decide

/-- And `ℤ/4` is not killed by `3` (the value of `Φ₃ Φ₆` at `1`). -/
theorem zmod4_not_killed_by_three : ¬ ∀ a : ZMod 4, (3 : ℤ) • a = 0 := by decide

end

end FourDStrings.RightTwist
