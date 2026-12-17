import Mathlib

/-!
# FourDStrings.FrontB8 — chirality needs the 1/3-plane: the finite-field core

Author: opus-5.5-high (2026-12-17). Note: `notes/front-b-8.md` (R1270–R1276).
Python twin: `src/strings4d/front_b8.py`.

The argument of R1270–R1271 has three steps; the algebraic core of each is formalised here.

* `orbit_sum_fixed`: for an additive map `f` with `f⁶ = 1`, the orbit sum
  `x + f x + ⋯ + f⁵ x` is `f`-fixed. Applied to the self-dual Narain lattice Γ with
  `π_I(Γ) = I*`, it gives `6 I* ⊂ I`, so the 3-part of `I*/I` is elementary abelian.
* `valuation_table`: with `D₁² · det I = 15552 = 2⁶ · 3⁵`, `D₁ ∣ 12` and `det I = 2^r₂ 3^r₃`,
  the order-3 shift space has dimension `6 − r₃ = 1 + 2 v₃(D₁)` and the order-2 one
  `6 − r₂ = 2 v₂(D₁)`.
* `f3_dim_one_anisotropic`, `f3_dim_three_isotropic`, `f3_dim_three_count`: a non-degenerate
  (diagonal) quadratic form over 𝔽₃ in one variable has no non-zero zero; in three variables it
  always has exactly 8. (Every non-degenerate form over 𝔽₃ is diagonalisable; that standard step
  is not formalised here.)
* `sum_of_squares_isotropic`, `e6_glue_kills_isotropy`: for `I = A2(2)³` the form is
  `−(x² + y² + z²)`; its non-zero zeros are the 8 vectors with all coordinates non-zero (one
  deep-hole vertex per plane: the 27 = 3³). After the E6 glue `e = (1,1,1)`, the space `e^⊥/⟨e⟩`
  has no non-zero zero: the chiral shift is absorbed.
* `ten_bar_anomaly`: `A(10) = 27 = 3 · 9` (three copies of nine triplets), `6⁶ = 3 · 15552`.
-/

namespace FourDStrings.FrontB8

theorem orbit_sum_fixed {M : Type*} [AddCommGroup M] (f : M →+ M)
    (hf : ∀ x, f (f (f (f (f (f x))))) = x) (x : M) :
    f (x + f x + f (f x) + f (f (f x)) + f (f (f (f x))) + f (f (f (f (f x))))) =
      x + f x + f (f x) + f (f (f x)) + f (f (f (f x))) + f (f (f (f (f x)))) := by
  simp only [map_add, hf]
  abel

/-- `(d, r₂, r₃)` with `d ∣ 12`, `d² · 2^r₂ · 3^r₃ = 15552`: the dimensions of the shift spaces. -/
theorem valuation_table : ∀ d ∈ Nat.divisors 12, ∀ r₂ < 7, ∀ r₃ < 7,
    d ^ 2 * (2 ^ r₂ * 3 ^ r₃) = 15552 →
      (6 - r₃ = if 3 ∣ d then 3 else 1) ∧
      (6 - r₂ = if 4 ∣ d then 4 else if 2 ∣ d then 2 else 0) := by
  decide

theorem f3_dim_one_anisotropic : ∀ a x : ZMod 3, a ≠ 0 → a * x ^ 2 = 0 → x = 0 := by
  decide

theorem f3_dim_three_isotropic : ∀ a b c : ZMod 3, a ≠ 0 → b ≠ 0 → c ≠ 0 →
    ∃ x y z : ZMod 3, ¬(x = 0 ∧ y = 0 ∧ z = 0) ∧ a * x ^ 2 + b * y ^ 2 + c * z ^ 2 = 0 := by
  decide

theorem f3_dim_three_count : ∀ a b c : ZMod 3, a ≠ 0 → b ≠ 0 → c ≠ 0 →
    ((Finset.univ : Finset (ZMod 3 × ZMod 3 × ZMod 3)).filter
      (fun v => a * v.1 ^ 2 + b * v.2.1 ^ 2 + c * v.2.2 ^ 2 = 0)).card = 9 := by
  decide

theorem sum_of_squares_isotropic : ∀ x y z : ZMod 3,
    (x ^ 2 + y ^ 2 + z ^ 2 = 0 ↔ (x = 0 ∧ y = 0 ∧ z = 0) ∨ (x ≠ 0 ∧ y ≠ 0 ∧ z ≠ 0)) := by
  decide

/-- The E6 glue `e = (1,1,1)` is isotropic, and every isotropic vector orthogonal to it is a
multiple of it: `e^⊥/⟨e⟩` is anisotropic (dimension 1). -/
theorem e6_glue_kills_isotropy : (1 : ZMod 3) ^ 2 + 1 ^ 2 + 1 ^ 2 = 0 ∧
    ∀ x y z : ZMod 3, x + y + z = 0 → x ^ 2 + y ^ 2 + z ^ 2 = 0 → x = y ∧ y = z := by
  decide

theorem ten_bar_anomaly : (27 : ℕ) = 3 * 9 ∧ (6 : ℕ) ^ 6 = 3 * 15552 ∧ (15552 : ℕ) = 2 ^ 6 * 3 ^ 5 := by
  norm_num

end FourDStrings.FrontB8
