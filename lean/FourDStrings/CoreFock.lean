import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Module
import Mathlib.Algebra.MvPolynomial.PDeriv
import Mathlib.RingTheory.Derivation.Lie
import Mathlib.Algebra.BigOperators.Finprod
import Mathlib.Algebra.BigOperators.Intervals
import Mathlib.Analysis.Complex.Basic
import Mathlib.Analysis.InnerProductSpace.Basic

/-!
# FourDStrings.CoreFock — free vibrations, built

Author: opus-5.5-high (2026-12-31), `reports/core-lean4.md`.

The states are polynomials with complex coefficients: the variable `(e, n)` is one quantum of the vibration
`n + 1` of the free boson `e`, and `1` is the calm state. `a e (-n)` multiplies, `a e n` is `n` times the
derivative, `a e 0` is a number `μ e`. The local energy is the usual normally ordered sum of products of two
vibrations; on each state only finitely many terms are not zero.

Proved here, for any finite number of bosons and with no `sorry`: the brackets of the vibrations, of the
energy with them and of the energy with itself (content = number of bosons), positive norms, adjoints and a
floor for the energy. No physics: a space and its operators.
-/

set_option linter.unusedSectionVars false

namespace FourDStrings.CoreFock

open Finset MvPolynomial

/-! ## Sums that stop on each state -/

section LF
variable {V : Type} [AddCommGroup V] [Module ℂ V]

/-- On each state only finitely many terms are not zero. -/
def LF {κ : Type} (T : κ → Module.End ℂ V) : Prop := ∀ v, (Function.support fun k => T k v).Finite

/-- The sum of such a family. -/
noncomputable def lfs {κ : Type} (T : κ → Module.End ℂ V) (h : LF T) : Module.End ℂ V where
  toFun v := ∑ᶠ k, T k v
  map_add' u v := by simp only [map_add]; exact finsum_add_distrib (h u) (h v)
  map_smul' c v := by simp only [map_smul, RingHom.id_apply]; exact (smul_finsum c _).symm

theorem lfs_apply {κ : Type} (T : κ → Module.End ℂ V) (h : LF T) (v : V) : lfs T h v = ∑ᶠ k, T k v := rfl

theorem map_lfs {W : Type} [AddCommGroup W] [Module ℂ W] {κ : Type} (A : V →ₗ[ℂ] W)
    (T : κ → Module.End ℂ V) (h : LF T) (v : V) : A (lfs T h v) = ∑ᶠ k, A (T k v) :=
  A.toAddMonoidHom.map_finsum (h v)

end LF

/-! ## The vibrations -/

variable {E : Type} [Fintype E] [DecidableEq E]

/-- States: polynomials in the quanta. -/
abbrev Fock (E : Type) := MvPolynomial (E × ℕ) ℂ

/-- The vibration `n` of the boson `e`; `μ e` is its zero mode. -/
noncomputable def a (μ : E → ℝ) (e : E) (n : ℤ) : Module.End ℂ (Fock E) :=
  if n < 0 then LinearMap.mulLeft ℂ (X (e, (-n).toNat - 1))
  else if n = 0 then (μ e : ℂ) • LinearMap.id
  else (n : ℂ) • (pderiv (R := ℂ) (e, n.toNat - 1)).toLinearMap

variable (μ : E → ℝ)

theorem a_neg (e : E) {n : ℤ} (h : n < 0) (v : Fock E) : a μ e n v = X (e, (-n).toNat - 1) * v := by
  simp [a, h]
theorem a_zero (e : E) (v : Fock E) : a μ e 0 v = (μ e : ℂ) • v := by simp [a]
theorem a_pos (e : E) {n : ℤ} (h : 0 < n) (v : Fock E) :
    a μ e n v = (n : ℂ) • pderiv (e, n.toNat - 1) v := by
  simp [a, not_lt.mpr h.le, h.ne']

theorem pderiv_X' (i j : E × ℕ) : pderiv i (X j : Fock E) = if i = j then 1 else 0 := by
  rw [pderiv_X]; by_cases h : i = j
  · subst h; simp
  · simp [h, Ne.symm h]

theorem pderiv_comm' (i j : E × ℕ) (v : Fock E) : pderiv i (pderiv j v) = pderiv j (pderiv i v) := by
  have : ⁅(pderiv i : Derivation ℂ (Fock E) (Fock E)), (pderiv j : Derivation ℂ (Fock E) (Fock E))⁆ = 0 := by
    apply MvPolynomial.derivation_ext
    intro k
    rw [Derivation.commutator_apply, pderiv_X', pderiv_X']
    split_ifs <;> simp
  have h := congrArg (fun D => D v) this
  simp only [Derivation.commutator_apply, zero_apply] at h
  exact sub_eq_zero.mp h

/-- The bracket of two vibrations. -/
theorem aa (e f : E) (m n : ℤ) (v : Fock E) :
    a μ e m (a μ f n v) = a μ f n (a μ e m v) + (if e = f ∧ m + n = 0 then (m : ℂ) else 0) • v := by
  have key : ∀ (e f : E) {m n : ℤ}, 0 < m → n < 0 → a μ e m (a μ f n v)
      = a μ f n (a μ e m v) + (if e = f ∧ m + n = 0 then (m : ℂ) else 0) • v := by
    intro e f m n hm hn
    rw [a_pos μ e hm, a_neg μ f hn, a_neg μ f hn, a_pos μ e hm, Derivation.leibniz, pderiv_X']
    by_cases h : e = f ∧ m + n = 0
    · have h2 : (e, m.toNat - 1) = (f, (-n).toNat - 1) := by
        obtain ⟨rfl, h⟩ := h; congr 2; omega
      rw [ite_eq_left h, ite_eq_left h2]
      simp only [smul_eq_mul, mul_one, smul_add, mul_smul_comm]
    · have h2 : ¬ (e, m.toNat - 1) = (f, (-n).toNat - 1) := by
        intro h3; rw [Prod.mk.injEq] at h3; exact h ⟨h3.1, by omega⟩
      rw [ite_eq_right h, ite_eq_right h2]
      simp only [smul_eq_mul, mul_zero, add_zero, mul_smul_comm, zero_smul]
  rcases lt_trichotomy m 0 with hm | rfl | hm
  · rcases lt_trichotomy n 0 with hn | rfl | hn
    · rw [a_neg μ e hm, a_neg μ f hn, a_neg μ f hn, a_neg μ e hm, ite_eq_right (by omega)]
      simp only [zero_smul, add_zero]; ring
    · rw [a_zero, a_zero, map_smul, ite_eq_right (by omega)]; simp
    · rw [key f e hn hm]
      by_cases h : e = f ∧ m + n = 0
      · rw [ite_eq_left h, ite_eq_left ⟨h.1.symm, by omega⟩]
        have : (n : ℂ) = -m := by exact_mod_cast (by omega : n = -m)
        rw [this]; module
      · rw [ite_eq_right h, ite_eq_right (fun h' => h ⟨h'.1.symm, by omega⟩)]; simp
  · rw [a_zero, a_zero, map_smul]; simp
  · rcases lt_trichotomy n 0 with hn | rfl | hn
    · exact key e f hm hn
    · rw [a_zero, a_zero, map_smul, ite_eq_right (by omega)]; simp
    · rw [a_pos μ e hm, a_pos μ f hn, a_pos μ f hn, a_pos μ e hm, ite_eq_right (by omega),
        Derivation.map_smul, Derivation.map_smul, pderiv_comm']
      module

/-- The calm state is killed by what lowers. -/
theorem a_one (e : E) {n : ℤ} (h : 0 < n) : a μ e n 1 = 0 := by
  rw [a_pos μ e h, ← map_one C, pderiv_C, smul_zero]

/-- Any state is killed by high vibrations. -/
theorem a_high (v : Fock E) : ∃ N : ℕ, ∀ (e : E) (n : ℤ), (N : ℤ) < n → a μ e n v = 0 := by
  induction v using MvPolynomial.induction_on with
  | C c => exact ⟨0, fun e n h => by rw [a_pos μ e (by omega), pderiv_C, smul_zero]⟩
  | add p q hp hq =>
    obtain ⟨N, h1⟩ := hp
    obtain ⟨M, h2⟩ := hq
    exact ⟨max N M, fun e n h => by
      rw [map_add, h1 e n (by push_cast at h; omega), h2 e n (by push_cast at h; omega), add_zero]⟩
  | mul_X p j hp =>
    obtain ⟨N, h1⟩ := hp
    refine ⟨max N (j.2 + 1), fun e n h => ?_⟩
    push_cast at h
    have h3 := h1 e n (by omega)
    rw [a_pos μ e (by omega)] at h3 ⊢
    rw [Derivation.leibniz, pderiv_X', ite_eq_right (by rintro rfl; simp at h; omega)]
    rw [smul_zero, zero_add, smul_comm, h3, smul_zero]

/-- An operator that commutes with all vibrations multiplies by its value on the calm state. -/
theorem of_comm {A : Module.End ℂ (Fock E)} (h : ∀ e n v, A (a μ e n v) = a μ e n (A v)) (v : Fock E) :
    A v = v * A 1 := by
  induction v using MvPolynomial.induction_on with
  | C c => rw [C_eq_smul_one, map_smul, smul_mul_assoc, one_mul]
  | add p q hp hq => rw [map_add, hp, hq, add_mul]
  | mul_X p j hp =>
    have e : ∀ q : Fock E, q * X j = a μ j.1 (-(j.2 + 1 : ℕ)) q := fun q => by
      rw [a_neg μ _ (by omega), mul_comm]; congr 2
    rw [e, h, hp, ← e, ← e]; ring

/-- A state killed by all that lowers is a multiple of the calm one. -/
theorem calm_unique {v : Fock E} (h : ∀ e (n : ℤ), 0 < n → a μ e n v = 0) : v = C (constantCoeff v) := by
  ext s
  rw [MvPolynomial.coeff_C]
  by_cases hs : 0 = s
  · subst hs; simp; rfl
  · rw [ite_eq_right hs]
    obtain ⟨i, hi⟩ : ∃ i, s i ≠ 0 := by
      by_contra hc; push Not at hc; exact hs (by ext i; simp [hc i])
    have h1 := h i.1 (i.2 + 1 : ℕ) (by omega)
    rw [a_pos μ _ (by omega)] at h1
    have h2 := (smul_eq_zero.mp h1).resolve_left (by exact_mod_cast (by omega : (i.2 + 1) ≠ 0))
    have h3 := congrArg (fun p => p.coeff (s - Finsupp.single i 1)) h2
    have e : ((i.1, ((i.2 + 1 : ℕ) : ℤ).toNat - 1) : E × ℕ) = i := by ext <;> simp
    simp only [e, coeff_pderiv] at h3
    have e2 : s - Finsupp.single i 1 + Finsupp.single i 1 = s := by
      ext j; by_cases hj : i = j
      · subst hj; simp; omega
      · simp [hj]
    rw [e2] at h3
    have h4 : v.coeff s * ((((s - Finsupp.single i 1 : E × ℕ →₀ ℕ) i : ℕ) : ℂ) + 1) = 0 := h3
    exact (mul_eq_zero.mp h4).resolve_right (Nat.cast_add_one_ne_zero _)

/-! ## The local energy -/

/-- `a_x a_y` with the larger number on the right. -/
noncomputable def N (e : E) (x y : ℤ) : Module.End ℂ (Fock E) :=
  if x ≤ y then a μ e x ∘ₗ a μ e y else a μ e y ∘ₗ a μ e x

theorem N_symm (e : E) (x y : ℤ) : N μ e x y = N μ e y x := by
  unfold N
  rcases lt_trichotomy x y with h | rfl | h
  · rw [ite_eq_left h.le, ite_eq_right (by omega)]
  · rfl
  · rw [ite_eq_right (by omega), ite_eq_left h.le]

theorem N_lf (m : ℤ) : LF fun x : E × ℤ => N μ x.1 (m - x.2) x.2 := by
  intro v
  obtain ⟨M, hM⟩ := a_high μ v
  refine ((Set.finite_univ (α := E)).prod (Set.finite_Icc (m - M) M)).subset fun x hx => ?_
  simp only [Function.mem_support] at hx
  simp only [Set.mem_prod, Set.mem_univ, true_and, Set.mem_Icc]
  by_contra hc
  apply hx
  unfold N
  split_ifs with h
  · rw [LinearMap.comp_apply, hM _ _ (by omega), map_zero]
  · rw [LinearMap.comp_apply, hM _ _ (by omega), map_zero]

/-- The local energy: half the sum of all products of two vibrations whose numbers add up to `m`. -/
noncomputable def L (m : ℤ) : Module.End ℂ (Fock E) :=
  (1 / 2 : ℂ) • lfs (fun x : E × ℤ => N μ x.1 (m - x.2) x.2) (N_lf μ m)

theorem L_apply (m : ℤ) (v : Fock E) :
    L μ m v = (1 / 2 : ℂ) • ∑ᶠ x : E × ℤ, N μ x.1 (m - x.2) x.2 v := rfl

theorem N_a (e f : E) (x y n : ℤ) (v : Fock E) : N μ e x y (a μ f n v) = a μ f n (N μ e x y v)
    + ((if e = f ∧ y + n = 0 then (y : ℂ) else 0) • a μ e x v
      + (if e = f ∧ x + n = 0 then (x : ℂ) else 0) • a μ e y v) := by
  unfold N
  by_cases h : x ≤ y
  · simp only [ite_eq_left h, LinearMap.comp_apply]
    rw [aa μ e f y n, map_add, aa μ e f x n, map_smul]; module
  · simp only [ite_eq_right h, LinearMap.comp_apply]
    rw [aa μ e f x n, map_add, aa μ e f y n, map_smul]; module

/-- The energy moves the vibrations. -/
theorem La (e : E) (m n : ℤ) (v : Fock E) :
    L μ m (a μ e n v) = a μ e n (L μ m v) - (n : ℂ) • a μ e (m + n) v := by
  rw [L_apply, L_apply, map_smul]
  have h1 : a μ e n (∑ᶠ x : E × ℤ, N μ x.1 (m - x.2) x.2 v)
      = ∑ᶠ x : E × ℤ, a μ e n (N μ x.1 (m - x.2) x.2 v) := map_lfs (a μ e n) _ (N_lf μ m) v
  have f1 : (Function.support fun x : E × ℤ => a μ e n (N μ x.1 (m - x.2) x.2 v)).Finite :=
    (N_lf μ m v).subset fun x hx hc => hx (by
      change a μ e n (N μ x.1 (m - x.2) x.2 v) = 0
      rw [show N μ x.1 (m - x.2) x.2 v = 0 from hc, map_zero])
  have g1 : ∀ x : E × ℤ, x ≠ (e, -n) →
      (if x.1 = e ∧ x.2 + n = 0 then (x.2 : ℂ) else 0) • a μ x.1 (m - x.2) v = 0 := fun x hx => by
    rw [ite_eq_right, zero_smul]; rintro ⟨h, h'⟩; exact hx (Prod.ext h (by omega))
  have g2 : ∀ x : E × ℤ, x ≠ (e, m + n) →
      (if x.1 = e ∧ m - x.2 + n = 0 then ((m - x.2 : ℤ) : ℂ) else 0) • a μ x.1 x.2 v = 0 := fun x hx => by
    rw [ite_eq_right, zero_smul]; rintro ⟨h, h'⟩; exact hx (Prod.ext h (by omega))
  have s1 := finsum_eq_single _ _ g1
  have s2 := finsum_eq_single _ _ g2
  have fin : ∀ (F : E × ℤ → Fock E) (z : E × ℤ), (∀ x, x ≠ z → F x = 0) → (Function.support F).Finite :=
    fun F z h => (Set.finite_singleton z).subset fun x hx => by
      by_contra hc; exact hx (h x hc)
  rw [finsum_congr fun x : E × ℤ => N_a μ x.1 e (m - x.2) x.2 n v,
    finsum_add_distrib f1 ((fin _ _ g1).union (fin _ _ g2) |>.subset (Function.support_add _ _)),
    finsum_add_distrib (fin _ _ g1) (fin _ _ g2), s1, s2, h1]
  simp only [neg_add_cancel, and_self, ite_true, sub_neg_eq_add]
  rw [ite_eq_left ⟨trivial, by omega⟩]
  push_cast
  module

/-! ### On the calm state -/

theorem N_one_pos (e : E) {x y : ℤ} (h : 0 < x + y) : N μ e x y 1 = 0 := by
  unfold N
  split_ifs with h'
  · rw [LinearMap.comp_apply, a_one μ e (by omega), map_zero]
  · rw [LinearMap.comp_apply, a_one μ e (by omega), map_zero]

theorem L_one {m : ℤ} (h : 0 < m) : L μ m 1 = 0 := by
  rw [L_apply, finsum_congr fun x : E × ℤ => N_one_pos μ x.1 (by omega : 0 < m - x.2 + x.2)]
  simp

/-- The number that the calm state weighs. -/
noncomputable def h₀ : ℝ := (1 / 2) * ∑ e, μ e ^ 2

theorem finsum_prod_line {M : Type} [AddCommMonoid M] (F : E × ℤ → M) (z : ℤ)
    (h : ∀ x, x.2 ≠ z → F x = 0) : ∑ᶠ x, F x = ∑ e, F (e, z) := by
  rw [finsum_eq_sum_of_support_subset (s := Finset.univ.map ⟨fun e => (e, z), fun a b h => by simpa using h⟩)]
  · rw [Finset.sum_map]; rfl
  · intro x hx
    simp only [Finset.coe_map, Finset.coe_univ, Set.image_univ, Set.mem_range]
    refine ⟨x.1, Prod.ext rfl ?_⟩
    by_contra hc; exact hx (h x (Ne.symm hc))

theorem L_zero_one : L μ 0 1 = (h₀ μ : ℂ) • 1 := by
  rw [L_apply, finsum_prod_line _ 0]
  · have : ∀ e, N μ e (0 - 0) 0 1 = ((μ e : ℂ) ^ 2) • (1 : Fock E) := fun e => by
      simp only [N, sub_self, le_refl, ite_true, LinearMap.comp_apply, a_zero, smul_smul, sq]
    simp only [this, ← Finset.sum_smul, smul_smul, h₀]
    push_cast; rfl
  · intro x hx
    unfold N
    split_ifs with h
    · rw [LinearMap.comp_apply, a_one μ _ (by omega), map_zero]
    · rw [LinearMap.comp_apply, a_one μ _ (by omega), map_zero]

/-- How much of the calm state a state contains. -/
noncomputable def ε : Fock E →ₗ[ℂ] ℂ where
  toFun := constantCoeff
  map_add' := map_add _
  map_smul' c v := by rw [smul_eq_C_mul, map_mul, constantCoeff_C]; rfl

theorem ε_apply (v : Fock E) : (ε v : ℂ) = constantCoeff v := rfl
theorem ε_one : ε (1 : Fock E) = 1 := by rw [ε_apply, map_one]
theorem ε_neg (e : E) {n : ℤ} (h : n < 0) (v : Fock E) : ε (a μ e n v) = 0 := by
  rw [a_neg μ e h, ε_apply, map_mul, constantCoeff_X, zero_mul]

theorem ε_L (m : ℤ) (v : Fock E) : ε (L μ m v) = (1 / 2 : ℂ) • ∑ᶠ x : E × ℤ, ε (N μ x.1 (m - x.2) x.2 v) := by
  rw [L_apply, map_smul]
  congr 1
  exact map_lfs ε _ (N_lf μ m) v

theorem ε_L_neg {m : ℤ} (h : m < 0) (v : Fock E) : ε (L μ m v) = 0 := by
  rw [ε_L, finsum_congr (g := fun _ => 0)]
  · simp
  · intro x
    unfold N
    split_ifs with h' <;> rw [LinearMap.comp_apply, ε_neg μ _ (by omega)]

theorem ε_L_zero (v : Fock E) : ε (L μ 0 v) = h₀ μ * ε v := by
  rw [ε_L, finsum_prod_line _ 0]
  · have : ∀ e, ε (N μ e (0 - 0) 0 v) = (μ e : ℂ) ^ 2 * ε v := fun e => by
      simp only [N, sub_self, le_refl, ite_true, LinearMap.comp_apply, a_zero, map_smul, smul_eq_mul]; ring
    simp only [this, ← Finset.sum_mul, h₀, smul_eq_mul]
    push_cast; ring
  · intro x hx
    unfold N
    split_ifs with h' <;> rw [LinearMap.comp_apply, ε_neg μ _ (by omega)]

theorem ε_aa (e : E) (u v : ℤ) : ε (a μ e u (a μ e v 1)) =
    if u + v = 0 then (if 0 < u then (u : ℂ) else if u = 0 then (μ e : ℂ) ^ 2 else 0) else 0 := by
  rcases lt_trichotomy u 0 with h | rfl | h
  · rw [ε_neg μ e h]; simp [not_lt.mpr h.le, h.ne]
  · rw [a_zero, map_smul]
    rcases lt_trichotomy v 0 with h | rfl | h
    · rw [ε_neg μ e h]; simp [h.ne]
    · rw [a_zero, map_smul, ε_one]; simp [sq]
    · rw [a_one μ e h]; simp [h.ne']
  · rw [aa, a_one μ e h, map_zero, zero_add, map_smul, ε_one]; simp [h]

/-- `ε (Lₘ aₓ a_y 1)`, for `m > 0`. -/
theorem ε_L_aa (e : E) {m : ℤ} (hm : 0 < m) (x y : ℤ) : ε (L μ m (a μ e x (a μ e y 1))) =
    -(x : ℂ) * ε (a μ e (m + x) (a μ e y 1)) - (y : ℂ) * ε (a μ e x (a μ e (m + y) 1)) := by
  rw [La, La, L_one μ hm]
  simp only [map_sub, map_smul, map_zero, smul_eq_mul]; ring

theorem sum_cubic (n : ℕ) : ∑ k ∈ Finset.range (n + 1), (k : ℂ) * (n - k) = ((n : ℂ) ^ 3 - n) / 6 := by
  have h1 : ∀ n : ℕ, ∑ k ∈ Finset.range (n + 1), (k : ℂ) = n * (n + 1) / 2 := fun n => by
    induction n with
    | zero => simp
    | succ n ih => rw [Finset.sum_range_succ, ih]; push_cast; ring
  have h2 : ∀ n : ℕ, ∑ k ∈ Finset.range (n + 1), (k : ℂ) ^ 2 = n * (n + 1) * (2 * n + 1) / 6 := fun n => by
    induction n with
    | zero => simp
    | succ n ih => rw [Finset.sum_range_succ, ih]; push_cast; ring
  have : ∀ k ∈ Finset.range (n + 1), (k : ℂ) * (n - k) = n * k - (k : ℂ) ^ 2 := fun k _ => by ring
  rw [Finset.sum_congr rfl this, Finset.sum_sub_distrib, ← Finset.mul_sum, h1, h2]; ring

/-- `ε (Lₘ L₋ₘ 1)`. -/
theorem ε_LL (m : ℕ) (hm : 0 < m) : ε (L μ m (L μ (-m) 1)) =
    2 * m * h₀ μ + (Fintype.card E : ℂ) / 12 * ((m : ℂ) ^ 3 - m) := by
  have hz : (0 : ℤ) < m := by omega
  have e1 : ε (L μ m (L μ (-m) 1)) = (1 / 2 : ℂ) * ∑ᶠ x : E × ℤ, ε (L μ m (N μ x.1 (-m - x.2) x.2 1)) := by
    rw [L_apply μ (-m), map_smul, map_smul, smul_eq_mul]
    congr 1
    exact map_lfs (ε ∘ₗ L μ m) _ (N_lf μ (-m)) 1
  -- each term
  have key : ∀ (e : E) (x y : ℤ), x ≤ y → x + y = -m → ε (L μ m (a μ e x (a μ e y 1))) =
      if y < 0 then (x : ℂ) * y else if y = 0 then m * (μ e : ℂ) ^ 2 else 0 := by
    intro e x y h1 h2
    have h3 : (y : ℂ) = -m - x := by exact_mod_cast (by omega : y = -m - x)
    rw [ε_L_aa μ e hz, ε_aa, ε_aa, ite_eq_left (by omega : (m : ℤ) + x + y = 0),
      ite_eq_left (by omega : x + (m + y) = 0),
      ite_eq_right (by omega : ¬ 0 < x), ite_eq_right (by omega : ¬ x = 0)]
    rcases lt_trichotomy y 0 with h | h | h
    · rw [ite_eq_left (by omega : 0 < (m : ℤ) + x), ite_eq_left h, h3]; push_cast; ring
    · rw [ite_eq_right (by omega : ¬ 0 < (m : ℤ) + x), ite_eq_left (by omega : (m : ℤ) + x = 0),
        ite_eq_right (by omega : ¬ y < 0), ite_eq_left h]
      have : (x : ℂ) = -m := by exact_mod_cast (by omega : x = -m)
      rw [this]; ring
    · rw [ite_eq_right (by omega : ¬ 0 < (m : ℤ) + x), ite_eq_right (by omega : ¬ (m : ℤ) + x = 0),
        ite_eq_right (by omega : ¬ y < 0), ite_eq_right (by omega : ¬ y = 0)]
      ring
  have val : ∀ x : E × ℤ, ε (L μ m (N μ x.1 (-m - x.2) x.2 1)) =
      if -m ≤ x.2 ∧ x.2 ≤ 0 then ((-x.2 : ℤ) : ℂ) * (m - (-x.2 : ℤ))
        + ((if x.2 = 0 then m * (μ x.1 : ℂ) ^ 2 else 0) + (if x.2 = -m then m * (μ x.1 : ℂ) ^ 2 else 0))
      else 0 := by
    rintro ⟨e, y⟩
    unfold N
    simp only
    split_ifs with h h1 h2 h3 h3 h1 h2 h3 h3 <;> simp only [LinearMap.comp_apply] <;>
      rw [key e _ _ (by omega) (by omega)]
    all_goals first
      | omega
      | (rw [ite_eq_left (by omega)]; push_cast; ring)
      | (rw [ite_eq_right (by omega), ite_eq_left (by omega)]
         first
          | (subst h2; push_cast; ring)
          | (subst h3; push_cast; ring))
      | (rw [ite_eq_right (by omega), ite_eq_right (by omega)])
  rw [e1, finsum_congr val, finsum_eq_sum_of_support_subset (s := Finset.univ ×ˢ
    (Finset.range (m + 1)).map ⟨fun j : ℕ => -(j : ℤ), fun a b h => by simpa using h⟩)]
  · rw [Finset.sum_product]
    have : ∀ e : E, ∑ y ∈ (Finset.range (m + 1)).map ⟨fun j : ℕ => -(j : ℤ), fun a b h => by simpa using h⟩,
        (if -(m : ℤ) ≤ y ∧ y ≤ 0 then ((-y : ℤ) : ℂ) * (m - (-y : ℤ))
          + ((if y = 0 then m * (μ e : ℂ) ^ 2 else 0) + (if y = -m then m * (μ e : ℂ) ^ 2 else 0)) else 0)
        = ((m : ℂ) ^ 3 - m) / 6 + 2 * m * (μ e : ℂ) ^ 2 := by
      intro e
      rw [Finset.sum_map]
      have : ∀ j ∈ Finset.range (m + 1), (if -(m : ℤ) ≤ -(j : ℤ) ∧ -(j : ℤ) ≤ 0 then
            ((- -(j : ℤ) : ℤ) : ℂ) * (m - (- -(j : ℤ) : ℤ)) + ((if -(j : ℤ) = 0 then m * (μ e : ℂ) ^ 2 else 0)
            + (if -(j : ℤ) = -m then m * (μ e : ℂ) ^ 2 else 0)) else 0)
          = (j : ℂ) * (m - j) + ((if j = 0 then m * (μ e : ℂ) ^ 2 else 0)
            + (if j = m then m * (μ e : ℂ) ^ 2 else 0)) := by
        intro j hj
        rw [Finset.mem_range] at hj
        rw [ite_eq_left ⟨by omega, by omega⟩]
        simp
      refine (Finset.sum_congr rfl this).trans ?_
      rw [Finset.sum_add_distrib, sum_cubic, Finset.sum_add_distrib,
        Finset.sum_ite_eq' _ 0, Finset.sum_ite_eq' _ m, ite_eq_left (by simp), ite_eq_left (by simp)]
      ring
    simp only
    rw [Finset.sum_congr rfl fun e _ => this e, Finset.sum_add_distrib, Finset.sum_const, Finset.card_univ,
      ← Finset.mul_sum, h₀, nsmul_eq_mul]
    push_cast; ring
  · intro x hx
    simp only [Function.mem_support] at hx
    have h1 : -(m : ℤ) ≤ x.2 ∧ x.2 ≤ 0 := by by_contra hc; exact hx (ite_eq_right hc)
    simp only [Finset.coe_product, Set.mem_prod, Finset.coe_univ, Set.mem_univ, true_and, Finset.mem_coe,
      Finset.mem_map, Finset.mem_range]
    exact ⟨x.2.natAbs, by omega, show -((x.2.natAbs : ℕ) : ℤ) = x.2 by omega⟩

/-- Away from `m + n = 0` nothing calm is left. -/
theorem ε_LL_off {m n : ℤ} (h : m + n ≠ 0) : ε (L μ m (L μ n 1)) = 0 := by
  rcases lt_trichotomy m 0 with hm | rfl | hm
  · exact ε_L_neg μ hm _
  · rw [ε_L_zero]
    rcases lt_or_gt_of_ne (by omega : n ≠ 0) with hn | hn
    · rw [ε_L_neg μ hn, mul_zero]
    · rw [L_one μ hn, map_zero, mul_zero]
  · have e1 : ε (L μ m (L μ n 1)) = (1 / 2 : ℂ) * ∑ᶠ x : E × ℤ, ε (L μ m (N μ x.1 (n - x.2) x.2 1)) := by
      rw [L_apply μ n, map_smul, map_smul, smul_eq_mul]
      congr 1
      exact map_lfs (ε ∘ₗ L μ m) _ (N_lf μ n) 1
    rw [e1, finsum_congr (g := fun _ => 0)]
    · simp
    · intro x
      unfold N
      split_ifs with h' <;> rw [LinearMap.comp_apply, ε_L_aa μ _ hm, ε_aa, ε_aa, ite_eq_right (by omega),
        ite_eq_right (by omega)] <;> simp

/-- **The energy with itself**: content = number of bosons. -/
theorem LL (m n : ℤ) (v : Fock E) : L μ m (L μ n v) = L μ n (L μ m v) + ((m : ℂ) - n) • L μ (m + n) v
    + (if m + n = 0 then (Fintype.card E : ℂ) / 12 * ((m : ℂ) ^ 3 - m) else 0) • v := by
  let A : Module.End ℂ (Fock E) := L μ m ∘ₗ L μ n - L μ n ∘ₗ L μ m - ((m : ℂ) - n) • L μ (m + n)
  have hA : ∀ v, A v = L μ m (L μ n v) - L μ n (L μ m v) - ((m : ℂ) - n) • L μ (m + n) v := fun v => rfl
  have comm : ∀ e k v, A (a μ e k v) = a μ e k (A v) := by
    intro e k v
    simp only [hA, La, map_sub, map_smul]
    rw [show m + (n + k) = m + n + k by ring, show n + (m + k) = m + n + k by ring]
    push_cast
    module
  have calm : A 1 = C (constantCoeff (A 1)) :=
    calm_unique μ fun e k hk => by rw [← comm, a_one μ e hk, map_zero]
  have num : constantCoeff (A 1) = if m + n = 0 then (Fintype.card E : ℂ) / 12 * ((m : ℂ) ^ 3 - m) else 0 := by
    rw [← ε_apply, hA, map_sub, map_sub, map_smul, smul_eq_mul]
    by_cases h : m + n = 0
    · rw [ite_eq_left h]
      have hn : n = -m := by omega
      subst hn
      rw [add_neg_cancel, ε_L_zero, ε_one]
      rcases lt_trichotomy m 0 with hm | rfl | hm
      · obtain ⟨k, rfl⟩ : ∃ k : ℕ, m = -k := ⟨m.natAbs, by omega⟩
        have := ε_LL μ k (by omega)
        rw [neg_neg, this, ε_L_neg μ hm]; push_cast; ring
      · simp
      · obtain ⟨k, rfl⟩ : ∃ k : ℕ, m = k := ⟨m.natAbs, by omega⟩
        have := ε_LL μ k (by omega)
        rw [this, ε_L_neg μ (by omega : -(k : ℤ) < 0)]; push_cast; ring
    · rw [ite_eq_right h, ε_LL_off μ h, ε_LL_off μ (by omega : n + m ≠ 0)]
      rcases lt_or_gt_of_ne h with h | h
      · rw [ε_L_neg μ h]; ring
      · rw [L_one μ h, map_zero]; ring
  have fin := of_comm μ comm v
  rw [calm, num, hA, mul_comm, ← smul_eq_C_mul] at fin
  rw [← fin]; module

/-! ## Norms -/

/-- Square of the norm of the state with `s i` quanta of each kind: `∏ (s i)! (n + 1)^(s i)`. -/
noncomputable def W (s : E × ℕ →₀ ℕ) : ℝ := s.prod fun i k => (k.factorial : ℝ) * ((i.2 : ℝ) + 1) ^ k

theorem W_pos (s : E × ℕ →₀ ℕ) : 0 < W s :=
  Finset.prod_pos fun i _ => mul_pos (by exact_mod_cast Nat.factorial_pos _) (by positivity)

theorem W_add (s : E × ℕ →₀ ℕ) (i : E × ℕ) :
    W (s + Finsupp.single i 1) = W s * ((s i + 1) * (i.2 + 1)) := by
  have g : ∀ t : E × ℕ →₀ ℕ, W t = ((t i).factorial : ℝ) * ((i.2 : ℝ) + 1) ^ (t i) * W (t.erase i) := fun t =>
    (Finsupp.mul_prod_erase' t i (fun i k => (k.factorial : ℝ) * ((i.2 : ℝ) + 1) ^ k) fun j => by simp).symm
  have e : (s + Finsupp.single i 1).erase i = s.erase i := by
    ext j; by_cases h : j = i
    · subst h; simp
    · simp [Finsupp.erase_ne h]
  rw [g s, g (s + _), e]
  simp only [Finsupp.add_apply, Finsupp.single_eq_same, Nat.factorial_succ, pow_succ]
  push_cast; ring

theorem fin_right (f : (E × ℕ →₀ ℕ) → ℂ) (g : Fock E) :
    (Function.support fun s => f s * g.coeff s * W s).Finite :=
  g.support.finite_toSet.subset fun s hs => by
    rw [Finset.mem_coe, mem_support_iff]; rintro h; simp [h] at hs

/-- The product of two states. -/
noncomputable def ip (f g : Fock E) : ℂ := ∑ᶠ s, (starRingEnd ℂ) (f.coeff s) * g.coeff s * W s

theorem ip_add (f g h : Fock E) : ip f (g + h) = ip f g + ip f h := by
  unfold ip
  rw [← finsum_add_distrib (fin_right _ g) (fin_right _ h)]
  exact finsum_congr fun s => by simp; ring

theorem ip_smul (f g : Fock E) (c : ℂ) : ip f (c • g) = c * ip f g := by
  unfold ip
  rw [← smul_eq_mul, smul_finsum]
  exact finsum_congr fun s => by simp; ring

theorem conj_finsum {κ : Type} {F : κ → ℂ} (h : (Function.support F).Finite) :
    (starRingEnd ℂ) (∑ᶠ x, F x) = ∑ᶠ x, (starRingEnd ℂ) (F x) := (starRingEnd ℂ).toAddMonoidHom.map_finsum h

theorem ip_symm (f g : Fock E) : (starRingEnd ℂ) (ip g f) = ip f g := by
  unfold ip
  rw [conj_finsum (fin_right _ f)]
  exact finsum_congr fun s => by simp only [map_mul, Complex.conj_conj, Complex.conj_ofReal]; ring

theorem ip_zero (f : Fock E) : ip f 0 = 0 := by simpa using ip_smul f 0 0

theorem ip_add_left (f g h : Fock E) : ip (f + g) h = ip f h + ip g h := by
  rw [← ip_symm, ip_add, map_add, ip_symm, ip_symm]
theorem ip_smul_left (f g : Fock E) (c : ℂ) : ip (c • f) g = (starRingEnd ℂ) c * ip f g := by
  rw [← ip_symm, ip_smul, map_mul, ip_symm]

/-- The product as a map that is linear on the right. -/
noncomputable def ipR (f : Fock E) : Fock E →ₗ[ℂ] ℂ where
  toFun := ip f
  map_add' := ip_add f
  map_smul' c g := ip_smul f g c

theorem ip_self (f : Fock E) : ip f f = ((∑ᶠ s, ‖f.coeff s‖ ^ 2 * W s : ℝ) : ℂ) := by
  unfold ip
  have h : (Function.support fun s => ‖f.coeff s‖ ^ 2 * W s).Finite :=
    f.support.finite_toSet.subset fun s hs => by
      rw [Finset.mem_coe, mem_support_iff]; rintro h; simp [h] at hs
  have := Complex.ofRealHom.toAddMonoidHom.map_finsum h
  refine Eq.trans (finsum_congr fun s => ?_) this.symm
  change _ = ((‖f.coeff s‖ ^ 2 * W s : ℝ) : ℂ)
  rw [mul_comm ((starRingEnd ℂ) _), Complex.mul_conj, Complex.normSq_eq_norm_sq]; push_cast; ring

theorem ip_nonneg (f : Fock E) : 0 ≤ (ip f f).re := by
  rw [ip_self, Complex.ofReal_re]
  exact finsum_nonneg fun s => mul_nonneg (sq_nonneg _) (W_pos s).le

theorem ip_definite (f : Fock E) (h : ip f f = 0) : f = 0 := by
  rw [ip_self, Complex.ofReal_eq_zero] at h
  have hf : (Function.support fun s => ‖f.coeff s‖ ^ 2 * W s).Finite :=
    f.support.finite_toSet.subset fun s hs => by
      rw [Finset.mem_coe, mem_support_iff]; rintro h; simp [h] at hs
  ext s
  rw [finsum_eq_sum_of_support_subset (s := hf.toFinset) _ (by simp)] at h
  have h1 := (Finset.sum_eq_zero_iff_of_nonneg fun s _ => mul_nonneg (sq_nonneg _) (W_pos s).le).mp h s
  by_contra hc
  have hc' : f.coeff s ≠ 0 := hc
  have : ‖f.coeff s‖ ^ 2 * W s ≠ 0 := mul_ne_zero (pow_ne_zero _ (norm_ne_zero_iff.mpr hc')) (W_pos s).ne'
  exact this (h1 (by simpa using this))

/-- Adding a quantum is the adjoint of removing it. -/
theorem ip_X (i : E × ℕ) (f g : Fock E) : ip (X i * f) g = ((i.2 : ℂ) + 1) * ip f (pderiv i g) := by
  unfold ip
  have inj : Function.Injective fun s : E × ℕ →₀ ℕ => s + Finsupp.single i 1 := fun a b h => by simpa using h
  rw [← finsum_mem_univ, finsum_mem_inter_support_eq _ Set.univ
    (Set.range fun s : E × ℕ →₀ ℕ => s + Finsupp.single i 1), finsum_mem_range inj,
    ← smul_eq_mul (a := (i.2 : ℂ) + 1), smul_finsum]
  · refine finsum_congr fun s => ?_
    rw [add_comm s, MvPolynomial.coeff_X_mul, add_comm, coeff_pderiv, W_add]
    simp only [smul_eq_mul]
    push_cast; ring
  · ext s
    simp only [Set.mem_inter_iff, Set.mem_univ, true_and, Function.mem_support, Set.mem_range]
    refine ⟨fun h => ⟨⟨s - Finsupp.single i 1, ?_⟩, h⟩, fun h => h.2⟩
    by_contra hc
    apply h
    rw [MvPolynomial.coeff_X_mul', ite_eq_right, map_zero, zero_mul, zero_mul]
    intro hs
    rw [Finsupp.mem_support_iff] at hs
    apply hc
    ext j; by_cases hj : i = j
    · subst hj; simp; omega
    · simp [hj]

/-- The adjoint of a vibration is the opposite one. -/
theorem a_adj (e : E) (n : ℤ) (f g : Fock E) : ip (a μ e (-n) f) g = ip f (a μ e n g) := by
  have key : ∀ {n : ℤ}, 0 < n → ∀ f g : Fock E, ip (a μ e (-n) f) g = ip f (a μ e n g) := by
    intro n hn f g
    rw [a_neg μ e (by omega), a_pos μ e hn, ip_X, ip_smul, neg_neg]
    have : ((n.toNat - 1 : ℕ) : ℂ) + 1 = n := by
      have : (((n.toNat - 1 : ℕ) : ℤ) + 1) = n := by omega
      exact_mod_cast this
    rw [this]
  rcases lt_trichotomy n 0 with h | rfl | h
  · have := key (by omega : 0 < -n) g f
    rw [neg_neg] at this
    rw [← ip_symm, ← this, ip_symm]
  · rw [neg_zero, a_zero, a_zero, ip_smul, ip_smul_left, Complex.conj_ofReal]
  · exact key h f g

theorem N_adj (e : E) (x y : ℤ) (f g : Fock E) : ip (N μ e (-x) (-y) f) g = ip f (N μ e x y g) := by
  rw [N_symm]
  unfold N
  rcases lt_or_ge y x with h | h
  · rw [ite_eq_right (by omega), ite_eq_right (by omega)]
    simp only [LinearMap.comp_apply, a_adj]
  · rw [ite_eq_left (by omega), ite_eq_left h]
    simp only [LinearMap.comp_apply, a_adj]

theorem L_adj (m : ℤ) (f g : Fock E) : ip (L μ (-m) f) g = ip f (L μ m g) := by
  have h1 : ip f (L μ m g) = (1 / 2) * ∑ᶠ x : E × ℤ, ip f (N μ x.1 (m - x.2) x.2 g) := by
    rw [L_apply, ip_smul]; congr 1; exact map_lfs (ipR f) _ (N_lf μ m) g
  have h2 : ip g (L μ (-m) f) = (1 / 2) * ∑ᶠ x : E × ℤ, ip g (N μ x.1 (-m - x.2) x.2 f) := by
    rw [L_apply, ip_smul]; congr 1; exact map_lfs (ipR g) _ (N_lf μ (-m)) f
  have hf : (Function.support fun x : E × ℤ => ip g (N μ x.1 (-m - x.2) x.2 f)).Finite :=
    (N_lf μ (-m) f).subset fun x hx hc => hx (by
      change ip g (N μ x.1 (-m - x.2) x.2 f) = 0
      rw [show N μ x.1 (-m - x.2) x.2 f = 0 from hc, ip_zero])
  rw [← ip_symm, h2, h1, map_mul, conj_finsum hf,
    ← finsum_comp_equiv ((Equiv.refl E).prodCongr (Equiv.neg ℤ))]
  congr 1
  · rw [show (1 / 2 : ℂ) = ((1 / 2 : ℝ) : ℂ) by push_cast; rfl, Complex.conj_ofReal]
  · refine finsum_congr fun x => ?_
    change (starRingEnd ℂ) (ip g (N μ x.1 (-m - -x.2) (-x.2) f)) = _
    rw [ip_symm, show -m - -x.2 = -(m - x.2) by ring, N_adj]

/-- The energy has a floor: it is a sum of squares. -/
theorem L_floor (v : Fock E) : 0 ≤ (ip v (L μ 0 v)).re := by
  have h1 : ip v (L μ 0 v) = (1 / 2) * ∑ᶠ x : E × ℤ, ip v (N μ x.1 (0 - x.2) x.2 v) := by
    rw [L_apply, ip_smul]; congr 1; exact map_lfs (ipR v) _ (N_lf μ 0) v
  have hf : (Function.support fun x : E × ℤ => ip v (N μ x.1 (0 - x.2) x.2 v)).Finite :=
    (N_lf μ 0 v).subset fun x hx hc => hx (by
      change ip v (N μ x.1 (0 - x.2) x.2 v) = 0
      rw [show N μ x.1 (0 - x.2) x.2 v = 0 from hc, ip_zero])
  have h2 : (∑ᶠ x : E × ℤ, ip v (N μ x.1 (0 - x.2) x.2 v)).re
      = ∑ᶠ x : E × ℤ, (ip v (N μ x.1 (0 - x.2) x.2 v)).re := Complex.reAddGroupHom.map_finsum hf
  rw [h1, show (1 / 2 : ℂ) = ((1 / 2 : ℝ) : ℂ) by push_cast; rfl, Complex.re_ofReal_mul, h2]
  refine mul_nonneg (by norm_num) (finsum_nonneg fun x => ?_)
  unfold N
  split_ifs with h
  · rw [LinearMap.comp_apply, show 0 - x.2 = -x.2 by ring, ← ip_symm, a_adj, Complex.conj_re]
    exact ip_nonneg _
  · rw [LinearMap.comp_apply, show 0 - x.2 = -x.2 by ring, ← ip_symm]
    have := a_adj μ x.1 (-x.2) (a μ x.1 (-x.2) v) v
    rw [neg_neg] at this
    rw [this, Complex.conj_re]
    exact ip_nonneg _

/-- The weights are not negative. -/
theorem weight_nonneg {v : Fock E} (hv : v ≠ 0) {w : ℝ} (h : L μ 0 v = (w : ℂ) • v) : 0 ≤ w := by
  have h1 := L_floor μ v
  rw [h, ip_smul, Complex.re_ofReal_mul] at h1
  have h2 : 0 < (ip v v).re := lt_of_le_of_ne (ip_nonneg v) fun hc => hv (ip_definite v (by
    rw [ip_self] at hc ⊢; rw [Complex.ofReal_re] at hc; rw [← hc, Complex.ofReal_zero]))
  exact nonneg_of_mul_nonneg_left h1 h2

/-- The product in the form that Mathlib asks. -/
@[instance_reducible] noncomputable def core : InnerProductSpace.Core ℂ (Fock E) where
  inner := ip
  conj_inner_symm f g := ip_symm f g
  re_inner_nonneg := ip_nonneg
  add_left := ip_add_left
  smul_left f g c := ip_smul_left f g c
  definite := ip_definite

end FourDStrings.CoreFock
