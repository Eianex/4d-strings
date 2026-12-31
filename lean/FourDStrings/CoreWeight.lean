import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Module
import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Analysis.SpecificLimits.Basic
import Mathlib.Analysis.InnerProductSpace.PiL2
import Mathlib.Analysis.InnerProductSpace.Spectrum
import Mathlib.LinearAlgebra.Charpoly.Basic
import Mathlib.Tactic.LinearCombination

/-!
# FourDStrings.CoreWeight — both one-sided weights are not negative

Author: opus-5.5-high (2026-12-31), `reports/core-lean5.md`. The induction on the total weight is Astra's;
the step without spectra (`gain`) is ours.

A space `D` with a positive inner product carries two ladders, `L₁, L₋₁, R` and `M₁, M₋₁, Q`, that commute
with each other, and the total weight is `R + Q`. `D` need not be complete and the spaces of fixed total
weight **need not be finite-dimensional**. If raising is the adjoint of lowering and the total weight has a
floor, then `0 ≤ R ≤ u` and `0 ≤ Q ≤ u` as forms on the space of total weight `u` (`Ladders.weights`).

*Physics, not proved here:* that the fields of a joining give such a space. Adjointness is the delicate
hypothesis: it asks that the calm state be still under both sides, `∫x²T` included.

The finite versions: `Ladders.split` (a finite-dimensional level splits, with real weights in `[0, u]`),
`no_logarithm`, and `fibre_finite`, Astra's criterion for a finite family. *That the joints of a string give
its map `φ` and its matrix `A` is physics, and is not proved.*

Counter-models: `no_adjoint` (positive norms, two states, floor, but raising is minus the adjoint of
lowering), `no_floor` (everything but the floor) and `one_per_level` (Astra's example: one state per level
does not give a finite family).
-/

namespace FourDStrings.CoreWeight

open scoped InnerProductSpace

section Step

variable {D : Type*} [NormedAddCommGroup D] [InnerProductSpace ℂ D]

/-- The mean of `R` in `v`. -/
noncomputable def mean (R : Module.End ℂ D) (v : D) : ℝ := (⟪R v, v⟫_ℂ).re

theorem re_self (v : D) : (⟪v, v⟫_ℂ).re = ‖v‖ ^ 2 := by
  have := inner_self_eq_norm_sq (𝕜 := ℂ) v
  simpa using this

/-- One ladder: `L₁` lowers, `L₋₁` raises, `R` is the weight, raising is the adjoint of lowering. -/
structure Ladder (L1 Lm R : Module.End ℂ D) : Prop where
  bracket : ∀ v, L1 (Lm v) = Lm (L1 v) + (2 : ℂ) • R v
  lower : ∀ v, R (L1 v) = L1 (R v) - L1 v
  adj : ∀ u v, ⟪L1 u, v⟫_ℂ = ⟪u, Lm v⟫_ℂ

variable {L1 Lm R : Module.End ℂ D}

theorem Ladder.adj' (h : Ladder L1 Lm R) (u v : D) : ⟪Lm u, v⟫_ℂ = ⟪u, L1 v⟫_ℂ := by
  rw [← inner_conj_symm, ← h.adj, inner_conj_symm]

/-- The weight is symmetric: it is half a commutator of adjoint ladders. -/
theorem Ladder.symm (h : Ladder L1 Lm R) (u v : D) : ⟪R u, v⟫_ℂ = ⟪u, R v⟫_ℂ := by
  have e : ∀ x, (2 : ℂ) • R x = L1 (Lm x) - Lm (L1 x) := fun x => by rw [h.bracket]; abel
  have : ⟪(2 : ℂ) • R u, v⟫_ℂ = ⟪u, (2 : ℂ) • R v⟫_ℂ := by
    rw [e, e, inner_sub_left, inner_sub_right, h.adj, h.adj', h.adj', h.adj]
  rw [inner_smul_left, inner_smul_right, Complex.conj_ofNat] at this
  exact mul_left_cancel₀ two_ne_zero this

/-- `‖L₋₁ v‖² = ‖L₁ v‖² + 2⟨R⟩`. -/
theorem Ladder.norms (h : Ladder L1 Lm R) (v : D) : ‖Lm v‖ ^ 2 = ‖L1 v‖ ^ 2 + 2 * mean R v := by
  have : ⟪Lm v, Lm v⟫_ℂ = ⟪L1 v, L1 v⟫_ℂ + 2 * ⟪R v, v⟫_ℂ := by
    rw [← h.adj, h.bracket, inner_add_left, h.adj', inner_smul_left, Complex.conj_ofNat]
  have := congrArg Complex.re this
  rw [Complex.add_re, re_self, re_self] at this
  simpa [mean] using this

/-- Lowering is bounded where raising is bounded one rung below. No completion is needed. -/
theorem Ladder.lower_bound (h : Ladder L1 Lm R) {M : ℝ} (hM0 : 0 ≤ M) {v : D}
    (hM : ‖Lm (L1 v)‖ ^ 2 ≤ M * ‖L1 v‖ ^ 2) : ‖L1 v‖ ^ 2 ≤ M * ‖v‖ ^ 2 := by
  have a : ‖L1 v‖ ^ 2 ≤ ‖v‖ * ‖Lm (L1 v)‖ := by
    rw [← re_self, h.adj]
    exact (Complex.re_le_norm _).trans (norm_inner_le_norm _ _)
  by_cases z : L1 v = 0
  · rw [z, norm_zero]; nlinarith [mul_nonneg hM0 (sq_nonneg ‖v‖)]
  · have p : 0 < ‖L1 v‖ ^ 2 := pow_pos (norm_pos_iff.2 z) 2
    have q : ‖L1 v‖ ^ 2 * ‖L1 v‖ ^ 2 ≤ M * ‖v‖ ^ 2 * ‖L1 v‖ ^ 2 := by
      calc _ = (‖L1 v‖ ^ 2) ^ 2 := by ring
        _ ≤ (‖v‖ * ‖Lm (L1 v)‖) ^ 2 := by gcongr
        _ = ‖v‖ ^ 2 * ‖Lm (L1 v)‖ ^ 2 := by ring
        _ ≤ ‖v‖ ^ 2 * (M * ‖L1 v‖ ^ 2) := by gcongr
        _ = _ := by ring
    exact le_of_mul_le_mul_right q p

/-- **The gain.** `W` is a space that `R` does not leave; one rung below, the weight is not negative and
raising is bounded. If `R ≥ -c` on `W`, then `R ≥ -θ c` with a fixed `θ < 1`. -/
theorem Ladder.gain (h : Ladder L1 Lm R) {W : Submodule ℂ D} (hW : ∀ v ∈ W, R v ∈ W) {M s c : ℝ}
    (hM0 : 0 ≤ M) (hs : 0 < s) (hc : 0 ≤ c)
    (hM : ∀ v ∈ W, ‖Lm (L1 v)‖ ^ 2 ≤ M * ‖L1 v‖ ^ 2) (hpos : ∀ v ∈ W, 0 ≤ mean R (L1 v))
    (hup : ∀ v ∈ W, mean R v + c * ‖v‖ ^ 2 ≤ s * ‖v‖ ^ 2)
    (hlo : ∀ v ∈ W, -c * ‖v‖ ^ 2 ≤ mean R v) :
    ∀ v ∈ W, -(M * s / (2 + M * s) * c) * ‖v‖ ^ 2 ≤ mean R v := by
  intro x hx
  set y := R x + (c : ℂ) • x with hy
  have hyW : y ∈ W := W.add_mem (hW x hx) (W.smul_mem _ hx)
  -- `‖y‖² ≤ s (⟨R⟩ + c)`: the form of `R + c` is not negative on `x - y/s`
  have cross : (⟪R x, y⟫_ℂ).re + c * (⟪x, y⟫_ℂ).re = ‖y‖ ^ 2 := by
    have : ⟪y, y⟫_ℂ = ⟪R x, y⟫_ℂ + (c : ℂ) * ⟪x, y⟫_ℂ := by
      rw [← Complex.conj_ofReal c, ← inner_smul_left, ← inner_add_left]
    rw [← re_self y, this, Complex.add_re, Complex.re_ofReal_mul]
  have cross' : (⟪R y, x⟫_ℂ).re + c * (⟪y, x⟫_ℂ).re = ‖y‖ ^ 2 := by
    rw [h.symm, ← inner_conj_symm y (R x), ← inner_conj_symm y x, Complex.conj_re, Complex.conj_re]
    exact cross
  have hy2 : ‖y‖ ^ 2 ≤ s * (mean R x + c * ‖x‖ ^ 2) := by
    have k := hlo (x - ((s⁻¹ : ℝ) : ℂ) • y) (W.sub_mem hx (W.smul_mem _ hyW))
    have e1 : mean R (x - ((s⁻¹ : ℝ) : ℂ) • y) = mean R x - s⁻¹ * (⟪R x, y⟫_ℂ).re
        - s⁻¹ * (⟪R y, x⟫_ℂ).re + s⁻¹ ^ 2 * mean R y := by
      simp only [mean, map_sub, map_smul, inner_sub_left, inner_sub_right, inner_smul_left,
        inner_smul_right, Complex.conj_ofReal, Complex.sub_re, Complex.re_ofReal_mul]
      ring
    have e2 : ‖x - ((s⁻¹ : ℝ) : ℂ) • y‖ ^ 2 = ‖x‖ ^ 2 - s⁻¹ * (⟪x, y⟫_ℂ).re
        - s⁻¹ * (⟪y, x⟫_ℂ).re + s⁻¹ ^ 2 * ‖y‖ ^ 2 := by
      rw [← re_self, ← re_self x, ← re_self y]
      simp only [inner_sub_left, inner_sub_right, inner_smul_left,
        inner_smul_right, Complex.conj_ofReal, Complex.sub_re, Complex.re_ofReal_mul]
      ring
    rw [e1, e2] at k
    have u := mul_le_mul_of_nonneg_left (hup y hyW) (sq_nonneg s⁻¹)
    have t : s⁻¹ ^ 2 * (s * ‖y‖ ^ 2) = s⁻¹ * ‖y‖ ^ 2 := by field_simp
    have f : s⁻¹ * ‖y‖ ^ 2 ≤ mean R x + c * ‖x‖ ^ 2 := by
      have c1 : s⁻¹ * ((⟪R x, y⟫_ℂ).re + c * (⟪x, y⟫_ℂ).re) = s⁻¹ * ‖y‖ ^ 2 := by rw [cross]
      have c2 : s⁻¹ * ((⟪R y, x⟫_ℂ).re + c * (⟪y, x⟫_ℂ).re) = s⁻¹ * ‖y‖ ^ 2 := by rw [cross']
      nlinarith
    calc ‖y‖ ^ 2 = s * (s⁻¹ * ‖y‖ ^ 2) := by field_simp
      _ ≤ _ := by gcongr
  -- lowering `x` gives almost nothing: there the weight would be `-(c + 1)`
  have low : R (L1 x) = L1 y - ((c + 1 : ℝ) : ℂ) • L1 x := by
    rw [h.lower, hy, map_add, map_smul]; push_cast; module
  have small : ‖L1 x‖ ≤ ‖L1 y‖ := by
    have p := hpos x hx
    rw [mean, low, inner_sub_left, inner_smul_left, Complex.conj_ofReal, Complex.sub_re,
      Complex.re_ofReal_mul, re_self] at p
    have q := (Complex.re_le_norm _).trans (norm_inner_le_norm (𝕜 := ℂ) (L1 y) (L1 x))
    by_contra n
    push Not at n
    nlinarith [norm_nonneg (L1 y), norm_nonneg (L1 x), mul_nonneg hc (sq_nonneg ‖L1 x‖)]
  have b1 : ‖L1 x‖ ^ 2 ≤ M * (s * (mean R x + c * ‖x‖ ^ 2)) :=
    calc ‖L1 x‖ ^ 2 ≤ ‖L1 y‖ ^ 2 := by gcongr
      _ ≤ M * ‖y‖ ^ 2 := h.lower_bound hM0 (hM y hyW)
      _ ≤ _ := by gcongr
  have b2 := h.norms x
  have b3 : 0 ≤ ‖Lm x‖ ^ 2 := by positivity
  have d : 0 < 2 + M * s := by positivity
  have e : -(M * s / (2 + M * s) * c) * ‖x‖ ^ 2 = -(M * s * c * ‖x‖ ^ 2) / (2 + M * s) := by
    field_simp
  rw [e, div_le_iff₀ d]
  nlinarith

/-- **One rung.** Weight not negative and raising bounded one rung below, and `R` bounded above here:
then the weight is not negative here. -/
theorem Ladder.rung (h : Ladder L1 Lm R) {W : Submodule ℂ D} (hW : ∀ v ∈ W, R v ∈ W) {M B : ℝ}
    (hM0 : 0 ≤ M) (hM : ∀ v ∈ W, ‖Lm (L1 v)‖ ^ 2 ≤ M * ‖L1 v‖ ^ 2)
    (hpos : ∀ v ∈ W, 0 ≤ mean R (L1 v)) (hB : ∀ v ∈ W, mean R v ≤ B * ‖v‖ ^ 2) :
    ∀ v ∈ W, 0 ≤ mean R v := by
  set s := |B| + M + 1 with hs
  have s0 : 0 < s := by positivity
  set θ := M * s / (2 + M * s) with hθ
  have θ0 : 0 ≤ θ := by positivity
  have θ1 : θ < 1 := by rw [hθ, div_lt_one (by positivity)]; linarith
  have start : ∀ v ∈ W, -M * ‖v‖ ^ 2 ≤ mean R v := fun v hv => by
    have := h.lower_bound hM0 (hM v hv)
    have := h.norms v
    nlinarith [sq_nonneg ‖Lm v‖, mul_nonneg hM0 (sq_nonneg ‖v‖)]
  have iter : ∀ n : ℕ, ∀ v ∈ W, -(θ ^ n * M) * ‖v‖ ^ 2 ≤ mean R v := by
    intro n
    induction n with
    | zero => simpa using start
    | succ n ih =>
      have le : θ ^ n * M ≤ M := mul_le_of_le_one_left hM0 (pow_le_one₀ θ0 θ1.le)
      have := h.gain hW hM0 s0 (c := θ ^ n * M) (by positivity) hM hpos
        (fun v hv => by
          have := hB v hv
          have := mul_le_mul_of_nonneg_right (le_abs_self B) (sq_nonneg ‖v‖)
          have := mul_le_mul_of_nonneg_right le (sq_nonneg ‖v‖)
          rw [hs]; nlinarith [sq_nonneg ‖v‖]) ih
      intro v hv
      have := this v hv
      rw [pow_succ]
      calc _ = -(θ * (θ ^ n * M)) * ‖v‖ ^ 2 := by ring
        _ ≤ _ := this
  intro v hv
  have lim : Filter.Tendsto (fun n : ℕ => -(θ ^ n * M) * ‖v‖ ^ 2) Filter.atTop (nhds 0) := by
    simpa using (((tendsto_pow_atTop_nhds_zero_of_lt_one θ0 θ1).mul_const M).neg).mul_const (‖v‖ ^ 2)
  exact le_of_tendsto' lim fun n => iter n v hv

end Step

/-! ## Both sides -/

section Both

variable {D : Type*} [NormedAddCommGroup D] [InnerProductSpace ℂ D]

/-- Two ladders, one per side; each side does not move the weight of the other. -/
structure Ladders (L1 Lm R M1 Mm Q : Module.End ℂ D) : Prop where
  left : Ladder L1 Lm R
  right : Ladder M1 Mm Q
  QL : ∀ v, Q (L1 v) = L1 (Q v)
  RM : ∀ v, R (M1 v) = M1 (R v)
  RQ : ∀ v, R (Q v) = Q (R v)

variable {L1 Lm R M1 Mm Q : Module.End ℂ D}

/-- The fields of total weight `u`. It may be infinite-dimensional. -/
def level (R Q : Module.End ℂ D) (u : ℝ) : Submodule ℂ D := Module.End.eigenspace (R + Q) (u : ℂ)

theorem mem_level {u : ℝ} {v : D} : v ∈ level R Q u ↔ R v + Q v = (u : ℂ) • v := by
  rw [level, Module.End.mem_eigenspace_iff, LinearMap.add_apply]

/-- What the induction carries: both weights not negative, and both raisings bounded. -/
def Good (Lm R Mm Q : Module.End ℂ D) (u : ℝ) : Prop :=
  (∀ v ∈ level R Q u, 0 ≤ mean R v ∧ 0 ≤ mean Q v) ∧
  ∃ M : ℝ, 0 ≤ M ∧ ∀ v ∈ level R Q u, ‖Lm v‖ ^ 2 ≤ M * ‖v‖ ^ 2 ∧ ‖Mm v‖ ^ 2 ≤ M * ‖v‖ ^ 2

theorem mean_sum {u : ℝ} {v : D} (hv : v ∈ level R Q u) : mean R v + mean Q v = u * ‖v‖ ^ 2 := by
  have := congrArg (fun x => (⟪x, v⟫_ℂ).re) (mem_level.1 hv)
  simp only [inner_add_left, inner_smul_left, Complex.conj_ofReal, Complex.add_re,
    Complex.re_ofReal_mul, re_self] at this
  exact this

theorem Ladders.step (h : Ladders L1 Lm R M1 Mm Q) {u : ℝ} (g : Good Lm R Mm Q (u - 1)) :
    Good Lm R Mm Q u := by
  obtain ⟨pos, M, M0, hM⟩ := g
  have dL : ∀ v ∈ level R Q u, L1 v ∈ level R Q (u - 1) := fun v hv => by
    rw [mem_level] at *
    have : R v = (u : ℂ) • v - Q v := by rw [← hv]; abel
    rw [h.left.lower, h.QL, this, map_sub, map_smul]; push_cast; module
  have dM : ∀ v ∈ level R Q u, M1 v ∈ level R Q (u - 1) := fun v hv => by
    rw [mem_level] at *
    have : R v = (u : ℂ) • v - Q v := by rw [← hv]; abel
    rw [h.right.lower, h.RM, this, map_sub, map_smul]; push_cast; module
  have sR : ∀ v ∈ level R Q u, R v ∈ level R Q u := fun v hv => by
    rw [mem_level] at *; rw [← h.RQ, ← map_add, hv, map_smul]
  have sQ : ∀ v ∈ level R Q u, Q v ∈ level R Q u := fun v hv => by
    rw [mem_level] at *; rw [h.RQ, ← map_add, hv, map_smul]
  have bL : ∀ v ∈ level R Q u, ‖L1 v‖ ^ 2 ≤ M * ‖v‖ ^ 2 := fun v hv =>
    h.left.lower_bound M0 (hM _ (dL v hv)).1
  have bM : ∀ v ∈ level R Q u, ‖M1 v‖ ^ 2 ≤ M * ‖v‖ ^ 2 := fun v hv =>
    h.right.lower_bound M0 (hM _ (dM v hv)).2
  have aR : ∀ v ∈ level R Q u, mean R v ≤ (u + M) * ‖v‖ ^ 2 := fun v hv => by
    have := mean_sum hv; have := h.right.norms v; have := bM v hv
    nlinarith [sq_nonneg ‖Mm v‖, sq_nonneg ‖M1 v‖]
  have aQ : ∀ v ∈ level R Q u, mean Q v ≤ (u + M) * ‖v‖ ^ 2 := fun v hv => by
    have := mean_sum hv; have := h.left.norms v; have := bL v hv
    nlinarith [sq_nonneg ‖Lm v‖, sq_nonneg ‖L1 v‖]
  have pR := h.left.rung sR M0 (fun v hv => (hM _ (dL v hv)).1) (fun v hv => (pos _ (dL v hv)).1) aR
  have pQ := h.right.rung sQ M0 (fun v hv => (hM _ (dM v hv)).2) (fun v hv => (pos _ (dM v hv)).2) aQ
  refine ⟨fun v hv => ⟨pR v hv, pQ v hv⟩, M + 2 * |u|, by positivity, fun v hv => ?_⟩
  have a := mul_le_mul_of_nonneg_right (le_abs_self u) (sq_nonneg ‖v‖)
  have := mean_sum hv; have := pR v hv; have := pQ v hv
  constructor
  · rw [h.left.norms]; linarith [bL v hv]
  · rw [h.right.norms]; linarith [bM v hv]

/-- **Both one-sided weights are not negative.** The total weights are any real numbers, not assumed
spaced by integers nor positive: only a floor `b` is asked. -/
theorem Ladders.good (h : Ladders L1 Lm R M1 Mm Q) {b : ℝ}
    (floor : ∀ u < b, level R Q u = ⊥) (u : ℝ) : Good Lm R Mm Q u := by
  obtain ⟨n, hn⟩ := exists_nat_gt (u - b)
  induction n generalizing u with
  | zero =>
    have e := floor u (by push_cast at hn; linarith)
    refine ⟨fun v hv => ?_, 0, le_rfl, fun v hv => ?_⟩ <;>
    · rw [e, Submodule.mem_bot] at hv
      simp [hv, mean]
  | succ n ih => exact h.step (ih (u - 1) (by push_cast at hn; linarith))

/-- `0 ≤ R ≤ u` and `0 ≤ Q ≤ u` on the fields of total weight `u`, with nothing about its dimension. -/
theorem Ladders.weights (h : Ladders L1 Lm R M1 Mm Q) {b : ℝ}
    (floor : ∀ u < b, level R Q u = ⊥) {u : ℝ} {v : D} (hv : v ∈ level R Q u) :
    (0 ≤ mean R v ∧ mean R v ≤ u * ‖v‖ ^ 2) ∧ (0 ≤ mean Q v ∧ mean Q v ≤ u * ‖v‖ ^ 2) := by
  obtain ⟨a, b⟩ := (h.good floor u).1 v hv
  have := mean_sum hv
  exact ⟨⟨a, by linarith⟩, ⟨b, by linarith⟩⟩

/-- So the floor, wherever it was put, is zero. -/
theorem Ladders.total_nonneg (h : Ladders L1 Lm R M1 Mm Q) {b : ℝ}
    (floor : ∀ u < b, level R Q u = ⊥) {u : ℝ} {v : D} (hv : v ∈ level R Q u) (v0 : v ≠ 0) :
    0 ≤ u := by
  obtain ⟨⟨a, c⟩, -⟩ := h.weights floor hv
  have : 0 < ‖v‖ ^ 2 := by positivity
  by_contra n
  push Not at n
  nlinarith

/-- A field with a definite left weight `z`, a complex number in principle: `z` is real, `0 ≤ z ≤ u`. -/
theorem Ladders.eigenvalue (h : Ladders L1 Lm R M1 Mm Q) {b : ℝ}
    (floor : ∀ u < b, level R Q u = ⊥) {u : ℝ} {v : D} (hv : v ∈ level R Q u) (v0 : v ≠ 0)
    {z : ℂ} (hz : R v = z • v) : z.im = 0 ∧ 0 ≤ z.re ∧ z.re ≤ u := by
  have p : 0 < ‖v‖ ^ 2 := by positivity
  have im : (⟪v, v⟫_ℂ).im = 0 := inner_self_im (𝕜 := ℂ) v
  have s := h.left.symm v v
  rw [hz, inner_smul_left, inner_smul_right] at s
  have nz : ⟪v, v⟫_ℂ ≠ 0 := inner_self_ne_zero.2 v0
  have m : mean R v = z.re * ‖v‖ ^ 2 := by
    rw [mean, hz, inner_smul_left, Complex.mul_re, im, re_self]; simp
  obtain ⟨⟨a, c⟩, -⟩ := h.weights floor hv
  rw [m] at a c
  exact ⟨Complex.conj_eq_iff_im.1 (mul_right_cancel₀ nz s),
    nonneg_of_mul_nonneg_left a p, le_of_mul_le_mul_right c p⟩

end Both

/-! ## The finite version -/

section Finite

variable {D : Type*} [NormedAddCommGroup D] [InnerProductSpace ℂ D]
variable {L1 Lm R M1 Mm Q : Module.End ℂ D}

/-- **If the space of total weight `u` is finite-dimensional, it splits** into fields of definite left
weight `h`, with `h` real and `0 ≤ h ≤ u`: no logarithms. -/
theorem Ladders.split (h : Ladders L1 Lm R M1 Mm Q) {b : ℝ} (floor : ∀ u < b, level R Q u = ⊥)
    {u : ℝ} [FiniteDimensional ℂ (level R Q u)] :
    level R Q u ≤ ⨆ t : Set.Icc 0 u, Module.End.eigenspace R ((t : ℝ) : ℂ) := by
  have sR : ∀ v ∈ level R Q u, R v ∈ level R Q u := fun v hv => by
    rw [mem_level] at *; rw [← h.RQ, ← map_add, hv, map_smul]
  let T : Module.End ℂ (level R Q u) := R.restrict sR
  have hT : T.IsSymmetric := fun x y => h.left.symm x y
  have top : ⨆ z : ℂ, Module.End.eigenspace T z = ⊤ := by
    rw [← Submodule.orthogonal_eq_bot_iff]
    exact hT.orthogonalComplement_iSup_eigenspaces_eq_bot
  have : (⨆ z : ℂ, Module.End.eigenspace T z).map (level R Q u).subtype
      ≤ ⨆ t : Set.Icc 0 u, Module.End.eigenspace R ((t : ℝ) : ℂ) := by
    rw [Submodule.map_iSup]
    refine iSup_le fun z => ?_
    rintro _ ⟨x, hx, rfl⟩
    by_cases x0 : (x : D) = 0
    · simp [x0]
    have e : R (x : D) = z • (x : D) := congrArg Subtype.val (Module.End.mem_eigenspace_iff.1 hx)
    obtain ⟨i, a, c⟩ := h.eigenvalue floor x.2 x0 e
    refine Submodule.mem_iSup_of_mem (⟨z.re, a, c⟩ : Set.Icc 0 u) ?_
    have zz : ((z.re : ℝ) : ℂ) = z := Complex.ext (by simp) (by simp [i])
    rw [Module.End.mem_eigenspace_iff]
    change R (x : D) = ((z.re : ℝ) : ℂ) • (x : D)
    rw [zz, e]
  rwa [top, Submodule.map_top, Submodule.range_subtype] at this

/-- **No logarithm**, as in step F of `core-final` @ 35e3469e: a nilpotent part that is antisymmetric for a
positive product is zero. -/
theorem no_logarithm (n : Module.End ℂ D) (anti : ∀ a b, ⟪n a, b⟫_ℂ = -⟪a, n b⟫_ℂ)
    (nil : IsNilpotent n) : n = 0 := by
  have sq : ∀ v, n (n v) = 0 → n v = 0 := fun v hv => by
    have := anti v (n v)
    rw [hv, inner_zero_right, neg_zero] at this
    exact inner_self_eq_zero.1 this
  have down : ∀ k : ℕ, ∀ v, (n ^ (k + 1)) v = 0 → n v = 0 := by
    intro k
    induction k with
    | zero => intro v hv; simpa using hv
    | succ k ih =>
      intro v hv
      exact sq v (ih (n v) (by rw [pow_succ] at hv; exact hv))
  obtain ⟨k, hk⟩ := nil
  ext v
  exact down k v (by rw [pow_succ', hk]; simp)

end Finite

section Fibre

open Polynomial

/-- **Astra's criterion.** A finite level `E` of the short string, a linear map `φ` from it to the fields of
the joint, and the one-sided stretch `Θ` that acts on them through a matrix `A` of `E`. Then one and the
same polynomial kills every field of the joint, seen or not seen. -/
theorem fibre_finite {E G : Type*} [AddCommGroup E] [Module ℂ E] [FiniteDimensional ℂ E]
    [AddCommGroup G] [Module ℂ G] (φ : E →ₗ[ℂ] G) (A : Module.End ℂ E) (Θ : Module.End ℂ G)
    (tw : ∀ e, Θ (φ e) = φ (A e)) : ∀ e, aeval Θ A.charpoly (φ e) = 0 := by
  have pw : ∀ (k : ℕ) e, (Θ ^ k) (φ e) = φ ((A ^ k) e) := by
    intro k
    induction k with
    | zero => simp
    | succ k ih => intro e; rw [pow_succ, pow_succ]; change (Θ ^ k) (Θ (φ e)) = _; rw [tw, ih]; rfl
  have all : ∀ (p : ℂ[X]) e, aeval Θ p (φ e) = φ (aeval A p e) := by
    intro p e
    induction p using Polynomial.induction_on' with
    | add p q hp hq => simp [hp, hq]
    | monomial k c => simp [aeval_monomial, pw, Module.algebraMap_end_apply]
  intro e
  rw [all, LinearMap.aeval_self_charpoly]; simp

/-- **One state per level is not enough (Astra's example).** A diagonal operator with different values, all
in `(0, 1]`, one per level: no polynomial but zero kills it, so its powers are independent. -/
theorem one_per_level : ∃ Θ : Module.End ℂ (ℕ → ℂ),
    (∀ n, Θ (Pi.single n 1) = ((1 / (n + 1) : ℝ) : ℂ) • Pi.single n 1) ∧
    ∀ p : ℂ[X], aeval Θ p = 0 → p = 0 := by
  let d : ℕ → ℂ := fun n => ((1 / (n + 1) : ℝ) : ℂ)
  have inj : Function.Injective d := fun m n h => by
    have h1 : (1 / (m + 1) : ℝ) = 1 / (n + 1) := Complex.ofReal_injective h
    have h2 : (m : ℝ) + 1 = n + 1 := by simpa using h1
    exact_mod_cast add_right_cancel h2
  let Θ : Module.End ℂ (ℕ → ℂ) := LinearMap.pi fun n => d n • LinearMap.proj n
  have act : ∀ n, Θ (Pi.single n 1) = d n • Pi.single n 1 := fun n => by
    ext m; by_cases h : m = n
    · subst h; simp [Θ]
    · simp [Θ, h]
  refine ⟨Θ, act, fun p hp => ?_⟩
  refine Polynomial.eq_zero_of_infinite_isRoot p (Set.Infinite.mono ?_ (Set.infinite_range_of_injective inj))
  rintro _ ⟨n, rfl⟩
  have ev : Module.End.HasEigenvector Θ (d n) (Pi.single n 1) :=
    ⟨Module.End.mem_eigenspace_iff.2 (act n), fun h => by simpa using congrFun h n⟩
  have := Module.End.aeval_apply_of_hasEigenvector (p := p) ev
  rw [hp] at this
  have := congrFun this n
  simpa using this.symm

end Fibre

/-! ## Counter-models -/

/-- Two states with positive norms. -/
abbrev Two := EuclideanSpace ℂ (Fin 2)

/-- `(x, y) ↦ (p x + q y, r x + s y)`. -/
noncomputable def op (p q r s : ℝ) : Module.End ℂ Two where
  toFun v := !₂[(p : ℂ) * v 0 + q * v 1, (r : ℂ) * v 0 + s * v 1]
  map_add' u v := by ext i; fin_cases i <;> simp <;> ring
  map_smul' c v := by ext i; fin_cases i <;> simp <;> ring

/-- **Without adjoint ladders it fails**, even with two states, positive norms, a floor and a symmetric
weight. Here raising is *minus* the adjoint of lowering, and one state has `R = -1/2`. -/
theorem no_adjoint : ∃ L1 Lm R : Module.End ℂ Two,
    (∀ v, L1 (Lm v) = Lm (L1 v) + (2 : ℂ) • R v) ∧ (∀ v, R (L1 v) = L1 (R v) - L1 v) ∧
    (∀ u v, ⟪R u, v⟫_ℂ = ⟪u, R v⟫_ℂ) ∧ (∀ u v, ⟪L1 u, v⟫_ℂ = -⟪u, Lm v⟫_ℂ) ∧
    (∀ u < (-1 / 2 : ℝ), level R 0 u = ⊥) ∧
    ∃ v ∈ level R 0 (-1 / 2), mean R v < 0 := by
  refine ⟨op 0 0 1 0, op 0 (-1) 0 0, op (1/2) 0 0 (-1/2), ?_, ?_, ?_, ?_, ?_, ?_⟩
  · intro v; ext i; fin_cases i <;> simp [op]; ring
  · intro v; ext i; fin_cases i <;> simp [op]; ring
  · intro u v; simp [op, PiLp.inner_apply, Complex.conj_ofNat]; ring
  · intro u v; simp [op, PiLp.inner_apply]
  · intro u hu
    rw [eq_bot_iff]
    intro v hv
    rw [mem_level] at hv
    have h0 : ((1/2 - u : ℝ) : ℂ) * v 0 = 0 := by
      have : ((1/2 : ℝ) : ℂ) * v 0 + ((0 : ℝ) : ℂ) * v 1 + 0 = (u : ℂ) * v 0 :=
        congrFun (congrArg (WithLp.ofLp) hv) 0
      push_cast at *; linear_combination this
    have h1 : ((-1/2 - u : ℝ) : ℂ) * v 1 = 0 := by
      have : ((0 : ℝ) : ℂ) * v 0 + ((-1/2 : ℝ) : ℂ) * v 1 + 0 = (u : ℂ) * v 1 :=
        congrFun (congrArg (WithLp.ofLp) hv) 1
      push_cast at *; linear_combination this
    have a0 : v 0 = 0 := (mul_eq_zero.1 h0).resolve_left
      (Complex.ofReal_ne_zero.2 (by intro h; linarith))
    have a1 : v 1 = 0 := (mul_eq_zero.1 h1).resolve_left
      (Complex.ofReal_ne_zero.2 (by intro h; linarith))
    rw [Submodule.mem_bot]
    ext i; fin_cases i <;> simp [a0, a1]
  · refine ⟨!₂[0, 1], ?_, ?_⟩
    · rw [mem_level]; ext i; fin_cases i <;> simp [op]
    · have : op (1/2) 0 0 (-1/2) !₂[0, 1] = (((-1/2 : ℝ)) : ℂ) • !₂[(0 : ℂ), 1] := by
        ext i; fin_cases i <;> simp [op]
      rw [mean, this, inner_smul_left, Complex.conj_ofReal, Complex.re_ofReal_mul, re_self]
      simp [EuclideanSpace.norm_sq_eq]; norm_num

/-! ### Without a floor: the ladder upside down -/

/-- States `e₀, e₁, …`, finite sums, orthonormal. -/
def Down := ℕ →₀ ℂ

noncomputable instance : AddCommGroup Down := inferInstanceAs (AddCommGroup (ℕ →₀ ℂ))
noncomputable instance : Module ℂ Down := inferInstanceAs (Module ℂ (ℕ →₀ ℂ))

/-- The product: `Σ conj (f n) g n`. -/
noncomputable def ip (f g : ℕ →₀ ℂ) : ℂ := f.sum fun n a => (starRingEnd ℂ) a * g n

theorem ip_self (f : ℕ →₀ ℂ) : (ip f f).re = ∑ n ∈ f.support, Complex.normSq (f n) := by
  rw [ip, Finsupp.sum, Complex.re_sum]
  refine Finset.sum_congr rfl fun n _ => ?_
  rw [← Complex.normSq_eq_conj_mul_self, Complex.ofReal_re]

theorem ip_symm (f g : ℕ →₀ ℂ) : (starRingEnd ℂ) (ip g f) = ip f g := by
  classical
  rw [ip, ip, Finsupp.sum_of_support_subset f (Finset.subset_union_left (s₂ := g.support)) _ (by simp),
    Finsupp.sum_of_support_subset g (Finset.subset_union_right (s₁ := f.support)) _ (by simp), map_sum]
  refine Finset.sum_congr rfl fun n _ => ?_
  rw [map_mul, Complex.conj_conj, mul_comm]

theorem ip_nonneg (f : ℕ →₀ ℂ) : 0 ≤ (ip f f).re := by
  rw [ip_self]; exact Finset.sum_nonneg fun n _ => Complex.normSq_nonneg _

theorem ip_smul (f g : ℕ →₀ ℂ) (c : ℂ) : ip (c • f) g = (starRingEnd ℂ) c * ip f g := by
  rw [ip, Finsupp.sum_smul_index' (by simp), ip, Finsupp.mul_sum]
  simp [mul_assoc]

theorem ip_definite (f : ℕ →₀ ℂ) (h : ip f f = 0) : f = 0 := by
  have h' := ip_self f
  rw [h, Complex.zero_re] at h'
  have z := (Finset.sum_eq_zero_iff_of_nonneg fun n _ => Complex.normSq_nonneg _).1 h'.symm
  ext n
  by_cases hn : n ∈ f.support
  · exact Complex.normSq_eq_zero.1 (z n hn)
  · exact Finsupp.notMem_support_iff.1 hn

@[reducible] noncomputable def Down.core : InnerProductSpace.Core ℂ Down where
  inner := ip
  conj_inner_symm f g := ip_symm f g
  re_inner_nonneg f := ip_nonneg f
  add_left f g h := Finsupp.sum_add_index' (f := f) (g := g) (by simp) (by simp [add_mul])
  smul_left f g c := ip_smul f g c
  definite f h := ip_definite f h

noncomputable instance : NormedAddCommGroup Down :=
  @InnerProductSpace.Core.toNormedAddCommGroup ℂ _ _ _ _ Down.core
noncomputable instance : InnerProductSpace ℂ Down := InnerProductSpace.ofCore Down.core.toCore

/-- The state `eₙ`. -/
noncomputable def e (n : ℕ) : Down := Finsupp.single n (1 : ℂ)

theorem inner_e (m n : ℕ) : ⟪e m, e n⟫_ℂ = if m = n then 1 else 0 := by
  change ip (Finsupp.single m (1 : ℂ)) (Finsupp.single n (1 : ℂ)) = _
  rw [ip, Finsupp.sum_single_index (by simp)]
  simp [Finsupp.single_apply, eq_comm]

/-- The operator with given values on the states `eₙ`. -/
noncomputable def lift (f : ℕ → Down) : Module.End ℂ Down := Finsupp.linearCombination ℂ f

theorem lift_e (f : ℕ → Down) (n : ℕ) : lift f (e n) = f n := by
  change Finsupp.linearCombination ℂ f (Finsupp.single n 1) = f n
  simp

theorem ext_e {A B : Down →ₗ[ℂ] Down} (h : ∀ n, A (e n) = B (e n)) : A = B :=
  Finsupp.lhom_ext' (M := ℂ) (N := Down) fun n => LinearMap.ext_ring (h n)

theorem induct {P : Down → Prop} (add : ∀ f g, P f → P g → P (f + g)) (smul : ∀ (c : ℂ) n, P (c • e n))
    (v : Down) : P v := by
  refine Finsupp.induction_linear (motive := P) v (by have := smul 0 0; rwa [zero_smul] at this)
    (fun f g => add f g) fun n c => ?_
  have : (Finsupp.single n c : ℕ →₀ ℂ) = c • Finsupp.single n 1 := by simp
  rw [this]; exact smul c n

/-- **Without a floor it fails:** two commuting ladders (the second one trivial), adjoint, positive norms, and
every state `eₙ` has weight `-(n + 1/2)`. -/
theorem no_floor : ∃ L1 Lm R : Module.End ℂ Down,
    Ladders L1 Lm R 0 0 0 ∧ ∀ n : ℕ, e n ∈ level R 0 (-(n + 1 / 2)) ∧ mean R (e n) < 0 := by
  let L1 := lift fun n => ((n + 1 : ℝ) : ℂ) • e (n + 1)
  let Lm := lift fun n => ((n : ℝ) : ℂ) • e (n - 1)
  let R := lift fun n => ((-(n + 1 / 2) : ℝ) : ℂ) • e n
  have a1 : ∀ n, L1 (e n) = ((n + 1 : ℝ) : ℂ) • e (n + 1) := lift_e _
  have am : ∀ n, Lm (e n) = ((n : ℝ) : ℂ) • e (n - 1) := lift_e _
  have ar : ∀ n, R (e n) = ((-(n + 1 / 2) : ℝ) : ℂ) • e n := lift_e _
  refine ⟨L1, Lm, R, ⟨⟨?_, ?_, ?_⟩, ⟨by simp, by simp, by simp⟩, by simp, by simp, by simp⟩, fun n => ⟨?_, ?_⟩⟩
  · have : L1 ∘ₗ Lm = Lm ∘ₗ L1 + (2 : ℂ) • R := ext_e fun n => by
      cases n with
      | zero => simp [a1, am, ar]
      | succ n =>
        simp only [LinearMap.comp_apply, LinearMap.add_apply, LinearMap.smul_apply, a1, am, ar, map_smul,
          Nat.add_sub_cancel]
        push_cast; module
    exact fun v => LinearMap.congr_fun this v
  · have : R ∘ₗ L1 = L1 ∘ₗ R - L1 := ext_e fun n => by
      simp only [LinearMap.comp_apply, LinearMap.sub_apply, a1, ar, map_smul]
      push_cast; module
    exact fun v => LinearMap.congr_fun this v
  · intro u v
    induction u using induct with
    | add f g hf hg => rw [map_add, inner_add_left, inner_add_left, hf, hg]
    | smul c m =>
      rw [map_smul, inner_smul_left, inner_smul_left]; congr 1
      induction v using induct with
      | add f g hf hg => rw [map_add, inner_add_right, inner_add_right, hf, hg]
      | smul c n =>
        rw [map_smul, inner_smul_right, inner_smul_right, a1, am, inner_smul_left, inner_smul_right,
          inner_e, inner_e, Complex.conj_ofReal]
        cases n with
        | zero => simp
        | succ n =>
          by_cases h : m = n
          · subst h; simp
          · simp [h]
  · rw [mem_level, ar]; simp
  · rw [mean, ar, inner_smul_left, Complex.conj_ofReal, inner_e]
    simp; linarith [(Nat.cast_nonneg n : (0 : ℝ) ≤ n)]

end FourDStrings.CoreWeight
