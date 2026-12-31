import FourDStrings.CoreSides
import Mathlib.LinearAlgebra.Trace
import Mathlib.LinearAlgebra.TensorProduct.Tower

/-!
# FourDStrings.CoreBoth — two checks on the realisation

Author: opus-5.5-high (2026-12-31), `reports/core-lean4.md`.

* `not_finite`: no small space can do it. The brackets of the vibrations and `φ ≠ 0` exclude the zero space and
  every space of finite dimension.
* `both`: `Pushed` speaks of one side and does not ask that the other move. Here both sides move: a whole
  closed string, with the same vibration `n` on each side, the same energy on both, and both pushes at work.
-/

set_option linter.unusedSectionVars false

namespace FourDStrings.CoreReal

open Finset FourDStrings.CoreFock FourDStrings.CorePush
open scoped TensorProduct

variable {ι : Type} [Fintype ι] [DecidableEq ι]

/-- **No trivial space**: the space of a push has infinite dimension. -/
theorem not_finite {a c k κ : ℝ} (P : Pushed ι a c k κ) : ¬ Module.Finite ℂ P.V := by
  intro hf
  obtain ⟨n₀, H⟩ := P.relativity
  obtain ⟨φ, w, -, h0, -⟩ := H n₀ le_rfl
  have h : P.O.a P.p 1 * P.O.a P.p (-1) = P.O.a P.p (-1) * P.O.a P.p 1 + 1 := by
    refine LinearMap.ext fun v => ?_
    have := P.brackets.aa P.p P.p 1 (-1) v
    simpa using this
  have t := congrArg (LinearMap.trace ℂ P.V) h
  rw [map_add, LinearMap.trace_mul_comm, LinearMap.trace_one] at t
  have hz : (Module.finrank ℂ P.V : ℂ) = 0 := by linear_combination -t
  have hz' : Module.finrank ℂ P.V = 0 := by exact_mod_cast hz
  have := Module.finrank_zero_iff.mp hz'
  exact h0 (Subsingleton.elim _ _)

variable {T E T' E' : Type}

/-- States of the two sides together. -/
abbrev Two (E E' : Type) := Fock E ⊗[ℂ] Fock E'

/-- An operator of this side. -/
noncomputable abbrev here (E' : Type) (F : Module.End ℂ (Fock E)) : Module.End ℂ (Two E E') := F.rTensor (Fock E')
/-- An operator of the other side. -/
noncomputable abbrev there (E : Type) (F : Module.End ℂ (Fock E')) : Module.End ℂ (Two E E') := F.lTensor (Fock E)

theorem comm_sides (F : Module.End ℂ (Fock E)) (G : Module.End ℂ (Fock E')) (v : Two E E') :
    there E G (here E' F v) = here E' F (there E G v) := by
  induction v using TensorProduct.inductionOn with
  | tmul x y => simp
  | add x y hx hy => rw [map_add, map_add, map_add, map_add, hx, hy]

theorem here_apply2 {F G : Module.End ℂ (Fock E)} (v : Two E E') : here E' F (here E' G v) = here E' (F * G) v := by
  rw [here, here, here, LinearMap.rTensor_mul]; rfl

variable [Fintype T] [DecidableEq T] [Fintype E] [DecidableEq E]

/-- The operators of this side, on both. -/
noncomputable def ops2 (P : Shape ι T E) (E' : Type) : Modes ι (Two E E') where
  a i n := here E' ((ops P).a i n)
  L n := here E' ((ops P).L n)
  S i j n := here E' ((ops P).S i j n)
  U n := here E' ((ops P).U n)
  R i := here E' ((ops P).R i)

theorem lift2 {F G H : Module.End ℂ (Fock E)} {r : ℂ} (h : ∀ v, F (G v) = G (F v) + H v + r • v) (v : Two E E') :
    here E' F (here E' G v) = here E' G (here E' F v) + here E' H v + r • v := by
  have e : F * G = G * F + H + r • 1 := LinearMap.ext fun v => by simpa using h v
  rw [here_apply2, here_apply2, e]
  simp only [here, LinearMap.rTensor_add, LinearMap.rTensor_smul, LinearMap.add_apply, LinearMap.smul_apply]
  congr 2
  exact congrFun (congrArg DFunLike.coe (LinearMap.rTensor_id (Fock E') (Fock E))) v

theorem lift1 {F G H : Module.End ℂ (Fock E)} {r : ℂ} (h : ∀ v, F (G v) = G (F v) - r • H v) (v : Two E E') :
    here E' F (here E' G v) = here E' G (here E' F v) - r • here E' H v := by
  have e : F * G = G * F - r • H := LinearMap.ext fun v => by simpa using h v
  rw [here_apply2, here_apply2, e]
  simp only [here, LinearMap.rTensor_sub, LinearMap.rTensor_smul, LinearMap.sub_apply, LinearMap.smul_apply]

theorem lift0 {F G : Module.End ℂ (Fock E)} (h : ∀ v, F (G v) = G (F v)) (v : Two E E') :
    here E' F (here E' G v) = here E' G (here E' F v) := by
  have e : F * G = G * F := LinearMap.ext fun v => by simpa using h v
  rw [here_apply2, here_apply2, e]

theorem brackets2 (P : Shape ι T E) (E' : Type) {p q : ι} (hpq : p ≠ q) :
    Brackets (ops2 P E') p q (Fintype.card E) (level P p q) 0 := by
  have B := brackets P hpq
  have z : ∀ {F G : Module.End ℂ (Fock E)} {r : ℂ}, (∀ v, F (G v) = G (F v) + r • v) → ∀ v : Two E E',
      here E' F (here E' G v) = here E' G (here E' F v) + r • v := fun {F G r} h v => by
    have := lift2 (E' := E') (H := 0) (r := r) (fun v => by rw [h v]; simp) v
    simpa using this
  refine ⟨hpq, fun i j m n v => z (B.aa i j m n) v, fun i m n v => lift1 (B.La i m n) v, fun m n v => ?_,
    fun m n v => lift1 (B.LU m n) v, fun m n v => z (B.UU m n) v, fun m n v => z (B.SS m n) v, fun i j m v => ?_,
    fun i j l m n v => lift0 (B.Sa i j l m n) v, fun l m n v => lift0 (B.Ua l m n) v,
    fun i l n v => lift0 (B.Ra i l n) v⟩
  · have := lift2 (E' := E') (H := ((m : ℂ) - n) • (ops P).L (m + n)) (fun v => B.LL m n v) v
    rw [here, here, here, LinearMap.rTensor_smul, LinearMap.smul_apply] at this
    exact this
  · have e : (ops P).S j i m = -(ops P).S i j m := LinearMap.ext fun v => by simpa using B.Santi i j m v
    change here E' ((ops P).S j i m) v = -here E' ((ops P).S i j m) v
    rw [e, here, LinearMap.rTensor_neg, LinearMap.neg_apply]

theorem isPush2 (P : Shape ι T E) (E' : Type) (i : ι) : (ops2 P E').IsPush i (here E' (Q P i)) := by
  have lin : ∀ (m : ℕ) (v : Two E E'), (ops2 P E').term i m v = here E' (termL P i m) v := by
    intro m v
    induction v using TensorProduct.inductionOn with
    | tmul x y =>
      rw [here, LinearMap.rTensor_tmul, termL_eq]
      simp only [Modes.term, ops2, here, LinearMap.rTensor_tmul, TensorProduct.add_tmul, TensorProduct.sub_tmul,
        TensorProduct.sum_tmul, ← TensorProduct.smul_tmul']
    | add x y hx hy =>
      rw [map_add, ← hx, ← hy]
      simp only [Modes.term, map_add, Finset.sum_add_distrib]
      module
  intro v
  have R0 : (ops2 P E').R i v = 0 := by simp [ops2, ops]
  simp only [R0, add_zero, lin]
  induction v using TensorProduct.inductionOn with
  | tmul x y =>
    obtain ⟨N₀, h⟩ := Q_sum P i x
    refine ⟨N₀, fun N hN => ?_⟩
    simp only [here, LinearMap.rTensor_tmul]
    rw [h N hN, TensorProduct.sum_tmul]
  | add x y hx hy =>
    obtain ⟨N₁, h1⟩ := hx (by simp [ops2, ops])
    obtain ⟨N₂, h2⟩ := hy (by simp [ops2, ops])
    refine ⟨max N₁ N₂, fun N hN => ?_⟩
    rw [map_add, h1 N (le_trans (le_max_left _ _) hN), h2 N (le_trans (le_max_right _ _) hN),
      ← Finset.sum_add_distrib]
    exact Finset.sum_congr rfl fun m _ => (map_add _ _ _).symm

/-- `[Q^p, Q^q]` on one quantum, with the numbers of a side. -/
theorem closes_num {P : Shape ι T E} {p q : ι} (hpq : p ≠ q) (hp : Only P p q) (hq : Only P q p) {a : ℝ}
    (hc : (Fintype.card E : ℝ) = 24 * a) (hk : 2 * a + level P p q = 2) {n : ℕ} (hn : 0 < n) :
    Q P p (Q P q (x (P.pos q) n)) = Q P q (Q P p (x (P.pos q) n)) - (2 * ((n : ℂ) - a)) • J P p q (x (P.pos q) n) := by
  have h := closes (P := P) hpq hp hq hn
  have j := (J_a (P := P) hpq (-n) 1).1
  rw [Derivation.map_one_eq_zero, map_zero, zero_add] at j
  have j' : J P p q (x (P.pos q) n) = x (P.pos p) n := j
  have h1 : (Fintype.card E : ℂ) = 24 * a := by exact_mod_cast hc
  have h2 : (level P p q : ℂ) = 2 - 2 * a := by
    have : level P p q = 2 - 2 * a := by linarith
    rw [this]; push_cast; ring
  rw [sub_eq_iff_eq_add.mp h, j', h1, h2]; module

theorem low2 (P : Shape ι T E) (y : Fock E') : Low (ops2 P E') ((1 : Fock E) ⊗ₜ y) := by
  have L := low_one P
  refine ⟨fun i m hm => ?_, fun m hm => ?_, fun i j m hm => ?_, fun m hm => ?_⟩ <;>
    simp only [ops2, here, LinearMap.rTensor_tmul]
  · rw [L.a i m hm, TensorProduct.zero_tmul]
  · rw [L.L m hm, TensorProduct.zero_tmul]
  · rw [L.S i j m hm, TensorProduct.zero_tmul]
  · rw [L.U m hm, TensorProduct.zero_tmul]

variable [Fintype T'] [DecidableEq T'] [Fintype E'] [DecidableEq E']

/-- **A whole closed string**: two sides of the same cost `a`, both with vibrations and with a push that is not
zero. The state is the vibration `n` in the direction `q` on each side. -/
noncomputable def both (P : Shape ι T E) (P' : Shape ι T' E') {p q : ι} (hpq : p ≠ q) (hp : Only P p q)
    (hq : Only P q p) (hp' : Only P' p q) (hq' : Only P' q p) {a : ℝ} (hc : (Fintype.card E : ℝ) = 24 * a)
    (hk : 2 * a + level P p q = 2) (hc' : (Fintype.card E' : ℝ) = 24 * a) (hk' : 2 * a + level P' p q = 2) :
    Pushed ι a (Fintype.card E) (level P p q) 0 where
  V := Two E E'
  O := ops2 P E'
  p := p
  q := q
  brackets := brackets2 P E' hpq
  Qp := here E' (Q P p)
  Qq := here E' (Q P q)
  Qp' := there E (Q P' p)
  Qq' := there E (Q P' q)
  J := here E' (J P p q).toLinearMap
  J' := there E (J P' p q).toLinearMap
  push_p := isPush2 P E' p
  push_q := isPush2 P E' q
  other_p := ⟨fun _ _ _ => comm_sides _ _ _, fun _ _ => comm_sides _ _ _, fun _ _ _ _ => comm_sides _ _ _,
    fun _ _ => comm_sides _ _ _, fun _ _ => comm_sides _ _ _⟩
  other_q := ⟨fun _ _ _ => comm_sides _ _ _, fun _ _ => comm_sides _ _ _, fun _ _ _ _ => comm_sides _ _ _,
    fun _ _ => comm_sides _ _ _, fun _ _ => comm_sides _ _ _⟩
  other_J := ⟨fun _ _ _ => comm_sides _ _ _, fun _ _ => comm_sides _ _ _, fun _ _ _ _ => comm_sides _ _ _,
    fun _ _ => comm_sides _ _ _, fun _ _ => comm_sides _ _ _⟩
  turn_q m v := by
    have := lift1 (E' := E') (r := -1) (H := b (P.pos p) m) (fun v => by
      have := (J_a (P := P) hpq m v).1; rw [neg_smul, one_smul, sub_neg_eq_add]; exact this) v
    refine this.trans ?_
    change _ = here E' (b (P.pos q) m) (here E' (J P p q).toLinearMap v) + here E' (b (P.pos p) m) v
    module
  turn_p m v := by
    have := lift1 (E' := E') (r := 1) (H := b (P.pos q) m) (fun v => by
      have := (J_a (P := P) hpq m v).2; rw [one_smul]; exact this) v
    rw [one_smul] at this
    exact this
  relativity := by
    refine ⟨1, fun n hn => ⟨(1 : Fock E) ⊗ₜ x (P'.pos q) n, 0, 4 * (n - a), ?_, low2 P _, ?_, ?_, ?_, ?_, ?_⟩⟩
    · intro h0
      have hx : x (P'.pos q) n ≠ 0 := by rw [x_pos _ hn]; exact MvPolynomial.X_ne_zero _
      have h1 := congrArg (fun z => TensorProduct.lid ℂ (Fock E') ((ε (E := E)).rTensor (Fock E') z)) h0
      simp only [LinearMap.rTensor_tmul, ε_one, TensorProduct.lid_tmul, one_smul, map_zero] at h1
      exact hx h1
    · have : (ops2 P E').R p ((1 : Fock E) ⊗ₜ x (P'.pos q) n) = 0 := by simp [ops2, ops]
      rw [this]
      exact ⟨fun _ _ _ => map_zero _, fun _ _ => map_zero _, fun _ _ _ _ => map_zero _, fun _ _ => map_zero _⟩
    · have : (ops2 P E').R q ((1 : Fock E) ⊗ₜ x (P'.pos q) n) = 0 := by simp [ops2, ops]
      rw [this]
      exact ⟨fun _ _ _ => map_zero _, fun _ _ => map_zero _, fun _ _ _ _ => map_zero _, fun _ _ => map_zero _⟩
    · have : ℓ 0 (1 : Fock E) = 0 := by unfold ℓ; rw [L_zero_one]; simp [h₀]
      change (ℓ 0 (1 : Fock E)) ⊗ₜ _ = _
      rw [this]; simp
    · have h1 : ℓ 0 (1 : Fock E) = 0 := by unfold ℓ; rw [L_zero_one]; simp [h₀]
      have h2 : ℓ 0 (x (P.pos q) n) = (n : ℂ) • x (P.pos q) n := by
        unfold x; rw [ℓb, h1, map_zero, zero_add]; push_cast; module
      change (ℓ 0 (x (P.pos q) n)) ⊗ₜ _ - (a : ℂ) • (x (P.pos q) n ⊗ₜ _) = _ • (x (P.pos q) n ⊗ₜ _)
      rw [h2, ← TensorProduct.smul_tmul']; module
    · change (here E' (Q P p) + there E (Q P' p)) ((here E' (Q P q) + there E (Q P' q))
          (x (P.pos q) n ⊗ₜ x (P'.pos q) n)) - (here E' (Q P q) + there E (Q P' q))
          ((here E' (Q P p) + there E (Q P' p)) (x (P.pos q) n ⊗ₜ x (P'.pos q) n))
        = _ • (here E' (J P p q).toLinearMap + there E (J P' p q).toLinearMap) (x (P.pos q) n ⊗ₜ x (P'.pos q) n)
      simp only [LinearMap.add_apply, map_add, here, there, LinearMap.rTensor_tmul, LinearMap.lTensor_tmul]
      change _ = _ • (J P p q (x (P.pos q) n) ⊗ₜ x (P'.pos q) n + x (P.pos q) n ⊗ₜ J P' p q (x (P'.pos q) n))
      rw [closes_num hpq hp hq hc hk hn, closes_num hpq hp' hq' hc' hk' hn]
      simp only [TensorProduct.sub_tmul, TensorProduct.tmul_sub, ← TensorProduct.smul_tmul', TensorProduct.tmul_smul]
      module

/-- On that string both sides weigh the same over their cost: `L₀ - a = L̄₀ - a = n - a`. -/
theorem same_weight (P : Shape ι T E) (P' : Shape ι T' E') (q : ι) (n : ℕ) :
    here E' (ℓ 0) (x (P.pos q) n ⊗ₜ x (P'.pos q) n) = there E (ℓ 0) (x (P.pos q) n ⊗ₜ x (P'.pos q) n) := by
  have h : ∀ {F : Type} [Fintype F] [DecidableEq F] (e : F), ℓ 0 (x e n) = (n : ℂ) • x e n := by
    intro F _ _ e
    have h1 : ℓ 0 (1 : Fock F) = 0 := by unfold ℓ; rw [L_zero_one]; simp [h₀]
    unfold x; rw [ℓb, h1, map_zero, zero_add]; push_cast; module
  simp only [here, there, LinearMap.rTensor_tmul, LinearMap.lTensor_tmul, h, TensorProduct.tmul_smul,
    ← TensorProduct.smul_tmul']

end FourDStrings.CoreReal
