import FourDStrings.CoreFock
import FourDStrings.CorePush
import Mathlib.RingTheory.PowerSeries.Basic

/-!
# FourDStrings.CoreReal — the hypothesis `Pushed` has a realisation

Author: opus-5.5-high (2026-12-31), `reports/core-lean4.md`.

`CorePush.Pushed` lists what the hand proof gives to the machine. Here one side is built that has all of it:
one free boson for each position, one for the own turn of each plane, and as many more as the content needs.
The trembling operators are those of `CoreFock`; `U` and the piece `R` are zero.

The heart is `closes`: on the vibration `n` of the calm state, the two pushes in the two orders differ by the
turn times the energy, as a whole state and not only in its projection. The part with three quanta cancels as
an identity between formal power series (`tree`); the part with one quantum gives the numbers.
-/

set_option linter.unusedSectionVars false

namespace FourDStrings.CoreReal

open Finset MvPolynomial FourDStrings.CoreFock FourDStrings.CorePush

/-- Which free boson of the list `E` is each position and each own turn. `σ i j t` says how the own turn `t`
acts in the plane `i j`. -/
structure Shape (ι T E : Type) where
  pos : ι → E
  own : T → E
  pos_inj : Function.Injective pos
  own_inj : Function.Injective own
  ne : ∀ i t, pos i ≠ own t
  σ : ι → ι → T → ℝ
  anti : ∀ i j t, σ j i t = -σ i j t

variable {ι T E : Type} [Fintype ι] [DecidableEq ι] [Fintype T] [DecidableEq T] [Fintype E] [DecidableEq E]

/-- The vibrations, with no momentum. -/
noncomputable def b (e : E) (n : ℤ) : Module.End ℂ (Fock E) := CoreFock.a 0 e n
/-- The local energy, with no momentum. -/
noncomputable def ℓ (n : ℤ) : Module.End ℂ (Fock E) := CoreFock.L 0 n

theorem bb (e f : E) (m n : ℤ) (v : Fock E) :
    b e m (b f n v) = b f n (b e m v) + (if e = f ∧ m + n = 0 then (m : ℂ) else 0) • v := aa 0 e f m n v
theorem ℓb (e : E) (m n : ℤ) (v : Fock E) : ℓ m (b e n v) = b e n (ℓ m v) - (n : ℂ) • b e (m + n) v :=
  La 0 e m n v
theorem ℓℓ (m n : ℤ) (v : Fock E) : ℓ m (ℓ n v) = ℓ n (ℓ m v) + ((m : ℂ) - n) • ℓ (m + n) v
    + (if m + n = 0 then (Fintype.card E : ℂ) / 12 * ((m : ℂ) ^ 3 - m) else 0) • v := LL 0 m n v
theorem b_one (e : E) {n : ℤ} (h : 0 ≤ n) : b e n 1 = 0 := by
  rcases h.eq_or_lt with rfl | h
  · unfold b; rw [a_zero]; simp
  · exact a_one 0 e h
theorem ℓ_one {n : ℤ} (h : 0 < n) : (ℓ n (1 : Fock E)) = 0 := L_one 0 h

/-- The own turn. -/
noncomputable def turn (P : Shape ι T E) (i j : ι) (n : ℤ) : Module.End ℂ (Fock E) :=
  ∑ t, (P.σ i j t : ℂ) • b (P.own t) n

theorem turn_apply (P : Shape ι T E) (i j : ι) (n : ℤ) (v : Fock E) :
    turn P i j n v = ∑ t, (P.σ i j t : ℂ) • b (P.own t) n v := by
  simp [turn, LinearMap.sum_apply]

/-- The operators. -/
noncomputable def ops (P : Shape ι T E) : Modes ι (Fock E) where
  a i n := b (P.pos i) n
  L n := ℓ n
  S i j n := turn P i j n
  U _ := 0
  R _ := 0

variable (P : Shape ι T E)

/-- The level of the own turn in the plane `p q`. -/
def level (p q : ι) : ℝ := ∑ t, P.σ p q t ^ 2

theorem turn_turn (p q i j : ι) (m n : ℤ) (v : Fock E) : turn P p q m (turn P i j n v)
    = turn P i j n (turn P p q m v)
      + (if m + n = 0 then ((∑ t, P.σ p q t * P.σ i j t : ℝ) : ℂ) * m else 0) • v := by
  rw [turn_apply P i j n v, turn_apply P p q m v, map_sum, map_sum]
  simp only [map_smul, turn_apply]
  have h : ∀ s t : T, b (P.own s) m (b (P.own t) n v)
      = b (P.own t) n (b (P.own s) m v) + (if s = t ∧ m + n = 0 then (m : ℂ) else 0) • v := by
    intro s t
    rw [bb]; simp only [P.own_inj.eq_iff]
  have e1 : ∀ t, (P.σ i j t : ℂ) • ∑ s, (P.σ p q s : ℂ) • b (P.own s) m (b (P.own t) n v)
      = (P.σ i j t : ℂ) • ∑ s, (P.σ p q s : ℂ) • b (P.own t) n (b (P.own s) m v)
        + (if m + n = 0 then ((P.σ p q t * P.σ i j t : ℝ) : ℂ) * m else 0) • v := by
    intro t
    have : ∀ s, (P.σ p q s : ℂ) • b (P.own s) m (b (P.own t) n v)
        = (P.σ p q s : ℂ) • b (P.own t) n (b (P.own s) m v)
          + (if s = t then (P.σ p q t : ℂ) • (if m + n = 0 then (m : ℂ) else 0) • v else 0) := by
      intro s
      rw [h]
      by_cases e : s = t
      · simp only [e, true_and, ite_true, smul_add]
      · simp only [e, false_and, ite_false, zero_smul, add_zero]
    rw [Finset.sum_congr rfl fun s _ => this s, Finset.sum_add_distrib, Finset.sum_ite_eq' _ t,
      ite_eq_left (Finset.mem_univ t), smul_add, smul_smul, smul_smul]
    refine congrArg₂ (· + ·) rfl (congrArg (· • v) ?_)
    split_ifs <;> push_cast <;> ring
  rw [Finset.sum_congr rfl fun t _ => e1 t, Finset.sum_add_distrib, ← Finset.sum_smul]
  refine congrArg₂ (· + ·) ?_ (congrArg (· • v) ?_)
  · simp only [Finset.smul_sum]
    rw [Finset.sum_comm]
    exact Finset.sum_congr rfl fun t _ => Finset.sum_congr rfl fun s _ => by
      rw [smul_smul, smul_smul, mul_comm]
  · split_ifs
    · push_cast; rw [Finset.sum_mul]
    · simp

/-- **The brackets.** -/
theorem brackets {p q : ι} (hpq : p ≠ q) :
    Brackets (ops P) p q (Fintype.card E) (level P p q) 0 where
  ne := hpq
  aa i j m n v := by
    have := bb (P.pos i) (P.pos j) m n v
    simp only [P.pos_inj.eq_iff] at this
    exact this
  La i m n v := ℓb _ m n v
  LL m n v := by
    have := ℓℓ (E := E) m n v
    push_cast
    exact this
  LU m n v := by simp [ops]
  UU m n v := by simp [ops]
  SS m n v := by
    have := turn_turn P p q p q m n v
    simp only [← sq] at this
    exact this
  Santi i j m v := by
    change turn P j i m v = -turn P i j m v
    simp only [turn_apply, ← Finset.sum_neg_distrib]
    exact Finset.sum_congr rfl fun t _ => by rw [P.anti i j t]; push_cast; module
  Sa i j l m n v := by
    change turn P i j m (b (P.pos l) n v) = b (P.pos l) n (turn P i j m v)
    simp only [turn_apply, map_sum, map_smul]
    refine Finset.sum_congr rfl fun t _ => ?_
    rw [bb, ite_eq_right (fun h => P.ne l t h.1.symm), zero_smul, add_zero]
  Ua l m n v := by simp [ops]
  Ra i l n v := by simp [ops]

/-- The calm state is the lowest. -/
theorem low_one : Low (ops P) 1 where
  a i m hm := b_one _ hm
  L m hm := ℓ_one hm
  S i j m hm := by
    change turn P i j m 1 = 0
    rw [turn_apply]; exact Finset.sum_eq_zero fun t _ => by rw [b_one _ hm.le, smul_zero]
  U m hm := by simp [ops]

theorem low_zero : Low (ops P) 0 :=
  ⟨fun _ _ _ => map_zero _, fun _ _ => map_zero _, fun _ _ _ _ => map_zero _, fun _ _ => map_zero _⟩

/-! ## The push -/

/-- One term of the push, as an operator. -/
noncomputable def termL (i : ι) (m : ℕ) : Module.End ℂ (Fock E) :=
  (1 / (m : ℂ)) • (b (P.pos i) (-m) ∘ₗ ℓ m - ℓ (-m) ∘ₗ b (P.pos i) m)
  + Complex.I • ∑ j, (b (P.pos j) (-m) ∘ₗ turn P i j m + turn P i j (-m) ∘ₗ b (P.pos j) m)

theorem termL_eq (i : ι) (m : ℕ) (v : Fock E) : termL P i m v = (ops P).term i m v := by
  simp [termL, Modes.term, ops, LinearMap.sum_apply]

theorem ℓ_high (v : Fock E) : ∃ N : ℕ, ∀ m : ℤ, (N : ℤ) < m → ℓ m v = 0 := by
  obtain ⟨M, hM⟩ := a_high 0 v
  refine ⟨2 * M, fun m hm => ?_⟩
  push_cast at hm
  unfold ℓ
  rw [L_apply, finsum_congr (g := fun _ => 0)]
  · simp
  · intro x
    unfold N
    split_ifs with h <;> rw [LinearMap.comp_apply, hM _ _ (by omega), map_zero]

theorem term_high (i : ι) (v : Fock E) : ∃ N : ℕ, ∀ m : ℕ, N < m → termL P i m v = 0 := by
  obtain ⟨M, hM⟩ := a_high 0 v
  obtain ⟨M', hM'⟩ := ℓ_high v
  refine ⟨max M M', fun m hm => ?_⟩
  have h1 : ∀ e, b e m v = 0 := fun e => hM e m (by omega)
  have h2 := hM' m (by omega)
  have h3 : ∀ j, turn P i j m v = 0 := fun j => by
    rw [turn_apply]; exact Finset.sum_eq_zero fun t _ => by rw [h1, smul_zero]
  simp only [termL, LinearMap.add_apply, LinearMap.smul_apply, LinearMap.sub_apply, LinearMap.comp_apply,
    LinearMap.sum_apply, h1, h2, h3, map_zero, sub_zero, smul_zero, add_zero, Finset.sum_const_zero]

/-- The family of the terms, from 1 on. -/
noncomputable def fam (i : ι) (m : ℕ) : Module.End ℂ (Fock E) := if m = 0 then 0 else termL P i m

theorem fam_high (i : ι) (v : Fock E) : ∃ N : ℕ, ∀ m : ℕ, N < m → fam P i m v = 0 := by
  obtain ⟨M, hM⟩ := term_high P i v
  exact ⟨M, fun m hm => by rw [fam, ite_eq_right (by omega), hM m hm]⟩

theorem push_lf (i : ι) : LF (fam P i) := by
  intro v
  obtain ⟨M, hM⟩ := fam_high P i v
  refine (Set.finite_Iic M).subset fun m hm => ?_
  by_contra hc
  exact hm (hM m (by simpa using hc))

/-- **The push**, the whole infinite sum. -/
noncomputable def Q (i : ι) : Module.End ℂ (Fock E) := lfs (fam P i) (push_lf P i)

theorem Q_sum (i : ι) (v : Fock E) : ∃ N₀ : ℕ, ∀ N ≥ N₀, Q P i v = ∑ m ∈ Icc 1 N, termL P i m v := by
  obtain ⟨M, hM⟩ := fam_high P i v
  refine ⟨M, fun N hN => ?_⟩
  rw [Q, lfs_apply, finsum_eq_sum_of_support_subset (s := Icc 1 N)]
  · refine Finset.sum_congr rfl fun m hm => ?_
    rw [Finset.mem_Icc] at hm
    rw [fam, ite_eq_right (by omega)]
  · intro m hm
    rw [Finset.coe_Icc, Set.mem_Icc]
    by_contra hc
    apply hm
    by_cases h : m = 0
    · simp [h, fam]
    · exact hM m (by omega)

theorem isPush (i : ι) : (ops P).IsPush i (Q P i) := by
  intro v
  obtain ⟨N₀, h⟩ := Q_sum P i v
  refine ⟨N₀, fun N hN => ?_⟩
  rw [h N hN, Finset.sum_congr rfl fun m _ => termL_eq P i m v]
  simp [ops]

/-- One quantum. -/
noncomputable def x (e : E) (n : ℕ) : Fock E := b e (-n) 1

theorem x_zero (e : E) : x e 0 = 0 := b_one e (by simp)

theorem x_pos (e : E) {n : ℕ} (h : 0 < n) : x e n = X (e, n - 1) := by
  unfold x b; rw [a_neg 0 e (by omega), mul_one, show (- -(n : ℤ)).toNat = n by omega]

theorem b_neg (e : E) {n : ℕ} (h : 0 < n) (v : Fock E) : b e (-n) v = x e n * v := by
  rw [x_pos e h]; unfold b; rw [a_neg 0 e (by omega), show (- -(n : ℤ)).toNat = n by omega]

theorem b_mul (e f : E) (m : ℤ) {n : ℕ} (hn : 0 < n) (v : Fock E) :
    b e m (x f n * v) = x f n * b e m v + (if e = f ∧ m = n then (m : ℂ) else 0) • v := by
  rw [← b_neg f hn, bb, b_neg f hn]
  simp only [add_neg_eq_zero]

theorem ℓ_mul (f : E) (m : ℤ) {n : ℕ} (hn : 0 < n) (v : Fock E) :
    ℓ m (x f n * v) = x f n * ℓ m v + (n : ℂ) • b f (m - n) v := by
  rw [← b_neg f hn, ℓb, b_neg f hn, sub_eq_add_neg m]; push_cast; module

/-! ### Two raisings at once -/

/-- What two raisings do together to an operator. -/
noncomputable def dd (p q : Fock E) (F : Module.End ℂ (Fock E)) (v : Fock E) : Fock E :=
  F (p * (q * v)) - p * F (q * v) - q * F (p * v) + p * (q * F v)

theorem dd_add (p q v : Fock E) (F G : Module.End ℂ (Fock E)) : dd p q (F + G) v = dd p q F v + dd p q G v := by
  simp only [dd, LinearMap.add_apply]; ring
theorem dd_sub (p q v : Fock E) (F G : Module.End ℂ (Fock E)) : dd p q (F - G) v = dd p q F v - dd p q G v := by
  simp only [dd, LinearMap.sub_apply]; ring
theorem dd_smul (p q v : Fock E) (c : ℂ) (F : Module.End ℂ (Fock E)) : dd p q (c • F) v = c • dd p q F v := by
  simp only [dd, LinearMap.smul_apply, smul_eq_C_mul]; ring
theorem dd_sum {κ : Type} (s : Finset κ) (p q v : Fock E) (F : κ → Module.End ℂ (Fock E)) :
    dd p q (∑ k ∈ s, F k) v = ∑ k ∈ s, dd p q (F k) v := by
  classical
  induction s using Finset.induction_on with
  | empty => simp [dd]
  | insert k s hk ih => rw [Finset.sum_insert hk, Finset.sum_insert hk, dd_add, ih]
theorem dd_mul (p q v : Fock E) (e : E) {m : ℕ} (hm : 0 < m) (F : Module.End ℂ (Fock E)) :
    dd p q (b e (-m) ∘ₗ F) v = x e m * dd p q F v := by
  simp only [dd, LinearMap.comp_apply, b_neg e hm]; ring

theorem dd_ℓ (e f : E) (m : ℤ) {r s : ℕ} (hr : 0 < r) (hs : 0 < s) (v : Fock E) :
    dd (x e r) (x f s) (ℓ m) v = (if e = f ∧ m = r + s then (r : ℂ) * s else 0) • v := by
  unfold dd
  rw [ℓ_mul e m hr, ℓ_mul f m hs, ℓ_mul e m hr, b_mul _ _ _ hs]
  by_cases h : e = f ∧ m = r + s
  · rw [ite_eq_left h, ite_eq_left ⟨h.1, by omega⟩]
    have : ((m - r : ℤ) : ℂ) = s := by exact_mod_cast (by omega : m - r = s)
    rw [this]; simp only [smul_eq_C_mul, map_mul]; ring
  · rw [ite_eq_right h, ite_eq_right (fun h' => h ⟨h'.1, by omega⟩)]
    simp only [smul_eq_C_mul, map_zero]; ring

theorem dd_bb (g h e f : E) {m r s : ℕ} (hm : 0 < m) (hr : 0 < r) (hs : 0 < s) (v : Fock E) :
    dd (x e r) (x f s) (b g (-m) ∘ₗ b h m) v = 0 := by
  rw [dd_mul _ _ _ _ hm]
  unfold dd
  rw [b_mul _ _ _ hr, b_mul _ _ _ hs, b_mul _ _ _ hr]
  simp only [smul_eq_C_mul]; ring

theorem dd_ℓb (g e f : E) {m r s : ℕ} (hm : 0 < m) (hr : 0 < r) (hs : 0 < s) (v : Fock E) :
    dd (x e r) (x f s) (ℓ (-m) ∘ₗ b g m) v =
      (if g = e ∧ m = r then (m : ℂ) * s else 0) • (x f (r + s) * v)
      + (if g = f ∧ m = s then (m : ℂ) * r else 0) • (x e (r + s) * v) := by
  have n1 : ∀ (f : E) (s : ℕ) (w : Fock E), b f (-(m : ℤ) - s) w = x f (m + s) * w := fun f s w => by
    rw [← b_neg f (by omega)]; congr 2; push_cast; ring
  unfold dd
  simp only [LinearMap.comp_apply]
  rw [b_mul _ _ _ hr, b_mul _ _ _ hs, b_mul _ _ _ hr]
  simp only [map_add, map_smul, mul_add, mul_smul_comm]
  rw [ℓ_mul e _ hr, ℓ_mul f _ hs, ℓ_mul e _ hr, ℓ_mul f _ hs, ℓ_mul e _ hr]
  simp only [n1, Nat.cast_inj]
  have t1 : ∀ w : Fock E, (if g = e ∧ m = r then (m : ℂ) * s else 0) • (x f (r + s) * w)
      = (if g = e ∧ m = r then (m : ℂ) else 0) • (s : ℂ) • (x f (m + s) * w) := fun w => by
    split_ifs with h
    · rw [h.2, smul_smul]
    · simp
  have t2 : ∀ w : Fock E, (if g = f ∧ m = s then (m : ℂ) * r else 0) • (x e (r + s) * w)
      = (if g = f ∧ m = s then (m : ℂ) else 0) • (r : ℂ) • (x e (m + r) * w) := fun w => by
    split_ifs with h
    · rw [h.2, smul_smul, add_comm]
    · simp
  rw [t1, t2]
  simp only [Int.cast_natCast, smul_eq_C_mul]; ring

/-- What two raisings do together to one term of the push: one quantum, or nothing. -/
theorem dd_term (i : ι) (e f : E) {m r s : ℕ} (hm : 0 < m) (hr : 0 < r) (hs : 0 < s) (v : Fock E) :
    dd (x e r) (x f s) (termL P i m) v =
      (if m = r + s then (if e = f then (r : ℂ) * s / (r + s) else 0) • (x (P.pos i) (r + s) * v) else 0)
      - (if m = r then (if P.pos i = e then (s : ℂ) else 0) • (x f (r + s) * v) else 0)
      - (if m = s then (if P.pos i = f then (r : ℂ) else 0) • (x e (r + s) * v) else 0) := by
  have hm0 : (m : ℂ) ≠ 0 := by exact_mod_cast hm.ne'
  have z : ∀ j, dd (x e r) (x f s) (b (P.pos j) (-m) ∘ₗ turn P i j m + turn P i j (-m) ∘ₗ b (P.pos j) m) v
      = 0 := by
    intro j
    have e1 : b (P.pos j) (-m) ∘ₗ turn P i j m
        = ∑ t, (P.σ i j t : ℂ) • (b (P.pos j) (-m) ∘ₗ b (P.own t) m) := by
      refine LinearMap.ext fun v => ?_
      simp only [turn, LinearMap.comp_apply, LinearMap.sum_apply, LinearMap.smul_apply, map_sum, map_smul]
    have e2 : turn P i j (-m) ∘ₗ b (P.pos j) m
        = ∑ t, (P.σ i j t : ℂ) • (b (P.own t) (-m) ∘ₗ b (P.pos j) m) := by
      refine LinearMap.ext fun v => ?_
      simp only [turn, LinearMap.comp_apply, LinearMap.sum_apply, LinearMap.smul_apply]
    rw [e1, e2, dd_add, dd_sum, dd_sum]
    simp only [dd_smul, dd_bb _ _ _ _ hm hr hs, smul_zero, Finset.sum_const_zero, add_zero]
  rw [termL, dd_add, dd_smul, dd_smul, dd_sum, Finset.sum_congr rfl fun j _ => z j, Finset.sum_const_zero,
    smul_zero, add_zero, dd_sub, dd_mul _ _ _ _ hm, dd_ℓ e f m hr hs, dd_ℓb _ _ _ hm hr hs, smul_sub, smul_add,
    mul_smul_comm, smul_smul, smul_smul, smul_smul, sub_sub]
  have hc : ((m : ℤ) = r + s) ↔ (m = r + s) := by omega
  simp only [hc]
  congr 1
  · by_cases h : m = r + s
    · subst h
      by_cases h' : e = f
      · simp only [h', and_self, ite_true]; congr 1; push_cast; ring
      · simp [h']
    · simp [h]
  · congr 1
    · by_cases h : m = r
      · by_cases h' : P.pos i = e
        · simp only [h, h', and_self, ite_true]; congr 1; rw [← h]; field_simp
        · simp [h']
      · simp [h]
    · by_cases h : m = s
      · by_cases h' : P.pos i = f
        · simp only [h, h', and_self, ite_true]; congr 1; rw [← h]; field_simp
        · simp [h']
      · simp [h]

/-- The same for the whole push. -/
theorem dd_Q (i : ι) (e f : E) {r s : ℕ} (hr : 0 < r) (hs : 0 < s) (v : Fock E) :
    dd (x e r) (x f s) (Q P i) v =
      (if e = f then (r : ℂ) * s / (r + s) else 0) • (x (P.pos i) (r + s) * v)
      - (if P.pos i = e then (s : ℂ) else 0) • (x f (r + s) * v)
      - (if P.pos i = f then (r : ℂ) else 0) • (x e (r + s) * v) := by
  obtain ⟨N₁, h1⟩ := Q_sum P i (x e r * (x f s * v))
  obtain ⟨N₂, h2⟩ := Q_sum P i (x f s * v)
  obtain ⟨N₃, h3⟩ := Q_sum P i (x e r * v)
  obtain ⟨N₄, h4⟩ := Q_sum P i v
  set M := N₁ + N₂ + N₃ + N₄ + (r + s)
  have : dd (x e r) (x f s) (Q P i) v = dd (x e r) (x f s) (∑ m ∈ Icc 1 M, termL P i m) v := by
    unfold dd
    rw [h1 M (by omega), h2 M (by omega), h3 M (by omega), h4 M (by omega)]
    simp only [LinearMap.sum_apply]
  rw [this, dd_sum, Finset.sum_congr rfl fun m hm =>
    dd_term P i e f (Finset.mem_Icc.mp hm).1 hr hs v, Finset.sum_sub_distrib, Finset.sum_sub_distrib,
    Finset.sum_ite_eq' _ (r + s), Finset.sum_ite_eq' _ r, Finset.sum_ite_eq' _ s,
    ite_eq_left (Finset.mem_Icc.mpr ⟨by omega, by omega⟩), ite_eq_left (Finset.mem_Icc.mpr ⟨by omega, by omega⟩),
    ite_eq_left (Finset.mem_Icc.mpr ⟨by omega, by omega⟩)]

end FourDStrings.CoreReal
