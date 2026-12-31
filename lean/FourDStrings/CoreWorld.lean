import FourDStrings.CoreSides
import FourDStrings.CoreFit

/-!
# FourDStrings.CoreWorld — the hypotheses of the law are not empty

Author: opus-5.5-high (2026-12-31), `reports/core-lean4.md`.

Three worlds whose sides are built, operator by operator, from free vibrations:

* `world4`: `D = 4`, sides 24 + 12. It obeys the twelve hypotheses of `CoreLawFinal.law_four` at once, and the
  eleven of `CoreFit.law_four`.
* `world26`: `D = 26`, sides 24 + 24: the first ceiling is reached.
* `world10`: `D = 10`, sides 24 + 12, with something that turns 1/2: the second ceiling is reached.

**What this is not.** It is not a string that describes our world: the colour, the weak force and their
numbers are, as before, simply written down. In `D = 10` only the turns of the four separate planes are built, not
the whole group of rotations. `Pushed` looks at one side: here the other one is still (`CoreBoth.lean` moves both).
And it asks relativity on one family of states only: on others the side of 12 fails with `R = 0`
(`scripts/core_lean4.py`), while the side of 24 does not.
-/

set_option linter.unusedSectionVars false

namespace FourDStrings.CoreWorld

open Finset FourDStrings.CoreFock FourDStrings.CorePush FourDStrings.CoreNorms
  FourDStrings.CoreReal FourDStrings.CoreLawFinal FourDStrings.CoreFit
open FourDStrings.CoreLaw hiding World

/-! ## Norms on the space of the push -/

noncomputable def fockNorm (E : Type) [Fintype E] [DecidableEq E] : PosForm (Fock E) where
  ip := ip
  add := ip_add
  smul := ip_smul
  symm := ip_symm
  pos v hv := lt_of_le_of_ne (ip_nonneg v) fun hc => hv (ip_definite v (by
    rw [ip_self] at hc ⊢; rw [Complex.ofReal_re] at hc; rw [← hc, Complex.ofReal_zero]))

section
variable {ι T E : Type} [Fintype ι] [DecidableEq ι] [Fintype T] [DecidableEq T] [Fintype E] [DecidableEq E]
variable {P : Shape ι T E}

theorem ip_sum (u : Fock E) (s : Finset T) (f : T → Fock E) : ip u (∑ t ∈ s, f t) = ∑ t ∈ s, ip u (f t) :=
  (fockNorm E).sum u s f

theorem turn_adj (i j : ι) (m : ℤ) (u v : Fock E) : ip (turn P i j (-m) u) v = ip u (turn P i j m v) := by
  rw [← ip_symm, turn_apply, turn_apply, ip_sum, ip_sum, map_sum]
  refine Finset.sum_congr rfl fun t _ => ?_
  rw [ip_smul, ip_smul, map_mul, Complex.conj_ofReal, ip_symm]
  exact congrArg _ (a_adj 0 _ m u v)

theorem ℓ_turn (i j : ι) (m n : ℤ) (v : Fock E) :
    ℓ m (turn P i j n v) = turn P i j n (ℓ m v) - (n : ℂ) • turn P i j (m + n) v := by
  simp only [turn_apply, map_sum, map_smul, ℓb, smul_sub, Finset.sum_sub_distrib, Finset.smul_sum]
  exact congrArg₂ (· - ·) rfl (Finset.sum_congr rfl fun t _ => by rw [smul_smul, smul_smul, mul_comm])

/-- The side of `CoreSides`, with its norms. -/
noncomputable def normed {p q : ι} (hpq : p ≠ q) (hp : Only P p q) (hq : Only P q p) {a : ℝ}
    (hc : (Fintype.card E : ℝ) = 24 * a) (hk : 2 * a + level P p q = 2) {r : ℕ} (pl : Fin r × Bool ↪ ι)
    (orth : ∀ t t' : Fin r, ∑ s, P.σ (pl (t, false)) (pl (t, true)) s * P.σ (pl (t', false)) (pl (t', true)) s
      = if t = t' then level P p q else 0) :
    Normed (pushed P hpq hp hq hc hk) r where
  norm := fockNorm E
  aadj i m u v := a_adj 0 _ m u v
  Ladj m u v := L_adj 0 m u v
  pl := pl
  Sadj t m u v := turn_adj _ _ m u v
  LS t m n v := ℓ_turn _ _ m n v
  SS t t' m n v := by
    have h := turn_turn P (pl (t, false)) (pl (t, true)) (pl (t', false)) (pl (t', true)) m n v
    rw [orth] at h
    refine h.trans ?_
    refine congrArg₂ (· + ·) rfl (congrArg (· • v) ?_)
    by_cases h1 : t = t' <;> by_cases h2 : m + n = 0 <;> simp [h1, h2]

/-- The clauses of `CoreFit.low_R` hold here, with `R = 0`. -/
theorem keeps_weight (P : Shape ι T E) : (∀ i v, (ops P).L 0 ((ops P).R i v) = (ops P).R i ((ops P).L 0 v)) ∧
    (∀ i j m v, (ops P).L 0 ((ops P).S i j m v) = (ops P).S i j m ((ops P).L 0 v) - (m : ℂ) • (ops P).S i j m v) ∧
    (ops P).L 0 1 = (0 : ℂ) • 1 ∧
    ∀ (v : Fock E) (w : ℂ), v ≠ 0 → (ops P).L 0 v = w • v → (0 : ℂ).re ≤ w.re := by
  refine ⟨fun i v => by simp [ops], fun i j m v => ?_, ?_, fun v w hv hw => ?_⟩
  · have := ℓ_turn (P := P) i j 0 m v
    rw [zero_add] at this
    exact this
  · change CoreFock.L 0 0 1 = _
    rw [L_zero_one]; simp [h₀]
  · have h := weight_real (fockNorm E) (L0 := CoreFock.L 0 0)
      (fun u v => by have := L_adj (E := E) 0 0 u v; rwa [neg_zero] at this) hv hw
    exact weight_nonneg 0 hv h

end

/-! ## The bosons of a side with `r` planes -/

/-- The two directions of the plane `t`. -/
def pl (r : ℕ) : Fin r × Bool ↪ Fin (2 * r) where
  toFun x := ⟨2 * x.1 + (if x.2 then 1 else 0), by have := x.1.2; split_ifs <;> omega⟩
  inj' := by
    rintro ⟨t, b⟩ ⟨t', b'⟩ h
    have h := Fin.mk.inj_iff.mp h
    cases b <;> cases b' <;> simp at h ⊢ <;> omega

/-- `2r` positions and `x` more bosons: no own turn. -/
def plain (r x : ℕ) : Shape (Fin (2 * r)) (Fin 0) (Fin (2 * r) ⊕ (Fin 0 ⊕ Fin x)) where
  pos := Sum.inl
  own := fun t => Sum.inr (Sum.inl t)
  pos_inj := Sum.inl_injective
  own_inj := Sum.inr_injective.comp Sum.inl_injective
  ne _ _ := Sum.inl_ne_inr
  σ _ _ _ := 0
  anti _ _ _ := neg_zero.symm

/-- `2r` positions, one own turn for each of the `r` planes, and `x` more bosons. -/
def turning (r x : ℕ) : Shape (Fin (2 * r)) (Fin r) (Fin (2 * r) ⊕ (Fin r ⊕ Fin x)) where
  pos := Sum.inl
  own := fun t => Sum.inr (Sum.inl t)
  pos_inj := Sum.inl_injective
  own_inj := Sum.inr_injective.comp Sum.inl_injective
  ne _ _ := Sum.inl_ne_inr
  σ i j t := if i = pl r (t, false) ∧ j = pl r (t, true) then 1
    else if i = pl r (t, true) ∧ j = pl r (t, false) then -1 else 0
  anti i j t := by
    have h : pl r (t, false) ≠ pl r (t, true) := fun h => by simpa using (pl r).injective h
    by_cases h1 : i = pl r (t, false) ∧ j = pl r (t, true)
    · rw [ite_eq_left h1, ite_eq_right (by rintro ⟨_, e2⟩; exact h (h1.1.symm.trans e2)),
        ite_eq_left ⟨h1.2, h1.1⟩]
    · by_cases h2 : i = pl r (t, true) ∧ j = pl r (t, false)
      · rw [ite_eq_right h1, ite_eq_left h2, ite_eq_left ⟨h2.2, h2.1⟩, neg_neg]
      · rw [ite_eq_right h1, ite_eq_right h2, ite_eq_right (fun e => h2 ⟨e.2, e.1⟩),
          ite_eq_right (fun e => h1 ⟨e.2, e.1⟩), neg_zero]

theorem σ_plane (r x : ℕ) (t s : Fin r) :
    (turning r x).σ (pl r (t, false)) (pl r (t, true)) s = if s = t then 1 else 0 := by
  simp only [turning, (pl r).injective.eq_iff, Prod.mk.injEq]
  by_cases h : t = s
  · simp [h]
  · simp [h, Ne.symm h]

theorem level_turning (r x : ℕ) (t : Fin r) : level (turning r x) (pl r (t, false)) (pl r (t, true)) = 1 := by
  unfold level
  simp only [σ_plane]
  simp

theorem only_turning (r x : ℕ) (t : Fin r) :
    Only (turning r x) (pl r (t, false)) (pl r (t, true)) ∧ Only (turning r x) (pl r (t, true)) (pl r (t, false)) := by
  constructor <;> intro l hl s <;> simp only [turning, (pl r).injective.eq_iff, Prod.mk.injEq]
  · rw [ite_eq_right (fun h => hl (by rw [h.2, h.1.1])), ite_eq_right (by simp)]
  · rw [ite_eq_right (by simp), ite_eq_right (fun h => hl (by rw [h.2, h.1.1]))]

/-- **A side of 24**, with positive norms, for `2r` directions and `24 - 2r` more bosons. -/
theorem side24 {r x : ℕ} (hr : 0 < r) (h : 2 * r + x = 24) :
    ∃ P : Pushed (Fin (2 * r)) s24.a s24.c s24.k s24.kap, Nonempty (Normed P r) := by
  have hl : ∀ i j, level (plain r x) i j = 0 := fun i j => by simp [level]
  have hpq : pl r (⟨0, hr⟩, false) ≠ pl r (⟨0, hr⟩, true) := fun h => by simpa using (pl r).injective h
  have hc : ((Fintype.card (Fin (2 * r) ⊕ (Fin 0 ⊕ Fin x)) : ℕ) : ℝ) = 24 := by
    rw [show Fintype.card (Fin (2 * r) ⊕ (Fin 0 ⊕ Fin x)) = 24 by simp; omega]; norm_num
  have only : ∀ i j, Only (plain r x) i j := fun _ _ _ _ _ => rfl
  have N := normed (P := plain r x) hpq (only _ _) (only _ _) (a := 1) (by rw [hc]; norm_num)
    (by rw [hl]; norm_num) (pl r) (fun t t' => by rw [hl]; simp)
  have e : ∀ {c k c' k' : ℝ} (P : Pushed (Fin (2 * r)) 1 c k 0), c = c' → k = k' → Nonempty (Normed P r) →
      ∃ P : Pushed (Fin (2 * r)) 1 c' k' 0, Nonempty (Normed P r) := by
    rintro c k _ _ P rfl rfl h; exact ⟨P, h⟩
  exact e _ hc (hl _ _) ⟨N⟩

/-- **A side of 12**, with positive norms: each plane takes `2 + 1 = 3`, and `12 - 3r` more bosons. -/
theorem side12 {r x : ℕ} (hr : 0 < r) (h : 3 * r + x = 12) :
    ∃ P : Pushed (Fin (2 * r)) s12.a s12.c s12.k s12.kap, Nonempty (Normed P r) := by
  have hl := level_turning r x ⟨0, hr⟩
  have hpq : pl r (⟨0, hr⟩, false) ≠ pl r (⟨0, hr⟩, true) := fun h => by simpa using (pl r).injective h
  have hc : ((Fintype.card (Fin (2 * r) ⊕ (Fin r ⊕ Fin x)) : ℕ) : ℝ) = 12 := by
    rw [show Fintype.card (Fin (2 * r) ⊕ (Fin r ⊕ Fin x)) = 12 by simp; omega]; norm_num
  have N := normed (P := turning r x) hpq (only_turning r x _).1 (only_turning r x _).2 (a := 1 / 2)
    (by rw [hc]; norm_num) (by rw [hl]; norm_num) (pl r) (fun t t' => by
      rw [hl]; simp only [σ_plane]
      by_cases h : t = t'
      · subst h; simp
      · simp [h, Ne.symm h])
  have e : ∀ {c k c' k' : ℝ} (P : Pushed (Fin (2 * r)) (1 / 2) c k 0), c = c' → k = k' → Nonempty (Normed P r) →
      ∃ P : Pushed (Fin (2 * r)) (1 / 2) c' k' 0, Nonempty (Normed P r) := by
    rintro c k _ _ P rfl rfl h; exact ⟨P, h⟩
  exact e _ hc hl ⟨N⟩

/-! ## The remainder: states of the graviton, of a quark, and what is left -/

/-- `N` free bosons as the leftover of a side. -/
noncomputable def left (N : ℕ) : Leftover (N : ℝ) :=
  letI := (CoreFock.core (E := Fin N)).toNormedAddCommGroup
  letI := InnerProductSpace.ofCore (CoreFock.core (E := Fin N)).toCore
  { H := Fock (Fin N)
    L := CoreFock.L 0
    LL := fun m n v => by have := LL (E := Fin N) 0 m n v; simpa using this
    Ladj := fun m u v => L_adj 0 m u v
    floor := ⟨0, fun v w hv h => weight_nonneg 0 hv h⟩
    state := ⟨1, 0, one_ne_zero, by rw [L_zero_one]; simp [h₀]⟩ }

/-- A remainder without own turn: `N` free bosons. -/
noncomputable def rem0 (N : ℕ) : Remainder 0 0 :=
  letI := (CoreFock.core (E := Fin N)).toNormedAddCommGroup
  letI := InnerProductSpace.ofCore (CoreFock.core (E := Fin N)).toCore
  { H := Fock (Fin N)
    L := CoreFock.L 0
    S := 0
    U := 0
    c := N
    LL := fun m n v => by have := LL (E := Fin N) 0 m n v; simpa using this
    LS := fun m n v => by simp
    LU := fun m n v => by simp
    SS := fun m n v => by simp
    UU := fun m n v => by simp
    SU := fun m n v => by simp
    Ladj := fun m u v => L_adj 0 m u v
    Sadj := fun m u v => by simp
    Uadj := fun m u v => by simp
    floor := ⟨0, fun v w hv h => weight_nonneg 0 hv h⟩ }

/-- The own turn `s` of the calm state, on the first boson. -/
def charge (N : ℕ) (s : ℝ) (e : Fin (N + 1)) : ℝ := if e = 0 then s else 0

/-- A remainder with own turn of level 1: `N + 1` free bosons; the first one is the turn, and the calm state
turns by `s`. -/
noncomputable def rem1 (N : ℕ) (s : ℝ) : Remainder 1 0 :=
  letI := (CoreFock.core (E := Fin (N + 1))).toNormedAddCommGroup
  letI := InnerProductSpace.ofCore (CoreFock.core (E := Fin (N + 1))).toCore
  { H := Fock (Fin (N + 1))
    L := CoreFock.L (charge N s)
    S := CoreFock.a (charge N s) 0
    U := 0
    c := (N + 1 : ℕ)
    LL := fun m n v => by
      have := LL (E := Fin (N + 1)) (charge N s) m n v
      rw [Fintype.card_fin] at this
      push_cast at this ⊢
      exact this
    LS := fun m n v => La _ 0 m n v
    LU := fun m n v => by simp
    SS := fun m n v => by have := aa (charge N s) 0 0 m n v; simpa using this
    UU := fun m n v => by simp
    SU := fun m n v => by simp
    Ladj := fun m u v => L_adj _ m u v
    Sadj := fun m u v => a_adj _ 0 m u v
    Uadj := fun m u v => by simp
    floor := ⟨0, fun v w hv h => weight_nonneg _ hv h⟩ }

/-- The calm state of a remainder. -/
noncomputable def calm1 (N : ℕ) (s : ℝ) : (rem1 N s).H := (1 : Fock (Fin (N + 1)))
noncomputable def calm0 (N : ℕ) : (rem0 N).H := (1 : Fock (Fin N))

theorem state1 (N : ℕ) (s : ℝ) : (rem1 N s).State (s ^ 2 / 2) s (calm1 N s) := by
  have h1 : CoreFock.L (charge N s) 0 (1 : Fock (Fin (N + 1))) = ((s ^ 2 / 2 : ℝ) : ℂ) • (1 : Fock (Fin (N + 1))) := by
    have : h₀ (charge N s) = s ^ 2 / 2 := by simp [h₀, charge, ite_pow]; ring
    rw [L_zero_one, this]
  have h2 : CoreFock.a (charge N s) 0 0 (1 : Fock (Fin (N + 1))) = (s : ℂ) • (1 : Fock (Fin (N + 1))) := by
    rw [a_zero]; rfl
  exact ⟨one_ne_zero (α := Fock (Fin (N + 1))), h1, h2⟩

theorem state0 (N : ℕ) : (rem0 N).State 0 0 (calm0 N) := by
  have h1 : CoreFock.L 0 0 (1 : Fock (Fin N)) = ((0 : ℝ) : ℂ) • (1 : Fock (Fin N)) := by
    rw [L_zero_one]; simp [h₀]
  have h2 : (0 : Module.End ℂ (Fock (Fin N))) (1 : Fock (Fin N)) = ((0 : ℝ) : ℂ) • (1 : Fock (Fin N)) := by simp
  exact ⟨one_ne_zero (α := Fock (Fin N)), h1, h2⟩

/-- On a side of 24, one vibration of a position turns by 1 and costs 1. -/
theorem half24 (N : ℕ) : HalfState s24 1 :=
  ⟨rem0 N, [(1, 1)], 0, 0, _, by simp [Vibrations], state0 N, by simp [s24], by simp⟩

/-- On a side of 12, the own turn 1 weighs 1/2, which is the cost. -/
theorem half12 (N : ℕ) : HalfState s12 1 :=
  ⟨rem1 N 1, [], 1 ^ 2 / 2, 1, _, by simp [Vibrations], state1 N 1, by simp [s12], by simp⟩

/-- Something turns by 1/2. -/
theorem quark (N : ℕ) : ∃ tL tR, AnyHalf s24 tL ∧ AnyHalf s12 tR ∧ tL + tR = 1 / 2 :=
  ⟨0, 1 / 2, ⟨rem0 N, [], 0, 0, _, state0 N, by simp⟩, ⟨rem1 N (1 / 2), [], _, 1 / 2, _, state1 N (1 / 2), by simp⟩,
    by norm_num⟩

theorem fit {S : Side} {D : ℕ} (N : ℕ) (h : S.room D = N) : Nonempty (Leftover (S.room D)) := by
  rw [h]; exact ⟨left N⟩

/-! ## Three worlds -/

/-- `D = 4`, sides 24 + 12. -/
noncomputable def world4 : World := base 4 hand4
/-- `D = 10`, sides 24 + 12. -/
noncomputable def world10 : World := base 10 fun _ _ => True
/-- `D = 26`, sides 24 + 24. -/
noncomputable def world26 : World := { base 26 (fun _ _ => True) with R := s24 }

theorem push4 : PushN world4 := ⟨side24 (r := 1) (x := 22) (by norm_num) rfl, side12 (r := 1) (x := 9) (by norm_num) rfl⟩
theorem push10 : PushN world10 := ⟨side24 (r := 4) (x := 16) (by norm_num) rfl, side12 (r := 4) (x := 0) (by norm_num) rfl⟩
theorem push26 : PushN world26 := ⟨side24 (r := 12) (x := 0) (by norm_num) rfl, side24 (r := 12) (x := 0) (by norm_num) rfl⟩

theorem halves4 : Halves world4 := ⟨1, 1, half24 22, half12 9, by norm_num⟩
theorem halves10 : Halves world10 := ⟨1, 1, half24 16, half12 3, by norm_num⟩
theorem halves26 : Halves world26 := ⟨1, 1, half24 0, half24 0, by norm_num⟩

theorem fit4 : Fit world4 :=
  ⟨fit 22 (by refine (room_24 is24 _).trans ?_; norm_num [world4, world10, world26, base]), fit 9 (by refine (room_12 is12 (by norm_num [world4, world10, base])).trans ?_; norm_num [world4, world10, base])⟩
theorem fit10 : Fit world10 :=
  ⟨fit 16 (by refine (room_24 is24 _).trans ?_; norm_num [world4, world10, world26, base]), fit 0 (by refine (room_12 is12 (by norm_num [world4, world10, base])).trans ?_; norm_num [world4, world10, base])⟩
theorem fit26 : Fit world26 :=
  ⟨fit 0 (by refine (room_24 is24 _).trans ?_; norm_num [world4, world10, world26, base]), fit 0 (by refine (room_24 is24 _).trans ?_; norm_num [world4, world10, world26, base])⟩

/-- **The twelve hypotheses of `CoreLawFinal.law_four` hold together**, in a world of `D = 4` whose sides are
built from operators. *So the law, as the machine reads it, is not empty.* -/
theorem not_empty : ∃ w : World, w.D = 4 ∧ Graviton w ∧ Push w ∧ Halves w ∧ Fit w ∧ F1 w ∧ Lemma10 w ∧ Rotations w ∧
    F2 w ∧ Gluon w ∧ OneField w ∧ Row13 w ∧ F3 w ∧ PushN w := by
  obtain ⟨⟨g, -, -, a, b, c, d, e, f, h⟩, hD⟩ := consistent_numbers
  exact ⟨world4, hD, g, push4.push, halves4, fit4, quark 22, a (by norm_num), b (by norm_num), c (by norm_num),
    d (by norm_num), e (by norm_num), f (by norm_num), h (by norm_num), push4⟩

/-- **The ceiling 26 is reached.** -/
theorem reach_26 : ∃ w : World, w.D = 26 ∧ Graviton w ∧ PushN w ∧ Halves w ∧ Fit w :=
  ⟨world26, rfl, by unfold Graviton; norm_num [world26, base], push26, halves26, fit26⟩

/-- **The ceiling 10 is reached**, with something that turns by 1/2. -/
theorem reach_10 : ∃ w : World, w.D = 10 ∧ Graviton w ∧ PushN w ∧ Halves w ∧ Fit w ∧ F1 w :=
  ⟨world10, rfl, by unfold Graviton; norm_num [world10, base], push10, halves10, fit10, quark 16⟩

end FourDStrings.CoreWorld
