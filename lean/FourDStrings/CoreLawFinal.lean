import FourDStrings.CoreLaw
import FourDStrings.CorePush
import FourDStrings.CoreNorms

/-!
# FourDStrings.CoreLawFinal — arithmetic and logic of the final edition of the law 26 → 10 → 4

Author: opus-5.5-high (2026-12-31), `reports/core-lean3.md`. Follows `reports/core-final.md` (@ 4f1c4a22):
11 rows, seven named assumptions, facts F1 to F3, lemmas 1 to 8 and 10. **It proves no physics.**

Against `CoreLaw.lean` (fourth edition) the equation of step 1, the signs of the levels, the floor of a
turn, "content is not negative", the table of hands and `4 ≤ D` are theorems now, not hypotheses.

| hypothesis | rows and lemmas of core-final | proved by hand there? |
|---|---|---|
| `Graviton` | 7, 9: a massless symmetric tensor without trace has some polarisation | row |
| `Push` | Lemmas 1 to 6 and row 9: brackets, form of the push, bracket of two pushes | **bridge** |
| `Halves` | 5, 7, Lemma 1: the graviton is two halves that turn by 2 in all | row |
| `Fit` | 5, 9, Lemma 1 and Sugawara: energy left after the positions and the own turn | **bridge** |
| `F1` | F1, 8 | fact |
| `Lemma10` | Lemma 10 | **bridge** |
| `Rotations` | 9: a representation of Spin(D - 2) holds the turns that rotations give | row |
| `F2` | F2 | fact |
| `Gluon` | 7, 8, F3, Lemmas 3 and 4; only `D = 8` | **bridge** |
| `OneField` | Lemma 4, (A0), 4.3 steps 2 to 5; only `D = 8` | **bridge** |
| `Row13` | 13 with (U); only `D = 8` | row |
| `F3` | F3; only `D = 8` | fact |
-/

namespace FourDStrings.CoreLawFinal

open FourDStrings.CoreLaw FourDStrings.CorePush FourDStrings.CoreNorms

/-! ## Data -/

/-- Number of planes across the flight. -/
abbrev planes (D : ℕ) : ℕ := (D - 2) / 2

/-- The turns of a fast particle of spin 1/2: `true` is `+1/2`, one sign for each plane. -/
abbrev Turns (D : ℕ) := Fin (planes D) → Bool

/-- How a half of a massless vector may turn in `D = 8`. -/
inductive Kind | scalar | spinor | vector

/-- Numbers that describe a world. `felt b t`: the weak force feels some coloured fast quark (`b = true`)
or antiquark (`b = false`) with turns `t`. `left`: in `D = 8`, the coloured matter with the hand of F2.
`gluonL`, `gluonR`: for each half of a gluon its kind, its colour (Casimir number: 0 neutral, 4/3 triplet, 3
octet) and the level of colour on that side. `k3`, `k2`: how strongly the two-index field joins two gluons
and two W. `payers`: the neutral massless two-index fields. -/
structure World where
  D : ℕ
  L : Side
  R : Side
  felt : Bool → Turns D → Prop
  left : List Multiplet
  gluonL : Kind × ℝ × ℝ
  gluonR : Kind × ℝ × ℝ
  k3 : ℝ
  k2 : ℝ
  payers : List Payer

/-- The same numbers in the form of `CoreLaw`, to use its theorems on the sums. -/
def World.old (w : World) : CoreLaw.World :=
  { D := w.D, L := w.L, R := w.R, left := w.left, gL := w.k3, gR := 0, k2 := w.k2, payers := w.payers }

/-! ## Step 1 -/

/-- One half of a massless string: vibrations of the positions and a state of the remainder. All of it
weighs the cost, and it turns by `t`. -/
def HalfState (S : Side) (t : ℝ) : Prop :=
  ∃ (M : Remainder S.k S.kap) (l : List (ℕ × ℤ)) (w s : ℝ) (v : M.H), Vibrations l ∧ M.State w s v ∧
    ((l.map Prod.fst).sum : ℕ) + w = S.a ∧ t = ((l.map Prod.snd).sum : ℤ) + s

/-- One half of any string, massive or not. -/
def AnyHalf (S : Side) (t : ℝ) : Prop :=
  ∃ (M : Remainder S.k S.kap) (l : List (ℕ × ℤ)) (w s : ℝ) (v : M.H), M.State w s v ∧
    t = ((l.map Prod.snd).sum : ℤ) + s

/-- `|t| ≤ N`, `s² ≤ 2kw` and levels that are not negative are consequences. -/
theorem HalfState.half {S : Side} {t : ℝ} (h : HalfState S t) : S.Norms ∧ S.Half t := by
  obtain ⟨M, l, w, s, v, hl, hv, ha, ht⟩ := h
  obtain ⟨hk, hκ, hw, hs⟩ := M.bounds hv
  refine ⟨⟨hk, hκ⟩, (l.map Prod.fst).sum, ((l.map Prod.snd).sum : ℤ), s, w, ?_, hw, hs, ha, ht⟩
  have h1 : ((|(l.map Prod.snd).sum| : ℤ) : ℝ) ≤ (((l.map Prod.fst).sum : ℕ) : ℤ) :=
    Int.cast_le.mpr (turn_le_weight hl)
  rwa [Int.cast_abs, Int.cast_natCast] at h1

theorem AnyHalf.half {S : Side} {t : ℝ} (h : AnyHalf S t) : S.QuarkHalf t := by
  obtain ⟨M, l, w, s, v, hv, ht⟩ := h
  obtain ⟨_, _, hw, hs⟩ := M.bounds hv
  exact ⟨_, s, w, hw, hs, ht⟩

/-- The two equations of step 1, in the form of `CoreLaw`. -/
theorem closes_of_push {S : Side} {ι : Type} [Fintype ι] [DecidableEq ι]
    (h : Nonempty (Pushed ι S.a S.c S.k S.kap)) (n : ℕ) : S.Closes n := by
  obtain ⟨P⟩ := h
  exact closes_all P.solved.1 P.solved.2 n

/-- **Theorem 1.** Brackets, the form of the push and positive norms leave two kinds of side: cost 1,
content 24, no own turn; cost 1/2, content 12, own turn of level 1. *No level is assumed to be whole.* -/
theorem theorem_one {L R : Side} {ι : Type} [Fintype ι] [DecidableEq ι]
    (hL : Nonempty (Pushed ι L.a L.c L.k L.kap)) (hR : Nonempty (Pushed ι R.a R.c R.k R.kap))
    (hg : ∃ tL tR, HalfState L tL ∧ HalfState R tR ∧ tL + tR = 2) :
    (L.Is24 ∨ L.Is12) ∧ (R.Is24 ∨ R.Is12) := by
  obtain ⟨tL, tR, h1, h2, h⟩ := hg
  exact sides h1.half.1 h2.half.1 (closes_of_push hL 1) (closes_of_push hL 2) (closes_of_push hR 1)
    (closes_of_push hR 2) ⟨tL, tR, h1.half.2, h2.half.2, h⟩

/-! ## The hand -/

/-- Turn the other way in every plane. -/
def reverse {r : ℕ} (t : Fin r → Bool) : Fin r → Bool := fun i => !t i

/-- Reverse the planes of a set. -/
def flip {r : ℕ} (s : Finset (Fin r)) (t : Fin r → Bool) : Fin r → Bool :=
  fun i => if i ∈ s then !t i else t i

theorem flip_univ {r : ℕ} (t : Fin r → Bool) : flip Finset.univ t = reverse t := by
  funext i; simp [flip, reverse]

theorem flip_flip {r : ℕ} {s s' : Finset (Fin r)} (h : Disjoint s s') (t : Fin r → Bool) :
    flip s (flip s' t) = flip (s ∪ s') t := by
  funext i
  by_cases h1 : i ∈ s
  · have h2 : i ∉ s' := Finset.disjoint_left.mp h h1
    simp [flip, h1, h2]
  · simp [flip, h1]

/-- If reversing two planes is allowed, reversing any even number is. -/
theorem flip_even {r : ℕ} {P : (Fin r → Bool) → Prop}
    (h : ∀ t (i j : Fin r), i ≠ j → P t → P (flip {i, j} t)) (m : ℕ) :
    ∀ s : Finset (Fin r), s.card = 2 * m → ∀ t, P t → P (flip s t) := by
  induction m with
  | zero =>
    intro s hs t ht
    have : s = ∅ := Finset.card_eq_zero.mp (by omega)
    subst this
    have e : flip (∅ : Finset (Fin r)) t = t := by funext i; simp [flip]
    rwa [e]
  | succ m ih =>
    intro s hs t ht
    obtain ⟨i, hi⟩ : s.Nonempty := Finset.card_pos.mp (by omega)
    obtain ⟨j, hj⟩ : (s.erase i).Nonempty :=
      Finset.card_pos.mp (by rw [Finset.card_erase_of_mem hi]; omega)
    have hij : i ≠ j := (Finset.ne_of_mem_erase hj).symm
    have hsub : ({i, j} : Finset (Fin r)) ⊆ s := by
      intro x hx
      rcases Finset.mem_insert.mp hx with rfl | hx
      · exact hi
      · rw [Finset.mem_singleton.mp hx]; exact Finset.mem_of_mem_erase hj
    have hc : (s \ {i, j}).card = 2 * m := by
      rw [Finset.card_sdiff_of_subset hsub, Finset.card_pair hij]; omega
    have := h _ i j hij (ih _ hc t ht)
    rwa [flip_flip Finset.disjoint_sdiff, Finset.union_sdiff_of_subset hsub] at this

/-- If reversing one plane is allowed, reversing all is. -/
theorem flip_any {r : ℕ} {P : (Fin r → Bool) → Prop} (h : ∀ t (i : Fin r), P t → P (flip {i} t))
    (s : Finset (Fin r)) : ∀ t, P t → P (flip s t) := by
  induction s using Finset.induction_on with
  | empty =>
    intro t ht
    have e : flip (∅ : Finset (Fin r)) t = t := by funext i; simp [flip]
    rwa [e]
  | insert i s hi ih =>
    intro t ht
    have := h _ i (ih t ht)
    rwa [flip_flip (Finset.disjoint_singleton_left.mpr hi), ← Finset.insert_eq] at this

/-! ## The hypotheses -/

/-- **Rows 7 and 9.** The graviton, a symmetric tensor without trace of the `D - 2` directions across the
flight, has some polarisation: `(D-2)(D-1)/2 - 1 > 0`. -/
def Graviton (w : World) : Prop := 0 < ((w.D : ℤ) - 2) * ((w.D : ℤ) - 1) / 2 - 1

/-- **Lemmas 1 to 6 and row 9.** Each side has the operators, the brackets, the push and the bracket of two
pushes written in `CorePush.Pushed`. Not one equation between cost, content and levels is asked. -/
def Push (w : World) : Prop :=
  Nonempty (Pushed (Fin (w.D - 2)) w.L.a w.L.c w.L.k w.L.kap) ∧
  Nonempty (Pushed (Fin (w.D - 2)) w.R.a w.R.c w.R.k w.R.kap)

/-- **Rows 5 and 7, Lemma 1.** The graviton is a massless state made of two halves; it turns by 2. -/
def Halves (w : World) : Prop := ∃ tL tR, HalfState w.L tL ∧ HalfState w.R tR ∧ tL + tR = 2

/-- **Rows 5 and 9, Lemma 1, Sugawara.** Taking out `D - 2` positions and the own turn `so(D-2)`, what is left
on each side is a local energy with positive norms. That it is not negative is a theorem. -/
def Fit (w : World) : Prop := Nonempty (Leftover (w.L.room w.D)) ∧ Nonempty (Leftover (w.R.room w.D))

/-- **F1 with row 8.** A string turns by 1/2. -/
def F1 (w : World) : Prop := ∃ tL tR, AnyHalf w.L tL ∧ AnyHalf w.R tR ∧ tL + tR = 1 / 2

/-- **Lemma 10.** With every quark that the weak force feels there is an antiquark, flying the same way, with
all its turns reversed, and the force feels it. -/
def Lemma10 (w : World) : Prop := ∀ t, w.felt true t → w.felt false (reverse t)

/-- **Row 9.** A fast antiquark is a representation of the rotations across the flight. These can reverse two
planes at once; with an odd number of directions, also a single one. -/
def Rotations (w : World) : Prop :=
  (∀ t (i j : Fin (planes w.D)), i ≠ j → w.felt false t → w.felt false (flip {i, j} t)) ∧
  (w.D % 2 = 1 → ∀ t (i : Fin (planes w.D)), w.felt false t → w.felt false (flip {i} t))

/-- **F2.** There are turns with which the weak force feels some quark and no antiquark. In `D = 8`, `left` is
the list of coloured matter with that hand. -/
def F2 (w : World) : Prop :=
  (∃ t, w.felt true t ∧ ¬ w.felt false t) ∧ (w.D = 8 → Fact2 w.left)

/-- Least weight of the own turn of a half in `D = 8`, for `so(6)` at the level of the side; a vector may also
be one vibration of a position, which weighs 1. -/
noncomputable def turnCost (S : Side) : Kind → ℝ
  | .scalar => 0
  | .spinor => 15 / 8 / (S.k + 4)
  | .vector => min 1 (5 / 2 / (S.k + 4))

/-- A massless half of kind `x.1` and colour `x.2.1` fits on side `S`, with colour at level `x.2.2`: weights
add up to at most the cost, contents to at most the room. A spinor needs own turn. *The level is any real
number that is not negative.* -/
def Side.Carries (S : Side) (x : Kind × ℝ × ℝ) : Prop :=
  0 ≤ x.2.2 ∧ (x.2.1 = 0 ∨ 4 / 3 ≤ x.2.1) ∧ turnCost S x.1 + x.2.1 / (x.2.2 + 3) ≤ S.a ∧
    x.2.2 * 8 / (x.2.2 + 3) ≤ S.room 8 ∧ (x.1 = .spinor → S.k ≠ 0)

/-- **Rows 7 and 8, F3, Lemmas 3 and 4**, only in `D = 8`. A gluon is a vector: vector × scalar, scalar ×
vector or spinor × spinor. It is a colour octet: if one half is neutral, the other is an octet. -/
def Gluon (w : World) : Prop := w.D = 8 →
  Side.Carries w.L w.gluonL ∧ Side.Carries w.R w.gluonR ∧
  ((w.gluonL.1 = .vector ∧ w.gluonR.1 = .scalar) ∨ (w.gluonL.1 = .scalar ∧ w.gluonR.1 = .vector) ∨
    (w.gluonL.1 = .spinor ∧ w.gluonR.1 = .spinor)) ∧
  (w.gluonL.2.1 = 0 → w.gluonR.2.1 = 3) ∧ (w.gluonR.2.1 = 0 → w.gluonL.2.1 = 3)

/-- One side of 24 and one of 12. -/
def World.Mixed (w : World) : Prop := (w.L.Is24 ∧ w.R.Is12) ∨ (w.L.Is12 ∧ w.R.Is24)

/-- **Lemma 4, (A0), and 4.3 steps 2 to 5.** In `D = 8` with sides 24 + 12 only one field can pay, and
it joins two gluons with a strength that is not zero. -/
def OneField (w : World) : Prop := w.D = 8 → w.Mixed →
  w.k3 ≠ 0 ∧ ∃ α : ℝ, w.payers = [⟨w.k3, w.k2, α⟩]

/-- **Row 13 with (U)**: in `D = 8` the sums of charges close. -/
def Row13 (w : World) : Prop := Cond13 w.old

/-- **F3**: in `D = 8` all coloured matter has mass with colour whole. -/
def F3 (w : World) : Prop := Fact3 w.old

/-! ## The chain -/

/-- A world has a graviton only from `D = 4` on: `D = 3` has none. -/
theorem four_le {w : World} (h : Graviton w) : 4 ≤ w.D := by
  unfold Graviton at h
  by_contra hc
  have : w.D = 0 ∨ w.D = 1 ∨ w.D = 2 ∨ w.D = 3 := by omega
  rcases this with e | e | e | e <;> rw [e] at h <;> norm_num at h

theorem world_sides {w : World} (hP : Push w) (hH : Halves w) :
    (w.L.Is24 ∨ w.L.Is12) ∧ (w.R.Is24 ∨ w.R.Is12) := theorem_one hP.1 hP.2 hH

/-- **Ceiling 26**: `24 / 1 + 2`. -/
theorem le_twenty_six {w : World} (hG : Graviton w) (hP : Push w) (hH : Halves w) (hF : Fit w) :
    w.D ≤ 26 := by
  rcases (world_sides hP hH).1 with a | a
  · exact ceiling_26 a (leftover_nonneg hF.1.some)
  · exact (ceiling_10 a (four_le hG) (leftover_nonneg hF.1.some)).trans (by norm_num)

/-- **Ceiling 10**: `12 / (1 + 1/2) + 2`, if something turns by 1/2. -/
theorem le_ten {w : World} (hG : Graviton w) (hP : Push w) (hH : Halves w) (hF : Fit w) (h1 : F1 w) :
    w.D ≤ 10 ∧ ((w.L.Is12 ∧ w.R.Is12) ∨ w.Mixed) := by
  obtain ⟨tL, tR, a, b, e⟩ := h1
  have hk := spin_half_needs_own_spin ⟨tL, tR, a.half, b.half, e⟩
  have fL := leftover_nonneg hF.1.some
  have fR := leftover_nonneg hF.2.some
  have h4 := four_le hG
  obtain ⟨sL | sL, sR | sR⟩ := world_sides hP hH
  · exact absurd ⟨sL.2.2.1, sR.2.2.1⟩ hk
  · exact ⟨ceiling_10 sR h4 fR, Or.inr (Or.inl ⟨sL, sR⟩)⟩
  · exact ⟨ceiling_10 sL h4 fL, Or.inr (Or.inr ⟨sL, sR⟩)⟩
  · exact ⟨ceiling_10 sL h4 fL, Or.inl ⟨sL, sR⟩⟩

/-- **The hand**, from Lemma 10 and rotations: reversing every plane is a rotation if their number is even or
if `D` is odd. So `D = 4, 8, 12, …` No string is used. -/
theorem hand {w : World} (h4 : 4 ≤ w.D) (hA : Lemma10 w) (hR : Rotations w) (h2 : F2 w) :
    w.D % 4 = 0 := by
  obtain ⟨⟨t, hq, ha⟩, -⟩ := h2
  by_contra hD
  refine ha ?_
  have back : reverse (reverse t) = t := by funext i; simp [reverse]
  rw [← back, ← flip_univ (reverse t)]
  rcases Nat.mod_two_eq_zero_or_one w.D with he | ho
  · refine flip_even (P := w.felt false) hR.1 ((w.D - 2) / 4) _ ?_ _ (hA t hq)
    rw [Finset.card_univ, Fintype.card_fin]
    simp only [planes]; omega
  · exact flip_any (P := w.felt false) (hR.2 ho) _ _ (hA t hq)

/-- Colour of a massless half of a side of 12 in `D = 8`: vector and spinor are neutral, and no octet is
light. The room is 3, so the level is at most 9/5, and an octet weighs at least `3/(9/5 + 3) = 5/8 > 1/2`. -/
theorem no_colour_12 {S : Side} (h : S.Is12) {x : Kind × ℝ × ℝ} (hx : Side.Carries S x) :
    x.2.1 ≠ 3 ∧ (x.1 ≠ .scalar → x.2.1 = 0) := by
  obtain ⟨K, C, l⟩ := x
  obtain ⟨hl, hC, hw, hr, -⟩ := hx
  simp only at hl hC hw hr ⊢
  have hp : 0 < l + 3 := by linarith
  rw [room_12 h (by norm_num), div_le_iff₀ hp] at hr
  norm_num at hr
  have hl2 : l + 3 ≤ 24 / 5 := by linarith
  -- a colour number C weighs at least 5C/24
  have hC0 : 0 ≤ C := by rcases hC with h | h <;> linarith
  have hge : C * (5 / 24) ≤ C / (l + 3) := by
    rw [le_div_iff₀ hp]; nlinarith
  rw [h.1] at hw
  have hk : S.k = 1 := h.2.2.1
  refine ⟨fun e => ?_, fun hK => ?_⟩
  · rw [e] at hge hw
    have : 0 ≤ turnCost S K := by
      cases K <;> simp only [turnCost, hk] <;> norm_num
    linarith
  · refine hC.resolve_right fun hC => ?_
    have : 3 / 8 ≤ turnCost S K := by
      cases K
      · exact absurd rfl hK
      · simp only [turnCost, hk]; norm_num
      · simp only [turnCost, hk]; norm_num
    linarith

/-- Two sides of 12 carry no gluon in `D = 8`. -/
theorem no_twelve_twelve {w : World} (h8 : w.D = 8) (hG : Gluon w) : ¬ (w.L.Is12 ∧ w.R.Is12) := by
  rintro ⟨a, b⟩
  obtain ⟨cL, cR, hK, h1, h2⟩ := hG h8
  obtain ⟨l1, l2⟩ := no_colour_12 a cL
  obtain ⟨r1, r2⟩ := no_colour_12 b cR
  rcases hK with ⟨h, _⟩ | ⟨_, h⟩ | ⟨h, _⟩
  · exact r1 (h1 (l2 (by rw [h]; exact Kind.noConfusion)))
  · exact l1 (h2 (r2 (by rw [h]; exact Kind.noConfusion)))
  · exact r1 (h1 (l2 (by rw [h]; exact Kind.noConfusion)))

/-- **The law, final edition, arithmetic and logic only.** Twelve hypotheses, five of them steps made by
hand (`Push`, `Fit`, `Lemma10`, `Gluon`, `OneField`). -/
theorem law_four (w : World) (hG : Graviton w) (hP : Push w) (hH : Halves w) (hF : Fit w) (h1 : F1 w)
    (hA : Lemma10 w) (hR : Rotations w) (h2 : F2 w) (hGl : Gluon w) (hO : OneField w) (h13 : Row13 w)
    (h3 : F3 w) : w.D = 4 := by
  have h4 := four_le hG
  have hmod := hand h4 hA hR h2
  obtain ⟨h10, hs⟩ := le_ten hG hP hH hF h1
  have h48 : w.D = 4 ∨ w.D = 8 := by omega
  refine h48.resolve_right fun h8 => ?_
  have hm : w.Mixed := hs.resolve_left (no_twelve_twelve h8 hGl)
  obtain ⟨hk, hα⟩ := hO h8 hm
  exact unpaid (w := w.old) h8 (h2.2 h8) (balance_of_masses (w := w.old) h8 h3)
    (by change w.k3 - 0 ≠ 0; rwa [sub_zero]) hm
    (fun _ _ => by change ∃ α : ℝ, w.payers = [⟨w.k3 - 0, w.k2, α⟩]; rwa [sub_zero]) h13

/-- Without `Gluon`, `OneField`, `Row13` and `F3` (that is, without (U) and (A0)): 4 or 8. -/
theorem four_or_eight {w : World} (hG : Graviton w) (hP : Push w) (hH : Halves w) (hF : Fit w)
    (h1 : F1 w) (hA : Lemma10 w) (hR : Rotations w) (h2 : F2 w) : w.D = 4 ∨ w.D = 8 := by
  have := four_le hG
  have := hand (four_le hG) hA hR h2
  have := (le_ten hG hP hH hF h1).1
  omega

/-! ## Numbers: what is not contradictory, and what is not idle

These are numbers, not strings. **Not covered:** `Push`, `Halves`, `Fit` and `F1` ask for operators, and no
operators are built in Lean; here the sides are simply of 24 or 12. `scripts/core_lean3.py` tests the brackets
of `Push` on known sides, on low states. -/

/-- All hypotheses of `law_four` that do not ask for operators, but the one named. -/
def Rest (w : World) (skip : ℕ) : Prop :=
  Graviton w ∧ ((w.L.Is12 ∧ w.R.Is12) ∨ w.Mixed) ∧ w.D ≤ 10 ∧ (skip ≠ 1 → Lemma10 w) ∧
  (skip ≠ 2 → Rotations w) ∧ (skip ≠ 3 → F2 w) ∧ (skip ≠ 4 → Gluon w) ∧ (skip ≠ 5 → OneField w) ∧
  (skip ≠ 6 → Row13 w) ∧ (skip ≠ 7 → F3 w)

/-- Sides 24 + 12 and one family; the turns are given apart. -/
noncomputable def base (D : ℕ) (felt : Bool → Turns D → Prop) : World :=
  { D := D, L := s24, R := s12, felt := felt, left := family, gluonL := (.scalar, 3, 1),
    gluonR := (.vector, 0, 0), k3 := 1, k2 := 1, payers := [⟨1, 1, 0⟩] }

theorem mixed_base (D : ℕ) (f : Bool → Turns D → Prop) : (base D f).Mixed := Or.inl ⟨is24, is12⟩

theorem rest_base {D : ℕ} (h : 4 ≤ D ∧ D ≤ 10 ∧ D ≠ 8) (f : Bool → Turns D → Prop) (skip : ℕ)
    (h1 : skip ≠ 1 → Lemma10 (base D f)) (h2 : skip ≠ 2 → Rotations (base D f))
    (h3 : skip ≠ 3 → ∃ t, f true t ∧ ¬ f false t) : Rest (base D f) skip := by
  have h8 : (base D f).D ≠ 8 := h.2.2
  refine ⟨?_, Or.inr (mixed_base D f), h.2.1, h1, h2, fun e => ⟨h3 e, fun e => absurd e h8⟩,
    fun _ e => absurd e h8, fun _ e => absurd e h8, fun _ e => absurd e h8, fun _ e => absurd e h8⟩
  obtain ⟨a, b, -⟩ := h
  unfold Graviton
  change 0 < ((D : ℤ) - 2) * ((D : ℤ) - 1) / 2 - 1
  interval_cases D <;> norm_num

/-- In `D = 4` there is one plane: a quark that turns one way, its antiquark the other way. -/
def hand4 (b : Bool) (t : Turns 4) : Prop := t ⟨0, by decide⟩ = b

instance (b : Bool) (t : Turns 4) : Decidable (hand4 b t) := inferInstanceAs (Decidable (_ = _))

theorem hand4_anti : ∀ t : Turns 4, hand4 true t → hand4 false (reverse t) := by decide
theorem hand4_rot : (∀ (t : Turns 4) (i j : Fin (planes 4)), i ≠ j → hand4 false t →
    hand4 false (flip {i, j} t)) ∧ (4 % 2 = 1 → ∀ (t : Turns 4) (i : Fin (planes 4)), hand4 false t →
    hand4 false (flip {i} t)) := by decide

/-- The numbers hold together with `D = 4`. -/
theorem consistent_numbers : Rest (base 4 hand4) 0 ∧ (base 4 hand4).D = 4 :=
  ⟨rest_base (by norm_num) _ 0 (fun _ => hand4_anti) (fun _ => hand4_rot)
    (fun _ => ⟨fun _ => true, by decide⟩), rfl⟩

/-- Without Lemma 10: `D = 10`, quarks and no antiquark. -/
theorem need_lemma10 : ∃ w, Rest w 1 ∧ w.D ≠ 4 :=
  ⟨base 10 fun b _ => b = true, rest_base (by norm_num) _ 1 (fun h => absurd rfl h)
    (fun _ => by unfold Rotations; simp [base]) (fun _ => ⟨fun _ => true, by simp⟩), by norm_num [base]⟩

/-- Without rotations: `D = 10`, with a single turn for the quark and the reverse for the antiquark. -/
theorem need_rotations : ∃ w, Rest w 2 ∧ w.D ≠ 4 :=
  ⟨base 10 fun b t => t = fun _ => b, rest_base (by norm_num) _ 2
    (fun _ t (h : t = fun _ => true) => by
      subst h; change reverse _ = fun _ => false; funext i; rfl)
    (fun h => absurd rfl h)
    (fun _ => ⟨fun _ => true, rfl, fun h => by have := congrFun h ⟨0, by decide⟩; simp at this⟩),
    by norm_num [base]⟩

/-- Without F2: `D = 10`, and the force feels everything. -/
theorem need_hand : ∃ w, Rest w 3 ∧ w.D ≠ 4 :=
  ⟨base 10 fun _ _ => True, rest_base (by norm_num) _ 3 (fun _ _ _ => trivial)
    (fun _ => ⟨fun _ _ _ _ _ => trivial, fun _ _ _ _ => trivial⟩) (fun h => absurd rfl h), by norm_num [base]⟩

/-- In `D = 8` the hand allows quarks with an even number of planes reversed and antiquarks with an odd one. -/
def hand8 (b : Bool) (t : Turns 8) : Prop := (t 0 ^^ (t 1 ^^ t 2)) = b

instance (b : Bool) (t : Turns 8) : Decidable (hand8 b t) := inferInstanceAs (Decidable (_ = _))

theorem hand8_anti : ∀ t : Turns 8, hand8 true t → hand8 false (reverse t) := by decide
theorem hand8_rot : ∀ (t : Turns 8) (i j : Fin (planes 8)), i ≠ j → hand8 false t →
    hand8 false (flip {i, j} t) := by decide
theorem hand8_fact : ∃ t : Turns 8, hand8 true t ∧ ¬ hand8 false t := ⟨fun _ => true, by decide⟩

/-- Assembly in `D = 8`: what does not depend on the sides, nor on the payers. -/
theorem rest_eight {w : World} (skip : ℕ) (hD : w = { base 8 hand8 with
      L := w.L, gluonL := w.gluonL, gluonR := w.gluonR, k3 := w.k3, payers := w.payers })
    (hs : (w.L.Is12 ∧ w.R.Is12) ∨ w.Mixed) (h4 : skip ≠ 4 → Gluon w) (h5 : skip ≠ 5 → OneField w)
    (h6 : skip ≠ 6 → Row13 w) : Rest w skip := by
  refine ⟨?_, hs, ?_, fun _ => ?_, fun _ => ?_, fun _ => ⟨?_, fun _ => ?_⟩, h4, h5, h6,
    fun _ => family_massive _ (by rw [hD]; rfl)⟩ <;> rw [hD]
  · unfold Graviton; norm_num [base]
  · norm_num [base]
  · exact hand8_anti
  · exact ⟨hand8_rot, fun h => by norm_num [base] at h⟩
  · exact hand8_fact
  · exact family_hand

theorem gluon_base : Gluon (base 8 hand8) := fun _ => by
  refine ⟨⟨?_, ?_, ?_, ?_, ?_⟩, ⟨?_, ?_, ?_, ?_, ?_⟩, Or.inr (Or.inl ⟨rfl, rfl⟩), ?_, ?_⟩ <;>
    norm_num [base, turnCost, s24, s12, Side.room, ownContent]

/-- Without the rule for gluons: `D = 8` with two sides of 12. -/
theorem need_gluon : ∃ w, Rest w 4 ∧ w.D ≠ 4 := by
  refine ⟨{ base 8 hand8 with L := s12, k3 := 0, payers := [⟨0, 1, 1 / 12⟩] },
    rest_eight 4 rfl (Or.inl ⟨is12, is12⟩) (fun h => absurd rfl h) (fun _ _ hs => ?_)
      (fun _ _ => by norm_num [World.old, base, colourSum, family_net, family_weak]), by norm_num [base]⟩
  rcases hs with ⟨a, _⟩ | ⟨_, a⟩ <;> · have := a.1; norm_num [s12, base] at this

/-- Without "that field joins two gluons": `D = 8`. One field that reads only the weak force pays all. -/
theorem need_one_field : ∃ w, Rest w 5 ∧ w.D ≠ 4 :=
  ⟨{ base 8 hand8 with k3 := 0, payers := [⟨0, 1, 1 / 12⟩] },
    rest_eight 5 rfl (Or.inr (mixed_base 8 hand8)) (fun _ => gluon_base) (fun h => absurd rfl h)
      (fun _ _ => by norm_num [World.old, base, colourSum, family_net, family_weak]), by norm_num [base]⟩

/-- Without row 13: `D = 8`. -/
theorem need_sums : ∃ w, Rest w 6 ∧ w.D ≠ 4 :=
  ⟨base 8 hand8, rest_eight 6 rfl (Or.inr (mixed_base 8 hand8)) (fun _ => gluon_base)
    (fun _ _ _ => ⟨by norm_num [base], 0, rfl⟩) (fun h => absurd rfl h), by norm_num [base]⟩

end FourDStrings.CoreLawFinal
