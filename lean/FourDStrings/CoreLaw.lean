import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.IntervalCases
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Ring
import Mathlib.Basic.Real.Basic

/-!
# FourDStrings.CoreLaw — arithmetic and logic of the law 26 → 10 → 4 (R15340–R15348)

Author: opus-5.5-high (2026-12-31). Report: `agents/opus-5.5-high/reports/core-lean1.md`.
Hypotheses compared with the reports, and changed where they differed, in
`agents/opus-5.5-high/reports/core-review20.md` (R15380–R15387).

**This file proves no physics.** It checks that the numbers and the logic of the chain close once each
physical statement is written as an explicit hypothesis (`Anti`, `HandFact`, `Closes`, …). Whether
nature or a string obeys those hypotheses is argued by hand in the reports named next to each one.

The chain (core-law4, core-lasttwo section 5, core-partner section 1, core-review17):
content 24 or 12 per side → `D ≤ 26`, `D ≤ 10` → not 8 → 4.
-/

namespace FourDStrings.CoreLaw

/-! ## Data -/

/-- One side of the string: cost `a` of the graviton's half, content `c`, level `k` of the own spin,
level `kap` of a neutral current. -/
structure Side where
  a : ℝ
  c : ℝ
  k : ℝ
  kap : ℝ

/-- A fast left-handed coloured multiplet. `quark = true`: colour 3; `false`: colour 3̄.
`dim`: dimension under the weak force. `idx`: its weak index in the units of the reports, 1 for a
doublet and 4 for a triplet, zero iff the W does not feel it. *The type itself says that handed colour
comes only as 3 and 3̄* (part of fact F3): sextets cannot be written here. -/
structure Multiplet where
  quark : Bool
  dim : ℕ
  idx : ℝ

/-- `+1` for a quark, `-1` for an antiquark (sign of `tr C³`). -/
def Multiplet.sgn (x : Multiplet) : ℝ := if x.quark then 1 else -1

/-- Numbers that describe a world. `gL`, `gR`: level with which the gluons live on each side, both
nonnegative; `k2`: level of the weak force in the coupling of the two-index field, left minus right.
The type itself says that both sides have the same `D - 2` positions, and that the level `k` of the own
spin is one number wherever it appears. -/
structure World where
  D : ℕ
  L : Side
  R : Side
  left : List Multiplet
  gL : ℝ
  gR : ℝ
  k2 : ℝ

/-! ## Step 1: the sides -/

/-- The closure of the local boosts on the `n`-th vibration (R14460, core-partner 1.2 step 9). -/
def Side.Closes (S : Side) (n : ℕ) : Prop :=
  (S.c / 12 + S.k + S.kap - 2) * (n : ℝ) ^ 3 - (S.c / 12 - 2 * S.a) * (n : ℝ) = 0

/-- Positive norms of the two currents. -/
def Side.Norms (S : Side) : Prop := 0 ≤ S.k ∧ 0 ≤ S.kap

/-- One half of a massless string turns by `t`: `N` units of vibration of the positions turn by at
most `N`, the own spin `s` weighs at least `s²/2k`, and all of it costs `a`. -/
def Side.Half (S : Side) (t : ℝ) : Prop :=
  ∃ (N : ℕ) (m s w : ℝ), |m| ≤ N ∧ 0 ≤ w ∧ s ^ 2 ≤ 2 * S.k * w ∧ (N : ℝ) + w = S.a ∧ t = m + s

/-- The first two vibrations are enough for `c = 24a` and `2a + k + κ = 2`. -/
theorem closure_solved {S : Side} (h1 : S.Closes 1) (h2 : S.Closes 2) :
    S.c = 24 * S.a ∧ 2 * S.a + S.k + S.kap = 2 := by
  unfold Side.Closes at h1 h2
  norm_num at h1 h2
  constructor <;> linarith

/-- Conversely, those two equations close every vibration: nothing more is asked by `n ≥ 3`. -/
theorem closes_all {S : Side} (hc : S.c = 24 * S.a) (hk : 2 * S.a + S.k + S.kap = 2) (n : ℕ) :
    S.Closes n := by
  unfold Side.Closes
  have : S.c / 12 + S.k + S.kap - 2 = 0 := by linarith
  have h2 : S.c / 12 - 2 * S.a = 0 := by linarith
  rw [this, h2]; ring

/-- The first vibration alone is not enough: it leaves the content free. -/
theorem one_vibration_not_enough : ∃ S : Side, S.Norms ∧ S.Closes 1 ∧ S.Half 1 ∧ S.c = 30 :=
  ⟨⟨1, 30, 0, 0⟩, by norm_num [Side.Norms], by norm_num [Side.Closes],
    ⟨1, 1, 0, 0, by norm_num, le_rfl, by norm_num, by norm_num, by norm_num⟩, rfl⟩

/-- The rare sides `18` (of `18 + 6`) and `6` (of `6 + 6`), with the levels that their gravitons
need, miss the closure by 1 on the first vibration and by 8 on the second (R15185). -/
theorem rare_sides_fail :
    ¬ (⟨3 / 4, 18, 3 / 2, 0⟩ : Side).Closes 1 ∧ ¬ (⟨3 / 4, 18, 3 / 2, 0⟩ : Side).Closes 2 ∧
    ¬ (⟨1 / 4, 6, 5 / 2, 0⟩ : Side).Closes 1 ∧ ¬ (⟨1 / 4, 6, 5 / 2, 0⟩ : Side).Closes 2 := by
  norm_num [Side.Closes]

/-- Own spin of a half made only of own spin: `s² ≤ 4a(1 - a) ≤ 1` (R15184). -/
theorem own_spin_bound {S : Side} (hn : S.Norms) (hk : 2 * S.a + S.k + S.kap = 2)
    {s : ℝ} (hs : s ^ 2 ≤ 2 * S.k * S.a) (ha : 0 ≤ S.a) :
    s ^ 2 ≤ 4 * S.a * (1 - S.a) ∧ s ^ 2 ≤ 1 := by
  obtain ⟨_, h0⟩ := hn
  have h1 : S.k * S.a ≤ (2 - 2 * S.a) * S.a := mul_le_mul_of_nonneg_right (by linarith) ha
  constructor <;> nlinarith [sq_nonneg (2 * S.a - 1)]

/-- The two kinds of side. -/
def Side.Is24 (S : Side) : Prop := S.a = 1 ∧ S.c = 24 ∧ S.k = 0 ∧ S.kap = 0
/-- The two kinds of side. -/
def Side.Is12 (S : Side) : Prop := S.a = 1 / 2 ∧ S.c = 12 ∧ S.k = 1 ∧ S.kap = 0

/-- A half never turns by more than 1, and by exactly 1 only on a side of 24 or of 12. -/
theorem half_le_one {S : Side} (hn : S.Norms) (h1 : S.Closes 1) (h2 : S.Closes 2)
    {t : ℝ} (ht : S.Half t) : t ≤ 1 ∧ (t = 1 → S.Is24 ∨ S.Is12) := by
  obtain ⟨hc, hk⟩ := closure_solved h1 h2
  obtain ⟨hk0, hκ0⟩ := hn
  obtain ⟨N, m, s, w, hm, hw, hs, ha, rfl⟩ := ht
  have hm' := (abs_le.mp hm).2
  have hN : N < 2 := by
    by_contra h
    have : (2 : ℝ) ≤ N := by exact_mod_cast not_lt.mp h
    linarith
  interval_cases N
  · -- no vibration: only own spin
    norm_num at hm ha
    have hwa : w = S.a := ha
    subst hm
    rw [hwa] at hs hw
    obtain ⟨hb, hb1⟩ := own_spin_bound ⟨hk0, hκ0⟩ hk hs hw
    refine ⟨by nlinarith, fun h => Or.inr ?_⟩
    have hs1 : s = 1 := by linarith
    rw [hs1] at hb hs
    have ha2 : S.a = 1 / 2 := by nlinarith [sq_nonneg (2 * S.a - 1)]
    rw [ha2] at hs hk hc
    exact ⟨ha2, by linarith, by linarith, by linarith⟩
  · -- one vibration: it spends everything
    norm_num at hm' ha
    have hw0 : w = 0 := by linarith
    have hs0 : s = 0 := by
      rw [hw0] at hs
      exact pow_eq_zero_iff (two_ne_zero) |>.mp (le_antisymm (by linarith) (sq_nonneg s))
    refine ⟨by linarith, fun _ => Or.inl ⟨by linarith, by linarith, by linarith, by linarith⟩⟩

/-- **Step 1.** If the graviton turns by 2 in all, each side is of 24 or of 12. -/
theorem sides {L R : Side} (hL : L.Norms) (hR : R.Norms)
    (cL1 : L.Closes 1) (cL2 : L.Closes 2) (cR1 : R.Closes 1) (cR2 : R.Closes 2)
    (hg : ∃ tL tR, L.Half tL ∧ R.Half tR ∧ tL + tR = 2) :
    (L.Is24 ∨ L.Is12) ∧ (R.Is24 ∨ R.Is12) := by
  obtain ⟨tL, tR, h1, h2, h⟩ := hg
  obtain ⟨l1, l2⟩ := half_le_one hL cL1 cL2 h1
  obtain ⟨r1, r2⟩ := half_le_one hR cR1 cR2 h2
  exact ⟨l2 (by linarith), r2 (by linarith)⟩

/-- **A hypothesis missing in the short wording.** If the halves of the graviton may turn only by own
spin (`s² ≤ 2ka`), the list loses the side of 24: only `(1/2, 12)` is left. The side of 24 needs the
sentence "a vibration of the positions costs 1 and turns by 1", written in `Side.Half`. -/
theorem own_spin_only_gives_12 {S : Side} (hn : S.Norms) (h1 : S.Closes 1) (h2 : S.Closes 2)
    (ha : 0 ≤ S.a) {s : ℝ} (hs : s ^ 2 ≤ 2 * S.k * S.a) (h : s = 1) : S.Is12 ∧ ¬ S.Is24 := by
  obtain ⟨hc, hk⟩ := closure_solved h1 h2
  have hb := (own_spin_bound hn hk hs ha).1
  rw [h] at hb hs
  have ha2 : S.a = 1 / 2 := by nlinarith [sq_nonneg (2 * S.a - 1)]
  obtain ⟨hk0, hκ0⟩ := hn
  rw [ha2] at hs hk hc
  refine ⟨⟨ha2, by linarith, by linarith, by linarith⟩, fun h24 => ?_⟩
  have := h24.1
  linarith

/-! ## The ceilings -/

/-- Content of the own spin `so(D-2)` at level `k`: `k · dim / (k + h)`, `h = D - 4`. -/
noncomputable def ownContent (D : ℕ) (k : ℝ) : ℝ :=
  k * (((D : ℝ) - 2) * ((D : ℝ) - 3) / 2) / (k + (D : ℝ) - 4)

/-- What is left on a side after `D - 2` positions, 1 each, and the own spin. -/
noncomputable def Side.room (S : Side) (D : ℕ) : ℝ := S.c - ((D : ℝ) - 2) - ownContent D S.k

/-- Level 1 takes 1/2 per direction: this is the "1/2" of `1 + 1/2 = 3/2`. -/
theorem ownContent_one {D : ℕ} (hD : 4 ≤ D) : ownContent D 1 = ((D : ℝ) - 2) / 2 := by
  have : (4 : ℝ) ≤ D := by exact_mod_cast hD
  unfold ownContent
  rw [div_eq_div_iff (by linarith) (by norm_num)]
  ring

theorem ownContent_zero (D : ℕ) : ownContent D 0 = 0 := by simp [ownContent]

theorem room_24 {S : Side} (h : S.Is24) (D : ℕ) : S.room D = 24 - ((D : ℝ) - 2) := by
  obtain ⟨_, hc, hk, _⟩ := h
  rw [Side.room, hc, hk, ownContent_zero]; ring

theorem room_12 {S : Side} (h : S.Is12) {D : ℕ} (hD : 4 ≤ D) :
    S.room D = 12 - 3 / 2 * ((D : ℝ) - 2) := by
  obtain ⟨_, hc, hk, _⟩ := h
  rw [Side.room, hc, hk, ownContent_one hD]; ring

/-- `24 / 1 + 2 = 26`. -/
theorem ceiling_26 {S : Side} (h : S.Is24) {D : ℕ} (hr : 0 ≤ S.room D) : D ≤ 26 := by
  rw [room_24 h] at hr
  have : (D : ℝ) ≤ 26 := by linarith
  exact_mod_cast this

/-- `12 / (3/2) + 2 = 10`. -/
theorem ceiling_10 {S : Side} (h : S.Is12) {D : ℕ} (hD : 4 ≤ D) (hr : 0 ≤ S.room D) :
    D ≤ 10 := by
  rw [room_12 h hD] at hr
  have : (D : ℝ) ≤ 10 := by linarith
  exact_mod_cast this

/-- A half of any string, massive or not: the positions turn in whole units. -/
def Side.QuarkHalf (S : Side) (t : ℝ) : Prop :=
  ∃ (m : ℤ) (s w : ℝ), 0 ≤ w ∧ s ^ 2 ≤ 2 * S.k * w ∧ t = m + s

/-- A particle that turns by 1/2 needs a side with own spin. -/
theorem spin_half_needs_own_spin {L R : Side}
    (hq : ∃ tL tR, L.QuarkHalf tL ∧ R.QuarkHalf tR ∧ tL + tR = 1 / 2) :
    ¬ (L.k = 0 ∧ R.k = 0) := by
  rintro ⟨hL, hR⟩
  obtain ⟨tL, tR, ⟨m, s, w, _, hs, rfl⟩, ⟨m', s', w', _, hs', rfl⟩, h⟩ := hq
  rw [hL] at hs
  rw [hR] at hs'
  have e : s = 0 := pow_eq_zero_iff two_ne_zero |>.mp (le_antisymm (by linarith) (sq_nonneg s))
  have e' : s' = 0 := pow_eq_zero_iff two_ne_zero |>.mp (le_antisymm (by linarith) (sq_nonneg s'))
  rw [e, e'] at h
  have h2 : (2 * (m + m') : ℤ) = 1 := by
    have : (2 * ((m : ℝ) + m')) = 1 := by linarith
    exact_mod_cast this
  omega

/-! ## Colour does not fit on a side of 12 in `D = 8` -/

/-- An adjoint of weight at most 1/2 takes at least `dim / 2`, for every real level (R15160). -/
theorem adjoint_room {h k dim : ℝ} (hh : 0 < h) (hk : 0 ≤ k) (hd : 0 ≤ dim)
    (hw : h / (k + h) ≤ 1 / 2) : h ≤ k ∧ dim / 2 ≤ k * dim / (k + h) := by
  have hp : 0 < k + h := by linarith
  rw [div_le_div_iff₀ hp two_pos] at hw
  have hk' : h ≤ k := by linarith
  refine ⟨hk', ?_⟩
  rw [div_le_div_iff₀ two_pos hp]
  nlinarith

/-- The eight gluons sit on side `S`: an octet of some level `l`, light enough, that fits. -/
def Side.HoldsOctet (S : Side) (D : ℕ) : Prop :=
  ∃ l : ℝ, 0 ≤ l ∧ 3 / (l + 3) ≤ S.a ∧ l * 8 / (l + 3) ≤ S.room D

/-- Room 3, needed 4. -/
theorem no_octet_12 {S : Side} (h : S.Is12) : ¬ S.HoldsOctet 8 := by
  rintro ⟨l, hl, hw, hr⟩
  rw [h.1] at hw
  have := (adjoint_room (by norm_num) hl (by norm_num : (0 : ℝ) ≤ 8) hw).2
  rw [room_12 h (by norm_num)] at hr
  norm_num at hr
  linarith

/-- Gluons with half a turn on both sides: three carriers that spend 1/16 each must fit next to the
`(D - 2)/16` of the own spin (R15163, with Astra's algebra lemma R14666 as part of the hypothesis). -/
def HalfHalf (L R : Side) (D : ℕ) : Prop :=
  0 < L.k ∧ 0 < R.k ∧
    (3 / 16 ≤ L.a - ((D : ℝ) - 2) / 16 ∨ 3 / 16 ≤ R.a - ((D : ℝ) - 2) / 16)

/-- 3/16 asked, 1/8 available. -/
theorem no_half_half {L R : Side} (hL : L.Is24 ∨ L.Is12) (hR : R.Is24 ∨ R.Is12) :
    ¬ HalfHalf L R 8 := by
  rintro ⟨l, r, h⟩
  have hL' : L.a = 1 / 2 := by
    rcases hL with h | h
    · have := h.2.2.1; linarith
    · exact h.1
  have hR' : R.a = 1 / 2 := by
    rcases hR with h | h
    · have := h.2.2.1; linarith
    · exact h.1
  rw [hL', hR'] at h
  norm_num at h

/-! ## The sum of charges in `D = 8` -/

/-- Colour 3, traceless: `tr C⁵ = (5/6) tr C² tr C³`. -/
theorem trace_five {x y z : ℝ} (h : x + y + z = 0) :
    x ^ 5 + y ^ 5 + z ^ 5 = 5 / 6 * (x ^ 2 + y ^ 2 + z ^ 2) * (x ^ 3 + y ^ 3 + z ^ 3) := by
  have : z = -x - y := by linarith
  subst this; ring

/-- Coefficient of `tr C³ tr W²` in the one-loop sum: `(5 choose 2)/5! = 1/12` per unit of index. -/
noncomputable def weakSum (l : List Multiplet) : ℝ := (l.map fun x => x.sgn * x.idx).sum / 12

/-- Net number of colour triplets among the left-handed fields. -/
def netColour (l : List Multiplet) : ℝ := (l.map fun x => x.sgn * (x.dim : ℝ)).sum

/-- Coefficient of `tr C² tr C³`: `(5/6)/5! = 1/144` per net triplet. -/
noncomputable def colourSum (l : List Multiplet) : ℝ := netColour l / 144

/-- `(C + W)⁵ / 5!` gives the 1/12, and `(5/6)/5!` the 1/144. -/
theorem coefficients : ((Nat.choose 5 2 : ℚ) / Nat.factorial 5 = 1 / 12) ∧
    ((5 / 6 : ℚ) / Nat.factorial 5 = 1 / 144) := by
  norm_num [Nat.choose, Nat.factorial]

/-- F2: the W feels some fast left-handed quark and no fast left-handed antiquark. -/
def HandFact (l : List Multiplet) : Prop :=
  (∃ x ∈ l, x.quark = true ∧ 0 < x.idx) ∧
  (∀ x ∈ l, x.quark = true → 0 ≤ x.idx) ∧ ∀ x ∈ l, x.quark = false → x.idx = 0

/-- With the fact F2 the weak sum is never zero. -/
theorem weakSum_pos {l : List Multiplet} (h : HandFact l) : 0 < weakSum l := by
  obtain ⟨⟨x, hx, hq, hi⟩, hpos, hanti⟩ := h
  have nonneg : ∀ y ∈ l.map (fun x => x.sgn * x.idx), 0 ≤ y := by
    intro y hy
    obtain ⟨z, hz, rfl⟩ := List.mem_map.mp hy
    cases hzq : z.quark
    · simp [hanti z hz hzq]
    · simpa [Multiplet.sgn, hzq] using hpos z hz hzq
  have hle := List.single_le_sum nonneg _ (List.mem_map.mpr ⟨x, hx, rfl⟩)
  have hx' : x.sgn * x.idx = x.idx := by simp [Multiplet.sgn, hq]
  rw [hx'] at hle
  unfold weakSum
  linarith

/-- One two-index field pays both sums with the same number `α`, in proportion to the levels
(R13006, R15126). The level it reads is that of the left side MINUS that of the right side: exchanging
the sides changes the sign of the two-index field (R15380). In the strength of the force they add. -/
def Pays (w : World) : Prop :=
  ∃ α : ℝ, (w.gL - w.gR) * α = colourSum w.left ∧ w.k2 * α = weakSum w.left

/-- If colour is balanced and its level is not zero, the weak sum stays unpaid. -/
theorem unpaid {w : World} (hF2 : HandFact w.left) (hF3 : netColour w.left = 0)
    (hk : w.gL - w.gR ≠ 0) : ¬ Pays w := by
  rintro ⟨α, h1, h2⟩
  rw [colourSum, hF3, zero_div] at h1
  have hα : α = 0 := (mul_eq_zero.mp h1).resolve_left hk
  rw [hα, mul_zero] at h2
  exact absurd h2 (weakSum_pos hF2).ne

/-! ## The same sum read by gravity (R15382)

The two-index field also reads the own spin, with the same sign rule: 0 on a side of 24, 1 on a side
of 12. The loop gives `tr C³ p₁` the coefficient `-1/144` per net triplet. -/

/-- One field pays the sum with the curvature and the weak sum. -/
def PaysWithGravity (w : World) : Prop :=
  ∃ α : ℝ, (w.L.k - w.R.k) * α = -(netColour w.left / 144) ∧ w.k2 * α = weakSum w.left

/-- With one side of 24 and one of 12 the levels 0 and 1 cannot cancel: the weak sum stays unpaid,
wherever colour lives. "4 > 3" is not used. -/
theorem unpaid_by_gravity {w : World} (hF2 : HandFact w.left) (hF3 : netColour w.left = 0)
    (h : (w.L.Is24 ∧ w.R.Is12) ∨ (w.L.Is12 ∧ w.R.Is24)) : ¬ PaysWithGravity w := by
  rintro ⟨α, h1, h2⟩
  have hk : w.L.k - w.R.k ≠ 0 := by
    rcases h with ⟨a, b⟩ | ⟨a, b⟩ <;> rw [a.2.2.1, b.2.2.1] <;> norm_num
  rw [hF3, zero_div, neg_zero] at h1
  rw [(mul_eq_zero.mp h1).resolve_left hk, mul_zero] at h2
  exact absurd h2 (weakSum_pos hF2).ne

/-! ## The hand -/

/-- Square of the product of all Dirac matrices with one time: `-(-1)^(D(D-1)/2)`. When it is `+1`
the hand is real and the antiparticle keeps it; when it is `-1` conjugation reverses it. -/
def volSq (D : ℕ) : ℤ := -(-1) ^ (D * (D - 1) / 2)

/-- The table: in even `D` the antiparticle has the same hand exactly for `D = 2, 6, 10, …`. -/
theorem volSq_table (D : ℕ) (he : D % 2 = 0) : volSq D = 1 ↔ D % 4 = 2 := by
  obtain ⟨m, rfl | rfl⟩ : ∃ m, D = 4 * m ∨ D = 4 * m + 2 := ⟨D / 4, by omega⟩
  · have e : 4 * m * (4 * m - 1) / 2 = 2 * (m * (4 * m - 1)) := by
      rw [show 4 * m * (4 * m - 1) = 2 * (2 * (m * (4 * m - 1))) by ring]
      exact Nat.mul_div_cancel_left _ two_pos
    have : volSq (4 * m) = -1 := by simp [volSq, e, pow_mul]
    rw [this]; constructor
    · intro h; norm_num at h
    · intro h; omega
  · have e : (4 * m + 2) * (4 * m + 2 - 1) / 2 = 2 * (4 * m ^ 2 + 3 * m) + 1 := by
      rw [show 4 * m + 2 - 1 = 4 * m + 1 by omega,
        show (4 * m + 2) * (4 * m + 1) = 2 * (2 * (4 * m ^ 2 + 3 * m) + 1) by ring]
      exact Nat.mul_div_cancel_left _ two_pos
    have : volSq (4 * m + 2) = 1 := by rw [volSq, e]; simp [pow_succ, pow_mul]
    rw [this]; constructor
    · intro _; omega
    · intro _; rfl

/-- Theorem on antiparticles, as a hypothesis on the list of fast left-handed fields. Odd `D`: there
are none. Even `D` with `volSq = 1`: with every quark comes its antiquark, equally felt by the W. -/
def Anti (w : World) : Prop :=
  (w.D % 2 = 1 → w.left = []) ∧
  (w.D % 2 = 0 → volSq w.D = 1 → ∀ x ∈ w.left, x.quark = true →
    ∃ y ∈ w.left, y.quark = false ∧ y.idx = x.idx)

/-- The hand leaves only `D = 0, 4, 8, 12, …`. No string is used. -/
theorem hand_mod_four {w : World} (ha : Anti w) (hF2 : HandFact w.left) : w.D % 4 = 0 := by
  obtain ⟨⟨x, hx, hq, hi⟩, _, hanti⟩ := hF2
  by_contra h
  rcases Nat.mod_two_eq_zero_or_one w.D with he | ho
  · obtain ⟨y, hy, hyq, hyi⟩ := ha.2 he ((volSq_table _ he).2 (by omega)) x hx hq
    have := hanti y hy hyq
    linarith
  · rw [ha.1 ho] at hx
    simp at hx

/-! ## The whole chain

Hypotheses about the string are asked only for `4 ≤ D`, those about colour only for `D = 8`. -/

/-- Condition 5: positive norms. -/
def HNorms (w : World) : Prop := 4 ≤ w.D → w.L.Norms ∧ w.R.Norms
/-- Conditions 9, 10 and 11 (with 1, 3, 4, 5, 7): the local boosts close on the first two vibrations. -/
def HCloses (w : World) : Prop := 4 ≤ w.D →
  (w.L.Closes 1 ∧ w.L.Closes 2) ∧ (w.R.Closes 1 ∧ w.R.Closes 2)
/-- Condition 7: a massless string turns by 2. -/
def HGraviton (w : World) : Prop := 4 ≤ w.D →
  ∃ tL tR, w.L.Half tL ∧ w.R.Half tR ∧ tL + tR = 2
/-- Conditions 3, 4 and 5: positions and own spin fit on each side. -/
def HRoom (w : World) : Prop := 4 ≤ w.D → 0 ≤ w.L.room w.D ∧ 0 ≤ w.R.room w.D
/-- Fact F1 with condition 8: a string turns by 1/2. -/
def HQuark (w : World) : Prop := 4 ≤ w.D →
  ∃ tL tR, w.L.QuarkHalf tL ∧ w.R.QuarkHalf tR ∧ tL + tR = 1 / 2
/-- Conditions 8, 5 and 11: where the eight gluons live. -/
def HGluons (w : World) : Prop := w.D = 8 →
  (0 ≤ w.gL ∧ 0 ≤ w.gR ∧ 0 < w.gL + w.gR ∧
    (0 < w.gL → w.L.HoldsOctet 8) ∧ (0 < w.gR → w.R.HoldsOctet 8)) ∨ HalfHalf w.L w.R 8
/-- Condition 12: the sums of charges close, paid by one field. Asked only if some side is not of 12:
the count of ONE two-index field is made for 24 + 12, and two sides of 12 have more (R15383). -/
def HPays (w : World) : Prop := w.D = 8 → ¬ (w.L.Is12 ∧ w.R.Is12) → Pays w
/-- Fact F3: as many left-handed quarks as antiquarks. -/
def HBalance (w : World) : Prop := w.D = 8 → netColour w.left = 0

/-- Ceiling 10 from the hypotheses that it uses. -/
theorem le_ten {w : World} (h4 : 4 ≤ w.D) (hN : HNorms w) (hC : HCloses w) (hG : HGraviton w)
    (hRm : HRoom w) (hQ : HQuark w) :
    w.D ≤ 10 ∧ (w.L.Is24 ∨ w.L.Is12) ∧ (w.R.Is24 ∨ w.R.Is12) ∧ (w.L.Is12 ∨ w.R.Is12) := by
  obtain ⟨⟨l1, l2⟩, r1, r2⟩ := hC h4
  obtain ⟨sL, sR⟩ := sides (hN h4).1 (hN h4).2 l1 l2 r1 r2 (hG h4)
  have hk := spin_half_needs_own_spin (hQ h4)
  have h12 : w.L.Is12 ∨ w.R.Is12 := by
    rcases sL with a | a
    · rcases sR with b | b
      · exact absurd ⟨a.2.2.1, b.2.2.1⟩ hk
      · exact Or.inr b
    · exact Or.inl a
  refine ⟨?_, sL, sR, h12⟩
  rcases h12 with a | a
  · exact ceiling_10 a h4 (hRm h4).1
  · exact ceiling_10 a h4 (hRm h4).2

/-- Two sides of 12 have no room for the gluons in `D = 8`: no sum of charges is needed. -/
theorem no_twelve_twelve {w : World} (h8 : w.D = 8) (hGl : HGluons w) :
    ¬ (w.L.Is12 ∧ w.R.Is12) := by
  rintro ⟨a, b⟩
  rcases hGl h8 with ⟨gL, gR, gs, oL, oR⟩ | hh
  · have h1 : ¬ 0 < w.gL := fun h => no_octet_12 a (oL h)
    have h2 : ¬ 0 < w.gR := fun h => no_octet_12 b (oR h)
    linarith
  · exact no_half_half (Or.inr a) (Or.inr b) hh

/-- **The law, arithmetic and logic only.** Eleven hypotheses, each named above. -/
theorem law_four (w : World) (hD : 0 < w.D) (hA : Anti w) (hF2 : HandFact w.left)
    (hN : HNorms w) (hC : HCloses w) (hG : HGraviton w) (hRm : HRoom w) (hQ : HQuark w)
    (hGl : HGluons w) (hP : HPays w) (hF3 : HBalance w) : w.D = 4 := by
  have hmod := hand_mod_four hA hF2
  have h4 : 4 ≤ w.D := by omega
  obtain ⟨h10, sL, sR, h12⟩ := le_ten h4 hN hC hG hRm hQ
  by_contra hne
  have h8 : w.D = 8 := by omega
  rcases hGl h8 with ⟨gL, gR, gs, oL, oR⟩ | hh
  · refine unpaid hF2 (hF3 h8) ?_ (hP h8 (no_twelve_twelve h8 hGl))
    rcases h12 with a | a
    · have : ¬ 0 < w.gL := fun h => no_octet_12 a (oL h)
      intro h; linarith
    · have : ¬ 0 < w.gR := fun h => no_octet_12 a (oR h)
      intro h; linarith
  · exact no_half_half sL sR hh

/-- **Second road through `D = 8`.** The gluons are asked only when both sides are of 12; with 24 + 12
the sum with the curvature does the work, and it does not matter on which side colour lives. -/
theorem law_four_gravity (w : World) (hD : 0 < w.D) (hA : Anti w) (hF2 : HandFact w.left)
    (hN : HNorms w) (hC : HCloses w) (hG : HGraviton w) (hRm : HRoom w) (hQ : HQuark w)
    (hGl : w.L.Is12 ∧ w.R.Is12 → HGluons w)
    (hP : w.D = 8 → ¬ (w.L.Is12 ∧ w.R.Is12) → PaysWithGravity w) (hF3 : HBalance w) : w.D = 4 := by
  have hmod := hand_mod_four hA hF2
  have h4 : 4 ≤ w.D := by omega
  obtain ⟨h10, sL, sR, h12⟩ := le_ten h4 hN hC hG hRm hQ
  by_contra hne
  have h8 : w.D = 8 := by omega
  have hb : ¬ (w.L.Is12 ∧ w.R.Is12) := fun h => no_twelve_twelve h8 (hGl h) h
  refine unpaid_by_gravity hF2 (hF3 h8) ?_ (hP h8 hb)
  rcases sL with a | a <;> rcases sR with b | b
  · rcases h12 with c | c
    · exact Or.inr ⟨c, b⟩
    · exact Or.inl ⟨a, c⟩
  · exact Or.inl ⟨a, b⟩
  · exact Or.inr ⟨a, b⟩
  · exact absurd ⟨a, b⟩ hb

/-! ## No hypothesis is idle, and they do not contradict each other

`worldFour` obeys all eleven. For each hypothesis there is a list of numbers that obeys the other ten
and has `D ≠ 4`. These are numbers, not strings: nothing is said about whether such a world exists. -/

/-- Side of 24. -/
def s24 : Side := ⟨1, 24, 0, 0⟩
/-- Side of 12. -/
noncomputable def s12 : Side := ⟨1 / 2, 12, 1, 0⟩
/-- One quark doublet and two antiquark singlets, all left-handed. -/
noncomputable def family : List Multiplet := [⟨true, 2, 1⟩, ⟨false, 1, 0⟩, ⟨false, 1, 0⟩]

theorem family_hand : HandFact family := by
  refine ⟨⟨⟨true, 2, 1⟩, by simp [family], rfl, by norm_num⟩, ?_, ?_⟩ <;>
  · intro x hx
    simp only [family, List.mem_cons, List.not_mem_nil, or_false] at hx
    rcases hx with rfl | rfl | rfl <;> norm_num

theorem family_net : netColour family = 0 := by norm_num [netColour, family, Multiplet.sgn]
theorem family_weak : weakSum family = 1 / 12 := by norm_num [weakSum, family, Multiplet.sgn]

theorem norms24 : s24.Norms := by norm_num [s24, Side.Norms]
theorem norms12 : s12.Norms := by norm_num [s12, Side.Norms]
theorem closes24 (n : ℕ) : s24.Closes n := closes_all (by norm_num [s24]) (by norm_num [s24]) n
theorem closes12 (n : ℕ) : s12.Closes n := closes_all (by norm_num [s12]) (by norm_num [s12]) n
theorem half24 : s24.Half 1 :=
  ⟨1, 1, 0, 0, by norm_num, le_rfl, by norm_num, by norm_num [s24], by norm_num⟩
theorem half12 : s12.Half 1 :=
  ⟨0, 0, 1, 1 / 2, by norm_num, by norm_num, by norm_num [s12], by norm_num [s12], by norm_num⟩
theorem whole (S : Side) : S.QuarkHalf 0 := ⟨0, 0, 0, le_rfl, by norm_num, by norm_num⟩
theorem spinor {S : Side} (h : S.k = 1) : S.QuarkHalf (1 / 2) :=
  ⟨0, 1 / 2, 1, by norm_num, by rw [h]; norm_num, by norm_num⟩
theorem anti4 {w : World} (h : w.D % 4 = 0) : Anti w :=
  ⟨fun h' => by omega, fun he hv => by have := (volSq_table _ he).1 hv; omega⟩

/-- All hypotheses but the ones named, as one statement, to write the examples shortly. -/
def Rest (w : World) (skip : ℕ) : Prop :=
  (skip ≠ 1 → 0 < w.D) ∧ (skip ≠ 2 → Anti w) ∧ (skip ≠ 3 → HandFact w.left) ∧
  (skip ≠ 4 → HNorms w) ∧ (skip ≠ 5 → HCloses w) ∧ (skip ≠ 6 → HGraviton w) ∧
  (skip ≠ 7 → HRoom w) ∧ (skip ≠ 8 → HQuark w) ∧ (skip ≠ 9 → HGluons w) ∧
  (skip ≠ 10 → HPays w) ∧ (skip ≠ 11 → HBalance w)

/-- With nothing skipped this is `law_four`. -/
theorem law_four' (w : World) (h : Rest w 0) : w.D = 4 := by
  obtain ⟨a, b, c, d, e, f, g, i, j, k, l⟩ := h
  exact law_four w (a (by norm_num)) (b (by norm_num)) (c (by norm_num)) (d (by norm_num))
    (e (by norm_num)) (f (by norm_num)) (g (by norm_num)) (i (by norm_num)) (j (by norm_num))
    (k (by norm_num)) (l (by norm_num))

/-- Sides of 24 and 12 with the balanced family, in `D` dimensions. -/
noncomputable def het (D : ℕ) (g : ℝ) : World := ⟨D, s24, s12, family, g, 0, 1⟩

theorem octet24 : s24.HoldsOctet 8 :=
  ⟨1, by norm_num, by norm_num [s24], by norm_num [s24, Side.room, ownContent]⟩

theorem consistent : Rest (het 4 1) 0 :=
  ⟨fun _ => by norm_num [het], fun _ => anti4 (by norm_num [het]), fun _ => family_hand,
   fun _ _ => ⟨norms24, norms12⟩, fun _ _ => ⟨⟨closes24 1, closes24 2⟩, closes12 1, closes12 2⟩,
   fun _ _ => ⟨1, 1, half24, half12, by norm_num⟩,
   fun _ _ => by norm_num [het, Side.room, ownContent, s24, s12],
   fun _ _ => ⟨0, 1 / 2, whole _, spinor rfl, by norm_num⟩,
   fun _ h => by norm_num [het] at h, fun _ h => by norm_num [het] at h,
   fun _ h => by norm_num [het] at h⟩

/-- 1. "At least one dimension": the table alone would let `D = 0` pass. -/
theorem need_one_time : ∃ w, Rest w 1 ∧ w.D ≠ 4 :=
  ⟨het 0 1, ⟨fun h => absurd rfl h, fun _ => anti4 (by norm_num [het]), fun _ => family_hand,
    fun _ h => by norm_num [het] at h, fun _ h => by norm_num [het] at h,
    fun _ h => by norm_num [het] at h, fun _ h => by norm_num [het] at h,
    fun _ h => by norm_num [het] at h, fun _ h => by norm_num [het] at h,
    fun _ h => by norm_num [het] at h, fun _ h => by norm_num [het] at h⟩, by norm_num [het]⟩

/-- 2. Without the theorem on antiparticles: `D = 2`. -/
theorem need_anti : ∃ w, Rest w 2 ∧ w.D ≠ 4 :=
  ⟨het 2 1, ⟨fun _ => by norm_num [het], fun h => absurd rfl h, fun _ => family_hand,
    fun _ h => by norm_num [het] at h, fun _ h => by norm_num [het] at h,
    fun _ h => by norm_num [het] at h, fun _ h => by norm_num [het] at h,
    fun _ h => by norm_num [het] at h, fun _ h => by norm_num [het] at h,
    fun _ h => by norm_num [het] at h, fun _ h => by norm_num [het] at h⟩, by norm_num [het]⟩

/-- 3. Without the hand of the quarks: `D = 10`, the ceiling itself. -/
theorem need_hand : ∃ w, Rest w 3 ∧ w.D ≠ 4 :=
  ⟨⟨10, s24, s12, [], 1, 0, 1⟩, ⟨fun _ => by norm_num, fun _ => ⟨fun _ => rfl, by simp⟩,
    fun h => absurd rfl h, fun _ _ => ⟨norms24, norms12⟩,
    fun _ _ => ⟨⟨closes24 1, closes24 2⟩, closes12 1, closes12 2⟩,
    fun _ _ => ⟨1, 1, half24, half12, by norm_num⟩,
    fun _ _ => by norm_num [Side.room, ownContent, s24, s12],
    fun _ _ => ⟨0, 1 / 2, whole _, spinor rfl, by norm_num⟩,
    fun _ h => by norm_num at h, fun _ h => by norm_num at h, fun _ h => by norm_num at h⟩,
    by norm_num⟩

/-- 4. Without positive norms: `D = 12`, a side of 24 with own spin paid by a negative current. -/
theorem need_norms : ∃ w, Rest w 4 ∧ w.D ≠ 4 :=
  ⟨⟨12, s24, ⟨1, 24, 1, -1⟩, family, 1, 0, 1⟩, ⟨fun _ => by norm_num,
    fun _ => anti4 (by norm_num), fun _ => family_hand, fun h => absurd rfl h,
    fun _ _ => ⟨⟨closes24 1, closes24 2⟩, closes_all (by norm_num) (by norm_num) 1,
      closes_all (by norm_num) (by norm_num) 2⟩,
    fun _ _ => ⟨1, 1, half24, ⟨1, 1, 0, 0, by norm_num, le_rfl, by norm_num, by norm_num,
      by norm_num⟩, by norm_num⟩,
    fun _ _ => by norm_num [Side.room, ownContent, s24],
    fun _ _ => ⟨0, 1 / 2, whole _, spinor rfl, by norm_num⟩,
    fun _ h => by norm_num at h, fun _ h => by norm_num at h, fun _ h => by norm_num at h⟩,
    by norm_num⟩

/-- 5. Without the closure of the boosts: `D = 12`. -/
theorem need_closure : ∃ w, Rest w 5 ∧ w.D ≠ 4 :=
  ⟨⟨12, s24, ⟨1, 24, 1, 0⟩, family, 1, 0, 1⟩, ⟨fun _ => by norm_num,
    fun _ => anti4 (by norm_num), fun _ => family_hand,
    fun _ _ => ⟨norms24, by norm_num [Side.Norms]⟩, fun h => absurd rfl h,
    fun _ _ => ⟨1, 1, half24, ⟨1, 1, 0, 0, by norm_num, le_rfl, by norm_num, by norm_num,
      by norm_num⟩, by norm_num⟩,
    fun _ _ => by norm_num [Side.room, ownContent, s24],
    fun _ _ => ⟨0, 1 / 2, whole _, spinor rfl, by norm_num⟩,
    fun _ h => by norm_num at h, fun _ h => by norm_num at h, fun _ h => by norm_num at h⟩,
    by norm_num⟩

/-- 6. Without the graviton: `D = 12`, with a side of 18. -/
theorem need_graviton : ∃ w, Rest w 6 ∧ w.D ≠ 4 :=
  ⟨⟨12, s24, ⟨3 / 4, 18, 1 / 2, 0⟩, family, 1, 0, 1⟩, ⟨fun _ => by norm_num,
    fun _ => anti4 (by norm_num), fun _ => family_hand,
    fun _ _ => ⟨norms24, by norm_num [Side.Norms]⟩,
    fun _ _ => ⟨⟨closes24 1, closes24 2⟩, closes_all (by norm_num) (by norm_num) 1,
      closes_all (by norm_num) (by norm_num) 2⟩, fun h => absurd rfl h,
    fun _ _ => by norm_num [Side.room, ownContent, s24],
    fun _ _ => ⟨0, 1 / 2, whole _, ⟨0, 1 / 2, 1, by norm_num, by norm_num, by norm_num⟩,
      by norm_num⟩,
    fun _ h => by norm_num at h, fun _ h => by norm_num at h, fun _ h => by norm_num at h⟩,
    by norm_num⟩

/-- 7. Without "it has to fit": `D = 12`. -/
theorem need_room : ∃ w, Rest w 7 ∧ w.D ≠ 4 :=
  ⟨het 12 1, ⟨fun _ => by norm_num [het], fun _ => anti4 (by norm_num [het]), fun _ => family_hand,
    fun _ _ => ⟨norms24, norms12⟩, fun _ _ => ⟨⟨closes24 1, closes24 2⟩, closes12 1, closes12 2⟩,
    fun _ _ => ⟨1, 1, half24, half12, by norm_num⟩, fun h => absurd rfl h,
    fun _ _ => ⟨0, 1 / 2, whole _, spinor rfl, by norm_num⟩,
    fun _ h => by norm_num [het] at h, fun _ h => by norm_num [het] at h,
    fun _ h => by norm_num [het] at h⟩, by norm_num [het]⟩

/-- 8. Without spin 1/2: `D = 24`, two sides of 24. -/
theorem need_quark : ∃ w, Rest w 8 ∧ w.D ≠ 4 :=
  ⟨⟨24, s24, s24, family, 1, 0, 1⟩, ⟨fun _ => by norm_num, fun _ => anti4 (by norm_num),
    fun _ => family_hand, fun _ _ => ⟨norms24, norms24⟩,
    fun _ _ => ⟨⟨closes24 1, closes24 2⟩, closes24 1, closes24 2⟩,
    fun _ _ => ⟨1, 1, half24, half24, by norm_num⟩,
    fun _ _ => by norm_num [Side.room, ownContent, s24], fun h => absurd rfl h,
    fun _ h => by norm_num at h, fun _ h => by norm_num at h, fun _ h => by norm_num at h⟩,
    by norm_num⟩

/-- The part common to the three examples in `D = 8`. -/
theorem het8 (l : List Multiplet) (hl : HandFact l) (gL gR k2 : ℝ) (skip : ℕ)
    (h9 : skip ≠ 9 → HGluons ⟨8, s24, s12, l, gL, gR, k2⟩)
    (h10 : skip ≠ 10 → HPays ⟨8, s24, s12, l, gL, gR, k2⟩)
    (h11 : skip ≠ 11 → HBalance ⟨8, s24, s12, l, gL, gR, k2⟩) :
    Rest ⟨8, s24, s12, l, gL, gR, k2⟩ skip :=
  ⟨fun _ => by norm_num, fun _ => anti4 (by norm_num), fun _ => hl,
    fun _ _ => ⟨norms24, norms12⟩, fun _ _ => ⟨⟨closes24 1, closes24 2⟩, closes12 1, closes12 2⟩,
    fun _ _ => ⟨1, 1, half24, half12, by norm_num⟩,
    fun _ _ => by norm_num [Side.room, ownContent, s24, s12],
    fun _ _ => ⟨0, 1 / 2, whole _, spinor rfl, by norm_num⟩, h9, h10, h11⟩

/-- 9. Without the rule for the gluons: `D = 8`. The colour levels of the two sides (1 and 1) cancel,
and the sum can be paid. **Forbidding this cancellation is all that "4 > 3" does with sides 24 + 12.**
Real gluons would need equal levels of at least 3, not 1; the numbers only show the logic. -/
theorem need_gluons : ∃ w, Rest w 9 ∧ w.D ≠ 4 ∧ 0 < w.gL ∧ 0 < w.gR :=
  ⟨_, het8 family family_hand 1 1 1 9 (fun h => absurd rfl h)
    (fun _ _ _ => ⟨1 / 12, by norm_num [colourSum, family_net], by norm_num [family_weak]⟩)
    (fun _ _ => family_net), by norm_num, by norm_num, by norm_num⟩

theorem gluons8 (l : List Multiplet) (k2 : ℝ) : HGluons ⟨8, s24, s12, l, 1, 0, k2⟩ :=
  fun _ => Or.inl ⟨by norm_num, le_rfl, by norm_num, fun _ => octet24, fun h => by norm_num at h⟩

/-- 10. Without the sums of charges: `D = 8`. -/
theorem need_sums : ∃ w, Rest w 10 ∧ w.D ≠ 4 :=
  ⟨_, het8 family family_hand 1 0 1 10 (fun _ => gluons8 _ _) (fun h => absurd rfl h)
    (fun _ _ => family_net), by norm_num⟩

/-- 11. Without the balance of colour: `D = 8`, one quark doublet alone. -/
theorem need_balance : ∃ w, Rest w 11 ∧ w.D ≠ 4 := by
  refine ⟨_, het8 [⟨true, 2, 1⟩] ?_ 1 0 6 11 (fun _ => gluons8 _ _)
    (fun _ _ _ => ⟨1 / 72, ?_, ?_⟩)
    (fun h => absurd rfl h), by norm_num⟩
  · refine ⟨⟨_, List.mem_singleton.mpr rfl, rfl, by norm_num⟩, ?_, ?_⟩ <;>
    · intro x hx
      rw [List.mem_singleton.mp hx]
      norm_num
  · norm_num [colourSum, netColour, Multiplet.sgn]
  · norm_num [weakSum, Multiplet.sgn]

end FourDStrings.CoreLaw
