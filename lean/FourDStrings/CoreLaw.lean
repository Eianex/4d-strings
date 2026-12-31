import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.IntervalCases
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Ring
import Mathlib.Basic.Real.Basic
import Mathlib.Basic.Complex.Basic
import Mathlib.LinearAlgebra.Matrix.ToLin
import Mathlib.LinearAlgebra.Dimension.Constructions

/-!
# FourDStrings.CoreLaw — arithmetic and logic of the law 26 → 10 → 4, fourth edition

Author: opus-5.5-high (2026-12-31). First version R15340–R15348 (`reports/core-lean1.md`), compared
with the reports in `reports/core-review20.md`; this version (R15720–R15728, `reports/core-lean2.md`)
follows the FOURTH EDITION, `agents/opus-5.5-high/reports/core-law.md`, and its numbering:
conditions 1–9, 11, 12, 13 (number 10 is deduced there and has no row) and quark facts F1–F4.

**This file proves no physics.** Each physical statement enters as an explicit hypothesis:

* `Cond…` and `Fact…` say what a row of the edition says;
* `Bridge…` say what the edition DEDUCES BY HAND from several rows. The machine does not check that
  deduction. Conditions 1, 2, 4, 6, 9, 11, 12 and fact F4 appear only inside bridges.

| hypothesis | rows of the edition | asked for |
|---|---|---|
| `Cond3` | 3: one time and one direction of space | every D |
| `BridgeAntiparticles` | 3, 6, 9 | every D |
| `Fact2` | F2 | every D |
| `Cond5` | 5: levels are not negative | 4 ≤ D |
| `BridgeClosure` | 1, 2, 3, 4, 5, 7, 9, 11, 12: step 1 | 4 ≤ D |
| `Cond7` | 7, with 1, 3, 5, 11 | 4 ≤ D |
| `BridgeFit` | 3, 4, 5, 11 | 4 ≤ D |
| `Fact1` | F1 with 8, 3, 11 | 4 ≤ D |
| `BridgeGluons` | 8 with 5, 12, F3, F4 and Astra's lemma R14666 | D = 8 |
| `BridgeNeutral` | 5, 11 and what follows from them: R15260 | D = 8 |
| `Cond13` | 13 (with 5, 6, 9 at one loop) | D = 8 |
| `BridgeOneField` | the sides 24 + 12: R15203, R15582, R15583 | D = 8 |
| `Fact3` | F3 (R15405), with F4 | D = 8 |

Three sentences sit in the types and not in the list (R15387): handed colour comes only as 3 and 3̄
(half of F3); there are two sides with the same positions (1 and 3); one single level of own spin
serves the closure, the weight and the room (11).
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
`dim`: dimension under the weak SU(2). *The type itself says that handed colour comes only as 3 and 3̄*
(part of fact F3): sextets cannot be written here. -/
structure Multiplet where
  quark : Bool
  dim : ℕ

/-- Weak index in the units of the reports: 1 for a doublet, 4 for a triplet, 0 for a singlet. -/
noncomputable def Multiplet.idx (x : Multiplet) : ℝ := (x.dim : ℝ) * ((x.dim : ℝ) ^ 2 - 1) / 6

/-- The W feels it: it is not a singlet. -/
def Multiplet.Felt (x : Multiplet) : Prop := 2 ≤ x.dim

theorem Multiplet.idx_pos {x : Multiplet} (h : x.Felt) : 0 < x.idx := by
  have : (2 : ℝ) ≤ x.dim := by exact_mod_cast h
  have h2 : (0 : ℝ) < (x.dim : ℝ) ^ 2 - 1 := by nlinarith
  unfold Multiplet.idx
  positivity

theorem Multiplet.idx_zero {x : Multiplet} (h : ¬ x.Felt) : x.idx = 0 := by
  unfold Multiplet.Felt at h
  have : x.dim = 0 ∨ x.dim = 1 := by omega
  rcases this with h | h <;> simp [Multiplet.idx, h]

theorem Multiplet.idx_nonneg (x : Multiplet) : 0 ≤ x.idx := by
  by_cases h : x.Felt
  · exact (x.idx_pos h).le
  · exact (x.idx_zero h).ge

/-- `+1` for a quark, `-1` for an antiquark (sign of `tr C³`). -/
def Multiplet.sgn (x : Multiplet) : ℝ := if x.quark then 1 else -1

/-- A neutral massless two-index field: the colour and weak levels that it reads, and the number
`amount` with which it pays. -/
structure Payer where
  colour : ℝ
  weak : ℝ
  amount : ℝ

/-- Numbers that describe a world. `gL`, `gR`: level with which the gluons live on each side.
`k2`: level of the weak force, left minus right. `payers`: the neutral massless two-index fields.
`halfL`, `halfR`: that side has a massless state whose own spin is 1/2. `forceL`, `forceR`: that side
carries a non-abelian force. -/
structure World where
  D : ℕ
  L : Side
  R : Side
  left : List Multiplet
  gL : ℝ
  gR : ℝ
  k2 : ℝ
  payers : List Payer
  halfL : Prop := False
  halfR : Prop := False
  forceL : Prop := False
  forceR : Prop := False

/-! ## Step 1: the sides -/

/-- The closure of the local pushes of one side on its `n`-th vibration: the equation of step 1
(R14460; from the edition's rows by R15080–R15082, R15240, R15241, R15500–R15504, by hand). -/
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

/-- **From the inequality alone.** `c = 24a`, `2a + k ≤ 2`, `0 ≤ k` and a half that turns by 1 leave
only the costs 1 and 1/2, contents 24 and 12, levels 0 and 1. The level `κ` of a neutral current is not
needed for this: it only has to be not negative. -/
theorem two_costs {S : Side} (hk0 : 0 ≤ S.k) (hc : S.c = 24 * S.a) (hk : 2 * S.a + S.k ≤ 2)
    (ht : S.Half 1) : (S.a = 1 ∧ S.c = 24 ∧ S.k = 0) ∨ (S.a = 1 / 2 ∧ S.c = 12 ∧ S.k = 1) := by
  -- the same side with the slack written as a neutral current obeys the closure
  let T : Side := ⟨S.a, S.c, S.k, 2 - 2 * S.a - S.k⟩
  have hT : T.Norms := ⟨hk0, by simp only [T]; linarith⟩
  have hs : 2 * T.a + T.k + T.kap = 2 := by
    change 2 * S.a + S.k + (2 - 2 * S.a - S.k) = 2
    ring
  have cl (n : ℕ) : T.Closes n := closes_all (S := T) hc hs n
  rcases (half_le_one hT (cl 1) (cl 2) (t := 1) ht).2 rfl with h | h
  · exact Or.inl ⟨h.1, h.2.1, h.2.2.1⟩
  · exact Or.inr ⟨h.1, h.2.1, h.2.2.1⟩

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

/-- Gluons with half a turn on both sides, the EARLIER road (R15163): three carriers that spend 1/16
each must fit next to the `(D - 2)/16` of the own spin. The edition in force uses `Split` below. -/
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

/-- **Section 1.4, point 5.** Part of the gluons turns by 1/2 on each side. Then both sides have own
spin and massless states of own spin 1/2, and by Astra's algebra lemma (R14666, inside this definition)
the part of colour that lives on one single side is non-abelian. -/
def Split (w : World) : Prop :=
  0 < w.L.k ∧ 0 < w.R.k ∧ w.halfL ∧ w.halfR ∧ (w.forceL ∨ w.forceR)

/-- R15260: on a side of 12, massless states of own spin 1/2 and a non-abelian force exclude each
other. -/
def BridgeNeutral (w : World) : Prop := w.D = 8 →
  (w.L.Is12 → w.halfL → ¬ w.forceL) ∧ (w.R.Is12 → w.halfR → ¬ w.forceR)

/-- Colour cannot be split between the two sides: own spin on both needs 12 + 12, and there the force
would live on a side whose states of own spin 1/2 forbid it. -/
theorem no_split {w : World} (h8 : w.D = 8) (hL : w.L.Is24 ∨ w.L.Is12) (hR : w.R.Is24 ∨ w.R.Is12)
    (hN : BridgeNeutral w) : ¬ Split w := by
  rintro ⟨l, r, hl, hr, hf⟩
  have hL' : w.L.Is12 := hL.resolve_left fun h => by have := h.2.2.1; linarith
  have hR' : w.R.Is12 := hR.resolve_left fun h => by have := h.2.2.1; linarith
  exact hf.elim ((hN h8).1 hL' hl) ((hN h8).2 hR' hr)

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

/-- **Fact F2.** The W feels some fast left-handed quark and no fast left-handed antiquark. ("Some" asks
less than "every".) -/
def Fact2 (l : List Multiplet) : Prop :=
  (∃ x ∈ l, x.quark = true ∧ x.Felt) ∧ ∀ x ∈ l, x.quark = false → ¬ x.Felt

/-- With the fact F2 the weak sum is never zero. -/
theorem weakSum_pos {l : List Multiplet} (h : Fact2 l) : 0 < weakSum l := by
  obtain ⟨⟨x, hx, hq, hi⟩, hanti⟩ := h
  have nonneg : ∀ y ∈ l.map (fun x => x.sgn * x.idx), 0 ≤ y := by
    intro y hy
    obtain ⟨z, hz, rfl⟩ := List.mem_map.mp hy
    cases hzq : z.quark
    · simp [z.idx_zero (hanti z hz hzq)]
    · simpa [Multiplet.sgn, hzq] using z.idx_nonneg
  have hle := List.single_le_sum nonneg _ (List.mem_map.mpr ⟨x, hx, rfl⟩)
  have hx' : x.sgn * x.idx = x.idx := by simp [Multiplet.sgn, hq]
  rw [hx'] at hle
  have := x.idx_pos hi
  unfold weakSum
  linarith

/-- Fast left-handed colour triplets, one for each weak component. -/
def quarks (l : List Multiplet) : ℕ := (l.map fun x => if x.quark then x.dim else 0).sum
/-- Fast left-handed colour antitriplets, one for each weak component. -/
def antiquarks (l : List Multiplet) : ℕ := (l.map fun x => if x.quark then 0 else x.dim).sum

theorem netColour_eq (l : List Multiplet) : netColour l = quarks l - antiquarks l := by
  induction l with
  | nil => simp [netColour, quarks, antiquarks]
  | cons x l ih =>
    simp only [netColour, quarks, antiquarks, List.map_cons, List.sum_cons, Nat.cast_add] at ih ⊢
    rw [ih]
    cases hq : x.quark <;> simp [Multiplet.sgn, hq] <;> ring

/-- **Fact F3.** All coloured matter has mass and colour stays whole: a mass joins a left triplet with a
left antitriplet, so the masses are a table quarks × antiquarks, and no combination of either kind is left
massless. Asked only for `D = 8`. -/
def Fact3 (w : World) : Prop := w.D = 8 →
  ∃ M : Matrix (Fin (quarks w.left)) (Fin (antiquarks w.left)) ℂ,
    (∀ v, M.mulVec v = 0 → v = 0) ∧ ∀ v, M.transpose.mulVec v = 0 → v = 0

/-- A table of masses that leaves nobody massless is square. -/
theorem square_of_massive {m n : ℕ} (M : Matrix (Fin m) (Fin n) ℂ)
    (h : ∀ v, M.mulVec v = 0 → v = 0) : n ≤ m := by
  have hi : Function.Injective M.mulVecLin :=
    (injective_iff_map_eq_zero M.mulVecLin).2 fun v hv => h v (by simpa using hv)
  have := LinearMap.finrank_le_finrank_of_injective hi
  rwa [Module.finrank_fintype_fun_eq_card, Module.finrank_fintype_fun_eq_card, Fintype.card_fin,
    Fintype.card_fin] at this

/-- R15405, its algebra: if every quark has mass there are as many left quarks as left antiquarks. -/
theorem balance_of_masses {w : World} (h8 : w.D = 8) (h : Fact3 w) : netColour w.left = 0 := by
  obtain ⟨M, h1, h2⟩ := h h8
  have : quarks w.left = antiquarks w.left :=
    le_antisymm (square_of_massive M.transpose h2) (square_of_massive M h1)
  rw [netColour_eq, this, sub_self]

/-- **Condition 13**, as used: in `D = 8` the sums of charges close, counting what the neutral two-index
fields pay, however many there are. -/
def Cond13 (w : World) : Prop := w.D = 8 →
  (w.payers.map fun p => p.colour * p.amount).sum = colourSum w.left ∧
  (w.payers.map fun p => p.weak * p.amount).sum = weakSum w.left

/-- One side of 24 and one of 12. -/
def TwentyFourTwelve (w : World) : Prop := (w.L.Is24 ∧ w.R.Is12) ∨ (w.L.Is12 ∧ w.R.Is24)

/-- With 24 + 12 there is exactly one such field, and it reads the level of the left side MINUS that of the
right side, because exchanging the sides changes its sign (R15380). In the edition this is a consequence
of the sides (R15203), by hand; here it is a hypothesis. For 12 + 12 nothing is said. -/
def BridgeOneField (w : World) : Prop := w.D = 8 → TwentyFourTwelve w →
  ∃ α : ℝ, w.payers = [⟨w.gL - w.gR, w.k2, α⟩]

/-- If colour is balanced and its level is not zero, the weak sum stays unpaid. -/
theorem unpaid {w : World} (h8 : w.D = 8) (hF2 : Fact2 w.left) (hF3 : netColour w.left = 0)
    (hk : w.gL - w.gR ≠ 0) (hs : TwentyFourTwelve w) (h1 : BridgeOneField w) : ¬ Cond13 w := by
  intro h
  obtain ⟨α, hα⟩ := h1 h8 hs
  obtain ⟨a, b⟩ := h h8
  simp only [hα, List.map_cons, List.map_nil, List.sum_cons, List.sum_nil, add_zero] at a b
  rw [colourSum, hF3, zero_div] at a
  rw [(mul_eq_zero.mp a).resolve_left hk, mul_zero] at b
  exact absurd b (weakSum_pos hF2).ne

/-! ## A control outside the list: the same sum read by gravity (R15382)

The edition does not ask that the sum with curvature closes: it is literature for 24 + 12.

The two-index field also reads the own spin, with the same sign rule: 0 on a side of 24, 1 on a side
of 12. The loop gives `tr C³ p₁` the coefficient `-1/144` per net triplet. -/

/-- One field pays the sum with the curvature and the weak sum. -/
def PaysWithGravity (w : World) : Prop :=
  ∃ α : ℝ, (w.L.k - w.R.k) * α = -(netColour w.left / 144) ∧ w.k2 * α = weakSum w.left

/-- With one side of 24 and one of 12 the levels 0 and 1 cannot cancel: the weak sum stays unpaid,
wherever colour lives. "4 > 3" is not used. -/
theorem unpaid_by_gravity {w : World} (hF2 : Fact2 w.left) (hF3 : netColour w.left = 0)
    (h : TwentyFourTwelve w) : ¬ PaysWithGravity w := by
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

/-- Conditions 3, 6 and 9 (known theorem on antiparticles, R14960, R14963), said of the fast left-handed
coloured fields. Odd `D`: there are none. Even `D` with `volSq = 1`: with every quark comes its antiquark
of the same hand, in a weak multiplet of the same size. -/
def BridgeAntiparticles (w : World) : Prop :=
  (w.D % 2 = 1 → w.left = []) ∧
  (w.D % 2 = 0 → volSq w.D = 1 → ∀ x ∈ w.left, x.quark = true →
    ∃ y ∈ w.left, y.quark = false ∧ y.dim = x.dim)

/-- The hand leaves only `D = 0, 4, 8, 12, …`. No string is used. -/
theorem hand_mod_four {w : World} (ha : BridgeAntiparticles w) (hF2 : Fact2 w.left) :
    w.D % 4 = 0 := by
  obtain ⟨⟨x, hx, hq, hi⟩, hanti⟩ := hF2
  by_contra h
  rcases Nat.mod_two_eq_zero_or_one w.D with he | ho
  · obtain ⟨y, hy, hyq, hyi⟩ := ha.2 he ((volSq_table _ he).2 (by omega)) x hx hq
    exact hanti y hy hyq (by unfold Multiplet.Felt at hi ⊢; omega)
  · rw [ha.1 ho] at hx
    simp at hx

/-! ## The whole chain

What concerns the string is asked only for `4 ≤ D`, and what concerns colour only for `D = 8`: that makes
each hypothesis weaker than its row. -/

/-- **Condition 3**, the part with a number: one time and at least one direction of space. -/
def Cond3 (w : World) : Prop := 2 ≤ w.D
/-- **Condition 5**: positive norms, so the two levels of each side are not negative. -/
def Cond5 (w : World) : Prop := 4 ≤ w.D → w.L.Norms ∧ w.R.Norms
/-- Step 1 of the edition, deduced there by hand: the local pushes close, here on the first two
vibrations only. It uses 1, 2, 3, 4, 5, 7, 9, 11 and 12. -/
def BridgeClosure (w : World) : Prop := 4 ≤ w.D →
  (w.L.Closes 1 ∧ w.L.Closes 2) ∧ (w.R.Closes 1 ∧ w.R.Closes 2)
/-- **Condition 7**: the graviton is a state of the string, massless and turning by 2 in all. How much a
half may turn (`Side.Half`) comes from 3, 5 and 11 (R15384). -/
def Cond7 (w : World) : Prop := 4 ≤ w.D →
  ∃ tL tR, w.L.Half tL ∧ w.R.Half tR ∧ tL + tR = 2
/-- Conditions 3, 4, 5 and 11: positions and own spin fit on each side. -/
def BridgeFit (w : World) : Prop := 4 ≤ w.D → 0 ≤ w.L.room w.D ∧ 0 ≤ w.R.room w.D
/-- **Fact F1** with condition 8: a string turns by 1/2. It need not be light. -/
def Fact1 (w : World) : Prop := 4 ≤ w.D →
  ∃ tL tR, w.L.QuarkHalf tL ∧ w.R.QuarkHalf tR ∧ tL + tR = 1 / 2
/-- **Condition 8** for the gluons, with 5 and 12: either each part of colour lives on one side, and
there is a light octet that fits there, or it is split. -/
def BridgeGluons (w : World) : Prop := w.D = 8 →
  (0 ≤ w.gL ∧ 0 ≤ w.gR ∧ 0 < w.gL + w.gR ∧
    (0 < w.gL → w.L.HoldsOctet 8) ∧ (0 < w.gR → w.R.HoldsOctet 8)) ∨ Split w

/-- The two sides of any world of the list with `4 ≤ D`. Neither facts nor hand. -/
theorem world_sides {w : World} (h4 : 4 ≤ w.D) (h5 : Cond5 w) (hC : BridgeClosure w)
    (h7 : Cond7 w) : (w.L.Is24 ∨ w.L.Is12) ∧ (w.R.Is24 ∨ w.R.Is12) := by
  obtain ⟨⟨l1, l2⟩, r1, r2⟩ := hC h4
  exact sides (h5 h4).1 (h5 h4).2 l1 l2 r1 r2 (h7 h4)

/-- **Ceiling 26** for a whole world, without any fact about quarks. -/
theorem le_twenty_six {w : World} (h5 : Cond5 w) (hC : BridgeClosure w) (h7 : Cond7 w)
    (hFit : BridgeFit w) : w.D ≤ 26 := by
  by_cases h4 : 4 ≤ w.D
  · rcases (world_sides h4 h5 hC h7).1 with a | a
    · exact ceiling_26 a (hFit h4).1
    · exact (ceiling_10 a h4 (hFit h4).1).trans (by norm_num)
  · omega

/-- **Ceiling 10** from the hypotheses that it uses. -/
theorem le_ten {w : World} (h4 : 4 ≤ w.D) (h5 : Cond5 w) (hC : BridgeClosure w) (h7 : Cond7 w)
    (hFit : BridgeFit w) (hF1 : Fact1 w) :
    w.D ≤ 10 ∧ (w.L.Is24 ∨ w.L.Is12) ∧ (w.R.Is24 ∨ w.R.Is12) ∧ (w.L.Is12 ∨ w.R.Is12) := by
  obtain ⟨sL, sR⟩ := world_sides h4 h5 hC h7
  have hk := spin_half_needs_own_spin (hF1 h4)
  have h12 : w.L.Is12 ∨ w.R.Is12 := by
    rcases sL with a | a
    · rcases sR with b | b
      · exact absurd ⟨a.2.2.1, b.2.2.1⟩ hk
      · exact Or.inr b
    · exact Or.inl a
  refine ⟨?_, sL, sR, h12⟩
  rcases h12 with a | a
  · exact ceiling_10 a h4 (hFit h4).1
  · exact ceiling_10 a h4 (hFit h4).2

/-- Without F1 (section 1.3 of the edition): only 4, 8, 12, 16, 20 and 24 are left. -/
theorem without_spin_half {w : World} (h3 : Cond3 w) (hA : BridgeAntiparticles w)
    (hF2 : Fact2 w.left) (h5 : Cond5 w) (hC : BridgeClosure w) (h7 : Cond7 w) (hFit : BridgeFit w) :
    w.D ∈ ({4, 8, 12, 16, 20, 24} : Finset ℕ) := by
  have := hand_mod_four hA hF2
  have := le_twenty_six h5 hC h7 hFit
  unfold Cond3 at h3
  simp only [Finset.mem_insert, Finset.mem_singleton]
  omega

/-- With the first eight hypotheses only 4 and 8 are left. The last five say "not 8" and nothing else. -/
theorem four_or_eight {w : World} (h3 : Cond3 w) (hA : BridgeAntiparticles w) (hF2 : Fact2 w.left)
    (h5 : Cond5 w) (hC : BridgeClosure w) (h7 : Cond7 w) (hFit : BridgeFit w) (hF1 : Fact1 w) :
    w.D = 4 ∨ w.D = 8 := by
  have hmod := hand_mod_four hA hF2
  unfold Cond3 at h3
  have := (le_ten (by omega) h5 hC h7 hFit hF1).1
  omega

/-- Two sides of 12 have no room for the gluons in `D = 8`: no sum of charges is needed. The octet fits on
NEITHER side, so the sentence "the side that gives the quark its 1/2 carries no non-abelian force" is used
only against split colour. -/
theorem no_twelve_twelve {w : World} (h8 : w.D = 8) (hGl : BridgeGluons w) (hN : BridgeNeutral w) :
    ¬ (w.L.Is12 ∧ w.R.Is12) := by
  rintro ⟨a, b⟩
  rcases hGl h8 with ⟨gL, gR, gs, oL, oR⟩ | hs
  · have h1 : ¬ 0 < w.gL := fun h => no_octet_12 a (oL h)
    have h2 : ¬ 0 < w.gR := fun h => no_octet_12 b (oR h)
    linarith
  · exact no_split h8 (Or.inr a) (Or.inr b) hN hs

/-- In `D = 8` the sides are 24 + 12, in some order. -/
theorem eight_is_24_12 {w : World} (h8 : w.D = 8) (h5 : Cond5 w) (hC : BridgeClosure w)
    (h7 : Cond7 w) (hFit : BridgeFit w) (hF1 : Fact1 w) (hb : ¬ (w.L.Is12 ∧ w.R.Is12)) :
    TwentyFourTwelve w := by
  obtain ⟨_, sL, sR, h12⟩ := le_ten (by omega) h5 hC h7 hFit hF1
  rcases sL with a | a <;> rcases sR with b | b
  · rcases h12 with c | c
    · exact Or.inr ⟨c, b⟩
    · exact Or.inl ⟨a, c⟩
  · exact Or.inl ⟨a, b⟩
  · exact Or.inr ⟨a, b⟩
  · exact absurd ⟨a, b⟩ hb

/-- **The law of the fourth edition, arithmetic and logic only.** Thirteen hypotheses. -/
theorem law_four (w : World) (h3 : Cond3 w) (hA : BridgeAntiparticles w) (hF2 : Fact2 w.left)
    (h5 : Cond5 w) (hC : BridgeClosure w) (h7 : Cond7 w) (hFit : BridgeFit w) (hF1 : Fact1 w)
    (hGl : BridgeGluons w) (hN : BridgeNeutral w) (h13 : Cond13 w) (h1 : BridgeOneField w)
    (hF3 : Fact3 w) : w.D = 4 := by
  refine (four_or_eight h3 hA hF2 h5 hC h7 hFit hF1).resolve_right fun h8 => ?_
  have hs := eight_is_24_12 h8 h5 hC h7 hFit hF1 (no_twelve_twelve h8 hGl hN)
  refine unpaid h8 hF2 (balance_of_masses h8 hF3) ?_ hs h1 h13
  rcases hGl h8 with ⟨gL, gR, gs, oL, oR⟩ | hh
  · rcases hs with a | a
    · have : ¬ 0 < w.gR := fun h => no_octet_12 a.2 (oR h)
      intro h; linarith
    · have : ¬ 0 < w.gL := fun h => no_octet_12 a.1 (oL h)
      intro h; linarith
  · exact absurd hh (no_split h8 (hs.elim (fun a => Or.inl a.1) fun a => Or.inr a.1)
      (hs.elim (fun a => Or.inr a.2) fun a => Or.inl a.2) hN)

/-- **Control, with one sentence that is NOT in the list** (`hP`: the sum with curvature closes too, paid
by one field). With 24 + 12 it does not matter on which side colour lives. -/
theorem law_four_gravity (w : World) (h3 : Cond3 w) (hA : BridgeAntiparticles w)
    (hF2 : Fact2 w.left) (h5 : Cond5 w) (hC : BridgeClosure w) (h7 : Cond7 w) (hFit : BridgeFit w)
    (hF1 : Fact1 w) (hGl : w.L.Is12 ∧ w.R.Is12 → BridgeGluons w) (hN : BridgeNeutral w)
    (hP : w.D = 8 → TwentyFourTwelve w → PaysWithGravity w) (hF3 : Fact3 w) : w.D = 4 := by
  refine (four_or_eight h3 hA hF2 h5 hC h7 hFit hF1).resolve_right fun h8 => ?_
  have hs := eight_is_24_12 h8 h5 hC h7 hFit hF1 fun h => no_twelve_twelve h8 (hGl h) hN h
  exact unpaid_by_gravity hF2 (balance_of_masses h8 hF3) hs (hP h8 hs)

/-! ## The list is not contradictory, and no hypothesis is idle

`consistent`: numbers that obey all thirteen, with `D = 4`. For each hypothesis there are numbers that obey
the other twelve and have `D ≠ 4`. These are numbers, not strings: nothing is said about whether such a
world exists. -/

/-- Side of 24. -/
def s24 : Side := ⟨1, 24, 0, 0⟩
/-- Side of 12. -/
noncomputable def s12 : Side := ⟨1 / 2, 12, 1, 0⟩
/-- One quark doublet and two antiquark singlets, all left-handed. -/
def family : List Multiplet := [⟨true, 2⟩, ⟨false, 1⟩, ⟨false, 1⟩]

theorem family_hand : Fact2 family := by
  refine ⟨⟨⟨true, 2⟩, by simp [family], rfl, le_refl 2⟩, ?_⟩
  intro x hx
  simp only [family, List.mem_cons, List.not_mem_nil, or_false] at hx
  rcases hx with rfl | rfl | rfl <;> simp [Multiplet.Felt]

theorem family_net : netColour family = 0 := by norm_num [netColour, family, Multiplet.sgn]
theorem family_weak : weakSum family = 1 / 12 := by
  norm_num [weakSum, family, Multiplet.sgn, Multiplet.idx]

/-- Two quarks, two antiquarks, equal masses. -/
theorem family_massive (w : World) (h : w.left = family) : Fact3 w := by
  intro _
  have e : antiquarks w.left = quarks w.left := by rw [h]; rfl
  rw [e]
  exact ⟨1, fun v hv => by rwa [Matrix.one_mulVec] at hv,
    fun v hv => by rwa [Matrix.transpose_one, Matrix.one_mulVec] at hv⟩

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
theorem is24 : s24.Is24 := ⟨rfl, rfl, rfl, rfl⟩
theorem is12 : s12.Is12 := ⟨rfl, rfl, rfl, rfl⟩
theorem anti4 {w : World} (h : w.D % 4 = 0) : BridgeAntiparticles w :=
  ⟨fun h' => by omega, fun he hv => by have := (volSq_table _ he).1 hv; omega⟩

/-- All hypotheses but the one named, as one statement, to write the examples shortly. -/
def Rest (w : World) (skip : ℕ) : Prop :=
  (skip ≠ 1 → Cond3 w) ∧ (skip ≠ 2 → BridgeAntiparticles w) ∧ (skip ≠ 3 → Fact2 w.left) ∧
  (skip ≠ 4 → Cond5 w) ∧ (skip ≠ 5 → BridgeClosure w) ∧ (skip ≠ 6 → Cond7 w) ∧
  (skip ≠ 7 → BridgeFit w) ∧ (skip ≠ 8 → Fact1 w) ∧ (skip ≠ 9 → BridgeGluons w) ∧
  (skip ≠ 10 → BridgeNeutral w) ∧ (skip ≠ 11 → Cond13 w) ∧ (skip ≠ 12 → BridgeOneField w) ∧
  (skip ≠ 13 → Fact3 w)

/-- With nothing skipped this is `law_four`. -/
theorem law_four' (w : World) (h : Rest w 0) : w.D = 4 := by
  obtain ⟨a, b, c, d, e, f, g, i, j, k, l, m, n⟩ := h
  exact law_four w (a (by norm_num)) (b (by norm_num)) (c (by norm_num)) (d (by norm_num))
    (e (by norm_num)) (f (by norm_num)) (g (by norm_num)) (i (by norm_num)) (j (by norm_num))
    (k (by norm_num)) (l (by norm_num)) (m (by norm_num)) (n (by norm_num))

/-- A world with colour of level `g` on the left and no two-index field, for `D ≠ 8`. -/
def plain (D : ℕ) (L R : Side) (l : List Multiplet) (g : ℝ) : World :=
  { D := D, L := L, R := R, left := l, gL := g, gR := 0, k2 := 1, payers := [] }

/-- The five hypotheses about colour say nothing outside `D = 8`. -/
theorem outside_eight {w : World} (h : w.D ≠ 8) :
    BridgeGluons w ∧ BridgeNeutral w ∧ Cond13 w ∧ BridgeOneField w ∧ Fact3 w :=
  ⟨fun h' => absurd h' h, fun h' => absurd h' h, fun h' => absurd h' h, fun h' => absurd h' h,
    fun h' => absurd h' h⟩

/-- Below four dimensions nothing is asked of the string. -/
theorem below_four {w : World} (h : ¬ 4 ≤ w.D) :
    Cond5 w ∧ BridgeClosure w ∧ Cond7 w ∧ BridgeFit w ∧ Fact1 w :=
  ⟨fun h' => absurd h' h, fun h' => absurd h' h, fun h' => absurd h' h, fun h' => absurd h' h,
    fun h' => absurd h' h⟩

/-- Assembly for `D ≠ 8`. -/
theorem rest_of {w : World} {skip : ℕ} (h8 : w.D ≠ 8) (h1 : skip ≠ 1 → Cond3 w)
    (h2 : skip ≠ 2 → BridgeAntiparticles w) (h3 : skip ≠ 3 → Fact2 w.left) (h4 : skip ≠ 4 → Cond5 w)
    (h5 : skip ≠ 5 → BridgeClosure w) (h6 : skip ≠ 6 → Cond7 w) (h7 : skip ≠ 7 → BridgeFit w)
    (h9 : skip ≠ 8 → Fact1 w) : Rest w skip := by
  obtain ⟨a, b, c, d, e⟩ := outside_eight h8
  exact ⟨h1, h2, h3, h4, h5, h6, h7, h9, fun _ => a, fun _ => b, fun _ => c, fun _ => d, fun _ => e⟩

/-- **The thirteen hold together**, with sides 24 + 12, one family and `D = 4`. -/
theorem consistent : Rest (plain 4 s24 s12 family 1) 0 ∧ (plain 4 s24 s12 family 1).D = 4 :=
  ⟨rest_of (by norm_num [plain]) (fun _ => by norm_num [plain, Cond3])
    (fun _ => anti4 (by norm_num [plain])) (fun _ => family_hand) (fun _ _ => ⟨norms24, norms12⟩)
    (fun _ _ => ⟨⟨closes24 1, closes24 2⟩, closes12 1, closes12 2⟩)
    (fun _ _ => ⟨1, 1, half24, half12, by norm_num⟩)
    (fun _ _ => by norm_num [plain, Side.room, ownContent, s24, s12])
    (fun _ _ => ⟨0, 1 / 2, whole _, spinor rfl, by norm_num⟩), rfl⟩

/-- 1. Condition 3, "one time and one direction": the table of hands alone would let `D = 0` pass. -/
theorem need_one_time : ∃ w, Rest w 1 ∧ w.D ≠ 4 := by
  refine ⟨plain 0 s24 s12 family 1, ?_, by norm_num [plain]⟩
  obtain ⟨a, b, c, d, e⟩ := below_four (w := plain 0 s24 s12 family 1) (by norm_num [plain])
  exact rest_of (by norm_num [plain]) (fun h => absurd rfl h) (fun _ => anti4 (by norm_num [plain]))
    (fun _ => family_hand) (fun _ => a) (fun _ => b) (fun _ => c) (fun _ => d) (fun _ => e)

/-- 2. Conditions 3, 6 and 9 through the antiparticles: `D = 2`. -/
theorem need_anti : ∃ w, Rest w 2 ∧ w.D ≠ 4 := by
  refine ⟨plain 2 s24 s12 family 1, ?_, by norm_num [plain]⟩
  obtain ⟨a, b, c, d, e⟩ := below_four (w := plain 2 s24 s12 family 1) (by norm_num [plain])
  exact rest_of (by norm_num [plain]) (fun _ => by norm_num [plain, Cond3])
    (fun h => absurd rfl h) (fun _ => family_hand) (fun _ => a) (fun _ => b) (fun _ => c) (fun _ => d)
    (fun _ => e)

/-- Sides 24 + 12 in ten dimensions, whatever the matter: the ceiling itself. -/
theorem ten {l : List Multiplet} {skip : ℕ} (h2 : skip ≠ 2 → BridgeAntiparticles (plain 10 s24 s12 l 1))
    (h3 : skip ≠ 3 → Fact2 l) : Rest (plain 10 s24 s12 l 1) skip :=
  rest_of (by norm_num [plain]) (fun _ => by norm_num [plain, Cond3]) h2 h3
    (fun _ _ => ⟨norms24, norms12⟩) (fun _ _ => ⟨⟨closes24 1, closes24 2⟩, closes12 1, closes12 2⟩)
    (fun _ _ => ⟨1, 1, half24, half12, by norm_num⟩)
    (fun _ _ => by norm_num [plain, Side.room, ownContent, s24, s12])
    (fun _ _ => ⟨0, 1 / 2, whole _, spinor rfl, by norm_num⟩)

/-- 3. Fact F2, its first half (some quark feels the W): `D = 10`, no matter at all. -/
theorem need_hand : ∃ w, Rest w 3 ∧ w.D ≠ 4 :=
  ⟨plain 10 s24 s12 [] 1, ten (fun _ => ⟨fun _ => rfl, by simp [plain]⟩) (fun h => absurd rfl h),
    by norm_num [plain]⟩

/-- 3 again. The second half of F2 (no antiquark feels it) works too: `D = 10` with a quark doublet and
an antiquark doublet. -/
theorem need_no_antiquark : ∃ w, Rest w 3 ∧ w.D ≠ 4 ∧ ∃ x ∈ w.left, x.quark = true ∧ x.Felt := by
  refine ⟨plain 10 s24 s12 [⟨true, 2⟩, ⟨false, 2⟩] 1, ten (fun _ => ⟨by simp [plain], ?_⟩)
    (fun h => absurd rfl h), by norm_num [plain], ⟨true, 2⟩, by simp [plain], rfl, le_refl 2⟩
  intro _ _ x hx hq
  simp only [plain, List.mem_cons, List.not_mem_nil, or_false] at hx
  rcases hx with rfl | rfl
  · exact ⟨⟨false, 2⟩, by simp [plain], rfl, rfl⟩
  · simp at hq

/-- One side of 24 and a strange one in twelve dimensions: the part common to examples 4 to 6. -/
theorem twelve {S : Side} {skip : ℕ} (h4 : skip ≠ 4 → S.Norms)
    (h5 : skip ≠ 5 → S.Closes 1 ∧ S.Closes 2) (h6 : skip ≠ 6 → S.Half 1) (h7 : 0 ≤ S.room 12)
    (h8 : S.QuarkHalf (1 / 2)) : Rest (plain 12 s24 S family 1) skip :=
  rest_of (by norm_num [plain]) (fun _ => by norm_num [plain, Cond3])
    (fun _ => anti4 (by norm_num [plain])) (fun _ => family_hand)
    (fun h _ => ⟨norms24, h4 h⟩) (fun h _ => ⟨⟨closes24 1, closes24 2⟩, h5 h⟩)
    (fun h _ => ⟨1, 1, half24, h6 h, by norm_num⟩)
    (fun _ _ => ⟨by norm_num [plain, Side.room, ownContent, s24], h7⟩)
    (fun _ _ => ⟨0, 1 / 2, whole _, h8, by norm_num⟩)

/-- 4. Without positive norms: `D = 12`, a side of 24 with own spin paid by a negative current. -/
theorem need_norms : ∃ w, Rest w 4 ∧ w.D ≠ 4 :=
  ⟨plain 12 s24 ⟨1, 24, 1, -1⟩ family 1, twelve (fun h => absurd rfl h)
    (fun _ => ⟨closes_all (by norm_num) (by norm_num) 1, closes_all (by norm_num) (by norm_num) 2⟩)
    (fun _ => ⟨1, 1, 0, 0, by norm_num, le_rfl, by norm_num, by norm_num, by norm_num⟩)
    (by norm_num [Side.room, ownContent]) (spinor rfl), by norm_num [plain]⟩

/-- 5. Without step 1: `D = 12`. -/
theorem need_closure : ∃ w, Rest w 5 ∧ w.D ≠ 4 :=
  ⟨plain 12 s24 ⟨1, 24, 1, 0⟩ family 1, twelve (fun _ => by norm_num [Side.Norms])
    (fun h => absurd rfl h)
    (fun _ => ⟨1, 1, 0, 0, by norm_num, le_rfl, by norm_num, by norm_num, by norm_num⟩)
    (by norm_num [Side.room, ownContent]) (spinor rfl), by norm_num [plain]⟩

/-- 5 again. Closing on the first vibration only is not enough: `D = 12`. -/
theorem need_second_vibration : ∃ w, Rest w 5 ∧ w.D ≠ 4 ∧ w.L.Closes 1 ∧ w.R.Closes 1 :=
  ⟨plain 12 s24 ⟨1 / 2, 24, 1, 0⟩ family 1, twelve (fun _ => by norm_num [Side.Norms])
    (fun h => absurd rfl h)
    (fun _ => ⟨0, 0, 1, 1 / 2, by norm_num, by norm_num, by norm_num, by norm_num, by norm_num⟩)
    (by norm_num [Side.room, ownContent]) (spinor rfl), by norm_num [plain], closes24 1,
    by norm_num [plain, Side.Closes]⟩

/-- 6. Condition 7. Without the graviton: `D = 12`, with a side of 18. -/
theorem need_graviton : ∃ w, Rest w 6 ∧ w.D ≠ 4 :=
  ⟨plain 12 s24 ⟨3 / 4, 18, 1 / 2, 0⟩ family 1, twelve (fun _ => by norm_num [Side.Norms])
    (fun _ => ⟨closes_all (by norm_num) (by norm_num) 1, closes_all (by norm_num) (by norm_num) 2⟩)
    (fun h => absurd rfl h) (by norm_num [Side.room, ownContent])
    ⟨0, 1 / 2, 1, by norm_num, by norm_num, by norm_num⟩, by norm_num [plain]⟩

/-- 7. Without "it has to fit": `D = 12`. -/
theorem need_room : ∃ w, Rest w 7 ∧ w.D ≠ 4 :=
  ⟨plain 12 s24 s12 family 1, rest_of (by norm_num [plain]) (fun _ => by norm_num [plain, Cond3])
    (fun _ => anti4 (by norm_num [plain])) (fun _ => family_hand) (fun _ _ => ⟨norms24, norms12⟩)
    (fun _ _ => ⟨⟨closes24 1, closes24 2⟩, closes12 1, closes12 2⟩)
    (fun _ _ => ⟨1, 1, half24, half12, by norm_num⟩) (fun h => absurd rfl h)
    (fun _ _ => ⟨0, 1 / 2, whole _, spinor rfl, by norm_num⟩), by norm_num [plain]⟩

/-- 8. Without fact F1: every value that `without_spin_half` allows does occur, with two sides of 24. -/
theorem without_spin_half_sharp {D : ℕ} (h : D ∈ ({4, 8, 12, 16, 20, 24} : Finset ℕ)) (h8 : D ≠ 8) :
    Rest (plain D s24 s24 family 1) 8 := by
  have hD : D % 4 = 0 ∧ 4 ≤ D ∧ D ≤ 24 := by
    simp only [Finset.mem_insert, Finset.mem_singleton] at h
    omega
  have hr : 0 ≤ s24.room D := by
    rw [room_24 is24]
    have : (D : ℝ) ≤ 24 := by exact_mod_cast hD.2.2
    linarith
  exact rest_of h8 (fun _ => le_trans (by norm_num) hD.2.1) (fun _ => anti4 hD.1)
    (fun _ => family_hand) (fun _ _ => ⟨norms24, norms24⟩)
    (fun _ _ => ⟨⟨closes24 1, closes24 2⟩, closes24 1, closes24 2⟩)
    (fun _ _ => ⟨1, 1, half24, half24, by norm_num⟩) (fun _ _ => ⟨hr, hr⟩) (fun h => absurd rfl h)

/-- 8. Without fact F1: `D = 24`, two sides of 24. -/
theorem need_quark : ∃ w, Rest w 8 ∧ w.D ≠ 4 :=
  ⟨_, without_spin_half_sharp (D := 24) (by simp) (by norm_num), by norm_num [plain]⟩

/-! ### The examples in `D = 8` -/

theorem octet24 : s24.HoldsOctet 8 :=
  ⟨1, by norm_num, by norm_num [s24], by norm_num [s24, Side.room, ownContent]⟩

/-- Assembly for `D = 8`: a side of 12 on the right and either kind on the left. -/
theorem eight {w : World} {skip : ℕ} (hD : w.D = 8) (hL : w.L = s24 ∨ w.L = s12) (hR : w.R = s12)
    (hF2 : Fact2 w.left) (h9 : skip ≠ 9 → BridgeGluons w) (h10 : skip ≠ 10 → BridgeNeutral w)
    (h11 : skip ≠ 11 → Cond13 w) (h12 : skip ≠ 12 → BridgeOneField w) (h13 : skip ≠ 13 → Fact3 w) :
    Rest w skip := by
  have hl : w.L.Norms ∧ w.L.Closes 1 ∧ w.L.Closes 2 ∧ w.L.Half 1 ∧ 0 ≤ w.L.room 8 := by
    rcases hL with h | h <;> rw [h]
    · exact ⟨norms24, closes24 1, closes24 2, half24, by norm_num [Side.room, ownContent, s24]⟩
    · exact ⟨norms12, closes12 1, closes12 2, half12, by norm_num [Side.room, ownContent, s12]⟩
  obtain ⟨n, c1, c2, h, r⟩ := hl
  exact ⟨fun _ => by unfold Cond3; omega, fun _ => anti4 (by omega), fun _ => hF2,
    fun _ _ => ⟨n, hR ▸ norms12⟩, fun _ _ => ⟨⟨c1, c2⟩, hR ▸ closes12 1, hR ▸ closes12 2⟩,
    fun _ _ => ⟨1, 1, h, hR ▸ half12, by norm_num⟩,
    fun _ _ => by rw [hD, hR]; exact ⟨r, by norm_num [Side.room, ownContent, s12]⟩,
    fun _ _ => ⟨0, 1 / 2, whole _, hR ▸ spinor rfl, by norm_num⟩, h9, h10, h11, h12, h13⟩

theorem neutral_of_none {w : World} (h : ¬ w.forceL ∧ ¬ w.forceR) : BridgeNeutral w :=
  fun _ => ⟨fun _ _ => h.1, fun _ _ => h.2⟩

/-- 9. Without the rule for the gluons: `D = 8`. The colour levels of the two sides (1 and 1) cancel,
and the sum can be paid. **Forbidding this cancellation is all that "4 > 3" does with sides 24 + 12.**
Real gluons would need equal levels of at least 3, not 1; the numbers only show the logic. -/
theorem need_gluons : ∃ w, Rest w 9 ∧ w.D ≠ 4 ∧ 0 < w.gL ∧ 0 < w.gR :=
  ⟨{ D := 8, L := s24, R := s12, left := family, gL := 1, gR := 1, k2 := 1,
     payers := [⟨1 - 1, 1, 1 / 12⟩] },
    eight rfl (Or.inl rfl) rfl family_hand (fun h => absurd rfl h)
      (fun _ => neutral_of_none ⟨id, id⟩)
      (fun _ _ => by norm_num [colourSum, family_net, family_weak]) (fun _ _ _ => ⟨_, rfl⟩)
      (fun _ => family_massive _ rfl), by norm_num, by norm_num, by norm_num⟩

/-- 10. Without R15260: `D = 8` with two sides of 12 and split colour. -/
theorem need_neutral : ∃ w, Rest w 10 ∧ w.D ≠ 4 :=
  ⟨{ D := 8, L := s12, R := s12, left := family, gL := 0, gR := 0, k2 := 1, payers := [⟨0, 1, 1 / 12⟩],
     halfL := True, halfR := True, forceL := True, forceR := True },
    eight rfl (Or.inr rfl) rfl family_hand
      (fun _ _ => Or.inr ⟨by norm_num [s12], by norm_num [s12], trivial, trivial, Or.inl trivial⟩)
      (fun h => absurd rfl h) (fun _ _ => by norm_num [colourSum, family_net, family_weak])
      (fun _ _ hs => by
        rcases hs with ⟨a, _⟩ | ⟨_, a⟩ <;> · have := a.1; norm_num [s12] at this)
      (fun _ => family_massive _ rfl), by norm_num⟩

/-- Colour of level 1 whole on the side of 24. -/
theorem gluons8 (l : List Multiplet) (k2 : ℝ) (p : List Payer) : BridgeGluons
    { D := 8, L := s24, R := s12, left := l, gL := 1, gR := 0, k2 := k2, payers := p } :=
  fun _ => Or.inl ⟨by norm_num, le_rfl, by norm_num, fun _ => octet24, fun h => by norm_num at h⟩

/-- 11. Without condition 13: `D = 8`. -/
theorem need_sums : ∃ w, Rest w 11 ∧ w.D ≠ 4 :=
  ⟨{ D := 8, L := s24, R := s12, left := family, gL := 1, gR := 0, k2 := 1, payers := [⟨1 - 0, 1, 0⟩] },
    eight rfl (Or.inl rfl) rfl family_hand (fun _ => gluons8 _ _ _)
      (fun _ => neutral_of_none ⟨id, id⟩) (fun h => absurd rfl h) (fun _ _ _ => ⟨_, rfl⟩)
      (fun _ => family_massive _ rfl), by norm_num⟩

/-- 12. Without "one single field": `D = 8`. Of two fields, one reads colour and pays nothing, the other
reads only the weak force and pays the 1/12. **Condition 13 alone does not exclude 8.** -/
theorem need_one_field : ∃ w, Rest w 12 ∧ w.D ≠ 4 :=
  ⟨{ D := 8, L := s24, R := s12, left := family, gL := 1, gR := 0, k2 := 1,
     payers := [⟨1, 0, 0⟩, ⟨0, 1, 1 / 12⟩] },
    eight rfl (Or.inl rfl) rfl family_hand (fun _ => gluons8 _ _ _)
      (fun _ => neutral_of_none ⟨id, id⟩)
      (fun _ _ => by norm_num [colourSum, family_net, family_weak]) (fun h => absurd rfl h)
      (fun _ => family_massive _ rfl), by norm_num⟩

/-- 13. Without fact F3: `D = 8`, one quark doublet alone, massless. -/
theorem need_balance : ∃ w, Rest w 13 ∧ w.D ≠ 4 := by
  refine ⟨{ D := 8, L := s24, R := s12, left := [⟨true, 2⟩], gL := 1, gR := 0, k2 := 6,
            payers := [⟨1 - 0, 6, 1 / 72⟩] },
    eight rfl (Or.inl rfl) rfl ?_ (fun _ => gluons8 _ _ _)
      (fun _ => neutral_of_none ⟨id, id⟩) (fun _ _ => ?_) (fun _ _ _ => ⟨_, rfl⟩)
      (fun h => absurd rfl h), by norm_num⟩
  · refine ⟨⟨_, List.mem_singleton.mpr rfl, rfl, le_refl 2⟩, ?_⟩
    intro x hx hq
    rw [List.mem_singleton.mp hx] at hq
    simp at hq
  · norm_num [colourSum, netColour, weakSum, Multiplet.sgn, Multiplet.idx]

end FourDStrings.CoreLaw
