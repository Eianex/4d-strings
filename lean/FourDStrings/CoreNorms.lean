import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Module
import Mathlib.Analysis.InnerProductSpace.Basic

/-!
# FourDStrings.CoreNorms — what positive norms say about one side

Author: opus-5.5-high (2026-12-31), `reports/core-lean3.md`.

Three facts that `CoreLaw.lean` took as hypotheses are deduced from brackets, positive norms and "the
energy has a floor":

* the levels `k`, `κ` are not negative, and a state of own turn `s` weighs at least `s²/2k`
  (`Remainder.bounds`). *That the level is a whole number is not assumed, nor needed*;
* what is left of the content after the positions and the own turn is not negative (`leftover_nonneg`);
* vibrations of the positions that weigh `N` turn by at most `N` (`turn_le_weight`).
-/

namespace FourDStrings.CoreNorms

open scoped InnerProductSpace

/-- The remainder of one side: states with positive norms, local energy `L`, own turn `S` of one plane,
neutral current `U`, their brackets, and a floor for the energy. -/
structure Remainder (k κ : ℝ) where
  H : Type
  [grp : NormedAddCommGroup H]
  [inn : InnerProductSpace ℂ H]
  L : ℤ → Module.End ℂ H
  S : ℤ → Module.End ℂ H
  U : ℤ → Module.End ℂ H
  c : ℝ
  LL : ∀ m n v, L m (L n v) = L n (L m v) + ((m : ℂ) - n) • L (m + n) v
    + (if m + n = 0 then (c : ℂ) / 12 * ((m : ℂ) ^ 3 - m) else 0) • v
  LS : ∀ m n v, L m (S n v) = S n (L m v) - (n : ℂ) • S (m + n) v
  LU : ∀ m n v, L m (U n v) = U n (L m v) - (n : ℂ) • U (m + n) v
  SS : ∀ m n v, S m (S n v) = S n (S m v) + (if m + n = 0 then (k : ℂ) * m else 0) • v
  UU : ∀ m n v, U m (U n v) = U n (U m v) + (if m + n = 0 then (κ : ℂ) * m else 0) • v
  SU : ∀ m n v, S m (U n v) = U n (S m v)
  Ladj : ∀ m u v, ⟪L (-m) u, v⟫_ℂ = ⟪u, L m v⟫_ℂ
  Sadj : ∀ m u v, ⟪S (-m) u, v⟫_ℂ = ⟪u, S m v⟫_ℂ
  Uadj : ∀ m u v, ⟪U (-m) u, v⟫_ℂ = ⟪u, U m v⟫_ℂ
  floor : ∃ b : ℝ, ∀ (v : H) (w : ℝ), v ≠ 0 → L 0 v = (w : ℂ) • v → b ≤ w

attribute [instance] Remainder.grp Remainder.inn

variable {k κ : ℝ}

/-- `v` is a state of weight `w` and own turn `s`. -/
def Remainder.State (M : Remainder k κ) (w s : ℝ) (v : M.H) : Prop :=
  v ≠ 0 ∧ M.L 0 v = (w : ℂ) • v ∧ M.S 0 v = (s : ℂ) • v

/-- Going down: under any state there is a lowest one with the same own turn. -/
theorem Remainder.lowest (M : Remainder k κ) {w s : ℝ} {v : M.H} (hv : M.State w s v) :
    ∃ (φ : M.H) (w' : ℝ), w' ≤ w ∧ M.State w' s φ ∧ M.L 1 φ = 0 ∧ M.S 1 φ = 0 ∧ M.U 1 φ = 0 := by
  obtain ⟨b, hb⟩ := M.floor
  obtain ⟨N, hN⟩ := exists_nat_gt (w - b)
  induction N generalizing w v with
  | zero =>
    have := hb v w hv.1 hv.2.1
    push_cast at hN; linarith
  | succ N ih =>
    obtain ⟨h0, hL, hS⟩ := hv
    have down : ∀ x : M.H, x ≠ 0 → M.L 0 x = ((w - 1 : ℝ) : ℂ) • x → M.S 0 x = (s : ℂ) • x →
        ∃ (φ : M.H) (w' : ℝ), w' ≤ w ∧ M.State w' s φ ∧ M.L 1 φ = 0 ∧ M.S 1 φ = 0 ∧ M.U 1 φ = 0 := by
      intro x hx h1 h2
      obtain ⟨φ, w', h, r⟩ := ih (w := w - 1) (v := x) ⟨hx, h1, h2⟩ (by push_cast at hN; linarith)
      exact ⟨φ, w', by linarith, r⟩
    by_cases l : M.L 1 v = 0
    · by_cases r : M.S 1 v = 0
      · by_cases u : M.U 1 v = 0
        · exact ⟨v, w, le_rfl, ⟨h0, hL, hS⟩, l, r, u⟩
        · refine down _ u ?_ (by rw [M.SU, hS, map_smul])
          rw [M.LU, hL, map_smul, zero_add]; push_cast; module
      · refine down _ r ?_ (by rw [M.SS, hS, map_smul]; simp)
        rw [M.LS, hL, map_smul, zero_add]; push_cast; module
    · refine down _ l ?_ ?_
      · have := M.LL 0 1 v
        rw [this, hL, map_smul]; simp; module
      · have := M.LS 1 0 v
        rw [hS, map_smul] at this
        simpa using this.symm

/-- **The floor of a turn.** Levels are not negative and a state of own turn `s` weighs at least `s²/2k`.
Proof: the norm of `(L₋₁ - x S₋₁) φ` is `2w - 2xs + x²k` for every `x`. -/
theorem Remainder.bounds (M : Remainder k κ) {w s : ℝ} {v : M.H} (hv : M.State w s v) :
    0 ≤ k ∧ 0 ≤ κ ∧ 0 ≤ w ∧ s ^ 2 ≤ 2 * k * w := by
  obtain ⟨φ, w', hw, ⟨h0, hL, hS⟩, l, r, u⟩ := M.lowest hv
  have pos : 0 < (⟪φ, φ⟫_ℂ).re := by
    have := inner_self_eq_norm_sq_to_K (𝕜 := ℂ) φ
    have hn : 0 < ‖φ‖ := norm_pos_iff.mpr h0
    rw [this]
    have e : ((‖φ‖ : ℂ) ^ 2).re = ‖φ‖ ^ 2 := by rw [← Complex.ofReal_pow, Complex.ofReal_re]
    exact e ▸ (by positivity)
  -- a number that is a norm
  have norm : ∀ (x : M.H) (t : ℝ), ⟪x, x⟫_ℂ = (t : ℂ) * ⟪φ, φ⟫_ℂ → 0 ≤ t := by
    intro x t h
    have h1 : 0 ≤ (⟪x, x⟫_ℂ).re := inner_self_nonneg (𝕜 := ℂ)
    rw [h, Complex.re_ofReal_mul] at h1
    exact nonneg_of_mul_nonneg_left h1 pos
  have sLL : M.L 1 (M.L (-1) φ) = ((2 * w' : ℝ) : ℂ) • φ := by
    rw [M.LL, l, map_zero]; norm_num [hL]; module
  have sLS : M.L 1 (M.S (-1) φ) = (s : ℂ) • φ := by
    rw [M.LS, l, map_zero]; norm_num [hS]
  have sSL : M.S 1 (M.L (-1) φ) = (s : ℂ) • φ := by
    have := M.LS (-1) 1 φ
    rw [r, map_zero] at this
    norm_num [hS] at this
    exact (sub_eq_zero.mp this.symm)
  have sSS : M.S 1 (M.S (-1) φ) = (k : ℂ) • φ := by
    rw [M.SS, r, map_zero]; norm_num
  have sUU : M.U 1 (M.U (-1) φ) = (κ : ℂ) • φ := by
    rw [M.UU, u, map_zero]; norm_num
  have hk : 0 ≤ k := norm (M.S (-1) φ) k (by rw [M.Sadj, sSS, inner_smul_right])
  have hκ : 0 ≤ κ := norm (M.U (-1) φ) κ (by rw [M.Uadj, sUU, inner_smul_right])
  have q : ∀ x : ℝ, 0 ≤ 2 * w' - 2 * x * s + x ^ 2 * k := by
    intro x
    refine norm (M.L (-1) φ - (x : ℂ) • M.S (-1) φ) _ ?_
    simp only [inner_sub_left, inner_sub_right, inner_smul_left, inner_smul_right, M.Ladj, M.Sadj, sLL, sLS,
      sSL, sSS, Complex.conj_ofReal]
    push_cast; ring
  have hw' : 0 ≤ w' := by have := q 0; linarith
  have main : s ^ 2 ≤ 2 * k * w' := by
    rcases hk.eq_or_lt with e | e
    · rw [← e] at q ⊢
      by_contra hs
      have hs0 : s ≠ 0 := by rintro rfl; norm_num at hs
      have := q ((w' + 1) / s)
      have e2 : 2 * ((w' + 1) / s) * s = 2 * (w' + 1) := by field_simp
      rw [e2] at this; linarith
    · have := q (s / k)
      have e2 : 2 * w' - 2 * (s / k) * s + (s / k) ^ 2 * k = (2 * k * w' - s ^ 2) / k := by
        field_simp; ring
      rw [e2] at this
      have := (div_nonneg_iff.mp this).resolve_right (fun h => by linarith [h.2])
      linarith [this.1]
  exact ⟨hk, hκ, hw'.trans hw, main.trans (mul_le_mul_of_nonneg_left hw (by linarith))⟩

/-- What remains of a side when the positions and the own turn are taken out: a local energy of content `c`
of its own, positive norms, a floor, and some state. -/
structure Leftover (c : ℝ) where
  H : Type
  [grp : NormedAddCommGroup H]
  [inn : InnerProductSpace ℂ H]
  L : ℤ → Module.End ℂ H
  LL : ∀ m n v, L m (L n v) = L n (L m v) + ((m : ℂ) - n) • L (m + n) v
    + (if m + n = 0 then (c : ℂ) / 12 * ((m : ℂ) ^ 3 - m) else 0) • v
  Ladj : ∀ m u v, ⟪L (-m) u, v⟫_ℂ = ⟪u, L m v⟫_ℂ
  floor : ∃ b : ℝ, ∀ (v : H) (w : ℝ), v ≠ 0 → L 0 v = (w : ℂ) • v → b ≤ w
  state : ∃ (v : H) (w : ℝ), v ≠ 0 ∧ L 0 v = (w : ℂ) • v

attribute [instance] Leftover.grp Leftover.inn

/-- **A content is not negative**: the norm of `L₋ₙ v` is `2nw + c (n³ - n)/12`, for every large `n`. -/
theorem leftover_nonneg {c : ℝ} (M : Leftover c) : 0 ≤ c := by
  obtain ⟨b, hb⟩ := M.floor
  obtain ⟨v, w, h0, hL⟩ := M.state
  have pos : 0 < (⟪v, v⟫_ℂ).re := by
    have := inner_self_eq_norm_sq_to_K (𝕜 := ℂ) v
    have hn : 0 < ‖v‖ := norm_pos_iff.mpr h0
    rw [this]
    have e : ((‖v‖ : ℂ) ^ 2).re = ‖v‖ ^ 2 := by rw [← Complex.ofReal_pow, Complex.ofReal_re]
    exact e ▸ (by positivity)
  have q : ∀ n : ℕ, w - b < n → 0 ≤ 2 * n * w + c / 12 * ((n : ℝ) ^ 3 - n) := by
    intro n hn
    have kill : M.L n v = 0 := by
      by_contra h
      have := hb _ (w - n) h (by
        rw [M.LL, hL, map_smul]
        by_cases e : (0 : ℤ) + n = 0
        · have : (n : ℤ) = 0 := by omega
          have h2 : n = 0 := by omega
          subst h2; norm_num
        · rw [ite_eq_right e, zero_add]; push_cast; module)
      linarith
    have e : M.L n (M.L (-n) v) = ((2 * n * w + c / 12 * ((n : ℝ) ^ 3 - n) : ℝ) : ℂ) • v := by
      rw [M.LL, kill, map_zero, add_neg_cancel, hL]; simp only [ite_true]; push_cast; module
    have h1 : 0 ≤ (⟪M.L (-n) v, M.L (-n) v⟫_ℂ).re := inner_self_nonneg (𝕜 := ℂ)
    rw [M.Ladj, e, inner_smul_right, Complex.re_ofReal_mul] at h1
    exact nonneg_of_mul_nonneg_left h1 pos
  by_contra hc
  push Not at hc
  -- for `n` large the cube wins
  obtain ⟨n, hn⟩ := exists_nat_gt (max (w - b) (max 2 (48 * |w| / -c)))
  have n1 := lt_of_le_of_lt (le_max_left _ _) hn
  have n2 := lt_of_le_of_lt ((le_max_left _ _).trans (le_max_right _ _)) hn
  have n3 := lt_of_le_of_lt ((le_max_right _ _).trans (le_max_right _ _)) hn
  have h := q n n1
  rw [div_lt_iff₀ (by linarith)] at n3
  have hw := le_abs_self w
  have hn0 : (0 : ℝ) < n := by linarith
  have e : 2 * (n : ℝ) * w + c / 12 * ((n : ℝ) ^ 3 - n) = n * (2 * w + c / 12 * ((n : ℝ) ^ 2 - 1)) := by ring
  rw [e] at h
  have h2 := nonneg_of_mul_nonneg_right h hn0
  have h3 : (n : ℝ) ≤ (n : ℝ) ^ 2 - 1 := by nlinarith
  have h4 : -c * n ≤ -c * ((n : ℝ) ^ 2 - 1) := mul_le_mul_of_nonneg_left h3 (by linarith)
  have := abs_nonneg w
  nlinarith

/-- A list of vibrations of the positions: each has a number `n ≥ 1`, which is what it weighs, and turns the
plane by at most 1. -/
def Vibrations (l : List (ℕ × ℤ)) : Prop := ∀ x ∈ l, 1 ≤ x.1 ∧ |x.2| ≤ 1

theorem turn_le_weight {l : List (ℕ × ℤ)} (h : Vibrations l) :
    |(l.map Prod.snd).sum| ≤ ((l.map Prod.fst).sum : ℕ) := by
  induction l with
  | nil => simp
  | cons x l ih =>
    have h1 := h x (by simp)
    have h2 := ih fun y hy => h y (by simp [hy])
    simp only [List.map_cons, List.sum_cons]
    push_cast at h2 ⊢
    have := abs_add_le x.2 (l.map Prod.snd).sum
    omega

end FourDStrings.CoreNorms
