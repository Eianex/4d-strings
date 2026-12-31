import FourDStrings.CoreLawFinal

/-!
# FourDStrings.CoreFit — each direction and each plane takes 1 of the content

Author: opus-5.5-high (2026-12-31), `reports/core-lean4.md`.

`CoreLawFinal.Fit` asked by hand that what is left of a side, once the positions and the own turn are taken
out, be a local energy with positive norms. It was used for one thing: that the room is not negative. Here
that is a theorem. Let `K` operators vibrate without seeing each other. On a lowest state `φ` take

  `X = ½ Σ (1/kₑ) Σ jᵉ₋ₘ jᵉ₋₍ₙ₋ₘ₎ φ`   (a finite sum),

the part of `L₋ₙ φ` that those `K` explain. What they do not explain has the norm
`2 n w + (c - K)(n³ - n)/12`, and a norm is not negative for any `n`: so `K ≤ c`.

With the `d` positions and the own turns of the `d/2` planes, which do not see each other, `d + d/2 ≤ c`.
No infinite sum, no splitting of the space and no Sugawara formula are needed.
-/

namespace FourDStrings.CoreFit

open Finset FourDStrings.CorePush FourDStrings.CoreNorms FourDStrings.CoreLawFinal

open FourDStrings.CoreLaw hiding World

/-- A product of states with positive norms. -/
structure PosForm (V : Type) [AddCommGroup V] [Module ℂ V] where
  ip : V → V → ℂ
  add : ∀ u v w, ip u (v + w) = ip u v + ip u w
  smul : ∀ u v (c : ℂ), ip u (c • v) = c * ip u v
  symm : ∀ u v, (starRingEnd ℂ) (ip v u) = ip u v
  pos : ∀ v, v ≠ 0 → 0 < (ip v v).re

section
variable {V : Type} [AddCommGroup V] [Module ℂ V] (B : PosForm V)

theorem PosForm.zero (u : V) : B.ip u 0 = 0 := by simpa using B.smul u 0 0
theorem PosForm.sum {κ : Type} (u : V) (s : Finset κ) (f : κ → V) : B.ip u (∑ k ∈ s, f k) = ∑ k ∈ s, B.ip u (f k) := by
  classical
  induction s using Finset.induction_on with
  | empty => simp [B.zero]
  | insert k s hk ih => rw [Finset.sum_insert hk, Finset.sum_insert hk, B.add, ih]
theorem PosForm.sub (u v w : V) : B.ip u (v - w) = B.ip u v - B.ip u w := by
  rw [show v - w = v + (-1 : ℂ) • w by module, B.add, B.smul]; ring
theorem PosForm.nonneg (v : V) : 0 ≤ (B.ip v v).re := by
  by_cases h : v = 0
  · rw [h, B.zero]; simp
  · exact (B.pos v h).le
theorem PosForm.real (v : V) : ((B.ip v v).re : ℂ) = B.ip v v := Complex.conj_eq_iff_re.mp (B.symm v v)

/-- If `2nw + c (n³ - n)/12` is never negative, neither is `c`: the cube wins. -/
theorem cube_wins {w c : ℝ} (q : ∀ n : ℕ, 1 ≤ n → 0 ≤ 2 * n * w + c / 12 * ((n : ℝ) ^ 3 - n)) : 0 ≤ c := by
  by_contra hc
  push Not at hc
  obtain ⟨n, hn⟩ := exists_nat_gt (max 2 (48 * |w| / -c))
  have n2 := lt_of_le_of_lt (le_max_left _ _) hn
  have n3 := lt_of_le_of_lt (le_max_right _ _) hn
  have h := q n (by exact_mod_cast (by linarith : (1 : ℝ) ≤ n))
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

theorem sum_cube (n : ℕ) : ∑ m ∈ Ico 1 n, (m : ℂ) * (n - m) = ((n : ℂ) ^ 3 - n) / 6 := by
  have h1 : ∀ n : ℕ, 1 ≤ n → ∑ m ∈ Ico 1 n, (m : ℂ) = n * (n - 1) / 2 := fun n hn => by
    induction n, hn using Nat.le_induction with
    | base => simp
    | succ n hn ih => rw [Finset.sum_Ico_succ_top hn, ih]; push_cast; ring
  have h2 : ∀ n : ℕ, 1 ≤ n → ∑ m ∈ Ico 1 n, (m : ℂ) ^ 2 = n * (n - 1) * (2 * n - 1) / 6 := fun n hn => by
    induction n, hn using Nat.le_induction with
    | base => simp
    | succ n hn ih => rw [Finset.sum_Ico_succ_top hn, ih]; push_cast; ring
  rcases Nat.eq_zero_or_pos n with rfl | hn
  · simp
  have : ∀ m ∈ Ico 1 n, (m : ℂ) * (n - m) = n * m - (m : ℂ) ^ 2 := fun k _ => by ring
  rw [Finset.sum_congr rfl this, Finset.sum_sub_distrib, ← Finset.mul_sum, h1 n hn, h2 n hn]; ring

/-- **Things that vibrate without seeing each other take 1 of the content each**, whatever their level. -/
theorem count {K : Type} [Fintype K] [DecidableEq K] {c w : ℝ} {lev : K → ℝ} (hlev : ∀ e, lev e ≠ 0)
    {L : ℤ → Module.End ℂ V} {j : K → ℤ → Module.End ℂ V}
    (LL : ∀ m n v, L m (L n v) = L n (L m v) + ((m : ℂ) - n) • L (m + n) v
      + (if m + n = 0 then (c : ℂ) / 12 * ((m : ℂ) ^ 3 - m) else 0) • v)
    (Lj : ∀ e m n v, L m (j e n v) = j e n (L m v) - (n : ℂ) • j e (m + n) v)
    (jj : ∀ e f m n v, j e m (j f n v) = j f n (j e m v) + (if e = f ∧ m + n = 0 then (lev e : ℂ) * m else 0) • v)
    (Ladj : ∀ m u v, B.ip (L (-m) u) v = B.ip u (L m v)) (jadj : ∀ e m u v, B.ip (j e (-m) u) v = B.ip u (j e m v))
    {φ : V} (h0 : φ ≠ 0) (hL : ∀ m : ℤ, 0 < m → L m φ = 0) (hj : ∀ e (m : ℤ), 0 < m → j e m φ = 0)
    (hw : L 0 φ = (w : ℂ) • φ) : (Fintype.card K : ℝ) ≤ c := by
  have main : ∀ n : ℕ, 1 ≤ n → 0 ≤ 2 * n * w + (c - Fintype.card K) / 12 * ((n : ℝ) ^ 3 - n) := by
    intro n hn
    have hz : (0 : ℤ) < n := by omega
    -- what the `K` operators explain
    set X : V := ∑ e, ∑ m ∈ Ico 1 n, (1 / (2 * lev e) : ℂ) • j e (-m) (j e (-(n - m)) φ) with hX
    set Y : V := L (-n) φ - X with hY
    have hl : ∀ e, (lev e : ℂ) ≠ 0 := fun e => by exact_mod_cast hlev e
    have low : ∀ (e : K) (m : ℕ), 1 ≤ m → m < n → j e m (L (-n) φ) = (m : ℂ) • j e (-(n - m)) φ := by
      intro e m h1 h2
      have h3 : j e m (L (-n) φ) = L (-n) (j e m φ) + (m : ℂ) • j e (-n + m) φ := by rw [Lj]; push_cast; module
      rw [h3, hj e m (by omega), map_zero, zero_add, show (-n + m : ℤ) = -(n - m) by ring]
    have low2 : ∀ (e : K) (m : ℕ), 1 ≤ m → m < n → j e m X = (m : ℂ) • j e (-(n - m)) φ := by
      intro e m h1 h2
      have t : ∀ f, ∀ m' ∈ Ico 1 n, j e m ((1 / (2 * lev f) : ℂ) • j f (-m') (j f (-(n - m')) φ)) =
          (if e = f then ((if m = m' then ((m : ℂ) / 2) • j e (-(n - m)) φ else 0)
            + (if m' = n - m then ((m : ℂ) / 2) • j e (-(n - m)) φ else 0)) else 0) := by
        intro f m' hm'
        rw [Finset.mem_Ico] at hm'
        rw [map_smul, jj e f m (-m'), jj e f m (-(n - m')), hj e m (by omega), map_zero, zero_add, map_smul]
        by_cases hf : e = f
        · subst hf
          simp only [true_and, ite_true]
          rw [smul_add, smul_smul, smul_smul, add_comm]
          congr 1
          · by_cases hm : m = m'
            · subst hm
              rw [ite_eq_left (by omega), ite_eq_left rfl]
              congr 1; have := hl e; push_cast; field_simp
            · rw [ite_eq_right (by omega), ite_eq_right hm]; simp
          · by_cases hm : m' = n - m
            · rw [ite_eq_left (by omega), ite_eq_left hm, show (-(m' : ℤ)) = -(n - m) by omega]
              congr 1; have := hl e; push_cast; field_simp
            · rw [ite_eq_right (by omega), ite_eq_right hm]; simp
        · simp [hf]
      rw [hX, map_sum, Finset.sum_congr rfl fun f _ => map_sum (j e m) _ _,
        Finset.sum_congr rfl fun f _ => Finset.sum_congr rfl fun m' hm' => t f m' hm']
      rw [Finset.sum_eq_single e (fun f _ hf => by simp [Ne.symm hf]) (fun h => absurd (Finset.mem_univ e) h)]
      simp only [ite_true]
      rw [Finset.sum_add_distrib, Finset.sum_ite_eq, Finset.sum_ite_eq', ite_eq_left (Finset.mem_Ico.mpr ⟨h1, h2⟩),
        ite_eq_left (Finset.mem_Ico.mpr ⟨by omega, by omega⟩)]
      module
    -- the rest does not see them
    have dead : ∀ (e : K) (m : ℕ), 1 ≤ m → m < n → j e m Y = 0 := fun e m h1 h2 => by
      rw [hY, map_sub, low e m h1 h2, low2 e m h1 h2, sub_self]
    have orth : B.ip Y X = 0 := by
      rw [hX, B.sum]
      refine Finset.sum_eq_zero fun e _ => ?_
      rw [B.sum]
      refine Finset.sum_eq_zero fun m hm => ?_
      rw [Finset.mem_Ico] at hm
      rw [B.smul, ← B.symm, jadj, dead e m hm.1 hm.2, B.zero]; simp
    have LX : L n X = ((Fintype.card K : ℂ) * ((n : ℂ) ^ 3 - n) / 12) • φ := by
      have t : ∀ e, ∀ m ∈ Ico 1 n, L n ((1 / (2 * lev e) : ℂ) • j e (-m) (j e (-(n - m)) φ))
          = ((m : ℂ) * (n - m) / 2) • φ := by
        intro e m hm
        rw [Finset.mem_Ico] at hm
        rw [map_smul, Lj, Lj, hL n hz, map_zero, show ((n : ℤ) + -(n - m)) = m by ring, hj e m (by omega),
          smul_zero, sub_zero, map_zero, zero_sub, show ((n : ℤ) + -m) = n - m by ring, jj,
          hj e _ (by omega), map_zero, zero_add, ite_eq_left ⟨rfl, by omega⟩, ← neg_smul, smul_smul, smul_smul]
        congr 1; have := hl e; push_cast; field_simp
      rw [hX, map_sum, Finset.sum_congr rfl fun e _ => map_sum (L n) _ _,
        Finset.sum_congr rfl fun e _ => Finset.sum_congr rfl fun m hm => t e m hm]
      simp only [← Finset.sum_smul, ← Finset.sum_div, sum_cube]
      rw [Finset.sum_const, Finset.card_univ, nsmul_eq_mul]
      congr 1; ring
    have LLφ : L n (L (-n) φ) = (2 * n * w + (c : ℂ) / 12 * ((n : ℂ) ^ 3 - n)) • φ := by
      rw [LL, hL n hz, map_zero, add_neg_cancel, hw]
      simp only [ite_true]
      push_cast
      module
    have val : B.ip Y Y = ((2 * n * w + (c - Fintype.card K) / 12 * ((n : ℝ) ^ 3 - n) : ℝ) : ℂ) * B.ip φ φ := by
      have e1 : B.ip Y Y = B.ip Y (L (-n) φ) := by
        conv_lhs => rw [hY]
        rw [B.sub, ← hY, orth, sub_zero]
      rw [e1, ← B.symm, Ladj, hY, map_sub, LLφ, LX, ← sub_smul, B.smul, map_mul, B.symm]
      congr 1
      have : (2 * n * w + (c : ℂ) / 12 * ((n : ℂ) ^ 3 - n) - (Fintype.card K : ℂ) * ((n : ℂ) ^ 3 - n) / 12)
          = ((2 * n * w + (c - Fintype.card K) / 12 * ((n : ℝ) ^ 3 - n) : ℝ) : ℂ) := by push_cast; ring
      rw [this, Complex.conj_ofReal]
    have p := B.nonneg Y
    rw [val, Complex.re_ofReal_mul] at p
    exact nonneg_of_mul_nonneg_left p (B.pos φ h0)
  have := cube_wins main
  linarith

end

/-! ## The push with norms -/

variable {ι : Type} [Fintype ι] [DecidableEq ι] {a c k κ : ℝ}

/-- **What replaces `Fit`.** The space of the push has positive norms, an operator and its opposite are
adjoint, and the own turns of `r` separate planes do not see each other, all with the same level and with the
bracket of a current with the energy. Nothing is asked of what is left over. -/
structure Normed (P : Pushed ι a c k κ) (r : ℕ) where
  norm : PosForm P.V
  aadj : ∀ i m u v, norm.ip (P.O.a i (-m) u) v = norm.ip u (P.O.a i m v)
  Ladj : ∀ m u v, norm.ip (P.O.L (-m) u) v = norm.ip u (P.O.L m v)
  pl : Fin r × Bool ↪ ι
  Sadj : ∀ t m u v, norm.ip (P.O.S (pl (t, false)) (pl (t, true)) (-m) u) v
    = norm.ip u (P.O.S (pl (t, false)) (pl (t, true)) m v)
  LS : ∀ t m n v, P.O.L m (P.O.S (pl (t, false)) (pl (t, true)) n v)
    = P.O.S (pl (t, false)) (pl (t, true)) n (P.O.L m v) - (n : ℂ) • P.O.S (pl (t, false)) (pl (t, true)) (m + n) v
  SS : ∀ t t' m n v, P.O.S (pl (t, false)) (pl (t, true)) m (P.O.S (pl (t', false)) (pl (t', true)) n v)
    = P.O.S (pl (t', false)) (pl (t', true)) n (P.O.S (pl (t, false)) (pl (t, true)) m v)
      + (if t = t' ∧ m + n = 0 then (k : ℂ) * m else 0) • v

/-- The weight of the lowest state is a real number. -/
theorem weight_real {V : Type} [AddCommGroup V] [Module ℂ V] (B : PosForm V) {L0 : Module.End ℂ V}
    (adj : ∀ u v, B.ip (L0 u) v = B.ip u (L0 v)) {φ : V} (h0 : φ ≠ 0) {w : ℂ} (hw : L0 φ = w • φ) :
    L0 φ = (w.re : ℂ) • φ := by
  have h1 := adj φ φ
  rw [hw, B.smul, ← B.symm, B.smul, map_mul, B.symm] at h1
  have h2 : B.ip φ φ ≠ 0 := fun h => by have := B.pos φ h0; rw [h] at this; simp at this
  rw [hw, Complex.conj_eq_iff_re.mp (mul_right_cancel₀ h2 h1)]

/-- **Each direction takes 1**: `D - 2 ≤ c`. -/
theorem directions_le (P : Pushed ι a c k κ) {r : ℕ} (N : Normed P r) : (Fintype.card ι : ℝ) ≤ c := by
  obtain ⟨n₀, H⟩ := P.relativity
  obtain ⟨φ, w, -, h0, h, -, -, hw, -⟩ := H n₀ le_rfl
  have hw' := weight_real N.norm (fun u v => by have := N.Ladj 0 u v; simpa using this) h0 hw
  exact count N.norm (lev := fun _ => 1) (fun _ => one_ne_zero) P.brackets.LL P.brackets.La
    (fun e f m n v => by rw [P.brackets.aa]; simp) N.Ladj N.aadj h0 h.L (fun e m hm => h.a e m hm.le) hw'

/-- **Each plane that has an own turn takes 1 more**: `(D - 2) + r ≤ c`. -/
theorem planes_le (P : Pushed ι a c k κ) (hk : k ≠ 0) {r : ℕ} (N : Normed P r) :
    (Fintype.card ι : ℝ) + r ≤ c := by
  obtain ⟨n₀, H⟩ := P.relativity
  obtain ⟨φ, w, -, h0, h, -, -, hw, -⟩ := H n₀ le_rfl
  have hw' := weight_real N.norm (fun u v => by have := N.Ladj 0 u v; simpa using this) h0 hw
  let j : ι ⊕ Fin r → ℤ → Module.End ℂ P.V :=
    Sum.elim P.O.a fun t => P.O.S (N.pl (t, false)) (N.pl (t, true))
  have key := count N.norm (K := ι ⊕ Fin r) (lev := Sum.elim (fun _ => 1) fun _ => k) (j := j) (c := c)
    (L := P.O.L) (w := w.re) (φ := φ) ?_ P.brackets.LL ?_ ?_ N.Ladj ?_ h0 h.L ?_ hw'
  · simpa using key
  · rintro (i | t)
    · exact one_ne_zero
    · exact hk
  · rintro (i | t)
    · exact P.brackets.La i
    · exact N.LS t
  · rintro (i | t) (i' | t') m n v
    · change P.O.a i m (P.O.a i' n v) = _
      rw [P.brackets.aa]; simp [j]
    · change P.O.a i m (P.O.S _ _ n v) = P.O.S _ _ n (P.O.a i m v) + _
      rw [P.brackets.Sa]; simp
    · change P.O.S _ _ m (P.O.a i' n v) = P.O.a i' n (P.O.S _ _ m v) + _
      rw [P.brackets.Sa]; simp
    · change P.O.S _ _ m (P.O.S _ _ n v) = P.O.S _ _ n (P.O.S _ _ m v) + _
      rw [N.SS]; simp
  · rintro (i | t)
    · exact N.aadj i
    · exact N.Sadj t
  · rintro (i | t) m hm
    · exact h.a i m hm.le
    · exact h.S _ _ m hm

/-! ## The ceilings and the law, without `Fit` -/

/-- The push of each side, with norms. -/
def PushN (w : World) : Prop :=
  (∃ P : Pushed (Fin (w.D - 2)) w.L.a w.L.c w.L.k w.L.kap, Nonempty (Normed P (planes w.D))) ∧
  (∃ P : Pushed (Fin (w.D - 2)) w.R.a w.R.c w.R.k w.R.kap, Nonempty (Normed P (planes w.D)))

theorem PushN.push {w : World} (h : PushN w) : Push w := ⟨h.1.nonempty, h.2.nonempty⟩

/-- **What `Fit` was used for is a theorem**: the room is not negative. -/
theorem room_nonneg {S : Side} {D : ℕ} (h4 : 4 ≤ D) (hS : S.Is24 ∨ S.Is12)
    (h : ∃ P : Pushed (Fin (D - 2)) S.a S.c S.k S.kap, Nonempty (Normed P (planes D))) : 0 ≤ S.room D := by
  obtain ⟨P, ⟨N⟩⟩ := h
  have cd : ((D - 2 : ℕ) : ℝ) = (D : ℝ) - 2 := by rw [Nat.cast_sub (by omega)]; norm_num
  rcases hS with s | s
  · have := directions_le P N
    rw [Fintype.card_fin, cd, s.2.1] at this
    rw [room_24 s]; linarith
  · have := planes_le P (by rw [s.2.2.1]; norm_num) N
    rw [Fintype.card_fin, s.2.1] at this
    have h1 : (D - 2) + planes D ≤ 12 := by exact_mod_cast this
    have h2 : D ≤ 10 := by simp only [planes] at h1; omega
    have h3 : (D : ℝ) ≤ 10 := by exact_mod_cast h2
    rw [room_12 s h4]; linarith

theorem le_twenty_six {w : World} (hG : Graviton w) (hP : PushN w) (hH : Halves w) : w.D ≤ 26 := by
  have h4 := four_le hG
  have r := room_nonneg h4 (world_sides hP.push hH).1 hP.1
  rcases (world_sides hP.push hH).1 with a | a
  · exact ceiling_26 a r
  · exact (ceiling_10 a h4 r).trans (by norm_num)

theorem le_ten {w : World} (hG : Graviton w) (hP : PushN w) (hH : Halves w) (h1 : F1 w) :
    w.D ≤ 10 ∧ ((w.L.Is12 ∧ w.R.Is12) ∨ w.Mixed) := by
  obtain ⟨tL, tR, a, b, e⟩ := h1
  have hk := spin_half_needs_own_spin ⟨tL, tR, a.half, b.half, e⟩
  have h4 := four_le hG
  have fL := room_nonneg h4 (world_sides hP.push hH).1 hP.1
  have fR := room_nonneg h4 (world_sides hP.push hH).2 hP.2
  obtain ⟨sL | sL, sR | sR⟩ := world_sides hP.push hH
  · exact absurd ⟨sL.2.2.1, sR.2.2.1⟩ hk
  · exact ⟨ceiling_10 sR h4 fR, Or.inr (Or.inl ⟨sL, sR⟩)⟩
  · exact ⟨ceiling_10 sL h4 fL, Or.inr (Or.inr ⟨sL, sR⟩)⟩
  · exact ⟨ceiling_10 sL h4 fL, Or.inl ⟨sL, sR⟩⟩

/-- **The law without `Fit`**: eleven hypotheses, four of them steps by hand (`PushN`, `Lemma10`, `Gluon`,
`OneField`). -/
theorem law_four (w : World) (hG : Graviton w) (hP : PushN w) (hH : Halves w) (h1 : F1 w)
    (hA : Lemma10 w) (hR : Rotations w) (h2 : F2 w) (hGl : Gluon w) (hO : OneField w) (h13 : Row13 w)
    (h3 : F3 w) : w.D = 4 := by
  have h4 := four_le hG
  have hmod := hand h4 hA hR h2
  obtain ⟨h10, hs⟩ := le_ten hG hP hH h1
  have h48 : w.D = 4 ∨ w.D = 8 := by omega
  refine h48.resolve_right fun h8 => ?_
  have hm : w.Mixed := hs.resolve_left (no_twelve_twelve h8 hGl)
  obtain ⟨hk, hα⟩ := hO h8 hm
  exact unpaid (w := w.old) h8 (h2.2 h8) (balance_of_masses (w := w.old) h8 h3)
    (by change w.k3 - 0 ≠ 0; rwa [sub_zero]) hm
    (fun _ _ => by change ∃ α : ℝ, w.payers = [⟨w.k3 - 0, w.k2, α⟩]; rwa [sub_zero]) h13

/-! ## The clause for Lemma 7: `R` keeps the weight -/

omit [Fintype ι] in
/-- **"R keeps the weight, so Rφ is again lowest."** Clauses: `R` and the own turn have the bracket of a weight
with `L₀`, and no state weighs less than `φ`. -/
theorem low_R {V : Type} [AddCommGroup V] [Module ℂ V] {O : Modes ι V} {p q : ι} (B : Brackets O p q c k κ)
    (R0 : ∀ i v, O.L 0 (O.R i v) = O.R i (O.L 0 v))
    (S0 : ∀ i j m v, O.L 0 (O.S i j m v) = O.S i j m (O.L 0 v) - (m : ℂ) • O.S i j m v)
    {φ : V} (h : Low O φ) {w : ℂ} (hw : O.L 0 φ = w • φ)
    (least : ∀ (v : V) (w' : ℂ), v ≠ 0 → O.L 0 v = w' • v → w.re ≤ w'.re) (i : ι) : Low O (O.R i φ) := by
  have hR : O.L 0 (O.R i φ) = w • O.R i φ := by rw [R0, hw, map_smul]
  have kill : ∀ (T : Module.End ℂ V) (m : ℤ), 0 < m →
      O.L 0 (T (O.R i φ)) = T (O.L 0 (O.R i φ)) - (m : ℂ) • T (O.R i φ) → T (O.R i φ) = 0 := by
    intro T m hm hT
    by_contra hc
    rw [hR, map_smul, ← sub_smul] at hT
    have := least _ _ hc hT
    have h2 : (0 : ℝ) < m := by exact_mod_cast hm
    simp at this
    linarith
  refine ⟨fun j m hm => ?_, fun m hm => ?_, fun j l m hm => ?_, fun m hm => ?_⟩
  · rw [← B.Ra, h.a j m hm, map_zero]
  · refine kill _ m hm ?_
    rw [B.LL]
    by_cases e : (0 : ℤ) + m = 0
    · omega
    · rw [ite_eq_right e, zero_add]; push_cast; module
  · exact kill _ m hm (S0 j l m _)
  · refine kill _ m hm ?_
    rw [B.LU, zero_add]

end FourDStrings.CoreFit
