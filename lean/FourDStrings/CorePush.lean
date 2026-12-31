import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Module
import Mathlib.Basic.Complex.Basic
import Mathlib.Algebra.Module.LinearMap.End
import Mathlib.Algebra.BigOperators.Intervals
import Mathlib.Algebra.Module.BigOperators

/-!
# FourDStrings.CorePush — where the equation of step 1 comes from

Author: opus-5.5-high (2026-12-31), `reports/core-lean3.md`.

`CoreLaw.lean` received `(c/12 + k + κ - 2) n³ = (c/12 - 2a) n` as a hypothesis. Here it is a theorem.
What goes in is lower down: abstract operators with their brackets, the form of the push (Lemma 6 of
`reports/core-proof.md`, by hand) and the bracket of two pushes that relativity asks (row 9).

**No physics is proved.** That gravity gives this push, and that a string has these operators, is by hand.
Nor is it proved here that such operators exist: see the report.
-/

namespace FourDStrings.CorePush

open Finset

/-! ## The finite sums -/

/-- `n(n-1) + n(n-2) + … + n·1 = n²(n-1)/2`. -/
theorem sum_down (n : ℕ) (x : ℂ) : ∑ m ∈ Ico 1 (n + 1), x * ((n : ℂ) + 1 - m) = x * (n * (n + 1) / 2) := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [Finset.sum_Ico_succ_top (by omega)]
    have : ∑ m ∈ Ico 1 (n + 1), x * (((n + 1 : ℕ) : ℂ) + 1 - m)
        = ∑ m ∈ Ico 1 (n + 1), x * ((n : ℂ) + 1 - m) + ∑ m ∈ Ico 1 (n + 1), x := by
      rw [← Finset.sum_add_distrib]
      exact Finset.sum_congr rfl fun m _ => by push_cast; ring
    rw [this, ih, Finset.sum_const, Nat.card_Ico]
    push_cast [nsmul_eq_mul]
    ring

/-! ## Operators and brackets -/

variable {ι V : Type} [Fintype ι] [DecidableEq ι] [AddCommGroup V] [Module ℂ V]

/-- The operators of one side: vibrations `a i n` in each transverse direction, local energy `L n`, own
turn `S i j n` in each plane, neutral current `U n`, and the two pieces `R i` without vibrations. -/
structure Modes (ι V : Type) [AddCommGroup V] [Module ℂ V] where
  a : ι → ℤ → Module.End ℂ V
  L : ℤ → Module.End ℂ V
  S : ι → ι → ℤ → Module.End ℂ V
  U : ℤ → Module.End ℂ V
  R : ι → Module.End ℂ V

/-- The brackets, each written as an exchange of order. Only those that the count uses are asked. `p`, `q`
are the two directions of the plane; `c` content, `k` level of the own turn, `κ` of the neutral current. -/
structure Brackets (O : Modes ι V) (p q : ι) (c k κ : ℝ) : Prop where
  ne : p ≠ q
  aa : ∀ i j m n v, O.a i m (O.a j n v)
    = O.a j n (O.a i m v) + (if i = j ∧ m + n = 0 then (m : ℂ) else 0) • v
  La : ∀ i m n v, O.L m (O.a i n v) = O.a i n (O.L m v) - (n : ℂ) • O.a i (m + n) v
  LL : ∀ m n v, O.L m (O.L n v) = O.L n (O.L m v) + ((m : ℂ) - n) • O.L (m + n) v
    + (if m + n = 0 then (c : ℂ) / 12 * ((m : ℂ) ^ 3 - m) else 0) • v
  LU : ∀ m n v, O.L m (O.U n v) = O.U n (O.L m v) - (n : ℂ) • O.U (m + n) v
  UU : ∀ m n v, O.U m (O.U n v) = O.U n (O.U m v) + (if m + n = 0 then (κ : ℂ) * m else 0) • v
  SS : ∀ m n v, O.S p q m (O.S p q n v)
    = O.S p q n (O.S p q m v) + (if m + n = 0 then (k : ℂ) * m else 0) • v
  Santi : ∀ i j m v, O.S j i m v = -O.S i j m v
  Sa : ∀ i j l m n v, O.S i j m (O.a l n v) = O.a l n (O.S i j m v)
  Ua : ∀ l m n v, O.U m (O.a l n v) = O.a l n (O.U m v)
  Ra : ∀ i l n v, O.R i (O.a l n v) = O.a l n (O.R i v)

/-- `ψ` is the lowest state of its side, at rest: nothing lowers it. -/
structure Low (O : Modes ι V) (ψ : V) : Prop where
  a : ∀ i (m : ℤ), 0 ≤ m → O.a i m ψ = 0
  L : ∀ m : ℤ, 0 < m → O.L m ψ = 0
  S : ∀ i j (m : ℤ), 0 < m → O.S i j m ψ = 0
  U : ∀ m : ℤ, 0 < m → O.U m ψ = 0

/-- The `m`-th term of the push in direction `i`:
`(1/m)(a₋ₘ Lₘ - L₋ₘ aₘ) + i Σⱼ (aʲ₋ₘ Sⁱʲₘ + Sⁱʲ₋ₘ aʲₘ) + i (a₋ₘ Uₘ + U₋ₘ aₘ)`. -/
noncomputable def Modes.term (O : Modes ι V) (i : ι) (m : ℕ) (v : V) : V :=
  (1 / (m : ℂ)) • (O.a i (-m) (O.L m v) - O.L (-m) (O.a i m v))
  + Complex.I • (∑ j, (O.a j (-m) (O.S i j m v) + O.S i j (-m) (O.a j m v)))
  + Complex.I • (O.a i (-m) (O.U m v) + O.U (-m) (O.a i m v))

/-- `Q` is the push in direction `i`: on each state the sum over `m` stops, and `Q` is that sum. -/
def Modes.IsPush (O : Modes ι V) (i : ι) (Q : Module.End ℂ V) : Prop :=
  ∀ v, ∃ N₀ : ℕ, ∀ N ≥ N₀, Q v = ∑ m ∈ Icc 1 N, O.term i m v + O.R i v

section
omit [Fintype ι]
variable {O : Modes ι V} {p q : ι} {c k κ : ℝ} (B : Brackets O p q c k κ)
include B

theorem aL (i : ι) (n m : ℤ) (v : V) :
    O.a i n (O.L m v) = O.L m (O.a i n v) + (n : ℂ) • O.a i (m + n) v := by
  rw [B.La]; module

/-- `aⁱₘ aʲ₋ₙ ψ`. -/
theorem lower_raise {ψ : V} (h : Low O ψ) (i j : ι) (m n : ℤ) (hm : 0 ≤ m) :
    O.a i m (O.a j (-n) ψ) = (if i = j ∧ m = n then (m : ℂ) else 0) • ψ := by
  rw [B.aa, h.a i m hm, map_zero, zero_add]
  congr 1
  simp only [add_neg_eq_zero]

variable [Fintype ι]

/-- One term of the push on the `n`-th vibration of the lowest state. -/
theorem term_raise {ψ : V} (h : Low O ψ) (i j : ι) {m n : ℕ} (hm : 1 ≤ m) :
    O.term i m (O.a j (-n) ψ) =
      (if m < n then ((n : ℂ) / m) • O.a i (-m) (O.a j (m - n) ψ) else 0)
      + (if m = n then -(if i = j then (1 : ℂ) else 0) • O.L (-n) ψ
        + (Complex.I * n) • O.S i j (-n) ψ
        + (if i = j then Complex.I * n else 0) • O.U (-n) ψ else 0) := by
  have hm0 : (m : ℂ) ≠ 0 := by exact_mod_cast (by omega : m ≠ 0)
  have hz : (0 : ℤ) < m := by omega
  have e1 : O.L m (O.a j (-n) ψ) = (n : ℂ) • O.a j (m - n) ψ := by
    rw [B.La, h.L m hz, map_zero, sub_eq_add_neg (m : ℤ)]
    push_cast
    module
  have e2 : ∀ l, O.S i l m (O.a j (-n) ψ) = 0 := fun l => by rw [B.Sa, h.S _ _ _ hz, map_zero]
  have e3 : O.U m (O.a j (-n) ψ) = 0 := by rw [B.Ua, h.U _ hz, map_zero]
  have e4 : ∀ l, O.a l m (O.a j (-n) ψ) = (if l = j ∧ m = n then (n : ℂ) else 0) • ψ := by
    intro l
    rw [lower_raise B h l j m n hz.le]
    simp only [Nat.cast_inj]
    by_cases e : l = j ∧ m = n
    · simp [e]
    · simp [e]
  unfold Modes.term
  simp only [e1, e2, e3, e4, map_zero, zero_add, map_smul]
  rcases lt_trichotomy m n with hl | he | hg
  · have : m ≠ n := by omega
    simp only [this, and_false, ite_false, zero_smul, sum_const_zero, smul_zero, add_zero, sub_zero,
      hl, ite_true, smul_smul]
    congr 1; ring
  · subst he
    have : O.a j ((m : ℤ) - m) ψ = 0 := h.a j _ (by omega)
    simp only [this, map_zero, smul_zero, lt_irrefl, ite_false, and_true, ite_true, zero_add, zero_sub]
    rw [Finset.sum_eq_single j (fun b _ hb => by simp [hb]) (fun hb => absurd (mem_univ j) hb)]
    by_cases hij : i = j
    · simp only [hij, ite_true, smul_neg, smul_smul, one_div, inv_mul_cancel₀ hm0]
      module
    · simp only [hij, ite_false, ite_true, zero_smul, smul_zero, neg_zero, smul_smul]
  · have h1 : ¬ m < n := by omega
    have h2 : m ≠ n := by omega
    have : O.a j ((m : ℤ) - n) ψ = 0 := h.a j _ (by omega)
    simp [this, h1, h2]

/-- The projection on the vibration `n` of direction `p` of one term of the push. -/
theorem lower_term {X : V} {n : ℕ} (hn : 1 ≤ n) (hX : ∀ r : ℤ, n ≤ r → O.a p r X = 0) (i : ι) {m : ℕ}
    (hm : 1 ≤ m) :
    O.a p n (O.term i m X) = -((n : ℂ) / m) • O.a p (n - m) (O.a i m X)
      + (if m = n then (if i = p then (1 : ℂ) else 0) • O.L n X
        + (Complex.I * n) • O.S i p n X + (if i = p then Complex.I * n else 0) • O.U n X else 0) := by
  have hm0 : (m : ℂ) ≠ 0 := by exact_mod_cast (by omega : m ≠ 0)
  have hXn := hX n le_rfl
  have dn : ∀ l (Y : V), O.a p n Y = 0 →
      O.a p n (O.a l (-m) Y) = (if m = n ∧ l = p then (n : ℂ) else 0) • Y := by
    intro l Y hY
    rw [B.aa, hY, map_zero, zero_add]
    congr 1
    by_cases e : m = n ∧ l = p
    · simp [e]
    · have : ¬ (p = l ∧ (n : ℤ) + -m = 0) := by
        rintro ⟨rfl, h⟩; exact e ⟨by omega, rfl⟩
      simp [e, this]
  have up : ∀ l, O.a p n (O.a l m X) = 0 := by
    intro l
    rw [B.aa, hXn, map_zero, zero_add, ite_eq_right (by omega), zero_smul]
  have f1 : O.a p n (O.L m X) = 0 := by
    rw [aL B, hXn, map_zero, hX _ (by omega)]; simp
  have f2 : O.a p n (O.L (-m) (O.a i m X)) = (n : ℂ) • O.a p (n - m) (O.a i m X) := by
    rw [aL B, up, map_zero, zero_add]
    congr 2; ring_nf
  have f3 : ∀ l, O.a p n (O.S i l m X) = 0 := fun l => by rw [← B.Sa, hXn, map_zero]
  have f4 : O.a p n (O.U m X) = 0 := by rw [← B.Ua, hXn, map_zero]
  have f5 : ∀ l, O.a p n (O.S i l (-m) (O.a l m X)) = 0 := fun l => by rw [← B.Sa, up, map_zero]
  have f6 : O.a p n (O.U (-m) (O.a i m X)) = 0 := by rw [← B.Ua, up, map_zero]
  unfold Modes.term
  simp only [map_add, map_sub, map_smul, map_sum, dn _ _ f1, dn _ _ f4, dn _ _ (f3 _), f2, f5, f6, add_zero]
  by_cases he : m = n
  · subst he
    simp only [true_and, ite_true]
    rw [Finset.sum_eq_single p (fun b _ hb => by simp [hb]) (fun hb => absurd (mem_univ p) hb)]
    by_cases hip : i = p
    · simp only [hip, ite_true, smul_sub, smul_smul, one_div, inv_mul_cancel₀ hm0]
      rw [div_self hm0]; module
    · simp only [hip, ite_false, ite_true, smul_sub, smul_smul, one_div, inv_mul_cancel₀ hm0, div_self hm0]
      module
  · simp only [he, false_and, ite_false, zero_smul, sum_const_zero]
    module

omit [Fintype ι] in
theorem S_self (i : ι) (m : ℤ) (v : V) : O.S i i m v = 0 := by
  have h := B.Santi i i m v
  have h2 : (2 : ℂ) • O.S i i m v = 0 := by rw [two_smul]; nth_rewrite 1 [h]; simp
  exact (smul_eq_zero.mp h2).resolve_left two_ne_zero

/-- The whole push on the `n`-th vibration of the lowest state. -/
theorem push_raise {ψ : V} (h : Low O ψ) {i : ι} {Q : Module.End ℂ V} (hQ : O.IsPush i Q) (j : ι)
    {n : ℕ} (hn : 1 ≤ n) :
    Q (O.a j (-n) ψ) = ∑ m ∈ Ico 1 n, ((n : ℂ) / m) • O.a i (-m) (O.a j (m - n) ψ)
      + (-(if i = j then (1 : ℂ) else 0) • O.L (-n) ψ + (Complex.I * n) • O.S i j (-n) ψ
        + (if i = j then Complex.I * n else 0) • O.U (-n) ψ) + O.R i (O.a j (-n) ψ) := by
  obtain ⟨N₀, hN⟩ := hQ (O.a j (-n) ψ)
  rw [hN (max N₀ n) (le_max_left _ _)]
  rw [Finset.sum_congr rfl fun m hm => term_raise B h i j (Finset.mem_Icc.mp hm).1]
  rw [Finset.sum_add_distrib, Finset.sum_ite_eq' _ n, ← Finset.sum_filter]
  have e1 : (Icc 1 (max N₀ n)).filter (· < n) = Ico 1 n := by
    ext m; simp only [Finset.mem_filter, Finset.mem_Icc, Finset.mem_Ico]; omega
  have e2 : n ∈ Icc 1 (max N₀ n) := Finset.mem_Icc.mpr ⟨hn, le_max_right _ _⟩
  rw [e1, ite_eq_left e2]

/-- The projection of the whole push. `X` has nothing above the vibration `n`. -/
theorem lower_push {X : V} {n : ℕ} (hn : 1 ≤ n) (hX : ∀ r : ℤ, n ≤ r → O.a p r X = 0) {i : ι}
    (hXi : ∀ r : ℤ, n < r → O.a i r X = 0) {Q : Module.End ℂ V} (hQ : O.IsPush i Q) :
    O.a p n (Q X) = -∑ m ∈ Ico 1 (n + 1), ((n : ℂ) / m) • O.a p (n - m) (O.a i m X)
      + ((if i = p then (1 : ℂ) else 0) • O.L n X
        + (Complex.I * n) • O.S i p n X + (if i = p then Complex.I * n else 0) • O.U n X) := by
  obtain ⟨N₀, hN⟩ := hQ X
  rw [hN (max N₀ n) (le_max_left _ _), map_add, map_sum, ← B.Ra, hX n le_rfl, map_zero, add_zero]
  rw [Finset.sum_congr rfl fun m hm => lower_term B hn hX i (Finset.mem_Icc.mp hm).1]
  have e2 : n ∈ Icc 1 (max N₀ n) := Finset.mem_Icc.mpr ⟨hn, le_max_right _ _⟩
  rw [Finset.sum_add_distrib, Finset.sum_ite_eq' _ n, ite_eq_left e2]
  congr 1
  rw [← Finset.sum_neg_distrib]
  symm
  have hsub : Ico 1 (n + 1) ⊆ Icc 1 (max N₀ n) := fun m hm => by
    simp only [Finset.mem_Icc, Finset.mem_Ico] at hm ⊢; omega
  rw [← Finset.sum_subset hsub]
  · exact Finset.sum_congr rfl fun m _ => by rw [neg_smul]
  · intro m hm hm'
    have : n < m := by simp only [Finset.mem_Icc, Finset.mem_Ico] at hm hm'; omega
    rw [hXi m (by omega), map_zero, smul_zero]

omit [Fintype ι] in
/-- Two different directions: `aᵖ_r` passes through and kills the state. -/
theorem other_dir {ψ : V} (h : Low O ψ) {i j : ι} (hij : i ≠ j) (r : ℤ) (hr : 0 ≤ r) (m m' : ℤ) :
    O.a i r (O.a j m (O.a j m' ψ)) = 0 := by
  rw [B.aa i j r m, B.aa i j r m', h.a i r hr]; simp [hij]

/-- **First order of the two pushes**: `aᵖₙ Qᵖ Q^q a^q₋ₙ φ`. -/
theorem first_order {φ : V} (h : Low O φ) (hR : Low O (O.R q φ)) {w : ℂ} (hw : O.L 0 φ = w • φ)
    {Qp Qq : Module.End ℂ V} (hp : O.IsPush p Qp) (hq : O.IsPush q Qq) {n : ℕ} (hn : 1 ≤ n) :
    O.a p n (Qp (Qq (O.a q (-n) φ))) =
      ((n : ℂ) ^ 2 * (n - 1) - 2 * n * w - (c : ℂ) / 12 * ((n : ℂ) ^ 3 - n) - κ * (n : ℂ) ^ 3) • φ := by
  have hz : (0 : ℤ) < n := by omega
  set X := Qq (O.a q (-n) φ) with hXdef
  have hXe := push_raise B h hq q hn
  rw [← hXdef] at hXe
  simp only [ite_true, S_self B, smul_zero, add_zero, neg_smul, one_smul, B.Ra] at hXe
  -- what `aᵖ` sees of `X`
  have hap : ∀ r : ℤ, 0 < r → O.a p r X = -((r : ℂ) • O.a p (r - n) φ) := by
    intro r hr
    have hU : O.a p r (O.U (-n) φ) = 0 := by rw [← B.Ua, h.a p r hr.le, map_zero]
    have hL : O.a p r (O.L (-n) φ) = (r : ℂ) • O.a p (r - n) φ := by
      rw [aL B, h.a p r hr.le, map_zero, zero_add]; congr 2; ring_nf
    have hR' : O.a p r (O.a q (-n) (O.R q φ)) = 0 := by
      rw [B.aa, hR.a p r hr.le]; simp [B.ne]
    rw [hXe]
    simp only [map_add, map_sum, map_smul, map_neg, other_dir B h B.ne r hr.le, hU, hL, hR',
      smul_zero, sum_const_zero, add_zero, zero_add]
  have hX : ∀ r : ℤ, n ≤ r → O.a p r X = 0 := fun r hr => by
    rw [hap r (by omega), h.a p _ (by omega)]; simp
  rw [lower_push B hn hX (fun r hr => hX r hr.le) hp]
  simp only [ite_true, one_smul, S_self B, smul_zero, add_zero]
  -- the sum over the lower vibrations
  have hsum : ∑ m ∈ Ico 1 (n + 1), ((n : ℂ) / m) • O.a p (n - m) (O.a p m X)
      = -(∑ m ∈ Ico 1 (n + 1), (n : ℂ) * (n - m)) • φ := by
    rw [neg_smul, Finset.sum_smul, ← Finset.sum_neg_distrib]
    refine Finset.sum_congr rfl fun m hm => ?_
    obtain ⟨h1, h2⟩ := Finset.mem_Ico.mp hm
    have hm0 : (m : ℂ) ≠ 0 := by exact_mod_cast (by omega : m ≠ 0)
    have := lower_raise B h p p (n - m) (n - m) (by omega)
    rw [hap m (by omega), map_neg, map_smul]
    rw [show ((m : ℤ) - n) = -((n : ℤ) - m) by ring, this]
    simp only [and_self, ite_true, smul_neg, smul_smul]
    congr 2
    push_cast
    field_simp
  -- the local energy
  have hLsum : ∀ m ∈ Ico 1 n, O.L n (((n : ℂ) / m) • O.a q (-m) (O.a q (m - n) φ))
      = ((n : ℂ) * (n - m)) • φ := by
    intro m hm
    obtain ⟨h1, h2⟩ := Finset.mem_Ico.mp hm
    have hm0 : (m : ℂ) ≠ 0 := by exact_mod_cast (by omega : m ≠ 0)
    have g := lower_raise B h q q (n - m) (n - m) (by omega)
    have g2 : O.a q ((n : ℤ) + (m - n)) φ = 0 := h.a q _ (by omega)
    rw [map_smul, B.La, B.La, h.L n hz, map_zero, g2]
    rw [show ((n : ℤ) + -m) = (n : ℤ) - m by ring, show ((m : ℤ) - n) = -((n : ℤ) - m) by ring, g]
    simp only [and_self, ite_true, smul_zero, sub_zero, map_zero, zero_sub, smul_smul,
      ← neg_smul]
    congr 1
    push_cast
    field_simp
  have hLL : O.L n (O.L (-n) φ) = (2 * n * w + (c : ℂ) / 12 * ((n : ℂ) ^ 3 - n)) • φ := by
    rw [B.LL, h.L n hz, map_zero, add_neg_cancel, hw]
    simp only [ite_true]
    push_cast
    module
  have hLU : O.L n (O.U (-n) φ) = (n : ℂ) • O.U 0 φ := by
    rw [B.LU, h.L n hz, map_zero, add_neg_cancel]; push_cast; module
  have hLR : O.L n (O.a q (-n) (O.R q φ)) = 0 := by
    rw [B.La, hR.L n hz, map_zero, add_neg_cancel, hR.a q 0 le_rfl]; simp
  have hLX : O.L n X = (∑ m ∈ Ico 1 n, (n : ℂ) * (n - m)) • φ
      - (2 * n * w + (c : ℂ) / 12 * ((n : ℂ) ^ 3 - n)) • φ + (Complex.I * n * n) • O.U 0 φ := by
    rw [hXe]
    simp only [map_add, map_sum, map_neg]
    rw [Finset.sum_congr rfl hLsum, hLL, map_smul, hLU, hLR, Finset.sum_smul]
    module
  -- the neutral current
  have hUL : O.U n (O.L (-n) φ) = (n : ℂ) • O.U 0 φ := by
    have := B.LU (-n) n φ
    rw [h.U n hz, map_zero, neg_add_cancel] at this
    have e : O.U n (O.L (-n) φ) = O.L (-n) (O.U n φ) + ((n : ℤ) : ℂ) • O.U (-n + n) φ := by
      rw [B.LU]; module
    rw [e, h.U n hz, map_zero, neg_add_cancel, zero_add]; push_cast; rfl
  have hUU : O.U n (O.U (-n) φ) = ((κ : ℂ) * n) • φ := by
    rw [B.UU, h.U n hz, map_zero, add_neg_cancel]; simp
  have hUX : O.U n X = -((n : ℂ) • O.U 0 φ) + (Complex.I * n * (κ * n)) • φ := by
    have e : ∀ m ∈ Ico 1 n, O.U n (((n : ℂ) / m) • O.a q (-m) (O.a q (m - n) φ)) = 0 := by
      intro m _
      rw [map_smul, B.Ua, B.Ua, h.U n hz]; simp
    rw [hXe]
    simp only [map_add, map_sum, map_neg, map_smul]
    simp only [map_smul] at e
    rw [Finset.sum_congr rfl e, hUL, hUU, B.Ua, hR.U n hz]
    simp only [sum_const_zero, map_zero, smul_smul]
    module
  rw [hsum, hLX, hUX]
  obtain ⟨n, rfl⟩ : ∃ k, n = k + 1 := ⟨n - 1, by omega⟩
  have s1 : ∑ m ∈ Ico 1 (n + 1), ((n + 1 : ℕ) : ℂ) * (((n + 1 : ℕ) : ℂ) - m)
      = ((n : ℂ) + 1) * (n * (n + 1) / 2) := by
    rw [← sum_down]; push_cast; rfl
  rw [Finset.sum_Ico_succ_top (by omega), s1]
  have hI : Complex.I * Complex.I = -1 := Complex.I_mul_I
  push_cast
  match_scalars
  · linear_combination ((κ : ℂ) * ((n : ℂ) + 1) ^ 3) * hI
  · ring

/-- **Second order**: `aᵖₙ Q^q Qᵖ a^q₋ₙ φ`. -/
theorem second_order {φ : V} (h : Low O φ) (hR : Low O (O.R p φ))
    {Qp Qq : Module.End ℂ V} (hp : O.IsPush p Qp) (hq : O.IsPush q Qq) {n : ℕ} (hn : 1 ≤ n) :
    O.a p n (Qq (Qp (O.a q (-n) φ))) =
      (-((n : ℂ) ^ 2 * (n - 1)) + k * (n : ℂ) ^ 3) • φ := by
  have hz : (0 : ℤ) < n := by omega
  have hqp : q ≠ p := B.ne.symm
  set Y := Qp (O.a q (-n) φ) with hYdef
  have hYe := push_raise B h hp q hn
  rw [← hYdef] at hYe
  simp only [B.ne, ite_false, neg_zero, zero_smul, zero_add, add_zero, B.Ra] at hYe
  have hSl : ∀ i j l (r : ℤ), 0 ≤ r → O.a l r (O.S i j (-n) φ) = 0 := fun i j l r hr => by
    rw [← B.Sa, h.a l r hr, map_zero]
  have hap : ∀ r : ℤ, n ≤ r → O.a p r Y = 0 := by
    intro r hr
    have e : ∀ m ∈ Ico 1 n, O.a p r (((n : ℂ) / m) • O.a p (-m) (O.a q (m - n) φ)) = 0 := by
      intro m hm
      obtain ⟨h1, h2⟩ := Finset.mem_Ico.mp hm
      rw [map_smul, B.aa, B.aa p q, h.a p r (by omega), ite_eq_right (by omega : ¬ (p = p ∧ r + -(m : ℤ) = 0))]
      simp [B.ne]
    rw [hYe]
    simp only [map_add, map_sum]
    rw [Finset.sum_congr rfl e, map_smul, hSl _ _ _ r (by omega), B.aa, hR.a p r (by omega)]
    simp [B.ne]
  have haq : ∀ m : ℕ, 1 ≤ m → O.a q m Y =
      (if m < n then ((n : ℂ) * m / (n - m)) • O.a p (m - n) φ else 0) + (if m = n then (n : ℂ) else 0) • O.R p φ := by
    intro m hm
    have e : ∀ m' ∈ Ico 1 n, O.a q m (((n : ℂ) / m') • O.a p (-m') (O.a q (m' - n) φ))
        = if m' = n - m then ((n : ℂ) * m / (n - m)) • O.a p (m - n) φ else 0 := by
      intro m' hm'
      obtain ⟨h1, h2⟩ := Finset.mem_Ico.mp hm'
      have hm0 : (m' : ℂ) ≠ 0 := by exact_mod_cast (by omega : m' ≠ 0)
      have g := lower_raise B h q q m (n - m') (by omega)
      rw [map_smul, B.aa, show ((m' : ℤ) - n) = -((n : ℤ) - m') by ring, g,
        ite_eq_right (by simp [hqp] : ¬ (q = p ∧ (m : ℤ) + -m' = 0)), zero_smul, add_zero, map_smul]
      by_cases e : m' = n - m
      · have e1 : (m : ℤ) = n - m' := by omega
        have e2 : (-(m' : ℤ)) = m - n := by omega
        have e3 : (m' : ℂ) = n - m := by rw [e]; push_cast [Nat.cast_sub (by omega : m ≤ n)]; rfl
        rw [ite_eq_left ⟨rfl, e1⟩, ite_eq_left e, e2, e3, smul_smul]
        congr 1
        push_cast; ring
      · have e1 : ¬ (m : ℤ) = n - m' := by omega
        simp [e, e1]
    rw [hYe]
    simp only [map_add, map_sum]
    rw [Finset.sum_congr rfl e, map_smul, hSl _ _ _ m (by omega), Finset.sum_ite_eq' _ (n - m),
      B.aa, hR.a q m (by omega), map_zero, zero_add, smul_zero, add_zero]
    congr 1
    · by_cases e : m < n
      · rw [ite_eq_left e, ite_eq_left (Finset.mem_Ico.mpr ⟨by omega, by omega⟩)]
      · rw [ite_eq_right e, ite_eq_right (fun h' => by have := Finset.mem_Ico.mp h'; omega)]
    · by_cases e : m = n
      · simp [e]
      · rw [ite_eq_right e, ite_eq_right (by omega)]
  have haq' : ∀ r : ℤ, n < r → O.a q r Y = 0 := by
    intro r hr
    obtain ⟨m, rfl⟩ : ∃ m : ℕ, r = m := ⟨r.toNat, by omega⟩
    rw [haq m (by omega), ite_eq_right (by omega), ite_eq_right (by omega)]; simp
  rw [lower_push B hn hap haq' hq]
  simp only [hqp, ite_false, zero_smul, zero_add, add_zero]
  have hsum : ∑ m ∈ Ico 1 (n + 1), ((n : ℂ) / m) • O.a p (n - m) (O.a q m Y)
      = ((n : ℂ) ^ 2 * (n - 1)) • φ := by
    rw [Finset.sum_Ico_succ_top hn, haq n hn]
    have : O.a p ((n : ℤ) - n) (O.R p φ) = 0 := hR.a p _ (by omega)
    simp only [lt_irrefl, ite_false, ite_true, zero_add, map_smul, this, smul_zero, add_zero]
    have e : ∀ m ∈ Ico 1 n, ((n : ℂ) / m) • O.a p (n - m) (O.a q m Y) = ((n : ℂ) ^ 2) • φ := by
      intro m hm
      obtain ⟨h1, h2⟩ := Finset.mem_Ico.mp hm
      have hm0 : (m : ℂ) ≠ 0 := by exact_mod_cast (by omega : m ≠ 0)
      have hnm : (n : ℂ) - m ≠ 0 := by
        rw [sub_ne_zero]; exact_mod_cast (by omega : n ≠ m)
      have g := lower_raise B h p p (n - m) (n - m) (by omega)
      rw [haq m h1, ite_eq_left h2, ite_eq_right (by omega), zero_smul, add_zero, map_smul,
        show ((m : ℤ) - n) = -((n : ℤ) - m) by ring, g]
      simp only [and_self, ite_true, smul_smul]
      congr 1
      push_cast
      field_simp
    rw [Finset.sum_congr rfl e, Finset.sum_const, Nat.card_Ico, ← Nat.cast_smul_eq_nsmul ℂ, smul_smul,
      Nat.cast_sub hn]
    congr 1
    push_cast; ring
  have hSS : O.S q p n (O.S p q (-n) φ) = -((k : ℂ) * n) • φ := by
    rw [B.Santi p q, B.SS, h.S _ _ n hz, map_zero, add_neg_cancel]; simp
  have hSY : O.S q p n Y = -(Complex.I * n * (k * n)) • φ := by
    have e : ∀ m ∈ Ico 1 n, O.S q p n (((n : ℂ) / m) • O.a p (-m) (O.a q (m - n) φ)) = 0 := by
      intro m _
      rw [map_smul, B.Sa, B.Sa, h.S _ _ n hz]; simp
    rw [hYe]
    simp only [map_add, map_sum]
    rw [Finset.sum_congr rfl e, map_smul, hSS, B.Sa, hR.S _ _ n hz]
    simp only [sum_const_zero, map_zero, smul_smul]
    module
  rw [hsum, hSY]
  have hI : Complex.I * Complex.I = -1 := Complex.I_mul_I
  match_scalars
  linear_combination -((k : ℂ) * (n : ℂ) ^ 3) * hI

/-- **The bracket of two pushes of one side on its `n`-th vibration.** The `2 n²(n-1)` are the two finite
sums; the 12 is that of the local energy. The first power of `w`, the weight of the state, is kept. -/
theorem push_bracket {φ : V} (h : Low O φ) (hRp : Low O (O.R p φ)) (hRq : Low O (O.R q φ)) {w : ℂ}
    (hw : O.L 0 φ = w • φ) {Qp Qq : Module.End ℂ V} (hp : O.IsPush p Qp) (hq : O.IsPush q Qq)
    {n : ℕ} (hn : 1 ≤ n) :
    O.a p n (Qp (Qq (O.a q (-n) φ)) - Qq (Qp (O.a q (-n) φ))) =
      (2 * (n : ℂ) ^ 2 * (n - 1) - 2 * n * w - (c : ℂ) / 12 * ((n : ℂ) ^ 3 - n)
        - (k + κ) * (n : ℂ) ^ 3) • φ := by
  rw [map_sub, first_order B h hRq hw hp hq hn, second_order B h hRp hp hq hn]
  module

end

/-- An operator of the other side: it commutes with everything of this one. -/
structure Other (O : Modes ι V) (T : Module.End ℂ V) : Prop where
  a : ∀ i m v, T (O.a i m v) = O.a i m (T v)
  L : ∀ m v, T (O.L m v) = O.L m (T v)
  S : ∀ i j m v, T (O.S i j m v) = O.S i j m (T v)
  U : ∀ m v, T (O.U m v) = O.U m (T v)
  R : ∀ i v, T (O.R i v) = O.R i (T v)

omit [DecidableEq ι] in
/-- What belongs to the other side commutes with the push of this one. -/
theorem Other.push {O : Modes ι V} {T : Module.End ℂ V} (hT : Other O T) {i : ι} {Q : Module.End ℂ V}
    (hQ : O.IsPush i Q) (v : V) : T (Q v) = Q (T v) := by
  obtain ⟨N₁, h1⟩ := hQ v
  obtain ⟨N₂, h2⟩ := hQ (T v)
  rw [h1 _ (le_max_left N₁ N₂), h2 _ (le_max_right N₁ N₂)]
  simp only [Modes.term, map_add, map_sum, map_smul, map_sub, hT.a, hT.L, hT.S, hT.U, hT.R]

/-- **What the hand proof gives to the machine** (Lemmas 1 to 6 and row 9), for ONE side of the string, of
cost `a`, content `c` and levels `k`, `κ`. No equation between the four numbers is written here.

* `Qp`, `Qq`: the pushes of this side in the two directions of a plane; `Qp'`, `Qq'`: those of the other
  side. `J`, `J'`: the turns of the two sides in that plane.
* `relativity`: for every large `n` there is a string at rest, of square mass `M2`, whose half on this side is
  the `n`-th vibration on a lowest state; there the bracket of the two whole pushes is the turn, times the
  energy that the string really has. -/
structure Pushed (ι : Type) [Fintype ι] [DecidableEq ι] (a c k κ : ℝ) where
  V : Type
  [grp : AddCommGroup V]
  [mod : Module ℂ V]
  O : Modes ι V
  p : ι
  q : ι
  brackets : Brackets O p q c k κ
  Qp : Module.End ℂ V
  Qq : Module.End ℂ V
  Qp' : Module.End ℂ V
  Qq' : Module.End ℂ V
  J : Module.End ℂ V
  J' : Module.End ℂ V
  push_p : O.IsPush p Qp
  push_q : O.IsPush q Qq
  other_p : Other O Qp'
  other_q : Other O Qq'
  other_J : Other O J'
  turn_q : ∀ m v, J (O.a q m v) = O.a q m (J v) + O.a p m v
  turn_p : ∀ m v, J (O.a p m v) = O.a p m (J v) - O.a q m v
  relativity : ∃ n₀ : ℕ, ∀ n ≥ n₀, ∃ (φ : V) (w M2 : ℂ), φ ≠ 0 ∧ Low O φ ∧ Low O (O.R p φ) ∧
    Low O (O.R q φ) ∧ O.L 0 φ = w • φ ∧
    O.L 0 (O.a q (-n) φ) - (a : ℂ) • O.a q (-n) φ = (M2 / 4) • O.a q (-n) φ ∧
    (Qp + Qp') ((Qq + Qq') (O.a q (-n) φ)) - (Qq + Qq') ((Qp + Qp') (O.a q (-n) φ))
      = -(M2 / 2) • (J + J') (O.a q (-n) φ)

attribute [instance] Pushed.grp Pushed.mod

/-- **The equation of step 1, for every large vibration.** -/
theorem Pushed.equation {a c k κ : ℝ} (P : Pushed ι a c k κ) :
    ∃ n₀ : ℕ, ∀ n ≥ n₀, (c / 12 + k + κ - 2) * (n : ℝ) ^ 3 = (c / 12 - 2 * a) * n := by
  obtain ⟨n₀, H⟩ := P.relativity
  refine ⟨max n₀ 1, fun n hn => ?_⟩
  have hn1 : 1 ≤ n := le_trans (le_max_right _ _) hn
  obtain ⟨φ, w, M2, hφ, h, hRp, hRq, hw, hm, hc⟩ := H n (le_trans (le_max_left _ _) hn)
  have B := P.brackets
  have hn0 : (n : ℂ) ≠ 0 := by exact_mod_cast (by omega : n ≠ 0)
  have hz : (0 : ℤ) ≤ n := by omega
  -- the mass of the string
  have low : ∀ i, P.O.a i n (P.O.a P.q (-n) φ) = (if i = P.q then (n : ℂ) else 0) • φ := fun i => by
    rw [lower_raise B h i P.q n n hz]; simp
  have hM : M2 / 4 = w + n - a := by
    have e : P.O.L 0 (P.O.a P.q (-n) φ) = (w + n) • P.O.a P.q (-n) φ := by
      rw [B.La, hw, map_smul, zero_add]; push_cast; module
    have e2 : (w + n - a - M2 / 4) • P.O.a P.q (-n) φ = 0 := by
      rw [e] at hm; rw [sub_smul, sub_smul, hm, sub_self]
    have hv : P.O.a P.q (-n) φ ≠ 0 := by
      intro h0
      have := low P.q
      rw [h0, map_zero, ite_eq_left rfl] at this
      exact (smul_ne_zero hn0 hφ) this.symm
    have := (smul_eq_zero.mp e2).resolve_right hv
    linear_combination -this
  -- the other side does not enter
  have hpq : P.O.a P.p n (P.O.a P.q (-n) φ) = 0 := by rw [low]; simp [B.ne]
  have kill : ∀ T, Other P.O T → P.O.a P.p n (T (P.O.a P.q (-n) φ)) = 0 := fun T hT => by
    rw [← hT.a, hpq, map_zero]
  have kill2 : ∀ T T', Other P.O T → Other P.O T' →
      P.O.a P.p n (T (T' (P.O.a P.q (-n) φ))) = 0 := fun T T' hT hT' => by
    rw [← hT.a, kill T' hT', map_zero]
  have hJ : P.O.a P.p n (P.J (P.O.a P.q (-n) φ)) = (n : ℂ) • φ := by
    have e : P.O.a P.p n (P.J φ) = 0 := by
      have := P.turn_p n φ
      rw [h.a _ _ hz, h.a _ _ hz, map_zero, sub_zero] at this
      exact this.symm
    have e2 := lower_raise B h P.p P.p n n hz
    rw [P.turn_q, map_add, e2, B.aa, e, map_zero]
    simp [B.ne]
  have key := congrArg (P.O.a P.p n) hc
  simp only [LinearMap.add_apply, map_add, map_sub, map_smul] at key
  rw [kill2 _ _ P.other_p P.other_q, kill2 _ _ P.other_q P.other_p, kill _ P.other_J, hJ,
    P.other_p.push P.push_q, P.other_q.push P.push_p] at key
  have main := push_bracket B h hRp hRq hw P.push_p P.push_q hn1
  rw [map_sub] at main
  have key2 : P.O.a P.p n (P.Qp (P.Qq (P.O.a P.q (-n) φ))) - P.O.a P.p n (P.Qq (P.Qp (P.O.a P.q (-n) φ)))
      = (-(M2 / 2) * n) • φ := by
    rw [← smul_smul, ← add_zero ((n : ℂ) • φ), ← key]; module
  rw [main] at key2
  have e3 := sub_eq_zero.mpr key2
  rw [← sub_smul] at e3
  have e4 := (smul_eq_zero.mp e3).resolve_right hφ
  have e5 : ((c : ℂ) / 12 + k + κ - 2) * (n : ℂ) ^ 3 = ((c : ℂ) / 12 - 2 * a) * n := by
    linear_combination -e4 + 2 * (n : ℂ) * hM
  exact_mod_cast e5

/-- **Two vibrations are enough**, whichever they are: `x n³ = y n` says `x n² = y`; for two different `n`
the same `y` needs `x = 0`. -/
theorem two_values {x y : ℝ} {m n : ℕ} (hm : 1 ≤ m) (hmn : m < n) (h1 : x * (m : ℝ) ^ 3 = y * m)
    (h2 : x * (n : ℝ) ^ 3 = y * n) : x = 0 ∧ y = 0 := by
  have m0 : (0 : ℝ) < m := by exact_mod_cast hm
  have mn : (m : ℝ) < n := by exact_mod_cast hmn
  have e1 : x * (m : ℝ) ^ 2 = y := mul_right_cancel₀ m0.ne' (by linear_combination h1)
  have e2 : x * (n : ℝ) ^ 2 = y := mul_right_cancel₀ (m0.trans mn).ne' (by linear_combination h2)
  have : x * ((n - m) * (n + m)) = 0 := by linear_combination e2 - e1
  have hx : x = 0 := (mul_eq_zero.mp this).resolve_right
    (mul_pos (sub_pos.mpr mn) (add_pos (m0.trans mn) m0)).ne'
  exact ⟨hx, by rw [← e1, hx, zero_mul]⟩

/-- **Step 1**: content `= 24 ×` cost, and `2 ×` cost `+` levels `= 2`. -/
theorem Pushed.solved {a c k κ : ℝ} (P : Pushed ι a c k κ) : c = 24 * a ∧ 2 * a + k + κ = 2 := by
  obtain ⟨n₀, H⟩ := P.equation
  obtain ⟨h1, h2⟩ := two_values (m := n₀ + 1) (n := n₀ + 2) (by omega) (by omega)
    (H _ (by omega)) (H _ (by omega))
  constructor <;> linarith

end FourDStrings.CorePush
