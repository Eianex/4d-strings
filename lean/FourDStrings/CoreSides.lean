import FourDStrings.CorePushReal

/-!
# FourDStrings.CoreSides — a side of 24 and a side of 12 exist

Author: opus-5.5-high (2026-12-31), `reports/core-lean4.md`.

`closes`: the two pushes on the vibration `n` of the calm state, in the two orders. `pushed`: everything that
`CorePush.Pushed` asks, for any numbers with content `= 24 ×` cost and `2 ×` cost `+` level `= 2`.
-/

set_option linter.unusedSectionVars false

namespace FourDStrings.CoreReal

open Finset MvPolynomial FourDStrings.CoreFock FourDStrings.CorePush

variable {ι T E : Type} [Fintype ι] [DecidableEq ι] [Fintype T] [DecidableEq T] [Fintype E] [DecidableEq E]
variable {P : Shape ι T E}

theorem sum_lin (n : ℕ) (hn : 0 < n) : ∑ m ∈ Ico 1 n, ((n - m : ℕ) : ℂ) = n * (n - 1) / 2 := by
  obtain ⟨n, rfl⟩ : ∃ k, n = k + 1 := ⟨n - 1, by omega⟩
  have := sum_down n 1
  simp only [one_mul] at this
  rw [Finset.sum_congr rfl (g := fun m : ℕ => ((n : ℂ) + 1 - m)) fun m hm => by
    rw [Finset.mem_Ico] at hm; rw [Nat.cast_sub (by omega)]; push_cast; ring, this]
  push_cast; ring

theorem sum_quad (n : ℕ) : ∑ m ∈ Ico 1 n, (m : ℂ) * ((n - m : ℕ) : ℂ) = ((n : ℂ) ^ 3 - n) / 6 := by
  rw [← sum_cubic]
  have e1 : ∀ m ∈ Ico 1 n, (m : ℂ) * ((n - m : ℕ) : ℂ) = (m : ℂ) * ((n : ℂ) - m) := fun m hm => by
    rw [Finset.mem_Ico] at hm; rw [Nat.cast_sub (by omega)]
  rw [Finset.sum_congr rfl e1]
  refine Finset.sum_subset (fun m hm => ?_) fun m hm hm' => ?_
  · simp only [Finset.mem_Ico, Finset.mem_range] at hm ⊢; omega
  · simp only [Finset.mem_Ico, Finset.mem_range] at hm hm'
    have : m = 0 ∨ m = n := by omega
    rcases this with rfl | rfl <;> simp

/-- One quantum out of two. -/
noncomputable def lin (P : Shape ι T E) (i : ι) (e f : E) (r s : ℕ) : Fock E :=
  (if e = f then (r : ℂ) * s / (r + s) else 0) • x (P.pos i) (r + s)
    - (if P.pos i = e then (s : ℂ) else 0) • x f (r + s) - (if P.pos i = f then (r : ℂ) else 0) • x e (r + s)

theorem Q_two (i : ι) (e f : E) {r s : ℕ} (hr : 0 < r) (hs : 0 < s) :
    Q P i (x e r * x f s) = D P i (x e r * x f s) + lin P i e f r s := by
  have h := dd_Q P i e f hr hs 1
  unfold dd at h
  simp only [mul_one, Q_one, mul_zero, add_zero] at h
  rw [Derivation.leibniz, D_x, D_x, smul_eq_mul, smul_eq_mul, lin, ← h]; ring

theorem Q_pairs (i : ι) (e f : E) (n : ℕ) (c : ℕ → ℂ) :
    Q P i (∑ m ∈ Ico 1 n, c m • (x e m * x f (n - m)))
      = D P i (∑ m ∈ Ico 1 n, c m • (x e m * x f (n - m))) + ∑ m ∈ Ico 1 n, c m • lin P i e f m (n - m) := by
  rw [map_sum, map_sum, ← Finset.sum_add_distrib]
  refine Finset.sum_congr rfl fun m hm => ?_
  rw [Finset.mem_Ico] at hm
  rw [map_smul, Derivation.map_smul, Q_two i e f (by omega) (by omega), smul_add]

theorem ℓ_pairs (n : ℕ) : ℓ (-n) (1 : Fock E)
    = (1 / 2 : ℂ) • ∑ e : E, ∑ m ∈ Ico 1 n, (1 : ℂ) • (x e m * x e (n - m)) := by
  rw [ℓ_calm]
  congr 1
  refine Finset.sum_congr rfl fun e _ => ?_
  rw [pairs (fun k l => x e k * x e l) n (by simp [x_zero]) (by simp [x_zero])]
  exact Finset.sum_congr rfl fun m _ => (one_smul _ _).symm

theorem Q_rot {i j : ι} (h : Only P i j) (l : ι) (n : ℕ) :
    Q P l (rot P i (P.pos j) n) = D P l (rot P i (P.pos j) n) := by
  rw [rot_only h]
  simp only [map_add, map_smul, map_sum, Derivation.map_smul, D_x]

/-- **The bracket of the two pushes on one quantum**, whole. -/
theorem closes {p q : ι} (hpq : p ≠ q) (hp : Only P p q) (hq : Only P q p) {n : ℕ} (hn : 0 < n) :
    Q P p (Q P q (x (P.pos q) n)) - Q P q (Q P p (x (P.pos q) n))
      = (2 * n * (n - 1) - Fintype.card E * ((n : ℂ) ^ 2 - 1) / 12 - level P p q * (n : ℂ) ^ 2)
        • x (P.pos p) n := by
  have hn0 : (n : ℂ) ≠ 0 := by exact_mod_cast hn.ne'
  have npq : P.pos p ≠ P.pos q := fun h => hpq (P.pos_inj h)
  have add_n : ∀ m ∈ Ico 1 n, m + (n - m) = n := fun m hm => by rw [Finset.mem_Ico] at hm; omega
  -- three quanta
  have t := congrArg (PowerSeries.coeff n) (tree hpq hp hq)
  simp only [map_sub, map_neg, coeff_Ds, coeff_X, coeff_num, coeff_θ, D_x, smul_smul] at t
  -- `Q^q` on the quantum
  have a1 : Q P q (x (P.pos q) n) = ∑ m ∈ Ico 1 n, ((n : ℂ) / m) • (x (P.pos q) m * x (P.pos q) (n - m))
      - ℓ (-n) 1 := by
    rw [Q_x P q _ hn, ite_eq_left rfl, one_smul, rot_only hq, num_pos, ite_eq_right npq]
    simp
  have a2 : Q P p (x (P.pos q) n) = ∑ m ∈ Ico 1 n, ((n : ℂ) / m) • (x (P.pos p) m * x (P.pos q) (n - m))
      + (Complex.I * n) • rot P p (P.pos q) n := by
    rw [Q_x P p _ hn, ite_eq_right npq, zero_smul, sub_zero]
  -- the single quantum of `Q^p Q^q`
  have l1 : ∑ m ∈ Ico 1 n, ((n : ℂ) / m) • lin P p (P.pos q) (P.pos q) m (n - m)
      = ((n : ℂ) * (n - 1) / 2) • x (P.pos p) n := by
    rw [← sum_lin n hn, Finset.sum_smul]
    refine Finset.sum_congr rfl fun m hm => ?_
    have hm0 : (m : ℂ) ≠ 0 := by rw [Finset.mem_Ico] at hm; exact_mod_cast (by omega : m ≠ 0)
    have h2 : (m : ℂ) + ((n - m : ℕ) : ℂ) = n := by exact_mod_cast add_n m hm
    rw [lin, add_n m hm, h2]
    simp only [npq, ite_true, ite_false, zero_smul, sub_zero, smul_smul]
    congr 1; field_simp
  have l2 : ∀ e, ∑ m ∈ Ico 1 n, (1 : ℂ) • lin P p e e m (n - m)
      = (((n : ℂ) ^ 2 - 1) / 6) • x (P.pos p) n
        - (if P.pos p = e then ((n : ℂ) * (n - 1)) • x (P.pos p) n else 0) := by
    intro e
    have : ∀ m ∈ Ico 1 n, (1 : ℂ) • lin P p e e m (n - m) = ((m : ℂ) * ((n - m : ℕ) : ℂ) / n) • x (P.pos p) n
        - (if P.pos p = e then (n : ℂ) • x (P.pos p) n else 0) := by
      intro m hm
      have h2 : (m : ℂ) + ((n - m : ℕ) : ℂ) = n := by exact_mod_cast add_n m hm
      rw [lin, add_n m hm, ite_eq_left rfl, h2, one_smul]
      split_ifs with h
      · rw [← h, sub_sub, ← add_smul, add_comm _ (m : ℂ), h2]
      · simp
    rw [Finset.sum_congr rfl this, Finset.sum_sub_distrib, ← Finset.sum_smul, ← Finset.sum_div, sum_quad,
      Finset.sum_const, Nat.card_Ico]
    congr 1
    · congr 1; field_simp
    · split_ifs
      · rw [← Nat.cast_smul_eq_nsmul ℂ, smul_smul, Nat.cast_sub hn]; congr 1; push_cast; ring
      · simp
  have b1 : Q P p (Q P q (x (P.pos q) n)) = D P p (Q P q (x (P.pos q) n))
      + ((n : ℂ) * (n - 1) - Fintype.card E * ((n : ℂ) ^ 2 - 1) / 12) • x (P.pos p) n := by
    have hℓ : Q P p (ℓ (-n) 1) = D P p (ℓ (-n) 1) + (1 / 2 : ℂ) • ((Fintype.card E : ℂ) •
        (((n : ℂ) ^ 2 - 1) / 6) • x (P.pos p) n - ((n : ℂ) * (n - 1)) • x (P.pos p) n) := by
      rw [ℓ_pairs, map_smul, Derivation.map_smul, map_sum, map_sum,
        Finset.sum_congr rfl fun e _ => Q_pairs p e e n fun _ => 1, Finset.sum_add_distrib,
        Finset.sum_congr rfl fun e _ => l2 e, Finset.sum_sub_distrib, Finset.sum_const, Finset.card_univ,
        ← Nat.cast_smul_eq_nsmul ℂ, Finset.sum_ite_eq, ite_eq_left (Finset.mem_univ _), smul_add]
    rw [a1, map_sub, map_sub, Q_pairs, l1, hℓ]
    module
  -- the single quantum of `Q^q Q^p`
  have l3 : ∑ m ∈ Ico 1 n, ((n : ℂ) / m) • lin P q (P.pos p) (P.pos q) m (n - m)
      = -((n : ℂ) * (n - 1)) • x (P.pos p) n := by
    have : ∀ m ∈ Ico 1 n, ((n : ℂ) / m) • lin P q (P.pos p) (P.pos q) m (n - m)
        = -((n : ℂ) • x (P.pos p) n) := by
      intro m hm
      have hm0 : (m : ℂ) ≠ 0 := by rw [Finset.mem_Ico] at hm; exact_mod_cast (by omega : m ≠ 0)
      rw [lin, add_n m hm]
      simp only [npq, npq.symm, ite_true, ite_false, zero_smul, sub_zero, zero_sub, smul_neg, smul_smul]
      rw [div_mul_cancel₀ _ hm0]
    rw [Finset.sum_congr rfl this, Finset.sum_const, Nat.card_Ico, ← Nat.cast_smul_eq_nsmul ℂ, smul_neg, smul_smul,
      Nat.cast_sub hn, neg_smul]
    congr 2; push_cast; ring
  have b2 : Q P q (Q P p (x (P.pos q) n)) = D P q (Q P p (x (P.pos q) n))
      - ((n : ℂ) * (n - 1)) • x (P.pos p) n := by
    rw [a2, map_add, map_add, Q_pairs, l3, map_smul, Derivation.map_smul, Q_rot hp]; module
  rw [b1, b2]
  have : D P p (Q P q (x (P.pos q) n)) = D P q (Q P p (x (P.pos q) n))
      - ((level P p q : ℂ) * (n * n)) • x (P.pos p) n := by
    rw [sub_eq_iff_eq_add.mp t]; module
  rw [this]; module

/-! ## The turn of the vibrations -/

/-- The turn in the plane `p q`: it takes `q` to `p` and `p` to `-q`. -/
noncomputable def J (P : Shape ι T E) (p q : ι) : Derivation ℂ (Fock E) (Fock E) :=
  mkDerivation ℂ fun k => if k.1 = P.pos q then X (P.pos p, k.2) else if k.1 = P.pos p then -X (P.pos q, k.2) else 0

theorem J_a {p q : ι} (hpq : p ≠ q) (m : ℤ) (v : Fock E) :
    J P p q (b (P.pos q) m v) = b (P.pos q) m (J P p q v) + b (P.pos p) m v ∧
    J P p q (b (P.pos p) m v) = b (P.pos p) m (J P p q v) - b (P.pos q) m v := by
  have npq : P.pos p ≠ P.pos q := fun h => hpq (P.pos_inj h)
  unfold b
  rcases lt_trichotomy m 0 with h | rfl | h
  · simp only [a_neg 0 _ h, Derivation.leibniz, smul_eq_mul]
    constructor
    · rw [J, mkDerivation_X, ite_eq_left rfl]; ring
    · rw [J, mkDerivation_X, ite_eq_right npq, ite_eq_left rfl]; ring
  · simp only [a_zero]; simp
  · simp only [a_pos 0 _ h, Derivation.map_smul]
    have key : ∀ k : ℕ, ∀ v : Fock E,
        J P p q (pderiv (P.pos q, k) v) = pderiv (P.pos q, k) (J P p q v) + pderiv (P.pos p, k) v ∧
        J P p q (pderiv (P.pos p, k) v) = pderiv (P.pos p, k) (J P p q v) - pderiv (P.pos q, k) v := by
      intro k v
      have c1 : ⁅J P p q, (pderiv (P.pos q, k) : Derivation ℂ (Fock E) (Fock E))⁆ = pderiv (P.pos p, k) := by
        apply MvPolynomial.derivation_ext
        rintro ⟨e, l⟩
        rw [Derivation.commutator_apply, pderiv_X', pderiv_X', J, mkDerivation_X]
        have h0 : mkDerivation ℂ (fun k : E × ℕ => if k.1 = P.pos q then (X (P.pos p, k.2) : Fock E)
          else if k.1 = P.pos p then -X (P.pos q, k.2) else 0) (if (P.pos q, k) = (e, l) then 1 else 0) = 0 := by
          split_ifs <;> simp
        rw [h0]
        simp only [Prod.mk.injEq]
        by_cases e1 : e = P.pos q
        · subst e1; simp only [pderiv_X', Prod.mk.injEq, npq, npq.symm, ite_true, ite_false, true_and, false_and, sub_zero, zero_sub, neg_zero]
        · by_cases e2 : e = P.pos p
          · subst e2; simp only [pderiv_X', map_neg, Prod.mk.injEq, npq, npq.symm, ite_true, ite_false, true_and, false_and, zero_sub, neg_neg]
          · simp [e1, e2, Ne.symm e2]
      have c2 : ⁅J P p q, (pderiv (P.pos p, k) : Derivation ℂ (Fock E) (Fock E))⁆ = -pderiv (P.pos q, k) := by
        apply MvPolynomial.derivation_ext
        rintro ⟨e, l⟩
        rw [Derivation.commutator_apply, neg_apply, pderiv_X', pderiv_X', J, mkDerivation_X]
        have h0 : mkDerivation ℂ (fun k : E × ℕ => if k.1 = P.pos q then (X (P.pos p, k.2) : Fock E)
          else if k.1 = P.pos p then -X (P.pos q, k.2) else 0) (if (P.pos p, k) = (e, l) then 1 else 0) = 0 := by
          split_ifs <;> simp
        rw [h0]
        simp only [Prod.mk.injEq]
        by_cases e1 : e = P.pos q
        · subst e1; simp only [pderiv_X', Prod.mk.injEq, npq, npq.symm, ite_true, ite_false, true_and, false_and, zero_sub]
        · by_cases e2 : e = P.pos p
          · subst e2; simp only [pderiv_X', map_neg, Prod.mk.injEq, npq, npq.symm, ite_true, ite_false, true_and, false_and, sub_zero, neg_zero]
          · simp [e1, e2, Ne.symm e1]
      have d1 := congrArg (fun F : Derivation ℂ (Fock E) (Fock E) => F v) c1
      have d2 := congrArg (fun F : Derivation ℂ (Fock E) (Fock E) => F v) c2
      simp only [Derivation.commutator_apply, neg_apply] at d1 d2
      exact ⟨by linear_combination d1, by linear_combination d2⟩
    obtain ⟨k1, k2⟩ := key (m.toNat - 1) v
    exact ⟨by rw [k1, smul_add], by rw [k2, smul_sub]⟩

/-! ## The realisation -/

/-- **`Pushed` is not empty.** For every list of free bosons whose content `c` and own turn `k` obey
`c = 24 a` and `2a + k = 2`, all the operators, brackets, pushes and the bracket of the two pushes that
`Pushed` asks are here. -/
noncomputable def pushed (P : Shape ι T E) {p q : ι} (hpq : p ≠ q) (hp : Only P p q) (hq : Only P q p) {a : ℝ}
    (hc : (Fintype.card E : ℝ) = 24 * a) (hk : 2 * a + level P p q = 2) :
    Pushed ι a (Fintype.card E) (level P p q) 0 where
  V := Fock E
  O := ops P
  p := p
  q := q
  brackets := brackets P hpq
  Qp := Q P p
  Qq := Q P q
  Qp' := 0
  Qq' := 0
  J := (J P p q).toLinearMap
  J' := 0
  push_p := isPush P p
  push_q := isPush P q
  other_p := by constructor <;> intros <;> simp
  other_q := by constructor <;> intros <;> simp
  other_J := by constructor <;> intros <;> simp
  turn_q m v := (J_a hpq m v).1
  turn_p m v := (J_a hpq m v).2
  relativity := by
    refine ⟨1, fun n hn => ⟨1, 0, 4 * (n - a), one_ne_zero, low_one P, low_zero P, low_zero P, ?_, ?_, ?_⟩⟩
    · change CoreFock.L 0 0 1 = _
      rw [L_zero_one]; simp [h₀]
    · change ℓ 0 (b (P.pos q) (-n) 1) - _ = _
      have : ℓ 0 (1 : Fock E) = 0 := by unfold ℓ; rw [L_zero_one]; simp [h₀]
      rw [ℓb, this, map_zero, zero_add]
      change _ - (a : ℂ) • b (P.pos q) (-n) 1 = _ • b (P.pos q) (-n) 1
      push_cast; module
    · have h := closes (P := P) hpq hp hq hn
      have j := (J_a (P := P) hpq (-n) 1).1
      rw [Derivation.map_one_eq_zero, map_zero, zero_add] at j
      change (Q P p + 0) ((Q P q + 0) (x (P.pos q) n)) - (Q P q + 0) ((Q P p + 0) (x (P.pos q) n))
        = _ • ((J P p q).toLinearMap + 0) (b (P.pos q) (-n) 1)
      simp only [add_zero]
      rw [h]
      change _ = _ • J P p q (b (P.pos q) (-n) 1)
      rw [j]
      change _ = _ • x (P.pos p) n
      congr 1
      have h1 : (Fintype.card E : ℂ) = 24 * a := by exact_mod_cast hc
      have h2 : (level P p q : ℂ) = 2 - 2 * a := by
        have : level P p q = 2 - 2 * a := by linarith
        rw [this]; push_cast; ring
      rw [h1, h2]; ring

end FourDStrings.CoreReal
