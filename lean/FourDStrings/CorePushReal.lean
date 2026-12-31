import FourDStrings.CoreReal

/-!
# FourDStrings.CorePushReal — one side of 24 and one of 12, with all that `Pushed` asks

Author: opus-5.5-high (2026-12-31), `reports/core-lean4.md`. Continues `CoreReal.lean`.
-/

set_option linter.unusedSectionVars false

namespace FourDStrings.CoreReal

open Finset MvPolynomial FourDStrings.CoreFock FourDStrings.CorePush

variable {ι T E : Type} [Fintype ι] [DecidableEq ι] [Fintype T] [DecidableEq T] [Fintype E] [DecidableEq E]
variable (P : Shape ι T E)

/-! ### One quantum -/

theorem turn_one (i j : ι) {m : ℤ} (hm : 0 ≤ m) : turn P i j m 1 = 0 := by
  rw [turn_apply]; exact Finset.sum_eq_zero fun t _ => by rw [b_one _ hm, smul_zero]

theorem Q_one (i : ι) : Q P i 1 = 0 := by
  obtain ⟨N, h⟩ := Q_sum P i 1
  rw [h N le_rfl]
  refine Finset.sum_eq_zero fun m hm => ?_
  have hm := (Finset.mem_Icc.mp hm).1
  simp only [termL, LinearMap.add_apply, LinearMap.smul_apply, LinearMap.sub_apply, LinearMap.comp_apply,
    LinearMap.sum_apply]
  rw [ℓ_one (by omega : (0 : ℤ) < m)]
  simp only [b_one _ (by omega : (0 : ℤ) ≤ m), turn_one P _ _ (by omega : (0 : ℤ) ≤ m), map_zero, sub_zero,
    smul_zero, add_zero, Finset.sum_const_zero]

/-- What the own turn does to one quantum. -/
noncomputable def rot (i : ι) (e : E) (n : ℕ) : Fock E :=
  ∑ j, ((∑ t, if P.own t = e then (P.σ i j t : ℂ) else 0) • x (P.pos j) n
    + (if P.pos j = e then 1 else 0 : ℂ) • ∑ t, (P.σ i j t : ℂ) • x (P.own t) n)

theorem term_x (i : ι) (e : E) {m n : ℕ} (hm : 0 < m) (hn : 0 < n) : termL P i m (x e n) =
    (if m < n then ((n : ℂ) / m) • (x (P.pos i) m * x e (n - m)) else 0)
    + (if m = n then -((if P.pos i = e then 1 else 0 : ℂ) • ℓ (-n) 1) + (Complex.I * n) • rot P i e n
        else 0) := by
  have hm0 : (m : ℂ) ≠ 0 := by exact_mod_cast hm.ne'
  have hb : ∀ g, b g m (x e n) = (if g = e ∧ m = n then (m : ℂ) else 0) • (1 : Fock E) := by
    intro g
    have := b_mul g e m hn 1
    rw [mul_one, b_one g (by omega), mul_zero, zero_add] at this
    simpa using this
  have hℓ : ℓ m (x e n) = if m < n then (n : ℂ) • x e (n - m) else 0 := by
    have := ℓ_mul e m hn 1
    rw [mul_one, ℓ_one (by omega), mul_zero, zero_add] at this
    rw [this]
    by_cases h : m < n
    · rw [ite_eq_left h, x]; congr 3; omega
    · rw [ite_eq_right h, b_one _ (by omega), smul_zero]
  have hs : ∀ j, turn P i j m (x e n)
      = (if m = n then (n : ℂ) * ∑ t, (if P.own t = e then (P.σ i j t : ℂ) else 0) else 0) • (1 : Fock E) := by
    intro j
    rw [turn_apply]
    simp only [hb, smul_smul, ← Finset.sum_smul]
    congr 1
    by_cases h : m = n
    · simp only [h, and_true, ite_true, Finset.mul_sum]
      exact Finset.sum_congr rfl fun t _ => by split_ifs <;> ring
    · simp [h]
  simp only [termL, LinearMap.add_apply, LinearMap.smul_apply, LinearMap.sub_apply, LinearMap.comp_apply,
    LinearMap.sum_apply, hb, hs, hℓ, map_smul]
  have x1 : ∀ g, b g (-m) (1 : Fock E) = x g m := fun g => rfl
  have x2 : ∀ j, turn P i j (-m) (1 : Fock E) = ∑ t, (P.σ i j t : ℂ) • x (P.own t) m := fun j => by
    rw [turn_apply]; rfl
  simp only [x1, x2]
  by_cases h : m < n
  · have h' : m ≠ n := by omega
    simp only [h, h', and_false, ite_false, ite_true, zero_smul, sub_zero, add_zero,
      Finset.sum_const_zero, smul_zero, b_neg _ hm, smul_smul, mul_smul_comm]
    congr 1; ring
  · rw [ite_eq_right h, ite_eq_right h, map_zero, zero_add, zero_sub]
    by_cases h' : m = n
    · subst h'
      simp only [and_true, ite_true, rot, smul_neg, smul_smul, Finset.smul_sum]
      refine congrArg₂ (· + ·) (congrArg Neg.neg (congrArg (· • ℓ (-m) (1 : Fock E)) ?_)) ?_
      · split_ifs
        · field_simp
        · simp
      · refine Finset.sum_congr rfl fun j _ => ?_
        rw [smul_add, smul_add, smul_smul, smul_smul, Finset.smul_sum, Finset.smul_sum]
        refine congrArg₂ (· + ·) (congrArg (· • x (P.pos j) m) ?_) (Finset.sum_congr rfl fun t _ => ?_)
        · ring
        · rw [smul_smul, smul_smul]
          refine congrArg (· • x (P.own t) m) ?_
          split_ifs <;> ring
    · simp [h']

/-- The push on one quantum. -/
theorem Q_x (i : ι) (e : E) {n : ℕ} (hn : 0 < n) : Q P i (x e n) =
    ∑ m ∈ Ico 1 n, ((n : ℂ) / m) • (x (P.pos i) m * x e (n - m))
      - (if P.pos i = e then 1 else 0 : ℂ) • ℓ (-n) 1 + (Complex.I * n) • rot P i e n := by
  obtain ⟨N₀, h⟩ := Q_sum P i (x e n)
  rw [h (N₀ + n) (by omega), Finset.sum_congr rfl fun m hm => term_x P i e (Finset.mem_Icc.mp hm).1 hn,
    Finset.sum_add_distrib, Finset.sum_ite_eq' _ n, ite_eq_left (Finset.mem_Icc.mpr ⟨by omega, by omega⟩),
    ← Finset.sum_filter]
  have : (Icc 1 (N₀ + n)).filter (· < n) = Ico 1 n := by
    ext m; simp only [Finset.mem_filter, Finset.mem_Icc, Finset.mem_Ico]; omega
  rw [this]; module

/-- The local energy on the calm state: pairs of quanta. -/
theorem ℓ_calm (n : ℕ) : ℓ (-n) (1 : Fock E) = (1 / 2 : ℂ) • ∑ e : E, ∑ k ∈ antidiagonal n, x e k.1 * x e k.2 := by
  unfold ℓ
  rw [L_apply, finsum_eq_sum_of_support_subset (s := Finset.univ ×ˢ
    (Finset.range (n + 1)).map ⟨fun j : ℕ => -(j : ℤ), fun a b h => by simpa using h⟩)]
  · congr 1
    rw [Finset.sum_product]
    refine Finset.sum_congr rfl fun e _ => ?_
    rw [Finset.sum_map, Finset.Nat.sum_antidiagonal_eq_sum_range_succ_mk]
    refine Finset.sum_congr rfl fun j hj => ?_
    rw [Finset.mem_range] at hj
    change N 0 e (-n - -(j : ℤ)) (-(j : ℤ)) 1 = x e j * x e (n - j)
    have key : ∀ k l : ℕ, b e (-(k : ℤ)) (b e (-(l : ℤ)) 1) = x e k * x e l := by
      intro k l
      rcases Nat.eq_zero_or_pos k with rfl | hk
      · rw [x_zero, zero_mul]; unfold b; rw [Nat.cast_zero, neg_zero, a_zero]; simp
      · rw [b_neg e hk]; rfl
    have h1 : (-n - -(j : ℤ)) = -((n - j : ℕ) : ℤ) := by omega
    rw [h1]
    unfold N
    split_ifs with h
    · rw [mul_comm]; exact key (n - j) j
    · exact key j (n - j)
  · intro y hy
    simp only [Function.mem_support] at hy
    simp only [Finset.coe_product, Set.mem_prod, Finset.coe_univ, Set.mem_univ, true_and, Finset.mem_coe,
      Finset.mem_map, Finset.mem_range]
    have h1 : -(n : ℤ) ≤ y.2 ∧ y.2 ≤ 0 := by
      by_contra hc
      apply hy
      unfold N
      split_ifs with h' <;> rw [LinearMap.comp_apply, a_one 0 _ (by omega), map_zero]
    exact ⟨y.2.natAbs, by omega, show -((y.2.natAbs : ℕ) : ℤ) = y.2 by omega⟩

/-! ### Three quanta: an identity between formal series -/

open PowerSeries (mk coeff)

/-- Series whose coefficients are states. -/
abbrev Ser (E : Type) := PowerSeries (Fock E)

/-- A number as a series. -/
noncomputable def num (r : ℂ) : Ser E := PowerSeries.C (MvPolynomial.C r)
theorem coeff_num (r : ℂ) (F : Ser E) (n : ℕ) : coeff n (num r * F) = r • coeff n F := by
  rw [num, PowerSeries.coeff_C_mul, smul_eq_C_mul]
theorem num_mul (r s : ℂ) : (num (r * s) : Ser E) = num r * num s := by simp [num]
theorem num_neg (r : ℂ) : (num (-r) : Ser E) = -num r := by simp [num]
theorem num_add (r s : ℂ) : (num (r + s) : Ser E) = num r + num s := by simp [num]
theorem num_one : (num 1 : Ser E) = 1 := by simp [num]
theorem num_zero : (num 0 : Ser E) = 0 := by simp [num]
theorem num_sum {κ : Type} (s : Finset κ) (r : κ → ℂ) : (num (∑ k ∈ s, r k) : Ser E) = ∑ k ∈ s, num (r k) := by
  simp [num]

/-- `t d/dt`. -/
noncomputable def θ (F : Ser E) : Ser E := mk fun n => (n : ℂ) • coeff n F
theorem coeff_θ (F : Ser E) (n : ℕ) : coeff n (θ F) = (n : ℂ) • coeff n F := by simp [θ]
theorem θ_add (F G : Ser E) : θ (F + G) = θ F + θ G := by ext1 n; simp only [map_add, coeff_θ, smul_add]
theorem θ_sub (F G : Ser E) : θ (F - G) = θ F - θ G := by ext1 n; simp only [map_sub, coeff_θ, smul_sub]
theorem θ_neg (F : Ser E) : θ (-F) = -θ F := by ext1 n; simp only [map_neg, coeff_θ, smul_neg]
theorem θ_zero : θ (0 : Ser E) = 0 := by ext1 n; simp only [map_zero, coeff_θ, smul_zero]
theorem θ_sum {κ : Type} (s : Finset κ) (F : κ → Ser E) : θ (∑ k ∈ s, F k) = ∑ k ∈ s, θ (F k) := by
  ext1 n; simp only [map_sum, coeff_θ, Finset.smul_sum]
theorem θ_num (r : ℂ) (F : Ser E) : θ (num r * F) = num r * θ F := by
  ext1 n; rw [coeff_θ, coeff_num, coeff_num, coeff_θ, smul_smul, smul_smul, mul_comm]
theorem θ_c (r : ℂ) : θ (num r : Ser E) = 0 := by
  ext1 n
  rw [coeff_θ, num, PowerSeries.coeff_C, map_zero]
  split_ifs with h
  · simp [h]
  · exact smul_zero _
theorem θ_mul (F G : Ser E) : θ (F * G) = θ F * G + F * θ G := by
  ext1 n
  rw [coeff_θ, map_add, PowerSeries.coeff_mul, PowerSeries.coeff_mul, PowerSeries.coeff_mul, Finset.smul_sum,
    ← Finset.sum_add_distrib]
  refine Finset.sum_congr rfl fun k hk => ?_
  have : (n : ℂ) = k.1 + k.2 := by exact_mod_cast (Finset.mem_antidiagonal.mp hk).symm
  rw [coeff_θ, coeff_θ, this]; simp only [smul_eq_C_mul, map_add]; ring

/-- The push on many quanta when they do not see each other. -/
noncomputable def D (i : ι) : Derivation ℂ (Fock E) (Fock E) := mkDerivation ℂ fun k => Q P i (X k)

theorem D_x (i : ι) (e : E) (n : ℕ) : D P i (x e n) = Q P i (x e n) := by
  rcases Nat.eq_zero_or_pos n with rfl | h
  · rw [x_zero, map_zero, map_zero]
  · rw [x_pos e h, D, mkDerivation_X]

/-- The same on series. -/
noncomputable def Ds (i : ι) (F : Ser E) : Ser E := mk fun n => D P i (coeff n F)
theorem coeff_Ds (i : ι) (F : Ser E) (n : ℕ) : coeff n (Ds P i F) = D P i (coeff n F) := by simp [Ds]
theorem Ds_add (i : ι) (F G : Ser E) : Ds P i (F + G) = Ds P i F + Ds P i G := by
  ext1 n; simp only [map_add, coeff_Ds]
theorem Ds_sub (i : ι) (F G : Ser E) : Ds P i (F - G) = Ds P i F - Ds P i G := by
  ext1 n; simp only [map_sub, coeff_Ds]
theorem Ds_neg (i : ι) (F : Ser E) : Ds P i (-F) = -Ds P i F := by
  ext1 n; simp only [map_neg, coeff_Ds]
theorem Ds_sum {κ : Type} (i : ι) (s : Finset κ) (F : κ → Ser E) :
    Ds P i (∑ k ∈ s, F k) = ∑ k ∈ s, Ds P i (F k) := by
  ext1 n; simp only [map_sum, coeff_Ds]
theorem Ds_num (i : ι) (r : ℂ) (F : Ser E) : Ds P i (num r * F) = num r * Ds P i F := by
  ext1 n; rw [coeff_Ds, coeff_num, coeff_num, coeff_Ds, Derivation.map_smul]
theorem Ds_θ (i : ι) (F : Ser E) : Ds P i (θ F) = θ (Ds P i F) := by
  ext1 n; rw [coeff_Ds, coeff_θ, coeff_θ, coeff_Ds, Derivation.map_smul]
theorem Ds_mul (i : ι) (F G : Ser E) : Ds P i (F * G) = Ds P i F * G + F * Ds P i G := by
  ext1 n
  rw [coeff_Ds, map_add, PowerSeries.coeff_mul, PowerSeries.coeff_mul, PowerSeries.coeff_mul, map_sum,
    ← Finset.sum_add_distrib]
  refine Finset.sum_congr rfl fun k _ => ?_
  rw [Derivation.leibniz, coeff_Ds, coeff_Ds, smul_eq_mul, smul_eq_mul]; ring

/-- One free boson as a series. -/
noncomputable def Xs (e : E) : Ser E := mk (x e)
/-- The same, integrated. -/
noncomputable def Ys (e : E) : Ser E := mk fun n => (1 / (n : ℂ)) • x e n
/-- The local energy on the calm state. -/
noncomputable def Ts : Ser E := mk fun n => ℓ (-n) 1
/-- The own turn in the plane `i j`, on the calm state. -/
noncomputable def Bs (i j : ι) : Ser E := ∑ t, num (P.σ i j t) * Xs (P.own t)

theorem coeff_X (e : E) (n : ℕ) : coeff n (Xs e) = x e n := by simp [Xs]
theorem coeff_Y (e : E) (n : ℕ) : coeff n (Ys e) = (1 / (n : ℂ)) • x e n := by simp [Ys]

theorem θ_Y (e : E) : θ (Ys e) = Xs e := by
  ext1 n
  rw [coeff_θ, coeff_Y, coeff_X, smul_smul]
  rcases Nat.eq_zero_or_pos n with rfl | h
  · rw [x_zero, smul_zero]
  · rw [mul_one_div, div_self (by exact_mod_cast h.ne'), one_smul]

theorem Ts_eq : (Ts : Ser E) = num (1 / 2) * ∑ e, Xs e * Xs e := by
  ext1 n
  rw [coeff_num, map_sum, Ts, PowerSeries.coeff_mk, ℓ_calm]
  simp only [PowerSeries.coeff_mul, coeff_X]

theorem Bs_anti (i j : ι) : Bs P j i = -Bs P i j := by
  unfold Bs
  rw [← Finset.sum_neg_distrib]
  exact Finset.sum_congr rfl fun t _ => by rw [P.anti i j t]; push_cast; rw [num_neg]; ring

/-- The sum over pairs whose ends are not calm. -/
theorem pairs (F : ℕ → ℕ → Fock E) (n : ℕ) (h0 : F 0 n = 0) (hn : F n 0 = 0) :
    ∑ k ∈ antidiagonal n, F k.1 k.2 = ∑ m ∈ Ico 1 n, F m (n - m) := by
  rw [Finset.Nat.sum_antidiagonal_eq_sum_range_succ F]
  symm
  refine Finset.sum_subset (fun m hm => ?_) fun m hm hm' => ?_
  · simp only [Finset.mem_Ico, Finset.mem_range] at hm ⊢; omega
  · simp only [Finset.mem_Ico, Finset.mem_range] at hm hm'
    have : m = 0 ∨ m = n := by omega
    rcases this with rfl | rfl
    · exact h0
    · rw [Nat.sub_self]; exact hn

variable {P}

/-- `i` turns only with `j`. -/
def Only (P : Shape ι T E) (i j : ι) : Prop := ∀ l, l ≠ j → ∀ t, P.σ i l t = 0

theorem rot_only {i j : ι} (h : Only P i j) (e : E) (n : ℕ) : rot P i e n =
    (∑ t, if P.own t = e then (P.σ i j t : ℂ) else 0) • x (P.pos j) n
    + (if P.pos j = e then 1 else 0 : ℂ) • ∑ t, (P.σ i j t : ℂ) • x (P.own t) n := by
  unfold rot
  rw [Finset.sum_eq_single j]
  · intro l _ hl
    simp [h l hl]
  · exact fun h => absurd (Finset.mem_univ j) h

/-- The push of one boson, as a series. -/
theorem Ds_X {i j : ι} (h : Only P i j) (e : E) : Ds P i (Xs e) = θ (Ys (P.pos i) * Xs e)
    - (if P.pos i = e then Ts else 0)
    + num Complex.I * θ (num (∑ t, if P.own t = e then (P.σ i j t : ℂ) else 0) * Xs (P.pos j)
      + (if P.pos j = e then Bs P i j else 0)) := by
  ext1 n
  rw [coeff_Ds, coeff_X, D_x, map_add, map_sub, coeff_num, coeff_θ, coeff_θ, map_add, coeff_num, coeff_X,
    PowerSeries.coeff_mul]
  have hB : coeff n (if P.pos j = e then Bs P i j else 0)
      = (if P.pos j = e then 1 else 0 : ℂ) • ∑ t, (P.σ i j t : ℂ) • x (P.own t) n := by
    split_ifs
    · simp only [Bs, map_sum, coeff_num, coeff_X, one_smul]
    · simp
  have hT : coeff n (if P.pos i = e then Ts else 0) = (if P.pos i = e then 1 else 0 : ℂ) • ℓ (-n) (1 : Fock E) := by
    split_ifs
    · simp [Ts]
    · simp
  rw [hB, hT, ← rot_only h]
  rcases Nat.eq_zero_or_pos n with rfl | hn
  · have : ℓ (-(0 : ℕ)) (1 : Fock E) = 0 := by rw [ℓ_calm]; simp [x_zero]
    rw [x_zero, map_zero, this]; simp
  · rw [Q_x P i e hn, pairs (fun k l => coeff k (Ys (P.pos i)) * coeff l (Xs e)) n
      (by simp [coeff_Y, x_zero]) (by simp [coeff_X, x_zero]), smul_smul, Finset.smul_sum]
    refine congrArg₂ (· + ·) (congrArg₂ (· - ·) (Finset.sum_congr rfl fun m _ => ?_) rfl) rfl
    rw [coeff_Y, coeff_X, smul_mul_assoc, smul_smul]
    refine congrArg (· • (x (P.pos i) m * x e (n - m))) ?_
    ring

theorem num_own (s : T) (i j : ι) : (∑ t, if P.own t = P.own s then (P.σ i j t : ℂ) else 0) = P.σ i j s := by
  simp only [P.own_inj.eq_iff, Finset.sum_ite_eq', Finset.mem_univ, ite_true]
theorem num_pos (l i j : ι) : (∑ t, if P.own t = P.pos l then (P.σ i j t : ℂ) else 0) = 0 :=
  Finset.sum_eq_zero fun t _ => ite_eq_right fun h => P.ne l t h.symm

theorem Ds_self {i j : ι} (h : Only P i j) (hij : i ≠ j) :
    Ds P i (Xs (P.pos i)) = θ (Ys (P.pos i) * Xs (P.pos i)) - Ts := by
  rw [Ds_X h, num_pos, num_zero, ite_eq_left rfl, ite_eq_right (fun e => hij (P.pos_inj e).symm), zero_mul,
    add_zero, θ_zero, mul_zero, add_zero]

theorem Ds_other {i j : ι} (h : Only P i j) (hij : i ≠ j) :
    Ds P i (Xs (P.pos j)) = θ (Ys (P.pos i) * Xs (P.pos j)) + num Complex.I * θ (Bs P i j) := by
  rw [Ds_X h, num_pos, num_zero, ite_eq_left rfl, ite_eq_right (fun e => hij (P.pos_inj e)), zero_mul,
    zero_add, sub_zero]

theorem Ds_otherY {i j : ι} (h : Only P i j) (hij : i ≠ j) :
    Ds P i (Ys (P.pos j)) = Ys (P.pos i) * Xs (P.pos j) + num Complex.I * Bs P i j := by
  have key := Ds_other h hij
  rw [← θ_num, ← θ_add] at key
  ext1 n
  rcases Nat.eq_zero_or_pos n with rfl | hn
  · have h0 : ∀ e : E, PowerSeries.constantCoeff (Xs e) = 0 := fun e => by simp [Xs, x_zero]
    simp [coeff_Ds, coeff_Y, Bs, x_zero, map_sum, h0]
  · have := congrArg (coeff n) key
    rw [coeff_θ, coeff_Ds, coeff_X] at this
    rw [coeff_Ds, coeff_Y, Derivation.map_smul, this, smul_smul, one_div,
      inv_mul_cancel₀ (by exact_mod_cast hn.ne'), one_smul]

theorem Ds_B {i j : ι} (h : Only P i j) :
    Ds P i (Bs P i j) = θ (Ys (P.pos i) * Bs P i j) + num Complex.I * num (level P i j) * θ (Xs (P.pos j)) := by
  have e1 : ∀ t, Ds P i (num (P.σ i j t) * Xs (P.own t)) = θ (Ys (P.pos i) * (num (P.σ i j t) * Xs (P.own t)))
      + num Complex.I * num (P.σ i j t ^ 2 : ℝ) * θ (Xs (P.pos j)) := by
    intro t
    rw [Ds_num, Ds_X h, num_own, ite_eq_right (P.ne i t), ite_eq_right (P.ne j t), add_zero, sub_zero, θ_num,
      mul_left_comm (Ys _), θ_num, sq]
    push_cast; rw [num_mul]; ring
  rw [Bs, Ds_sum, Finset.sum_congr rfl fun t _ => e1 t, Finset.sum_add_distrib, Finset.mul_sum, θ_sum,
    ← Finset.sum_mul, ← Finset.mul_sum, ← num_sum]
  simp only [level]; push_cast; rfl

theorem half2 : (num (1 / 2) * 2 : Ser E) = 1 := by
  have : (2 : Ser E) = num 2 := by rw [show (2 : ℂ) = 1 + 1 by norm_num, num_add, num_one]; norm_num
  rw [this, ← num_mul]; norm_num [num_one]

theorem Ds_T {i j : ι} (h : Only P i j) (hij : i ≠ j) :
    Ds P i Ts = θ (Ys (P.pos i) * Ts) + num Complex.I * θ (Xs (P.pos j) * Bs P i j) := by
  have e0 : Ds P i Ts = ∑ e, Xs e * Ds P i (Xs e) := by
    rw [Ts_eq, Ds_num, Ds_sum, Finset.mul_sum]
    refine Finset.sum_congr rfl fun e _ => ?_
    rw [Ds_mul]; linear_combination (Xs e * Ds P i (Xs e)) * half2 (E := E)
  have e1 : θ (Ts : Ser E) = ∑ e, Xs e * θ (Xs e) := by
    rw [Ts_eq, θ_num, θ_sum, Finset.mul_sum]
    refine Finset.sum_congr rfl fun e _ => ?_
    rw [θ_mul]; linear_combination (Xs e * θ (Xs e)) * half2 (E := E)
  have e2 : (∑ e, Xs e * Xs e : Ser E) = 2 * Ts := by
    rw [Ts_eq]; linear_combination -(∑ e, Xs e * Xs e : Ser E) * half2 (E := E)
  have e3 : ∀ e, Xs e * Ds P i (Xs e) = Xs (P.pos i) * (Xs e * Xs e) + Ys (P.pos i) * (Xs e * θ (Xs e))
      - (if P.pos i = e then Xs e * Ts else 0)
      + num Complex.I * ((∑ t, if P.own t = e then num (P.σ i j t) * Xs e * θ (Xs (P.pos j)) else 0)
        + if P.pos j = e then Xs e * θ (Bs P i j) else 0) := by
    intro e
    rw [Ds_X h, θ_mul, θ_Y, θ_add, θ_num, num_sum]
    have a1 : (∑ t, if P.own t = e then num (P.σ i j t) * Xs e * θ (Xs (P.pos j)) else 0)
        = (∑ t, num (if P.own t = e then (P.σ i j t : ℂ) else 0)) * Xs e * θ (Xs (P.pos j)) := by
      rw [Finset.sum_mul, Finset.sum_mul]
      exact Finset.sum_congr rfl fun t _ => by split_ifs <;> simp [num_zero]
    rw [a1]
    split_ifs <;> (try simp only [θ_zero]) <;> ring
  rw [e0, Finset.sum_congr rfl fun e _ => e3 e, Finset.sum_add_distrib, Finset.sum_sub_distrib,
    Finset.sum_add_distrib, ← Finset.mul_sum, ← Finset.mul_sum, ← Finset.mul_sum, e2, ← e1,
    Finset.sum_add_distrib, Finset.sum_comm, θ_mul, θ_Y, θ_mul]
  simp only [Finset.sum_ite_eq, Finset.mem_univ, ite_true]
  rw [← Finset.sum_mul]
  change _ + num Complex.I * (Bs P i j * _ + _) = _
  ring

/-- **The part with three and with two quanta cancels.** What is left is the level of the own turn. -/
theorem tree {p q : ι} (hpq : p ≠ q) (hp : Only P p q) (hq : Only P q p) :
    Ds P p (Ds P q (Xs (P.pos q))) - Ds P q (Ds P p (Xs (P.pos q)))
      = -(num (level P p q) * θ (θ (Xs (P.pos p)))) := by
  have hI : (num Complex.I * num Complex.I : Ser E) = -1 := by
    rw [← num_mul, Complex.I_mul_I, num_neg, num_one]
  have hk : level P q p = level P p q := by
    unfold level; exact Finset.sum_congr rfl fun t _ => by rw [P.anti p q t, neg_sq]
  have hB := Bs_anti P p q
  have b1 := Ds_B hq
  rw [hB, hk, Ds_neg, mul_neg, θ_neg] at b1
  have b2 : Ds P q (Bs P p q) = θ (Ys (P.pos q) * Bs P p q)
      - num Complex.I * num (level P p q) * θ (Xs (P.pos p)) := by linear_combination -b1
  rw [Ds_self hq hpq.symm, Ds_other hp hpq, Ds_sub, Ds_add, Ds_θ, Ds_θ, Ds_mul, Ds_mul, Ds_num, Ds_θ, b2,
    Ds_otherY hp hpq, Ds_other hp hpq, Ds_T hp hpq, Ds_otherY hq hpq.symm, Ds_self hq hpq.symm, hB]
  have e : ∀ F : Ser E, num Complex.I * num (level P p q) * F = num Complex.I * (num (level P p q) * F) :=
    fun F => by ring
  rw [e]
  simp only [θ_add, θ_sub, θ_mul, θ_c, θ_neg, θ_Y, mul_neg]
  linear_combination (num (level P p q) * θ (θ (Xs (P.pos p)))) * hI

end FourDStrings.CoreReal
