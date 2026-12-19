import FourDStrings.Math.OneStar

/-!
# The entropy (Gibbs) bound for the permanent, and Alpöge's `star` for a square integer matrix

Math branch, part 5 of the one-definition notes (`notes/math/one-definition-part5.md`, issue #191).

For a nonnegative square matrix `a` with `perm a > 0`, let `p(σ) = Π_c a (σ c) c / perm a` be the
Gibbs law on permutations and `w r c = P(σ c = r)` its marginal. Then `w` is doubly stochastic,
supported on `a ≠ 0`, and (`log_permanent_le_entropy`)

    log perm a ≤ Σ_{r,c} (w_rc log a_rc − w_rc log w_rc).

Proof: the right side equals `E_p[Σ_c log a (σ c) c − Σ_c log w (σ c) c] = log perm a + KL(p ‖ q)`
with `q(σ) = Π_c w (σ c) c`, and `KL(p ‖ q) ≥ 0` because `Σ_σ q(σ) ≤ Π_c Σ_r w r c = 1`
(Gibbs' inequality from `log x ≤ x − 1`). This is the entropy-subadditivity step `H(σ) ≤ Σ_c H(σ c)`
in disguise. So `log perm a ≤ G(a)`, the maximum of the right side over transport plans.

With `one_star` this gives `alpoge_star_square`: the right-hand side of Alpöge's `star`
(`w988133`, with `ε = 0`) for a square integer matrix with nonzero determinant.

Status: `formal` (no `sorry`).
-/

namespace FourDStrings.Math.Entropy

open Matrix Finset Equiv

variable {ι : Type*} [Fintype ι] [DecidableEq ι]

/-- The marginal matrix of a law `p` on permutations: `w r c = P(σ c = r)`. -/
def marginal (p : Perm ι → ℝ) : Matrix ι ι ℝ := fun r c => ∑ σ, if σ c = r then p σ else 0

lemma sum_marginal_mul (p : Perm ι → ℝ) (f : ι → ι → ℝ) :
    ∑ r, ∑ c, marginal p r c * f r c = ∑ σ, p σ * ∑ c, f (σ c) c := by
  have h1 : ∀ r c, marginal p r c * f r c = ∑ σ, if σ c = r then p σ * f r c else 0 := by
    intro r c
    simp only [marginal, Finset.sum_mul, ite_mul, zero_mul]
  simp_rw [h1, Finset.mul_sum]
  rw [Finset.sum_comm (s := (univ : Finset ι)) (t := (univ : Finset ι))]
  calc ∑ c, ∑ r, ∑ σ : Perm ι, (if σ c = r then p σ * f r c else 0)
      = ∑ c, ∑ σ : Perm ι, ∑ r, (if σ c = r then p σ * f r c else 0) :=
        Finset.sum_congr rfl fun c _ => Finset.sum_comm
    _ = ∑ c, ∑ σ : Perm ι, p σ * f (σ c) c := by
        refine Finset.sum_congr rfl fun c _ => Finset.sum_congr rfl fun σ _ => ?_
        rw [Finset.sum_ite_eq]; simp
    _ = ∑ σ : Perm ι, ∑ c, p σ * f (σ c) c := Finset.sum_comm

lemma marginal_row (p : Perm ι → ℝ) (r : ι) : ∑ c, marginal p r c = ∑ σ, p σ := by
  simp only [marginal]
  rw [Finset.sum_comm]
  refine Finset.sum_congr rfl fun σ _ => ?_
  simp_rw [← Equiv.eq_symm_apply]
  simp

lemma marginal_col (p : Perm ι → ℝ) (c : ι) : ∑ r, marginal p r c = ∑ σ, p σ := by
  simp only [marginal]
  rw [Finset.sum_comm]
  refine Finset.sum_congr rfl fun σ _ => ?_
  rw [Finset.sum_ite_eq]
  simp

/-- Permanents with nonnegative entries are at most the product of the column sums. -/
lemma sum_perm_prod_le (w : Matrix ι ι ℝ) (hw : ∀ i j, 0 ≤ w i j) :
    ∑ σ : Perm ι, ∏ c, w (σ c) c ≤ ∏ c, ∑ r, w r c := by
  rw [Fintype.prod_sum (fun c r => w r c)]
  have hinj : Function.Injective (fun σ : Perm ι => (⇑σ : ι → ι)) := DFunLike.coe_injective
  calc ∑ σ : Perm ι, ∏ c, w (σ c) c
      = ∑ f ∈ (univ : Finset (Perm ι)).map ⟨_, hinj⟩, ∏ c, w (f c) c := by
        rw [Finset.sum_map]; rfl
    _ ≤ ∑ f : ι → ι, ∏ c, w (f c) c :=
        Finset.sum_le_sum_of_subset_of_nonneg (Finset.subset_univ _)
          fun f _ _ => Finset.prod_nonneg fun c _ => hw _ _

/-- **Gibbs / entropy bound for the permanent.** For a nonnegative square matrix `a` with
`perm a > 0`, the marginal `w` of the Gibbs law `p(σ) = Π_c a (σ c) c / perm a` is doubly
stochastic, supported on `a ≠ 0`, and
`log perm a ≤ Σ_{r,c} (w log a − w log w)`.
Hence `log perm a ≤ G(a)`, the maximum of the right side over such `w`. -/
theorem log_permanent_le_entropy (a : Matrix ι ι ℝ) (ha : ∀ i j, 0 ≤ a i j)
    (hP : 0 < a.permanent) :
    ∃ w : Matrix ι ι ℝ, (∀ i j, 0 ≤ w i j) ∧ (∀ i, ∑ j, w i j = 1) ∧ (∀ j, ∑ i, w i j = 1) ∧
      (∀ i j, w i j ≠ 0 → a i j ≠ 0) ∧
      Real.log a.permanent ≤ ∑ i, ∑ j, (w i j * Real.log (a i j) - w i j * Real.log (w i j)) := by
  set P := a.permanent with hPdef
  set p : Perm ι → ℝ := fun σ => (∏ c, a (σ c) c) / P with hp
  have hp0 : ∀ σ, 0 ≤ p σ := fun σ =>
    div_nonneg (Finset.prod_nonneg fun c _ => ha _ _) hP.le
  have hp1 : ∑ σ, p σ = 1 := by
    simp only [hp, ← Finset.sum_div]
    rw [hPdef, Matrix.permanent]
    exact div_self hP.ne'
  set w := marginal p with hw
  have hw0 : ∀ i j, 0 ≤ w i j := fun i j =>
    Finset.sum_nonneg fun σ _ => by split_ifs <;> simp [hp0]
  have hcol : ∀ j, ∑ i, w i j = 1 := fun j => by rw [hw, marginal_col, hp1]
  have hrow : ∀ i, ∑ j, w i j = 1 := fun i => by rw [hw, marginal_row, hp1]
  -- a positive Gibbs weight forces positive entries and positive marginals along `σ`
  have hpos_a : ∀ σ, 0 < p σ → ∀ c, 0 < a (σ c) c := by
    intro σ hσ c
    have hprod : 0 < ∏ c, a (σ c) c := by
      have := (div_pos_iff_of_pos_right hP).mp hσ
      exact this
    refine lt_of_le_of_ne (ha _ _) fun h => ?_
    have h0 : ∏ c, a (σ c) c = 0 := Finset.prod_eq_zero (Finset.mem_univ c) h.symm
    linarith
  have hle_w : ∀ σ c, p σ ≤ w (σ c) c := by
    intro σ c
    have := Finset.single_le_sum (f := fun τ : Perm ι => if τ c = σ c then p τ else 0)
      (fun τ _ => by split_ifs <;> simp [hp0]) (Finset.mem_univ σ)
    simpa [hw, marginal] using this
  refine ⟨w, hw0, hrow, hcol, ?_, ?_⟩
  · intro i j hij
    obtain ⟨σ, -, hσ⟩ := Finset.exists_ne_zero_of_sum_ne_zero hij
    split_ifs at hσ with h
    · subst h
      exact (hpos_a σ (lt_of_le_of_ne (hp0 σ) (Ne.symm hσ)) j).ne'
    · exact absurd rfl hσ
  -- rewrite the right side as an expectation over the Gibbs law
  set q : Perm ι → ℝ := fun σ => ∏ c, w (σ c) c with hq
  have hrhs : ∑ i, ∑ j, (w i j * Real.log (a i j) - w i j * Real.log (w i j)) =
      ∑ σ, p σ * ∑ c, (Real.log (a (σ c) c) - Real.log (w (σ c) c)) := by
    have h := sum_marginal_mul p (fun r c => Real.log (a r c) - Real.log (w r c))
    rw [← h]
    simp_rw [mul_sub]
    rfl
  have hterm : ∀ σ, p σ * Real.log P + (p σ - q σ) ≤
      p σ * ∑ c, (Real.log (a (σ c) c) - Real.log (w (σ c) c)) := by
    intro σ
    rcases (hp0 σ).eq_or_lt with h0 | hpos
    · rw [← h0]
      simp only [zero_mul, zero_sub, zero_add, Left.neg_nonpos_iff]
      exact Finset.prod_nonneg fun c _ => hw0 _ _
    · have ha' := hpos_a σ hpos
      have hw' : ∀ c, 0 < w (σ c) c := fun c => hpos.trans_le (hle_w σ c)
      have hqpos : 0 < q σ := Finset.prod_pos fun c _ => hw' c
      rw [Finset.sum_sub_distrib, ← Real.log_prod (fun c _ => (ha' c).ne'),
        ← Real.log_prod (fun c _ => (hw' c).ne')]
      have hprod : ∏ c, a (σ c) c = P * p σ := by
        simp only [hp]; field_simp
      rw [hprod, Real.log_mul hP.ne' hpos.ne']
      -- `p (log q − log p) ≤ q − p`, from `log x ≤ x − 1`
      have key := Real.log_le_sub_one_of_pos (div_pos hqpos hpos)
      rw [Real.log_div hqpos.ne' hpos.ne'] at key
      have : p σ * (Real.log (q σ) - Real.log (p σ)) ≤ q σ - p σ := by
        have := mul_le_mul_of_nonneg_left key hpos.le
        rwa [mul_sub (p σ) (q σ / p σ), mul_div_cancel₀ _ hpos.ne', mul_one] at this
      change p σ * Real.log P + (p σ - q σ) ≤ p σ * (Real.log P + Real.log (p σ) - Real.log (q σ))
      nlinarith
  have hqsum : ∑ σ, q σ ≤ 1 := by
    have := sum_perm_prod_le w hw0
    simpa [hcol] using this
  rw [hrhs]
  calc Real.log P = ∑ σ, p σ * Real.log P + (∑ σ, p σ - ∑ σ, q σ) - (1 - ∑ σ, q σ) := by
        rw [← Finset.sum_mul, hp1]; ring
    _ ≤ ∑ σ, p σ * Real.log P + (∑ σ, p σ - ∑ σ, q σ) := by linarith
    _ = ∑ σ, (p σ * Real.log P + (p σ - q σ)) := by
        rw [Finset.sum_add_distrib, Finset.sum_sub_distrib]
    _ ≤ _ := Finset.sum_le_sum fun σ _ => hterm σ

/-- **Alpöge's `star` for a square integer matrix, with `ε = 0`.** For `A ∈ M_n(ℤ)` with
`det A ≠ 0` there is a transport plan `w` (doubly stochastic, supported on `A ≠ 0`) with

  `Σ_{ℓ ∣ det A} log ℓ · (n − rank_{𝔽_ℓ} A) ≤ Σ_{r,c} (w log |A| − w log w)`.

Chain: `one_star` (ℓ-adic side ≤ log |det A| ≤ log perm |A|) and `log_permanent_le_entropy`. -/
theorem alpoge_star_square {n : ℕ} (A : Matrix (Fin n) (Fin n) ℤ) (hA : A.det ≠ 0) :
    ∃ w : Matrix (Fin n) (Fin n) ℝ, (∀ i j, 0 ≤ w i j) ∧ (∀ i, ∑ j, w i j = 1) ∧
      (∀ j, ∑ i, w i j = 1) ∧ (∀ i j, w i j ≠ 0 → A i j ≠ 0) ∧
      (∑ p ∈ A.det.natAbs.primeFactors, Real.log p * (OneStar.corank A p : ℝ)) ≤
        ∑ i, ∑ j, (w i j * Real.log |(A i j : ℝ)| - w i j * Real.log (w i j)) := by
  obtain ⟨h1, h2, -, -, -⟩ := OneStar.one_star A hA
  set a : Matrix (Fin n) (Fin n) ℝ := A.map fun x => |(x : ℝ)| with ha
  have hdetpos : 0 < |(A.det : ℝ)| := abs_pos.mpr (Int.cast_ne_zero.mpr hA)
  have hR : ((A.map (Int.cast : ℤ → ℝ)).det) = (A.det : ℝ) := by
    have := (Int.castRingHom ℝ).map_det A
    simpa using this.symm
  have hperm : |(A.det : ℝ)| ≤ a.permanent := by
    have := OneStar.abs_det_le_permanent (A.map (Int.cast : ℤ → ℝ))
    rw [hR] at this
    simpa [ha, Matrix.map_map, Function.comp_def] using this
  obtain ⟨w, hw0, hrow, hcol, hsupp, hG⟩ :=
    log_permanent_le_entropy a (fun i j => abs_nonneg _) (hdetpos.trans_le hperm)
  refine ⟨w, hw0, hrow, hcol, fun i j hij => ?_, ?_⟩
  · have := hsupp i j hij
    simp only [ha, Matrix.map_apply, ne_eq, abs_eq_zero, Int.cast_eq_zero] at this
    exact this
  · calc _ ≤ _ := h1
      _ = Real.log |(A.det : ℝ)| := h2
      _ ≤ Real.log a.permanent := Real.log_le_log hdetpos hperm
      _ ≤ _ := hG

end FourDStrings.Math.Entropy
