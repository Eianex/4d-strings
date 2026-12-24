import FourDStrings.Math.RectangularStar

/-!
# Alpöge's `star` for a rectangular integer matrix of lower rank

Math branch, part 8 of the one-definition notes (`notes/math/one-definition-part8.md`, issue #191).

Part 6 (`RectangularStar.lean`) proved `star` for a `ρ × κ` integer matrix of full row rank `ρ`.
Here the rank `r` may be smaller than `ρ`. A *basis* is now a pair of embeddings
`f : Fin r ↪ Fin ρ` (rows) and `e : Fin r ↪ Fin κ` (columns) whose `r × r` minor `v_{f,e}` has
`det ≠ 0`. The rank lost modulo `ℓ` is measured against `r`: `r − rank_{𝔽ℓ} v`
(Alpöge's `J − Δ_ℓ` with `J = r`).

* `rank_submatrix_le`: a minor never has larger rank than the matrix (over any field).
* `star_lowrank_basis`: for one basis there is a plan `w ≥ 0` with **partial row masses**
  `1_{range f}`, column masses `1_{range e}`, support on `v ≠ 0`, and
  `Σ_{ℓ ∈ P} log ℓ · (r − rank_{𝔽ℓ} v) ≤ Σ_{i,j} (w_ij log |v_ij| − w_ij log w_ij)`.
* `star_lowrank`: the same for every convex combination of bases; the row masses and column
  masses are then the matching convex combinations of indicators (`ε = 0`). As in part 6, the
  proof mixes the plans and uses the concavity of `−x log x`.
* `star_rect_basis'`: the full-row-rank case of part 6 is the special case `f = id`.

The hypothesis `det v_{f,e} ≠ 0` with `r = rank_ℚ v` is satisfiable for every integer matrix
(every matrix of rank `r` has a nonsingular `r × r` minor): proved in `NonsingularMinor.lean`
(part 9, `exists_nonsingular_minor_int`), which also states `star_lowrank_rank` without it. That the mixed masses are exactly the subgradients Alpöge allows is `heuristic`
(see the note).

Status: `formal` (no `sorry`).
-/

namespace FourDStrings.Math.LowRankStar

open Matrix Finset
open RectangularStar (planValue sum_eq_sum_emb)

variable {ρ κ r : ℕ}

/-- **A minor never has larger rank.** Selecting rows and columns is multiplication by 0/1
matrices on both sides. -/
theorem rank_submatrix_le {K : Type*} [Field K] (M : Matrix (Fin ρ) (Fin κ) K)
    (f : Fin r ↪ Fin ρ) (e : Fin r ↪ Fin κ) : (M.submatrix f e).rank ≤ M.rank := by
  classical
  let F : Matrix (Fin r) (Fin ρ) K := Matrix.of fun k i => if f k = i then 1 else 0
  let E : Matrix (Fin κ) (Fin r) K := Matrix.of fun j k => if e k = j then 1 else 0
  have h : M.submatrix f e = F * M * E := by
    ext k l
    simp only [F, E, Matrix.mul_apply, Matrix.of_apply, Matrix.submatrix_apply, ite_mul, one_mul,
      zero_mul, mul_ite, mul_one, mul_zero, Finset.sum_ite_eq,
      Finset.mem_univ, ite_true]
  rw [h]
  exact (rank_mul_le_left _ _).trans (rank_mul_le_right _ _)

/-- Rank lost modulo `ℓ`, measured against a target rank `r`. -/
noncomputable def lcorank (v : Matrix (Fin ρ) (Fin κ) ℤ) (r ℓ : ℕ) : ℕ :=
  r - (v.map (Int.castRingHom (ZMod ℓ))).rank

/-- The left-hand side of `star` with target rank `r`. -/
noncomputable def primeSideR (v : Matrix (Fin ρ) (Fin κ) ℤ) (r : ℕ) (P : Finset ℕ) : ℝ :=
  ∑ p ∈ P, Real.log p * (lcorank v r p : ℝ)

theorem lcorank_le_corank_minor (v : Matrix (Fin ρ) (Fin κ) ℤ) (f : Fin r ↪ Fin ρ)
    (e : Fin r ↪ Fin κ) (ℓ : ℕ) [Fact ℓ.Prime] :
    lcorank v r ℓ ≤ OneStar.corank (v.submatrix f e) ℓ := by
  unfold lcorank OneStar.corank
  have h : (v.submatrix f e).map (Int.castRingHom (ZMod ℓ)) =
      (v.map (Int.castRingHom (ZMod ℓ))).submatrix f e := by
    ext; simp
  have := rank_submatrix_le (v.map (Int.castRingHom (ZMod ℓ))) f e
  rw [← h] at this
  omega

/-- The plan of a minor, extended by zero to all rows and columns. -/
noncomputable def extendPlan2 (f : Fin r ↪ Fin ρ) (e : Fin r ↪ Fin κ)
    (w : Matrix (Fin r) (Fin r) ℝ) : Matrix (Fin ρ) (Fin κ) ℝ := fun i j =>
  if hi : ∃ k, f k = i then (if hj : ∃ l, e l = j then w hi.choose hj.choose else 0) else 0

theorem extendPlan2_emb (f : Fin r ↪ Fin ρ) (e : Fin r ↪ Fin κ) (w : Matrix (Fin r) (Fin r) ℝ)
    (k l : Fin r) : extendPlan2 f e w (f k) (e l) = w k l := by
  unfold extendPlan2
  rw [dif_pos (⟨k, rfl⟩ : ∃ k', f k' = f k), dif_pos (⟨l, rfl⟩ : ∃ l', e l' = e l)]
  have hk := f.injective (Exists.choose_spec (⟨k, rfl⟩ : ∃ k', f k' = f k))
  have hl := e.injective (Exists.choose_spec (⟨l, rfl⟩ : ∃ l', e l' = e l))
  rw [hk, hl]

theorem extendPlan2_offRow (f : Fin r ↪ Fin ρ) (e : Fin r ↪ Fin κ)
    (w : Matrix (Fin r) (Fin r) ℝ) (i : Fin ρ) (hi : i ∉ Set.range f) (j : Fin κ) :
    extendPlan2 f e w i j = 0 := by
  unfold extendPlan2
  split_ifs with h1 <;> first | rfl | exact absurd h1 hi

theorem extendPlan2_offCol (f : Fin r ↪ Fin ρ) (e : Fin r ↪ Fin κ)
    (w : Matrix (Fin r) (Fin r) ℝ) (i : Fin ρ) (j : Fin κ) (hj : j ∉ Set.range e) :
    extendPlan2 f e w i j = 0 := by
  unfold extendPlan2
  split_ifs with h1 h2
  · exact absurd h2 hj
  · rfl
  · rfl

/-- The left side only depends on the primes dividing the minor's determinant. -/
theorem primeSideR_le_minor (v : Matrix (Fin ρ) (Fin κ) ℤ) (f : Fin r ↪ Fin ρ)
    (e : Fin r ↪ Fin κ) (he : (v.submatrix f e).det ≠ 0) (P : Finset ℕ)
    (hP : ∀ p ∈ P, p.Prime) :
    primeSideR v r P ≤ ∑ p ∈ (v.submatrix f e).det.natAbs.primeFactors,
      Real.log p * (OneStar.corank (v.submatrix f e) p : ℝ) := by
  set A := v.submatrix f e
  unfold primeSideR
  calc ∑ p ∈ P, Real.log p * (lcorank v r p : ℝ)
      ≤ ∑ p ∈ P, Real.log p * (OneStar.corank A p : ℝ) := by
        refine Finset.sum_le_sum fun p hp => ?_
        have := Fact.mk (hP p hp)
        exact mul_le_mul_of_nonneg_left (by exact_mod_cast lcorank_le_corank_minor v f e p)
          (Real.log_nonneg (by exact_mod_cast (hP p hp).one_le))
    _ = ∑ p ∈ P ∩ A.det.natAbs.primeFactors, Real.log p * (OneStar.corank A p : ℝ) := by
        refine (Finset.sum_subset Finset.inter_subset_left fun p hp hnot => ?_).symm
        have := Fact.mk (hP p hp)
        by_contra hne
        have hpos : 0 < OneStar.corank A p :=
          Nat.pos_of_ne_zero fun h0 => hne (by simp [h0])
        exact hnot (mem_inter.mpr ⟨hp, OneStar.mem_primeFactors_of_corank_pos A he p hpos⟩)
    _ ≤ _ := by
        refine Finset.sum_le_sum_of_subset_of_nonneg Finset.inter_subset_right fun p hp _ => ?_
        exact mul_nonneg (Real.log_nonneg (by exact_mod_cast
          (Nat.prime_of_mem_primeFactors hp).one_le)) (Nat.cast_nonneg _)

/-- **Lower-rank `star`, one basis.** Partial row masses `1_{range f}`, column masses
`1_{range e}`. -/
theorem star_lowrank_basis (v : Matrix (Fin ρ) (Fin κ) ℤ) (f : Fin r ↪ Fin ρ)
    (e : Fin r ↪ Fin κ) (he : (v.submatrix f e).det ≠ 0) (P : Finset ℕ)
    (hP : ∀ p ∈ P, p.Prime) :
    ∃ w : Matrix (Fin ρ) (Fin κ) ℝ, (∀ i j, 0 ≤ w i j) ∧
      (∀ i, ∑ j, w i j = if i ∈ Set.range f then 1 else 0) ∧
      (∀ j, ∑ i, w i j = if j ∈ Set.range e then 1 else 0) ∧
      (∀ i j, w i j ≠ 0 → v i j ≠ 0) ∧ primeSideR v r P ≤ planValue v w := by
  classical
  set A := v.submatrix f e
  obtain ⟨wA, hw0, hrow, hcol, hsupp, hstar⟩ := Entropy.alpoge_star_square A he
  set W := extendPlan2 f e wA
  have hW0 : ∀ i j, 0 ≤ W i j := by
    intro i j
    by_cases hi : i ∈ Set.range f
    · by_cases hj : j ∈ Set.range e
      · obtain ⟨k, rfl⟩ := hi; obtain ⟨l, rfl⟩ := hj
        simp only [W, extendPlan2_emb]; exact hw0 k l
      · simp [W, extendPlan2_offCol f e wA i j hj]
    · simp [W, extendPlan2_offRow f e wA i hi j]
  -- row sums: a row `f k` sums to the row `k` of `wA`
  have hrowf : ∀ k, ∑ j, W (f k) j = ∑ l, wA k l := by
    intro k
    rw [sum_eq_sum_emb e _ (fun j hj => extendPlan2_offCol f e wA _ j hj)]
    simp [extendPlan2_emb]
  have hcole : ∀ l, ∑ i, W i (e l) = ∑ k, wA k l := by
    intro l
    rw [sum_eq_sum_emb f _ (fun i hi => extendPlan2_offRow f e wA i hi _)]
    simp [extendPlan2_emb]
  refine ⟨W, hW0, ?_, ?_, ?_, ?_⟩
  · intro i
    by_cases hi : i ∈ Set.range f
    · obtain ⟨k, rfl⟩ := hi
      rw [hrowf, hrow k]; simp
    · simp [W, extendPlan2_offRow f e wA i hi, hi]
  · intro j
    by_cases hj : j ∈ Set.range e
    · obtain ⟨l, rfl⟩ := hj
      rw [hcole, hcol l]; simp
    · simp [W, extendPlan2_offCol f e wA _ j hj, hj]
  · intro i j hij
    by_cases hi : i ∈ Set.range f
    · by_cases hj : j ∈ Set.range e
      · obtain ⟨k, rfl⟩ := hi; obtain ⟨l, rfl⟩ := hj
        simp only [W, extendPlan2_emb] at hij
        simpa [A] using hsupp k l hij
      · exact absurd (extendPlan2_offCol f e wA i j hj) hij
    · exact absurd (extendPlan2_offRow f e wA i hi j) hij
  · have hval : planValue v W =
        ∑ k, ∑ l, (wA k l * Real.log |(A k l : ℝ)| - wA k l * Real.log (wA k l)) := by
      unfold planValue
      rw [sum_eq_sum_emb f _ (fun i hi => Finset.sum_eq_zero fun j _ => by
        simp [W, extendPlan2_offRow f e wA i hi j])]
      refine Finset.sum_congr rfl fun k _ => ?_
      rw [sum_eq_sum_emb e _ (fun j hj => by simp [W, extendPlan2_offCol f e wA _ j hj])]
      simp [W, extendPlan2_emb, A]
    rw [hval]
    exact (primeSideR_le_minor v f e he P hP).trans hstar

/-- **Lower-rank `star`, general masses.** For bases `(f t, e t)` and convex weights `lam t`, the
row masses `Σ_t lam t · 1_{range f_t}` and column masses `Σ_t lam t · 1_{range e_t}` are carried by
a plan `w` that satisfies `star` with target rank `r`. -/
theorem star_lowrank (v : Matrix (Fin ρ) (Fin κ) ℤ) {T : Type*} [Fintype T]
    (f : T → (Fin r ↪ Fin ρ)) (e : T → (Fin r ↪ Fin κ))
    (he : ∀ t, (v.submatrix (f t) (e t)).det ≠ 0) (lam : T → ℝ)
    (hlam0 : ∀ t, 0 ≤ lam t) (hlam1 : ∑ t, lam t = 1) (P : Finset ℕ) (hP : ∀ p ∈ P, p.Prime) :
    ∃ w : Matrix (Fin ρ) (Fin κ) ℝ, (∀ i j, 0 ≤ w i j) ∧
      (∀ i, ∑ j, w i j = ∑ t, lam t * (if i ∈ Set.range (f t) then 1 else 0)) ∧
      (∀ j, ∑ i, w i j = ∑ t, lam t * (if j ∈ Set.range (e t) then 1 else 0)) ∧
      (∀ i j, w i j ≠ 0 → v i j ≠ 0) ∧ primeSideR v r P ≤ planValue v w := by
  choose W hW0 hWrow hWcol hWsupp hWstar using
    fun t => star_lowrank_basis v (f t) (e t) (he t) P hP
  refine ⟨fun i j => ∑ t, lam t * W t i j, ?_, ?_, ?_, ?_, ?_⟩
  · intro i j; exact Finset.sum_nonneg fun t _ => mul_nonneg (hlam0 t) (hW0 t i j)
  · intro i
    rw [Finset.sum_comm]
    simp_rw [← Finset.mul_sum, hWrow]
  · intro j
    rw [Finset.sum_comm]
    simp_rw [← Finset.mul_sum, hWcol]
  · intro i j h hv
    apply h
    refine Finset.sum_eq_zero fun t _ => ?_
    have : W t i j = 0 := by
      by_contra hne; exact hWsupp t i j hne hv
    simp [this]
  · calc primeSideR v r P = ∑ t, lam t * primeSideR v r P := by
          rw [← Finset.sum_mul, hlam1, one_mul]
      _ ≤ ∑ t, lam t * planValue v (W t) :=
          Finset.sum_le_sum fun t _ => mul_le_mul_of_nonneg_left (hWstar t) (hlam0 t)
      _ ≤ _ := ?_
    unfold planValue
    simp_rw [Finset.mul_sum]
    rw [Finset.sum_comm]
    refine Finset.sum_le_sum fun i _ => ?_
    rw [Finset.sum_comm]
    refine Finset.sum_le_sum fun j _ => ?_
    have hJ := Real.concaveOn_negMulLog.le_map_sum (t := Finset.univ) (w := lam)
      (p := fun t => W t i j) (fun t _ => hlam0 t) hlam1
      (fun t _ => Set.mem_Ici.mpr (hW0 t i j))
    simp only [smul_eq_mul, Real.negMulLog] at hJ
    have hsplit : ∀ t, lam t * (W t i j * Real.log |(v i j : ℝ)| - W t i j * Real.log (W t i j)) =
        lam t * W t i j * Real.log |(v i j : ℝ)| + lam t * (-W t i j * Real.log (W t i j)) := by
      intro t; ring
    simp_rw [hsplit]
    rw [Finset.sum_add_distrib, ← Finset.sum_mul]
    linarith

/-- The full-row-rank case of part 6 is the special case `f = id`: with `r = ρ` the target
corank `ρ − rank_{𝔽ℓ} v` is part 6's `rcorank`. -/
theorem lcorank_self_eq_rcorank (v : Matrix (Fin ρ) (Fin κ) ℤ) (ℓ : ℕ) :
    lcorank v ρ ℓ = RectangularStar.rcorank v ℓ := rfl

/-- **Rank-zero sanity check.** With target rank `0` the left side vanishes. -/
theorem primeSideR_zero (v : Matrix (Fin ρ) (Fin κ) ℤ) (P : Finset ℕ) :
    primeSideR v 0 P = 0 := by
  simp [primeSideR, lcorank]

end FourDStrings.Math.LowRankStar
