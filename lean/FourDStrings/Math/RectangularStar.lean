import FourDStrings.Math.Entropy

/-!
# Alpöge's `star` for a rectangular integer matrix, with general column masses

Math branch, part 6 of the one-definition notes (`notes/math/one-definition-part6.md`, issue #191).

Let `v` be a `ρ × κ` integer matrix and `P` any finite set of primes. A *basis* is a choice of
`ρ` columns, `e : Fin ρ ↪ Fin κ`, whose square minor `v_e` has `det ≠ 0`. A *column-mass vector*
in the base polytope is `sh = Σ_t λ_t · 1_{range e_t}`, a convex combination of basis indicators.

* `star_rect_basis`: for one basis `e` there is a plan `w ≥ 0` with row masses `1`, column masses
  `1_{range e}`, support on `v ≠ 0`, and
  `Σ_{ℓ ∈ P} log ℓ · (ρ − rank_{𝔽ℓ} v) ≤ Σ_{i,j} (w_ij log |v_ij| − w_ij log w_ij)`.
* `star_rect`: the same for every `sh` in the base polytope (Alpöge's general form, `w988133`, with
  `J = rank`, `Δ_ℓ = rank mod ℓ` and `ε = 0`). The proof mixes the plans of the bases and uses
  that `−x log x` is concave (Jensen).

Status: `formal` (no `sorry`). Not covered: matrices of rank `< ρ` (the rows would not all carry
mass 1), and the claim that these `sh` are exactly the subgradients Alpöge allows (`heuristic`,
see the note).
-/

namespace FourDStrings.Math.RectangularStar

open Matrix Finset

variable {ρ κ : ℕ}

/-- Rank lost modulo `ℓ` by a rectangular integer matrix with `ρ` rows. -/
noncomputable def rcorank (v : Matrix (Fin ρ) (Fin κ) ℤ) (ℓ : ℕ) : ℕ :=
  ρ - (v.map (Int.castRingHom (ZMod ℓ))).rank

/-- The square minor on the columns `e`. -/
def minor (v : Matrix (Fin ρ) (Fin κ) ℤ) (e : Fin ρ ↪ Fin κ) : Matrix (Fin ρ) (Fin ρ) ℤ :=
  v.submatrix id e

/-- Selecting columns cannot raise the rank, so the corank of `v` is at most that of a minor. -/
theorem rcorank_le_corank_minor (v : Matrix (Fin ρ) (Fin κ) ℤ) (e : Fin ρ ↪ Fin κ) (ℓ : ℕ)
    [Fact ℓ.Prime] :
    rcorank v ℓ ≤ OneStar.corank (minor v e) ℓ := by
  unfold rcorank OneStar.corank
  let E : Matrix (Fin κ) (Fin ρ) (ZMod ℓ) := fun j k => if e k = j then 1 else 0
  have h : (minor v e).map (Int.castRingHom (ZMod ℓ)) = v.map (Int.castRingHom (ZMod ℓ)) * E := by
    ext i k
    rw [Matrix.mul_apply]
    simp [E, minor]
  have := rank_mul_le_left (v.map (Int.castRingHom (ZMod ℓ))) E
  rw [← h] at this
  omega

/-- A sum over `Fin κ` of a function vanishing off `range e` is a sum over `Fin ρ`. -/
theorem sum_eq_sum_emb (e : Fin ρ ↪ Fin κ) (h : Fin κ → ℝ)
    (hh : ∀ j, j ∉ Set.range e → h j = 0) : ∑ j, h j = ∑ k, h (e k) := by
  rw [← Finset.sum_map univ e h]
  refine (Finset.sum_subset (subset_univ _) fun j _ hj => hh j ?_).symm
  rintro ⟨k, rfl⟩
  exact hj (mem_map_of_mem e (mem_univ k))

/-- The plan of a minor, extended by zero to all columns. -/
noncomputable def extendPlan (e : Fin ρ ↪ Fin κ) (w : Matrix (Fin ρ) (Fin ρ) ℝ) :
    Matrix (Fin ρ) (Fin κ) ℝ := fun i j =>
  if h : ∃ k, e k = j then w i h.choose else 0

theorem extendPlan_emb (e : Fin ρ ↪ Fin κ) (w : Matrix (Fin ρ) (Fin ρ) ℝ) (i k : Fin ρ) :
    extendPlan e w i (e k) = w i k := by
  unfold extendPlan
  split_ifs with h
  · rw [e.injective h.choose_spec]
  · exact absurd ⟨k, rfl⟩ h

theorem extendPlan_off (e : Fin ρ ↪ Fin κ) (w : Matrix (Fin ρ) (Fin ρ) ℝ) (i : Fin ρ)
    (j : Fin κ) (hj : j ∉ Set.range e) : extendPlan e w i j = 0 := by
  unfold extendPlan
  split_ifs with h
  · exact absurd h hj
  · rfl

/-- The right-hand side of `star`: `Σ_{i,j} (w_ij log |v_ij| − w_ij log w_ij)`. -/
noncomputable def planValue (v : Matrix (Fin ρ) (Fin κ) ℤ) (w : Matrix (Fin ρ) (Fin κ) ℝ) : ℝ :=
  ∑ i, ∑ j, (w i j * Real.log |(v i j : ℝ)| - w i j * Real.log (w i j))

/-- The left-hand side of `star` for a finite set of primes `P`. -/
noncomputable def primeSide (v : Matrix (Fin ρ) (Fin κ) ℤ) (P : Finset ℕ) : ℝ :=
  ∑ p ∈ P, Real.log p * (rcorank v p : ℝ)

/-- **Rectangular `star`, one basis.** -/
theorem star_rect_basis (v : Matrix (Fin ρ) (Fin κ) ℤ) (e : Fin ρ ↪ Fin κ)
    (he : (minor v e).det ≠ 0) (P : Finset ℕ) (hP : ∀ p ∈ P, p.Prime) :
    ∃ w : Matrix (Fin ρ) (Fin κ) ℝ, (∀ i j, 0 ≤ w i j) ∧ (∀ i, ∑ j, w i j = 1) ∧
      (∀ j, ∑ i, w i j = if j ∈ Set.range e then 1 else 0) ∧
      (∀ i j, w i j ≠ 0 → v i j ≠ 0) ∧ primeSide v P ≤ planValue v w := by
  classical
  set A := minor v e
  obtain ⟨wA, hw0, hrow, hcol, hsupp, hstar⟩ := Entropy.alpoge_star_square A he
  refine ⟨extendPlan e wA, ?_, ?_, ?_, ?_, ?_⟩
  · intro i j
    by_cases hj : j ∈ Set.range e
    · obtain ⟨k, rfl⟩ := hj; rw [extendPlan_emb]; exact hw0 i k
    · rw [extendPlan_off e wA i j hj]
  · intro i
    rw [sum_eq_sum_emb e _ (fun j hj => extendPlan_off e wA i j hj)]
    simpa [extendPlan_emb] using hrow i
  · intro j
    by_cases hj : j ∈ Set.range e
    · obtain ⟨k, rfl⟩ := hj
      simp only [extendPlan_emb, Set.mem_range_self, ite_true]
      exact hcol k
    · simp [extendPlan_off e wA _ j hj, hj]
  · intro i j hij
    by_cases hj : j ∈ Set.range e
    · obtain ⟨k, rfl⟩ := hj; rw [extendPlan_emb] at hij; exact hsupp i k hij
    · exact absurd (extendPlan_off e wA i j hj) hij
  · have hval : planValue v (extendPlan e wA) =
        ∑ i, ∑ k, (wA i k * Real.log |(A i k : ℝ)| - wA i k * Real.log (wA i k)) := by
      unfold planValue
      refine Finset.sum_congr rfl fun i _ => ?_
      rw [sum_eq_sum_emb e _ (fun j hj => by simp [extendPlan_off e wA i j hj])]
      simp [extendPlan_emb, A, minor]
    rw [hval]
    refine le_trans ?_ hstar
    -- primes of `P` outside the prime factors of `det A` lose no rank
    unfold primeSide
    calc ∑ p ∈ P, Real.log p * (rcorank v p : ℝ)
        ≤ ∑ p ∈ P, Real.log p * (OneStar.corank A p : ℝ) := by
          refine Finset.sum_le_sum fun p hp => ?_
          have := Fact.mk (hP p hp)
          exact mul_le_mul_of_nonneg_left (by exact_mod_cast rcorank_le_corank_minor v e p)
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

/-- **Rectangular `star`, general column masses** (Alpöge's form with `J = rank`, `ε = 0`). For
bases `e t` and convex weights `lam t`, the column masses `sh j = Σ_t lam t · [j ∈ range e_t]` are
carried by a plan `w` that satisfies `star`. -/
theorem star_rect (v : Matrix (Fin ρ) (Fin κ) ℤ) {T : Type*} [Fintype T]
    (e : T → (Fin ρ ↪ Fin κ)) (he : ∀ t, (minor v (e t)).det ≠ 0) (lam : T → ℝ)
    (hlam0 : ∀ t, 0 ≤ lam t) (hlam1 : ∑ t, lam t = 1) (P : Finset ℕ) (hP : ∀ p ∈ P, p.Prime) :
    ∃ w : Matrix (Fin ρ) (Fin κ) ℝ, (∀ i j, 0 ≤ w i j) ∧ (∀ i, ∑ j, w i j = 1) ∧
      (∀ j, ∑ i, w i j = ∑ t, lam t * (if j ∈ Set.range (e t) then 1 else 0)) ∧
      (∀ i j, w i j ≠ 0 → v i j ≠ 0) ∧ primeSide v P ≤ planValue v w := by
  choose W hW0 hWrow hWcol hWsupp hWstar using fun t => star_rect_basis v (e t) (he t) P hP
  refine ⟨fun i j => ∑ t, lam t * W t i j, ?_, ?_, ?_, ?_, ?_⟩
  · intro i j; exact Finset.sum_nonneg fun t _ => mul_nonneg (hlam0 t) (hW0 t i j)
  · intro i
    rw [Finset.sum_comm]
    simp_rw [← Finset.mul_sum, hWrow, mul_one, hlam1]
  · intro j
    rw [Finset.sum_comm]
    simp_rw [← Finset.mul_sum, hWcol]
  · intro i j h hv
    apply h
    refine Finset.sum_eq_zero fun t _ => ?_
    have : W t i j = 0 := by
      by_contra hne; exact hWsupp t i j hne hv
    simp [this]
  · calc primeSide v P = ∑ t, lam t * primeSide v P := by rw [← Finset.sum_mul, hlam1, one_mul]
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

end FourDStrings.Math.RectangularStar
