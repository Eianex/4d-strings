import FourDStrings.Math.LowRankStar

/-!
# Every matrix of rank `r` has a nonsingular `r × r` minor

Math branch, part 9 of the one-definition notes (`notes/math/one-definition-part9.md`, issue #191).

Part 8 (`LowRankStar.lean`) proved Alpöge's `star` for an integer matrix of any rank `r`, but took
as a hypothesis a choice of `r` rows and `r` columns whose minor has nonzero determinant. This file
proves that such a choice always exists, so the hypothesis can be dropped.

* `exists_linearIndependent_fin`: from any finite family one can pick `r` members, `r` the
  dimension of their span, that are linearly independent and span the same space.
* `exists_nonsingular_minor`: over a field, a `ρ × κ` matrix `M` has row and column embeddings
  `f, e : Fin M.rank ↪ _` with `det (M.submatrix f e) ≠ 0`. Proof: pick `rank M` independent rows;
  the submatrix they form has rank `rank M`, so pick that many independent columns of it; a square
  matrix with independent columns is invertible.
* `exists_nonsingular_minor_int`: the same for an integer matrix with `r = rank_ℚ v` (the integer
  determinant maps to the rational one).
* `star_lowrank_rank`: `star` with target rank `rank_ℚ v` and no hypothesis on minors.

Mathlib (at the pinned commit) has the rank of a submatrix (`Matrix.rank_submatrix_le`) and the
rank of a matrix with independent rows (`LinearIndependent.rank_matrix`), but we found no lemma
that produces a nonsingular maximal minor; this file supplies it.

Status: `formal` (no `sorry`).
-/

namespace FourDStrings.Math.NonsingularMinor

open Matrix Module Submodule

variable {ρ κ : ℕ}

/-- **Independent members of a finite family.** If the members of `v` span a space of dimension
`r`, then `r` of them, chosen by an embedding `Fin r ↪ ι`, are linearly independent. -/
theorem exists_linearIndependent_fin {K V ι : Type*} [Field K] [AddCommGroup V] [Module K V]
    [Finite ι] (v : ι → V) {r : ℕ} (hr : finrank K (span K (Set.range v)) = r) :
    ∃ f : Fin r ↪ ι, LinearIndependent K (v ∘ f) := by
  obtain ⟨κ', a, ha, hspan, hli⟩ := exists_linearIndependent' K v
  have : Finite κ' := Finite.of_injective a ha
  have : Fintype κ' := Fintype.ofFinite κ'
  have hcard : Fintype.card κ' = r := by
    rw [← hr, ← hspan]
    exact linearIndependent_iff_card_eq_finrank_span.mp hli
  let eq : Fin r ≃ κ' := (Fintype.equivFinOfCardEq hcard).symm
  refine ⟨⟨a ∘ eq, ha.comp eq.injective⟩, ?_⟩
  have : v ∘ (a ∘ eq) = (v ∘ a) ∘ eq := rfl
  simpa [Function.Embedding.coeFn_mk, this] using hli.comp eq eq.injective

/-- **A nonsingular maximal minor exists** (over a field). -/
theorem exists_nonsingular_minor {K : Type*} [Field K] (M : Matrix (Fin ρ) (Fin κ) K) :
    ∃ (f : Fin M.rank ↪ Fin ρ) (e : Fin M.rank ↪ Fin κ), (M.submatrix f e).det ≠ 0 := by
  obtain ⟨f, hf⟩ := exists_linearIndependent_fin (K := K) M.row (finrank_span_range_row M)
  set A₁ : Matrix (Fin M.rank) (Fin κ) K := M.submatrix f id
  have hA₁ : LinearIndependent K A₁.row := by
    have : A₁.row = M.row ∘ f := by ext i j; rfl
    rw [this]; exact hf
  have hrank : A₁.rank = M.rank := by
    rw [hA₁.rank_matrix, Fintype.card_fin]
  obtain ⟨e, he⟩ := exists_linearIndependent_fin (K := K) A₁.col
    ((finrank_span_range_col A₁).trans hrank)
  refine ⟨f, e, ?_⟩
  have hcol : (M.submatrix f e).col = A₁.col ∘ e := by ext j i; rfl
  have hunit : IsUnit (M.submatrix f e) := by
    rw [← linearIndependent_col_iff_isUnit, hcol]; exact he
  exact ((Matrix.isUnit_iff_isUnit_det _).mp hunit).ne_zero

/-- **Integer version.** With `r = rank_ℚ v`, some `r × r` minor of the integer matrix `v` has
nonzero (integer) determinant. -/
theorem exists_nonsingular_minor_int (v : Matrix (Fin ρ) (Fin κ) ℤ) :
    ∃ (f : Fin (v.map (Int.castRingHom ℚ)).rank ↪ Fin ρ)
      (e : Fin (v.map (Int.castRingHom ℚ)).rank ↪ Fin κ), (v.submatrix f e).det ≠ 0 := by
  obtain ⟨f, e, h⟩ := exists_nonsingular_minor (v.map (Int.castRingHom ℚ))
  refine ⟨f, e, fun h0 => h ?_⟩
  have : (v.map (Int.castRingHom ℚ)).submatrix f e = (v.submatrix f e).map (Int.castRingHom ℚ) :=
    rfl
  rw [this, ← RingHom.mapMatrix_apply, ← RingHom.map_det, h0, map_zero]

/-- **`star` for an integer matrix of any rank, with no hypothesis.** With `r = rank_ℚ v` there are
`r` rows and `r` columns, and a plan `w ≥ 0` with row masses `1_{range f}`, column masses
`1_{range e}` and support in `{v ≠ 0}`, such that
`Σ_{ℓ ∈ P} log ℓ · (r − rank_{𝔽ℓ} v) ≤ Σ (w log |v| − w log w)`. -/
theorem star_lowrank_rank (v : Matrix (Fin ρ) (Fin κ) ℤ) (P : Finset ℕ)
    (hP : ∀ p ∈ P, p.Prime) :
    ∃ (f : Fin (v.map (Int.castRingHom ℚ)).rank ↪ Fin ρ)
      (e : Fin (v.map (Int.castRingHom ℚ)).rank ↪ Fin κ) (w : Matrix (Fin ρ) (Fin κ) ℝ),
      (∀ i j, 0 ≤ w i j) ∧
      (∀ i, ∑ j, w i j = if i ∈ Set.range f then 1 else 0) ∧
      (∀ j, ∑ i, w i j = if j ∈ Set.range e then 1 else 0) ∧
      (∀ i j, w i j ≠ 0 → v i j ≠ 0) ∧
      LowRankStar.primeSideR v (v.map (Int.castRingHom ℚ)).rank P ≤
        RectangularStar.planValue v w := by
  obtain ⟨f, e, he⟩ := exists_nonsingular_minor_int v
  obtain ⟨w, h⟩ := LowRankStar.star_lowrank_basis v f e he P hP
  exact ⟨f, e, w, h⟩

end FourDStrings.Math.NonsingularMinor
