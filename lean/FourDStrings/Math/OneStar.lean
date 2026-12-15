import Mathlib

/-!
# One `star`: the product formula, rank lost mod ℓ, Liouville and Hadamard for an integer determinant

Math branch, part 4 of the one-definition notes (`notes/math/one-definition-part4.md`, issue #191).

For an integer square matrix `A` with `det A ≠ 0` we prove (`one_star`)

    Σ_ℓ log ℓ · (n − rank_{𝔽_ℓ} A) ≤ Σ_ℓ ord_ℓ(det A) · log ℓ = log |det A|,
    0 ≤ log |det A|,
    log |det A| ≤ log Π_j ‖A_{·j}‖₂        (Hadamard),
    log |det A| ≤ log perm |A|.

The ℓ-adic side (`prime_pow_corank_dvd_det`) is proved by lifting the Gaussian elimination over
`𝔽_ℓ` (transvections, `Matrix.Pivot`) to `ℤ`. Hadamard (`hadamard`) is Mathlib's bound for the
volume form of an oriented Euclidean space (`Orientation.abs_volumeForm_apply_le`).
`det_one_add_two_smul_odd` is the ℓ = 2 Liouville step that closes the rank lemma `w056803` of the
Alpöge release (part 4, §1).

Status: `formal` for every theorem below (no `sorry`). The entropy (Gibbs) bound
`log perm |A| ≤ max_w [Σ w log|A| − Σ w log w]`, which turns the last line into the right-hand side
of Alpöge's `star`, is proved in `FourDStrings.Math.Entropy` (part 5); the rank lemma `w056803`
itself is in `FourDStrings.Math.HalfIdentityRank`.
-/

namespace FourDStrings.Math.OneStar

open Matrix Finset
open scoped Finset

/-- Product formula, logarithmic form: `Σ_p ord_p(d) log p = log |d|` for `d ≠ 0`. -/
theorem product_formula_log (d : ℤ) (hd : d ≠ 0) :
    ∑ p ∈ d.natAbs.primeFactors, (d.natAbs.factorization p : ℝ) * Real.log p =
      Real.log |(d : ℝ)| := by
  have hn : d.natAbs ≠ 0 := Int.natAbs_ne_zero.mpr hd
  have h := Nat.prod_factorization_pow_eq_self hn
  have habs : |(d : ℝ)| = ((d.natAbs : ℕ) : ℝ) := by
    rw [Nat.cast_natAbs, Int.cast_abs]
  rw [habs]
  conv_rhs => rw [← h]
  rw [Finsupp.prod, Nat.support_factorization]
  push_cast
  rw [Real.log_prod]
  · exact Finset.sum_congr rfl fun p _ => by rw [Real.log_pow]
  · intro p hp
    exact pow_ne_zero _ (Nat.cast_ne_zero.mpr (Nat.prime_of_mem_primeFactors hp).ne_zero)

/-- Liouville: a nonzero integer has `log |d| ≥ 0`. -/
theorem liouville (d : ℤ) (hd : d ≠ 0) : 0 ≤ Real.log |(d : ℝ)| := by
  apply Real.log_nonneg
  have := Int.one_le_abs hd
  rw [← Int.cast_abs]; exact_mod_cast this

open EuclideanSpace in
/-- **Hadamard's inequality**: `|det A| ≤ Π_j ‖column j‖₂`. -/
theorem hadamard {n : ℕ} (A : Matrix (Fin n) (Fin n) ℝ) :
    |A.det| ≤ ∏ j, Real.sqrt (∑ i, A i j ^ 2) := by
  let b := EuclideanSpace.basisFun (Fin n) ℝ
  let o := b.toBasis.orientation
  let v : Fin n → EuclideanSpace ℝ (Fin n) := fun j => WithLp.toLp 2 (fun i => A i j)
  have h1 := o.abs_volumeForm_apply_le v
  rw [o.volumeForm_robust b rfl, Module.Basis.det_apply] at h1
  have hm : b.toBasis.toMatrix v = A := by
    ext i j; rw [Module.Basis.toMatrix_apply]; rfl
  rw [hm] at h1
  refine h1.trans_eq (Finset.prod_congr rfl fun j _ => ?_)
  rw [EuclideanSpace.norm_eq]
  congr 1
  exact Finset.sum_congr rfl fun i _ => by simp [v, Real.norm_eq_abs, sq_abs]

/-- `|det A| ≤ perm |A|` (triangle inequality on the Leibniz expansion). -/
theorem abs_det_le_permanent {ι : Type*} [Fintype ι] [DecidableEq ι] (A : Matrix ι ι ℝ) :
    |A.det| ≤ (A.map abs).permanent := by
  rw [Matrix.det_apply, Matrix.permanent]
  refine (abs_sum_le_sum_abs _ _).trans (Finset.sum_le_sum fun σ _ => ?_)
  rcases Int.units_eq_one_or (Equiv.Perm.sign σ) with h | h <;>
    simp [h, abs_prod, Matrix.map_apply]


/-! ### The ℓ-adic side: rank lost mod ℓ is bounded by the ℓ-adic valuation -/

/-- Lift a transvection over `ZMod ℓ` to one over `ℤ` (same position, coefficient `c.val`). -/
def liftT {n : Type*} {ℓ : ℕ} (t : TransvectionStruct n (ZMod ℓ)) : TransvectionStruct n ℤ :=
  ⟨t.i, t.j, t.hij, (t.c.val : ℤ)⟩

lemma liftT_map {n : Type*} [Fintype n] [DecidableEq n] {ℓ : ℕ} [NeZero ℓ]
    (t : TransvectionStruct n (ZMod ℓ)) :
    (Int.castRingHom (ZMod ℓ)).mapMatrix (liftT t).toMatrix = t.toMatrix := by
  ext a b
  simp only [RingHom.mapMatrix_apply, Matrix.map_apply, liftT, TransvectionStruct.toMatrix,
    transvection, Matrix.add_apply, Matrix.one_apply, Matrix.single_apply]
  split_ifs <;> simp

lemma map_liftT_prod {n : Type*} [Fintype n] [DecidableEq n] {ℓ : ℕ} [NeZero ℓ]
    (L : List (TransvectionStruct n (ZMod ℓ))) :
    (Int.castRingHom (ZMod ℓ)).mapMatrix ((L.map liftT).map TransvectionStruct.toMatrix).prod =
      (L.map TransvectionStruct.toMatrix).prod := by
  rw [map_list_prod, List.map_map, List.map_map]
  congr 1
  exact List.map_congr_left fun t _ => liftT_map t

/-- If the rows in `S` of an integer matrix are divisible by `q`, then `q ^ #S` divides `det`. -/
lemma pow_card_dvd_det {n : Type*} [Fintype n] [DecidableEq n] (M : Matrix n n ℤ) (q : ℤ)
    (S : Finset n) (h : ∀ i ∈ S, ∀ j, q ∣ M i j) : q ^ S.card ∣ M.det := by
  let d : n → ℤ := fun i => if i ∈ S then q else 1
  let M' : Matrix n n ℤ := Matrix.of fun i j => if i ∈ S then M i j / q else M i j
  have hM : M = diagonal d * M' := by
    ext i j
    simp only [diagonal_mul, d, M', Matrix.of_apply]
    split_ifs with hi
    · exact (Int.mul_ediv_cancel' (h i hi j)).symm
    · simp
  rw [hM, det_mul, det_diagonal]
  apply Dvd.dvd.mul_right
  simp only [d]
  rw [Finset.prod_ite_mem, Finset.univ_inter, Finset.prod_const]

/-- The corank of an integer matrix modulo `ℓ`. -/
noncomputable def corank {n : ℕ} (A : Matrix (Fin n) (Fin n) ℤ) (ℓ : ℕ) : ℕ :=
  n - (A.map (Int.castRingHom (ZMod ℓ))).rank

/-- **Rank lost mod ℓ divides the determinant**: `ℓ ^ (n - rank_{𝔽_ℓ} A) ∣ det A`. -/
theorem prime_pow_corank_dvd_det {n : ℕ} (A : Matrix (Fin n) (Fin n) ℤ) (ℓ : ℕ)
    [Fact ℓ.Prime] : (ℓ : ℤ) ^ corank A ℓ ∣ A.det := by
  classical
  set Ab := A.map (Int.castRingHom (ZMod ℓ)) with hAb
  obtain ⟨L, L', D, hD⟩ := Pivot.exists_list_transvec_mul_mul_list_transvec_eq_diagonal Ab
  set P : Matrix (Fin n) (Fin n) ℤ := ((L.map liftT).map TransvectionStruct.toMatrix).prod
  set Q : Matrix (Fin n) (Fin n) ℤ := ((L'.map liftT).map TransvectionStruct.toMatrix).prod
  set M := P * A * Q with hM
  have hMmap : (Int.castRingHom (ZMod ℓ)).mapMatrix M = diagonal D := by
    rw [hM, map_mul, map_mul, map_liftT_prod, map_liftT_prod]
    exact hD
  have hdet : M.det = A.det := by
    rw [hM, det_mul, det_mul, TransvectionStruct.det_toMatrix_prod,
      TransvectionStruct.det_toMatrix_prod, one_mul, mul_one]
  have hrank : Ab.rank = Fintype.card {i // D i ≠ 0} := by
    rw [← rank_diagonal D, ← hD, rank_mul_eq_left_of_isUnit_det, rank_mul_eq_right_of_isUnit_det]
    · simp
    · simp
  set S := Finset.univ.filter (fun i => D i = 0)
  have hS : S.card = corank A ℓ := by
    have h1 := Finset.card_filter_add_card_filter_not (s := Finset.univ)
      (fun i : Fin n => D i = 0)
    rw [corank, ← hAb, hrank, Fintype.card_subtype]
    simp only [ne_eq, Finset.card_univ, Fintype.card_fin] at h1 ⊢
    have e : S.card = #{i | D i = 0} := by simp only [S]
    omega
  have hdiv : ∀ i ∈ S, ∀ j, (ℓ : ℤ) ∣ M i j := by
    intro i hi j
    rw [← ZMod.intCast_zmod_eq_zero_iff_dvd]
    have := congrFun (congrFun hMmap i) j
    simp only [RingHom.mapMatrix_apply, Matrix.map_apply, eq_intCast, diagonal_apply] at this
    rw [this]
    simp only [S, Finset.mem_filter] at hi
    split_ifs with hij
    · subst hij; exact hi.2
    · rfl
  rw [← hdet, ← hS]
  exact pow_card_dvd_det M ℓ S hdiv

/-- A prime that loses rank divides the determinant. -/
lemma mem_primeFactors_of_corank_pos {n : ℕ} (A : Matrix (Fin n) (Fin n) ℤ) (hA : A.det ≠ 0)
    (ℓ : ℕ) [hℓ : Fact ℓ.Prime] (h : 0 < corank A ℓ) : ℓ ∈ A.det.natAbs.primeFactors := by
  rw [Nat.mem_primeFactors]
  refine ⟨hℓ.out, ?_, Int.natAbs_ne_zero.mpr hA⟩
  have := (pow_dvd_pow (ℓ : ℤ) h).trans (prime_pow_corank_dvd_det A ℓ)
  rw [pow_one] at this
  exact Int.ofNat_dvd_left.mp this

/-! ### Liouville at ℓ = 2 (the step that closes Alpöge's `w056803`) -/

/-- `det (1 + 2 Z)` is odd for every integer matrix `Z`; in particular it is a nonzero integer. -/
theorem det_one_add_two_smul_odd {n : Type*} [Fintype n] [DecidableEq n] (Z : Matrix n n ℤ) :
    ¬ (2 : ℤ) ∣ (1 + 2 • Z).det := by
  intro h
  have h0 := (ZMod.intCast_zmod_eq_zero_iff_dvd _ 2).mpr (by exact_mod_cast h)
  rw [← eq_intCast (Int.castRingHom (ZMod 2)), RingHom.map_det, map_add, map_one, map_nsmul] at h0
  have h2 : (2 • (Int.castRingHom (ZMod 2)).mapMatrix Z) = 0 := by
    ext a b
    simp only [Matrix.smul_apply, two_nsmul, Matrix.zero_apply]
    exact CharTwo.add_self_eq_zero _
  rw [h2, add_zero, det_one] at h0
  exact one_ne_zero h0

/-! ### One `star` -/

/-- **One `star`.** For an integer square matrix with nonzero determinant,

  `Σ_ℓ log ℓ · (rank lost mod ℓ) ≤ Σ_ℓ ord_ℓ(det) · log ℓ = log |det| `,
  `0 ≤ log |det|` (Liouville: a nonzero integer has absolute value at least 1),
  `log |det| ≤ log Π_j ‖column j‖` (Hadamard) and `log |det| ≤ log perm |A|`.

The sums run over the primes dividing `det`; a prime that loses rank divides `det`
(`mem_primeFactors_of_corank_pos`), so no prime with positive corank is left out. -/
theorem one_star {n : ℕ} (A : Matrix (Fin n) (Fin n) ℤ) (hA : A.det ≠ 0) :
    (∑ p ∈ A.det.natAbs.primeFactors, Real.log p * (corank A p : ℝ)) ≤
        ∑ p ∈ A.det.natAbs.primeFactors, (A.det.natAbs.factorization p : ℝ) * Real.log p ∧
      ∑ p ∈ A.det.natAbs.primeFactors, (A.det.natAbs.factorization p : ℝ) * Real.log p =
        Real.log |(A.det : ℝ)| ∧
      0 ≤ Real.log |(A.det : ℝ)| ∧
      Real.log |(A.det : ℝ)| ≤ Real.log (∏ j, Real.sqrt (∑ i, ((A i j : ℤ) : ℝ) ^ 2)) ∧
      Real.log |(A.det : ℝ)| ≤ Real.log ((A.map fun x => |(x : ℝ)|).permanent) := by
  have hR : ((A.map (Int.cast : ℤ → ℝ)).det) = (A.det : ℝ) := by
    have := (Int.castRingHom ℝ).map_det A
    simpa using this.symm
  have hpos : 0 < |(A.det : ℝ)| := abs_pos.mpr (Int.cast_ne_zero.mpr hA)
  refine ⟨?_, product_formula_log _ hA, liouville _ hA, ?_, ?_⟩
  · refine Finset.sum_le_sum fun p hp => ?_
    have hprime := Nat.prime_of_mem_primeFactors hp
    have := Fact.mk hprime
    rw [mul_comm]
    refine mul_le_mul_of_nonneg_right ?_ (Real.log_nonneg (by exact_mod_cast hprime.one_le))
    have hd := prime_pow_corank_dvd_det A p
    have hd' : p ^ corank A p ∣ A.det.natAbs := by
      have := Int.natAbs_dvd_natAbs.mpr hd
      simpa [Int.natAbs_pow] using this
    exact_mod_cast (hprime.pow_dvd_iff_le_factorization (Int.natAbs_ne_zero.mpr hA)).mp hd'
  · refine Real.log_le_log hpos ?_
    have := hadamard (A.map (Int.cast : ℤ → ℝ))
    rw [hR] at this
    simpa using this
  · refine Real.log_le_log hpos ?_
    have := abs_det_le_permanent (A.map (Int.cast : ℤ → ℝ))
    rw [hR] at this
    simpa [Matrix.map_map, Function.comp_def] using this

end FourDStrings.Math.OneStar
