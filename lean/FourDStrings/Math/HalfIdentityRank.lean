import Mathlib

/-!
# Half the identity modulo ℤ has high rank (the engine of Alpöge's mod-1 bound)

Math branch, part 5 of the one-definition notes (`notes/math/one-definition-part5.md`, issue #191).

**Theorem (`rank_half_identity_mod_one`).** Let `A` be an `N × N` rational matrix with
`|A x y| ≤ 2 ^ h`, and suppose that for all `x, y` there is an integer `z` with
`|½·[x = y] − A x y − z| ≤ 1 / (16 N)`. Then `N ≤ rank A · (h + ⌊log₂ N⌋ + 8)`.

This is `w056803` of the Alpöge release (`math/alpoge-arithmetic`,
`Arithmetic/project-11/src/P/M48715.lean`), ported with readable names to the Mathlib pinned in
`lean/` (status: `formal` here; the source proof is the same). Proof:

1. write `2 (A + E) = 1 − 2 Z` with `Z` integer and `|E| ≤ 1/(16N)`;
2. `det (1 − 2 Z)` is odd (`one_le_abs_det_one_sub_two_smul`), so `2^N |det (A + E)| ≥ 1`
   (Liouville at ℓ = 2);
3. expand `det (A + E)` multilinearly in the rows: a term with more than `rank A` rows from `A`
   vanishes (`card_le_rank_of_det_ne_zero`), and each term is at most `N! Π_x r_x`
   (`abs_det_le_factorial_mul_prod`), so `|det (A + E)| ≤ 2^N N! ε^N (2^h/ε)^{rank A}`;
4. combine: `4^N ≤ (2^h · 16 N)^{rank A}`.
-/

namespace FourDStrings.Math.HalfIdentityRank

noncomputable section

open Finset Matrix
open Fintype (card)
open scoped Classical

variable {X : Type*} [Fintype X]

/-- `|det A| ≤ N! · Π_x r_x` when every entry of row `x` is at most `r_x` in absolute value. -/
lemma abs_det_le_factorial_mul_prod (A : Matrix X X ℚ) (r : X → ℚ) (h : ∀ x y, |A x y| ≤ r x) :
    |A.det| ≤ (card X).factorial * ∏ x, r x := by
  rw [← Matrix.det_transpose, Matrix.det_apply', ← Fintype.card_perm, ← nsmul_eq_mul, ← card_univ]
  refine (abs_sum_le_sum_abs _ _).trans (sum_le_card_nsmul _ _ _ fun σ _ => ?_)
  have hs : |((Equiv.Perm.sign σ : ℤ) : ℚ)| = 1 := by
    rcases Int.units_eq_one_or (Equiv.Perm.sign σ) with e | e <;> simp [e]
  rw [abs_mul, hs, one_mul, abs_prod]
  exact prod_le_prod₀ (fun _ _ => abs_nonneg _) fun x _ => h x _

/-- Rows in `S` from `A`, the other rows from `E`. -/
def mixRows (S : Finset X) (A E : Matrix X X ℚ) : Matrix X X ℚ :=
  Matrix.of fun x y => if x ∈ S then A x y else E x y

/-- If the mixed matrix is invertible, its `#S` rows from `A` are independent: `#S ≤ rank A`. -/
lemma card_le_rank_of_det_ne_zero (A E : Matrix X X ℚ) (S : Finset X)
    (h : (mixRows S A E).det ≠ 0) : #S ≤ A.rank := by
  have h1 := (Matrix.linearIndependent_rows_of_det_ne_zero h).comp (fun x : S => x.1)
    Subtype.val_injective
  have h2 : LinearIndependent ℚ fun x : S => A.row x := by
    convert h1 using 1
    ext x y
    change A x y = (if (x : X) ∈ S then A x y else E x y)
    simp [x.2]
  rw [← Matrix.finrank_span_range_row, ← Fintype.card_coe, ← finrank_span_eq_card h2]
  exact Submodule.finrank_mono (Submodule.span_mono (by rintro _ ⟨x, rfl⟩; exact ⟨x, rfl⟩))

/-- Size bound by the rank: `|det (A + E)| ≤ 2^N N! ε^N (a/ε)^{rank A}`. -/
lemma abs_det_add_le (A E : Matrix X X ℚ) {a ε : ℚ} (hε : 0 < ε) (hεa : ε ≤ a)
    (hA : ∀ x y, |A x y| ≤ a) (hE : ∀ x y, |E x y| ≤ ε) :
    |(A + E).det| ≤ 2 ^ card X * ((card X).factorial * (ε ^ card X * (a / ε) ^ A.rank)) := by
  have hsum : (A + E).det = ∑ S : Finset X, (mixRows S A E).det := by
    refine ((Matrix.detRowAlternating (n := X) (R := ℚ)).map_add_univ A E).trans
      (sum_congr rfl fun S _ => ?_)
    refine congrArg Matrix.det (Matrix.ext fun x y => ?_)
    by_cases hx : x ∈ S
    · exact (congrFun (S.piecewise_eq_of_mem A E hx) y).trans (ite_eq_left hx).symm
    · exact (congrFun (S.piecewise_eq_of_notMem A E hx) y).trans (ite_eq_right hx).symm
  have hcard : (2 : ℚ) ^ card X = card (Finset X) := by simp
  have h1 : 1 ≤ a / ε := (one_le_div hε).2 hεa
  rw [hsum, hcard, ← nsmul_eq_mul, ← card_univ]
  refine (abs_sum_le_sum_abs _ _).trans (sum_le_card_nsmul _ _ _ fun S _ => ?_)
  by_cases h0 : (mixRows S A E).det = 0
  · rw [h0, abs_zero]; positivity
  refine (abs_det_le_factorial_mul_prod _ (fun x => ε * if x ∈ S then a / ε else 1)
    fun x y => ?_).trans ?_
  · by_cases hx : x ∈ S
    · simpa [mixRows, hx, mul_div_cancel₀ _ hε.ne'] using hA x y
    · simpa [mixRows, hx] using hE x y
  · rw [prod_mul_distrib, prod_const, card_univ, prod_ite_mem, univ_inter, prod_const]
    have := card_le_rank_of_det_ne_zero A E S h0
    gcongr

/-- Liouville at ℓ = 2: `det (1 − 2 Z)` is odd, so `|det (1 − 2 Z)| ≥ 1`. -/
lemma one_le_abs_det_one_sub_two_smul [DecidableEq X] (Z : Matrix X X ℤ) :
    1 ≤ |(1 - 2 • Z).det| := by
  refine Int.one_le_abs fun h0 => ?_
  have h := (Int.castRingHom (ZMod 2)).map_det (1 - 2 • Z)
  have h2 : (Int.castRingHom (ZMod 2)).mapMatrix (2 • Z) = 0 := by
    rw [map_nsmul]
    ext x y
    rw [Matrix.smul_apply, two_nsmul, CharTwo.add_self_eq_zero, Matrix.zero_apply]
  rw [h0, map_zero, map_sub, map_one, h2, sub_zero, Matrix.det_one] at h
  exact zero_ne_one h

/-- `½·[x = y]` as a rational number. -/
def halfDelta (x y : X) : ℚ := (if x = y then 1 else 0) / 2

/-- The exponential form: `4^N ≤ (2^h · 16 N)^{rank A}`. -/
lemma four_pow_le (A : Matrix X X ℚ) {h : ℕ} (hN : 0 < card X) (hA : ∀ x y, |A x y| ≤ 2 ^ h)
    (hc : ∀ x y, ∃ z : ℤ, |halfDelta x y - A x y - z| ≤ 1 / (16 * card X)) :
    (4 : ℚ) ^ card X ≤ (2 ^ h * (16 * card X)) ^ A.rank := by
  choose z hz using hc
  set N := card X
  have hN' : (1 : ℚ) ≤ N := by exact_mod_cast hN
  let E : Matrix X X ℚ := Matrix.of fun x y => halfDelta x y - z x y - A x y
  have hE : ∀ x y, |E x y| ≤ 1 / (16 * N) := fun x y => by
    simpa only [E, Matrix.of_apply, sub_right_comm] using hz x y
  have hodd : 1 ≤ 2 ^ N * |(A + E).det| := by
    have hM : (Int.castRingHom ℚ).mapMatrix (1 - 2 • Matrix.of z) = (2 : ℚ) • (A + E) := by
      ext x y
      simp only [E, halfDelta, Matrix.one_apply, RingHom.mapMatrix_apply, Matrix.map_apply,
        Matrix.sub_apply, Matrix.smul_apply, Matrix.add_apply, Matrix.of_apply]
      split_ifs
      · simp; ring
      · simp
    have h1 : (1 : ℚ) ≤ |(((1 - 2 • Matrix.of z).det : ℤ) : ℚ)| := by
      exact_mod_cast one_le_abs_det_one_sub_two_smul (Matrix.of z)
    rwa [← eq_intCast (Int.castRingHom ℚ), RingHom.map_det, hM, Matrix.det_smul, abs_mul,
      abs_pow, abs_two] at h1
  have hle : (1 : ℚ) / (16 * N) ≤ 2 ^ h :=
    (div_le_one (by positivity)).2 (by linarith) |>.trans (one_le_pow₀ one_le_two)
  have hdet := abs_det_add_le A E (by positivity) hle hA hE
  have hfac : (N.factorial : ℚ) ≤ N ^ N := by exact_mod_cast N.factorial_le_pow
  rw [div_div_eq_mul_div, div_one] at hdet
  generalize ((2 : ℚ) ^ h * (16 * N)) ^ A.rank = R at hdet ⊢
  have hR : 0 ≤ R := by
    by_contra hneg
    have : (2 : ℚ) ^ N * (N.factorial * ((1 / (16 * N)) ^ N * R)) < 0 :=
      mul_neg_of_pos_of_neg (by positivity) (mul_neg_of_pos_of_neg (by positivity)
        (mul_neg_of_pos_of_neg (by positivity) (not_le.1 hneg)))
    exact (abs_nonneg _).not_gt (hdet.trans_lt this)
  calc (4 : ℚ) ^ N = 4 ^ N * 1 := (mul_one _).symm
    _ ≤ 4 ^ N * (2 ^ N * (2 ^ N * (N ^ N * ((1 / (16 * N)) ^ N * R)))) := by
        refine mul_le_mul_of_nonneg_left (hodd.trans ?_) (by positivity)
        refine mul_le_mul_of_nonneg_left (hdet.trans ?_) (by positivity)
        gcongr
    _ = (4 * 2 * 2 * N * (1 / (16 * N))) ^ N * R := by simp only [mul_pow]; ring
    _ = R := by
        rw [show (4 * 2 * 2 * N * (1 / (16 * N)) : ℚ) = 1 by field_simp; norm_num, one_pow,
          one_mul]

/-- **Half the identity modulo ℤ has high rank** (`w056803`). If `|A x y| ≤ 2^h` and
`A ≡ ½·I (mod ℤ)` entrywise to within `1/(16N)`, then `N ≤ rank A · (h + ⌊log₂ N⌋ + 8)`. -/
theorem rank_half_identity_mod_one (A : Matrix X X ℚ) {h : ℕ} (hA : ∀ x y, |A x y| ≤ 2 ^ h)
    (hc : ∀ x y, ∃ z : ℤ, |halfDelta x y - A x y - z| ≤ 1 / (16 * card X)) :
    card X ≤ A.rank * (h + Nat.log 2 (card X) + 8) := by
  rcases (card X).eq_zero_or_pos with h0 | hN
  · omega
  have h1 : 4 ^ card X ≤ (2 ^ h * (16 * card X)) ^ A.rank := by
    exact_mod_cast four_pow_le A hN hA hc
  have h2 : 2 ^ h * (16 * card X) ≤ 2 ^ (h + Nat.log 2 (card X) + 8) := by
    have := Nat.lt_pow_succ_log_self one_lt_two (card X)
    rw [add_assoc, pow_add, pow_add]
    exact Nat.mul_le_mul_left _ (by omega)
  have h3 : 2 ^ card X ≤ (2 ^ (h + Nat.log 2 (card X) + 8)) ^ A.rank :=
    ((Nat.pow_le_pow_left (by norm_num) _).trans h1).trans (Nat.pow_le_pow_left h2 _)
  rwa [← pow_mul, Nat.pow_le_pow_iff_right one_lt_two, mul_comm] at h3

end

end FourDStrings.Math.HalfIdentityRank
