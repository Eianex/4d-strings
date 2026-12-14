module

public import Mathlib.LinearAlgebra.Matrix.Rank
public import Mathlib.LinearAlgebra.Matrix.Notation
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.IntervalCases
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Ring
import Mathlib.Tactic.NormNum

@[expose] public section

namespace FourDStrings.AsymmetricA2Cubic

def cycle {R : Type*} [CommRing R] : Matrix (Fin 3) (Fin 3) R :=
  !![0, 0, 1; 1, 0, 0; 0, 1, 0]

def swap {R : Type*} [CommRing R] : Matrix (Fin 3) (Fin 3) R :=
  !![1, 0, 0; 0, 0, 1; 0, 1, 0]

def fourier {R : Type*} [CommRing R] (ω : R) : Matrix (Fin 3) (Fin 3) R :=
  !![1, 1, 1; 1, ω, ω ^ 2; 1, ω ^ 2, ω]

/-- At the enhanced point the order-three Weyl action becomes a Cartan phase. -/
theorem fourier_diagonalizes_cycle {R : Type*} [CommRing R] (ω : R)
    (root : ω ^ 2 + ω + 1 = 0) :
    fourier ω * cycle = Matrix.diagonal ![1, ω, ω ^ 2] * fourier ω := by
  have third : ω ^ 3 = 1 := by linear_combination (ω - 1) * root
  have fourth : ω ^ 4 = ω := by linear_combination (ω ^ 2 - ω) * root
  ext i j
  fin_cases i <;> fin_cases j <;>
    norm_num [fourier, cycle, Matrix.mul_apply, Fin.sum_univ_succ] <;> ring_nf
  all_goals first | exact third.symm | exact fourth.symm

/-- The extra Weyl reflection in conjugating the outer involution is the
    swap of the two eigenlines with nontrivial cubic phase. -/
theorem fourier_times_transpose {R : Type*} [CommRing R] (ω : R)
    (root : ω ^ 2 + ω + 1 = 0) :
    fourier ω * (fourier ω).transpose = (3 : R) • swap := by
  have third : ω ^ 3 = 1 := by linear_combination (ω - 1) * root
  have fourth : ω ^ 4 = ω := by linear_combination (ω ^ 2 - ω) * root
  ext i j
  fin_cases i <;> fin_cases j <;>
    norm_num [fourier, swap, Matrix.mul_apply, Fin.sum_univ_succ] <;> ring_nf
  all_goals first
    | linear_combination root
    | linear_combination root + fourth
    | linear_combination 2 * third

def rootGenerator : Matrix (Fin 3) (Fin 3) ℤ := !![0, 0, 0; 0, 0, 1; 0, 0, 0]

/-- The root fixed by the new reflection has a sign in the vertex-operator lift. -/
theorem fixed_root_generator_has_minus_sign :
    -(swap * rootGenerator.transpose * swap) = -rootGenerator := by
  ext i j
  fin_cases i <;> fin_cases j <;> decide +kernel

/-- Coordinates in units of α/12 and β/12, where α² = 2 and β² = 6. -/
def weight (x y : ℤ) : Prop :=
  (2 * x) % 12 = 0 ∧ (3 * y - x) % 12 = 0

/-- Short momenta of the order-three shift in the old A₂ weight lattice. -/
theorem shifted_ground_momenta (x y : ℤ) :
    (weight (x - 8) y ∧ x ^ 2 + 3 * y ^ 2 = 16) ↔
      (x = -4 ∧ y = 0) ∨ (x = 2 ∧ (y = 2 ∨ y = -2)) := by
  constructor
  · rintro ⟨hl, hn⟩
    have lowX : -4 ≤ x := by
      by_contra! h
      nlinarith only [hn, sq_nonneg y,
        mul_nonneg (show 0 ≤ -5 - x by omega) (show 0 ≤ 5 - x by omega)]
    have highX : x ≤ 4 := by
      by_contra! h
      nlinarith only [hn, sq_nonneg y,
        mul_nonneg (show 0 ≤ x - 5 by omega) (show 0 ≤ x + 5 by omega)]
    have lowY : -2 ≤ y := by
      by_contra! h
      nlinarith only [hn, sq_nonneg x,
        mul_nonneg (show 0 ≤ -3 - y by omega) (show 0 ≤ 3 - y by omega)]
    have highY : y ≤ 2 := by
      by_contra! h
      nlinarith only [hn, sq_nonneg x,
        mul_nonneg (show 0 ≤ y - 3 by omega) (show 0 ≤ y + 3 by omega)]
    interval_cases x <;> interval_cases y <;> norm_num [weight] at *
  · rintro (⟨rfl, rfl⟩ | ⟨rfl, rfl | rfl⟩) <;> norm_num [weight]

/-- The order-two fixed-current momentum condition in the same units. -/
def reflectedCharge (x shift : ℤ) : Prop := (x - shift) % 6 = 3

theorem primitive_reflection_minimum (x : ℤ)
    (allowed : reflectedCharge x 4) (short : x ^ 2 ≤ 1) : x = 1 := by
  rw [reflectedCharge] at allowed
  have lower : -1 ≤ x := by
    by_contra! h
    nlinarith only [short,
      mul_nonneg (show 0 ≤ -2 - x by omega) (show 0 ≤ 2 - x by omega)]
  have upper : x ≤ 1 := by
    by_contra! h
    nlinarith only [short,
      mul_nonneg (show 0 ≤ x - 2 by omega) (show 0 ≤ x + 2 by omega)]
  omega

/-- The Cartan charges separate the two projected order-three states of a plane. -/
theorem cartan_channels :
    (1 + (-4 : ℤ) + 3 = 0) ∧ (1 + 2 + (-3 : ℤ) = 0) ∧
    (1 + (-4 : ℤ) + (-3) ≠ 0) ∧ (1 + 2 + (3 : ℤ) ≠ 0) := by
  decide +kernel

/-- A nonzero diagonal minor with a witness for each row forces full row rank. -/
theorem full_row_rank_of_witnesses {K R C : Type*} [Field K] [Fintype R] [Fintype C]
    (M : Matrix R C K) (col : R → C)
    (nonzero : ∀ i, M i (col i) ≠ 0)
    (off : ∀ i j, i ≠ j → M i (col j) = 0) : M.rank = Fintype.card R := by
  classical
  have diagonal : M.submatrix id col = Matrix.diagonal (fun i => M i (col i)) := by
    ext i j
    by_cases h : i = j
    · subst j
      simp
    · simp [Matrix.submatrix_apply, Matrix.diagonal, h, off i j h]
  have det : (M.submatrix id col).det ≠ 0 := by
    rw [diagonal, Matrix.det_diagonal]
    exact Finset.prod_ne_zero_iff.mpr (fun i _ => nonzero i)
  have lower := Matrix.rank_submatrix_le M id col
  rw [Matrix.rank_of_det_ne_zero det] at lower
  exact le_antisymm (by simpa using M.rank_le_card_height) lower

/-- The six-row asymmetric example is a specialization. -/
theorem rank_six_of_witnesses {K C : Type*} [Field K] [Fintype C]
    (M : Matrix (Fin 6) C K) (col : Fin 6 → C)
    (nonzero : ∀ i, M i (col i) ≠ 0)
    (off : ∀ i j, i ≠ j → M i (col j) = 0) : M.rank = 6 := by
  simpa using full_row_rank_of_witnesses M col nonzero off

end FourDStrings.AsymmetricA2Cubic
