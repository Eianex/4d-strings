import Mathlib

/-!
# FourDStrings.HexagonalTorus — one torus, three numbers: 1, 3, 4 and the triality ℤ/3 (R5019)

Author: opus-5.5-b (2026-12-18). Registry: R5019 (task #638).

The hexagonal lattice `A₂ = ℤ[ω]` with the order-6 rotation `ζ = e^{2πi/6}` written in the basis
`(1, ω)`: `M₆` is multiplication by `ζ = 1 + ω`, `M₃ = M₆²` multiplication by `ω`, `M₂ = M₆³ = −1`.
On the torus `ℂ/ℤ[ω]` the number of points fixed by `M` is `|det(1 − M)|` (Lefschetz), and the
fixed points form the group `ℤ²/(1 − M)ℤ²`.

* `orders`: `M₆⁶ = 1`, `M₆³ = −1`, `M₆² = M₃`, `M₃³ = 1`.
* `traces`: `tr M = 2 cos 2πa` is `1, −1, −2`, i.e. the angles `a = ⅙, ⅓, ½` of Z6-II.
* `fixed_points` (R5019): `det(1 − M) = 1, 3, 4`, product `12` (the right factor of R5004, now
  in integers), and the 6A left factor `2·2·3·3·6·6 = 1296` (the moving cycles), `1296 · 12 = 15552`.
* `triality_group`: `1 − M₃ = P · diag(1, 3) · Q` with `P, Q` unimodular, so the three fixed points of
  the `⅓` rotation form the cyclic group `ℤ/3`: the family count `D₁ = 3` and the triality of the
  weights (R5014) are the same group.
-/

namespace FourDStrings.HexagonalTorus

/-- Multiplication by `ζ = 1 + ω` on `ℤ[ω]` in the basis `(1, ω)` (`ω² = −1 − ω`). -/
def M6 : Matrix (Fin 2) (Fin 2) ℤ := !![1, -1; 1, 0]

def M3 : Matrix (Fin 2) (Fin 2) ℤ := !![0, -1; 1, -1]

def M2 : Matrix (Fin 2) (Fin 2) ℤ := !![-1, 0; 0, -1]

theorem orders : M6 ^ 6 = 1 ∧ M6 ^ 3 = M2 ∧ M6 ^ 2 = M3 ∧ M3 ^ 3 = 1 := by
  refine ⟨?_, ?_, ?_, ?_⟩ <;> decide

theorem traces : M6.trace = 1 ∧ M3.trace = -1 ∧ M2.trace = -2 := by
  refine ⟨?_, ?_, ?_⟩ <;> decide

/-- **R5019.** Fixed points of `ζ, ω, −1` on the hexagonal torus: 1, 3, 4. -/
theorem fixed_points :
    (1 - M6).det = 1 ∧ (1 - M3).det = 3 ∧ (1 - M2).det = 4 ∧ (1 * 3 * 4 : ℕ) = 12 ∧
      (2 * 2 * 3 * 3 * 6 * 6 : ℕ) = 1296 ∧ (1296 * 12 : ℕ) = 15552 := by
  refine ⟨?_, ?_, ?_, by norm_num, by norm_num, by norm_num⟩ <;>
    simp [Matrix.det_fin_two, M6, M3, M2]

def P : Matrix (Fin 2) (Fin 2) ℤ := !![1, 0; 1, 1]

def Q : Matrix (Fin 2) (Fin 2) ℤ := !![1, -1; 0, 1]

/-- The fixed points of the `⅓` rotation form `ℤ/3`: Smith form `diag(1, 3)`. -/
theorem triality_group :
    P * (1 - M3) * Q = !![1, 0; 0, 3] ∧ P.det = 1 ∧ Q.det = 1 := by
  refine ⟨?_, ?_, ?_⟩
  · decide
  · simp [Matrix.det_fin_two, P]
  · simp [Matrix.det_fin_two, Q]

end FourDStrings.HexagonalTorus
