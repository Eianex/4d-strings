import Mathlib

/-!
# FourDStrings.FrontA6

Arithmetic behind `notes/front-a-6.md` (R1150–R1157): the hypercharge floor of model B
(`strings4d.front_a6`).

* `ky_three`: the floor hypercharge `Y₃` of model B (Cartesian, blocks of the four A5 copies and
  D4) has squared norm `1/6 + 1/6 + 1/6 + 1 = 3/2`, so `k_Y = 2 Y² = 3` and, with `k₂ = 1`,
  `sin²θ_W = k₂ / (k₂ + k_Y) = 1/4` at the string scale. Its SM-block part is traceless and
  vanishes on the colour entries.
* `ky_twentyfive_thirds`: the abelian floor `k_Y = 25/3` gives `sin²θ_W = 3/28`.
* `kostant_not_constant`: inside an `l`-cycle (`l = 2, 3, 6`) two neighbouring entries of the
  Kostant shift `ρ/l` differ by `12/l` twelfths, which is not `0 mod 12`: a lifted Weyl element
  leaves a whole SU(6) block unbroken only on a block of type `(1⁶)`.
-/

namespace FourDStrings.FrontA6

theorem ky_three :
    ((0 : ℚ) + 0 + 0 + (-1 / 6) + (-1 / 6) + 1 / 3 = 0) ∧
    ((-1 / 6 : ℚ) ^ 2 + (-1 / 6) ^ 2 + (1 / 3) ^ 2 = 1 / 6) ∧
    (6 * (1 / 6 : ℚ) ^ 2 = 1 / 6) ∧
    (4 * (1 / 2 : ℚ) ^ 2 = 1) ∧
    (2 * ((1 / 6 : ℚ) + 1 / 6 + 1 / 6 + 1) = 3) ∧
    ((1 : ℚ) / (1 + 3) = 1 / 4) := by
  norm_num

theorem ky_twentyfive_thirds : (1 : ℚ) / (1 + 25 / 3) = 3 / 28 := by
  norm_num

theorem kostant_not_constant :
    ∀ l ∈ ({2, 3, 6} : Finset ℕ), (12 / l) % 12 ≠ 0 := by
  decide

end FourDStrings.FrontA6
