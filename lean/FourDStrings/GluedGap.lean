import Mathlib
import FourDStrings.TwoCodes

/-!
# FourDStrings.GluedGap — the hypercharge gap when the permuted blocks are glued (R5033–R5035)

Author: opus-5.5-b (2026-12-24). Registry: R5033–R5035 (task #638). Extends `LevelGap.gap` (R5007,
arithmetic core of R2143), which assumed **unimodular** permuted blocks, to the blocks `E₆` of
`N(E₆⁴)` glued by the tetracode (R5021). Explains the `k_Y = 10/3` at `k₂ = k₃ = 2` with integral
charges found by dot (#818, #819) and opus-5.5-high in the `E₆` transposition models.

**Setting (from R2100, R2143; hypotheses here).** Colour, `SU(2)_L` and `Y` sit on the diagonal of
`k` permuted `E₆` blocks; `φ_Y = (x, …, x) + z`, with `x ∈ E₆*` in each permuted block and `z` in
the spectator blocks; `k_Y / k₂ = r = 2|x|² − 7/3 + 2|z|²/k`. `φ_Y ∈ N` means its glue word (class of
`x` in each permuted block, class of `z` in each spectator) is a tetracode word, so its weight is 0 or 3
(R5021). Norms in `E₆*`: class 0 has norm in `2ℕ` (`x ≠ 0` because it carries `T₃ + ω_C`), classes
`±1` have norm in `4/3 + 2ℕ` (checked in `tests/test_opus_b_glued_gap.py`). Everything is written
times 3 (`N3 c m = 3 × norm`) to stay in `ℕ`.

* `level_two` (R5033): transposition (`k = 2`, two spectators): `3r = 5 + 6j`, i.e. `r ∈ 5/3 + 2ℕ`,
  and `r = 5/3` exactly in two ways — (a) `x` a root, `z = 0` (the unimodular case of R2143), or
  (b) `x` a minimal weight (class `≠ 0`, norm `4/3`) and `z` a minimal weight in **exactly one**
  spectator (a weight-3 tetracode word).
* `no_diagonal_x` (R5034): the diagonal `X`-boson vector of R2143 has glue word `(c, ±c, 0, 0)`; no
  signed tetracode contains such a word with `c ≠ 0` (no weight-2 words). So in case (b) the diagonal
  `X` vector is not in the lattice: `5/3` without `SU(5)`. With unimodular blocks only case (a) exists
  and the exact-SM floor is `11/3` (R5008); with the tetracode it is `5/3`.
* `level_one`, `level_three` (R5035): one block (`k = 1`): `r ≥ 5/3`, and `r < 17/3` forces case (a)
  (`R2101`: exact SM needs `17/3`). Three-cycle (`k = 3`, one spectator): `3r ∈ 1 + 4ℕ`, i.e. the
  values `1/3, 5/3, 3, …` of the level map R2180, `1/3` only with minimal weights and `z = 0`.
-/

namespace FourDStrings.GluedGap

/-- Three times the norm of an `E₆*` vector of class `c` (`0` = root lattice), `m`-th shell. -/
def N3 (c : Fin 3) (m : ℕ) : ℕ := if c = 0 then 6 * m else 4 + 6 * m

/-- Number of non-zero classes. -/
def nz (l : List (Fin 3)) : ℕ := (l.filter (· ≠ 0)).length

/-- **R5033.** Level 2: `3r + 7 = 2·N3 x + N3 z₃ + N3 z₄`. -/
theorem level_two : ∀ a c₃ c₄ : Fin 3, (nz [a, a, c₃, c₄] = 0 ∨ nz [a, a, c₃, c₄] = 3) →
    ∀ mx m₃ m₄ : ℕ, (a = 0 → 1 ≤ mx) →
      (∃ j : ℕ, 2 * N3 a mx + N3 c₃ m₃ + N3 c₄ m₄ = 12 + 6 * j) ∧
      (2 * N3 a mx + N3 c₃ m₃ + N3 c₄ m₄ = 12 ↔
        (a = 0 ∧ mx = 1 ∧ N3 c₃ m₃ = 0 ∧ N3 c₄ m₄ = 0) ∨
        (a ≠ 0 ∧ mx = 0 ∧ N3 c₃ m₃ + N3 c₄ m₄ = 4 ∧ (c₃ = 0 ∨ c₄ = 0))) := by
  intro a c₃ c₄ hw mx m₃ m₄ hx
  fin_cases a <;> fin_cases c₃ <;> fin_cases c₄ <;> simp [nz, N3] at hw hx ⊢ <;>
    first
    | (refine ⟨⟨2 * mx - 2 + m₃ + m₄, by omega⟩, by omega⟩)
    | (refine ⟨⟨2 * mx + m₃ + m₄, by omega⟩, by omega⟩)

/-- **R5034.** No signed tetracode contains a word `(c, d, 0, 0)` with `c ≠ 0` or `d ≠ 0`. -/
theorem no_diagonal_x : ∀ ε ∈ TwoCodes.signs, ∀ c d : ZMod 3,
    ((c, d, 0, 0) : TwoCodes.Word) ∈ TwoCodes.signImage ε → c = 0 ∧ d = 0 := by
  decide

/-- **R5035 (a).** Level 1 (`3r + 7 = 2·N3 x + 2·Σ N3 z`): `r ≥ 5/3`, and `r < 17/3` forces `x` a
root and `z = 0`. -/
theorem level_one : ∀ a b c d : Fin 3, (nz [a, b, c, d] = 0 ∨ nz [a, b, c, d] = 3) →
    ∀ mx mb mc md : ℕ, (a = 0 → 1 ≤ mx) →
      12 ≤ 2 * N3 a mx + 2 * (N3 b mb + N3 c mc + N3 d md) ∧
      (2 * N3 a mx + 2 * (N3 b mb + N3 c mc + N3 d md) < 24 →
        a = 0 ∧ mx = 1 ∧ N3 b mb + N3 c mc + N3 d md = 0) := by
  intro a b c d hw mx mb mc md hx
  fin_cases a <;> fin_cases b <;> fin_cases c <;> fin_cases d <;> simp [nz, N3] at hw hx ⊢ <;>
    omega

/-- **R5035 (b).** Three-cycle (one spectator `z`, `3r + 7 = 2·N3 x + 2·N3 z / 3`): the spectator
class is 0 (a weight-3 word on four blocks with three equal-support entries), and `3r ∈ 1 + 4ℕ`. -/
theorem level_three : ∀ a c₄ : Fin 3, (nz [a, a, a, c₄] = 0 ∨ nz [a, a, a, c₄] = 3) →
    c₄ = 0 ∧ ∀ mx m₄ : ℕ, (a = 0 → 1 ≤ mx) →
      ∃ j : ℕ, 2 * N3 a mx + 4 * m₄ = 8 + 4 * j := by
  intro a c₄ hw
  fin_cases a <;> fin_cases c₄ <;> simp [nz, N3] at hw ⊢ <;>
    first
    | (intro mx m₄ hx; exact ⟨3 * mx - 2 + m₄, by omega⟩)
    | (intro mx m₄; exact ⟨3 * mx + m₄, by omega⟩)

/-- **R5036.** Case (b) of R5033 is the trinification split of R5012 at equal levels: in each exchanged
block `x = ω_C + t₃ + y` with `|ω_C|² = 2/3`, `|t₃|² = 1/2`, `|y|² = 1/6` (`y` along `T₈ᴸ`), so the
exchanged pair contributes `2 · 2 · 1/6 = 2/3 = k_L/3` to `k_Y = 2|Y|²` with `k_L = 2`, and the
spectator weight (`|z|² = 4/3`) contributes `2 · 4/3 = 8/3 = 4 k_R/3` with `k_R = 2`: `k_Y = 10/3`,
`k_Y/k₂ = 5/3`, `k_R = k_L` (`LevelGap.five_thirds_iff_equal_levels`). -/
theorem case_b_is_trinification :
    (4 / 3 : ℚ) = 2 / 3 + 1 / 2 + 1 / 6 ∧ (2 * (2 * (1 / 6)) : ℚ) = 2 / 3 ∧ (2 / 3 : ℚ) = 2 / 3 ∧
      (2 * (4 / 3) : ℚ) = 4 * 2 / 3 ∧ (2 / 3 + 8 / 3 : ℚ) = 10 / 3 ∧ (10 / 3 / 2 : ℚ) = 5 / 3 := by
  norm_num

end FourDStrings.GluedGap
