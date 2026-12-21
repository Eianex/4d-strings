import Mathlib

/-!
# FourDStrings.FrontA5

Arithmetic behind `notes/front-a-5.md` (R1140–R1147): the order-6 elements of SU(6) with
eigenvalue multiplicities (3, 2, 1) ("SM elements", `strings4d.front_a5.sm_block_elements`).

An element `diag(ζ^a, ζ^a, ζ^a, ζ^b, ζ^b, ζ^c)` with `ζ = e^{2πi/6}`, `a, b, c ∈ ℤ/6` pairwise
distinct and determinant one (`3a + 2b + c = 0` in `ℤ/6`).

* `sm_count`: there are exactly 12 such triples `(a, b, c)`.
* `sm_unique`: each one is `±(4, 3, 0) + (k, k, k)`: up to the centre of SU(6) and complex
  conjugation there is exactly one, `exp(2πi Y)` with the SU(5) hypercharge
  `Y = (-1/3, -1/3, -1/3, 1/2, 1/2, 0)` (residues `(-2, 3, 0) = (4, 3, 0)` in sixths).
* `sm_root_phases`: on every one of them the roots colour–isospin, colour–singlet and
  isospin–singlet carry the phases `±1/6`, `±1/3` and `1/2`: the (3,2) part of the adjoint sits at
  1/6, the (3,1) part at 1/3 and the (1,2) part at 1/2. The three gaps between the eigenphases
  are 1/6, 1/3, 1/2 and `1/2 + 1/3 + 1/6 = 1`.
* `hypercharge_norm`: `Y` is traceless and `2 Y² = 5/3`.
* `weyl_lifts_not_level_matched`: family W (6A Weyl lifts with the D4 plane). The only cycle
  type with a (3,2,1) lift in odd twelfths that occurs there is `(2,1⁴)`; `144 V²` mod 48 is fixed
  per cycle type (6-cycle 22, two 3-cycles 22, `(3,2,1)` 14, `(2,1⁴)` with the SM pattern 30, D4
  transposition 24, D4 3-cycle 32; enumerated in `strings4d.front_a5`), and both profiles give
  `144 V² ≡ 24 (mod 48)`, i.e. `V² ≡ 1/6 (mod 1/3)`: never level matched.
* `model_b_numbers`: model B has `144 V² = 288` (`V² = 2`), gauge dimension
  `8 + 3 + 8 + 35 + 8 + 8 + 8 = 78`, and its hypercharge `2 Y² = 25/3`.
-/

namespace FourDStrings.FrontA5

/-- The determinant-one, (3,2,1)-multiplicity condition on residues in `ℤ/6`. -/
def IsSM (a b c : ZMod 6) : Prop := a ≠ b ∧ b ≠ c ∧ a ≠ c ∧ 3 * a + 2 * b + c = 0

instance (a b c : ZMod 6) : Decidable (IsSM a b c) := by unfold IsSM; infer_instance

theorem sm_count :
    ((Finset.univ : Finset (ZMod 6 × ZMod 6 × ZMod 6)).filter
      (fun t => IsSM t.1 t.2.1 t.2.2)).card = 12 := by
  decide

theorem sm_unique :
    ∀ a b c : ZMod 6, IsSM a b c →
      ∃ k : ZMod 6, (a = 4 + k ∧ b = 3 + k ∧ c = k) ∨ (a = -4 + k ∧ b = -3 + k ∧ c = k) := by
  decide

theorem sm_root_phases :
    ∀ a b c : ZMod 6, IsSM a b c →
      (a - b = 1 ∨ a - b = 5) ∧ (a - c = 2 ∨ a - c = 4) ∧ b - c = 3 := by
  decide

theorem hypercharge_norm :
    3 * (-(1 : ℚ) / 3) + 2 * (1 / 2) + 0 = 0 ∧
    2 * (3 * (1 / 3 : ℚ) ^ 2 + 2 * (1 / 2) ^ 2) = 5 / 3 ∧
    (1 / 6 : ℚ) + 1 / 3 + 1 / 2 = 1 := by
  norm_num

theorem weyl_lifts_not_level_matched :
    (22 + 22 + 22 + 30 + 24) % 48 = 24 ∧ (22 + 22 + 14 + 30 + 32) % 48 = 24 := by
  norm_num

theorem model_b_numbers :
    (4 + 4 + 4 + 16 + 16 + 196) + (36 + 4 + 4 + 4) = 2 * 144 ∧
    8 + 3 + 8 + 35 + 8 + 8 + 8 = 78 ∧ 2 + 1 + 2 + 5 + 2 + 2 + 8 = 22 ∧
    2 * ((2 * (1 / 6 : ℚ) ^ 2 + (1 / 3) ^ 2) + (5 * (1 / 6) ^ 2 + (5 / 6) ^ 2)
      + (3 * (1 / 2) ^ 2 + (1 / 6) ^ 2 + 2 * (5 / 6) ^ 2) + 1) = 25 / 3 := by
  norm_num

end FourDStrings.FrontA5
