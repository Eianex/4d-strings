import Mathlib

/-!
# FourDStrings.FrontA4

Arithmetic behind `notes/front-a-4.md` (R1130–R1137): the lifts of the 6A-shaped Weyl element
(6)(6)(3,3)(2,2,1,1) of N(A₅⁴D₄) written as shifts V in twelfths (`strings4d.front_a4`).

* `block3_always_abelian`: in the block with two 3-cycles the lift is
  `(4+t, t, t−4, 4−t, −t, −4−t)/12` with `t` odd; its six entries are distinct mod 12, so no
  root of that SU(6) survives (the block stays U(1)⁵ in every lift).
* `block4_su3_pair`: in the block with two 2-cycles, `(3+A, A−3, 3+B, B−3, C, D)` with `A = B`,
  `C = 3 + A` and `D = −(2A + 2B + C)` gives `D ≡ A − 3` exactly when `A` is even: the pattern
  `(x, y, x, y, x, y)`, i.e. SU(3) × SU(3).
* `lift_norms`: `144 V²` of the representatives (288, 288, 336, colour 288) are multiples of 48,
  i.e. `V² ∈ ℤ/3` (level matching).
* `lift_count`: `1296 + 5184 + 5184 = 11664 = 6⁶ / 4` order-six lifts are level matched.
* `nsv_frames`: `D_k² = det′/|A_k|` in the shift frame `(1, 1, 2)` and in the rotation frame
  `(6, 3, 4)` (front-b-2 element) and `(2, 1, 4)` (colour element).
* `gauge_dimension`: `8 + 8 + 3 + 17 = 36` vectors of rank `2 + 2 + 1 + 17 = 22`.
-/

namespace FourDStrings.FrontA4

theorem block3_always_abelian :
    ∀ t : ZMod 12, t.val % 2 = 1 →
      [4 + t, t, t - 4, 4 - t, -t, -4 - t].Nodup := by
  decide

theorem block4_su3_pair :
    ∀ A : ZMod 12, (-(2 * A + 2 * A + (3 + A)) = A - 3 ↔ A.val % 2 = 0) := by
  decide

theorem lift_norms :
    3 * 70 + (9 + 9 + 25 + 1 + 1 + 25) + 8 = 6 * 48 ∧
    3 * 70 + (9 + 9 + 25 + 1 + 9 + 49) + 24 = 7 * 48 ∧
    3 * 70 + 6 * 9 + 24 = 6 * 48 ∧
    2 * 70 + 2 * (1 + 25 + 9 + 1 + 25 + 1) + 24 = 6 * 48 := by
  norm_num

theorem lift_count : 1296 + 5184 + 5184 = 6 ^ 6 / 4 := by norm_num

theorem nsv_frames :
    (12 = 12 * 1 ^ 2 ∧ 9 = 9 * 1 ^ 2 ∧ 16 = 4 * 2 ^ 2) ∧
    (2 ^ 6 * 3 ^ 5 = 432 * 6 ^ 2 ∧ 3 ^ 8 = 729 * 3 ^ 2 ∧ 2 ^ 12 = 256 * 4 ^ 2) ∧
    (2 ^ 6 * 3 ^ 5 = 3888 * 2 ^ 2 ∧ 3 ^ 8 = 6561 * 1 ^ 2 ∧ 2 ^ 12 = 256 * 4 ^ 2) := by
  norm_num

theorem gauge_dimension : 8 + 8 + 3 + 17 = 36 ∧ 2 + 2 + 1 + 17 = 22 := by norm_num

end FourDStrings.FrontA4
