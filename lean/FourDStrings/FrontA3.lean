import Mathlib

/-!
# FourDStrings.FrontA3

Arithmetic behind `notes/front-a-3.md` (R1120–R1127): the fixed-point degeneracies of the
(6A | Z6-II) Leech model, the Euler-number family counts of the symmetric benchmarks, and the
sector splits found by the SL(2, ℤ) engine `strings4d.front_a3`.

* `nsv_degeneracies`: `D_k² = det′(1 − g^k) / |A_k|` with `det′ = 2⁶3⁵, 3⁸, 2¹²` and the computed
  discriminants `|A_k| = 1728, 729, 1024` gives `D = 3, 3, 2`.
* `z6ii_fixed_points`: `|1 − ζ₆|² |1 − ζ₃|² |1 − (−1)|² = 1 · 3 · 4 = 12` fixed points of Z6-II.
* `z6ii_euler`: the 24 pairs `(a, b)` generating ℤ₆ each fix 12 points, the other pairs fix tori
  (Euler number 0): `χ = 24 · 12 / 6 = 48`, and `χ / 2 = 24 = 2 + 12 + 6 + 4` (untwisted, ⅙, ⅓, ½).
* `z3_euler`: `χ = 8 · 27 / 3 = 72`, `χ / 2 = 36 = 9 + 27`.
* `leech_net_index`: `3 · 27 + 9 = 90` net chiral multiplets, and the Hamming-graph H(3, 3) pair
  counts of the 27 charges add up to `C(27, 2)`.
-/

namespace FourDStrings.FrontA3

theorem nsv_degeneracies :
    2 ^ 6 * 3 ^ 5 = 1728 * 3 ^ 2 ∧ 3 ^ 8 = 729 * 3 ^ 2 ∧ 2 ^ 12 = 1024 * 2 ^ 2 := by
  norm_num

theorem z6ii_fixed_points : 1 * 3 * 4 = 12 := by norm_num

/-- Pairs `(a, b) ∈ (ℤ/6)²` that generate ℤ/6 (gcd(a, b, 6) = 1). -/
theorem z6ii_generating_pairs :
    ((Finset.univ : Finset (ZMod 6 × ZMod 6)).filter
      (fun p => Nat.gcd (Nat.gcd p.1.val p.2.val) 6 = 1)).card = 24 := by
  decide

theorem z6ii_euler : 24 * 12 / 6 = 48 ∧ 48 / 2 = 24 ∧ 2 + 12 + 6 + 4 = 24 := by norm_num

theorem z3_euler : 8 * 27 / 3 = 72 ∧ 72 / 2 = 36 ∧ 9 + 27 = 36 := by norm_num

theorem leech_net_index :
    3 * 27 + 9 = 90 ∧ 27 * 6 / 2 + 27 * 12 / 2 + 27 * 8 / 2 = Nat.choose 27 2 := by
  decide

end FourDStrings.FrontA3
