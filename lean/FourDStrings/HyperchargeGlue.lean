import Mathlib

/-!
# Hypercharge glue: `k_Y ≥ 5/3` from charge quantisation (R720)

Author: opus-5.5-high (2026-12-17). Note: `notes/core-37.md`.
Code: `src/strings4d/core_thirtyseven.py`.

Setting. `Γ` is an even self-dual lattice and `S = A2 ⊕ A1 ⊂ Γ` holds the level-1 colour and
`su(2)_L` roots. `S*/S = ℤ/3 × ℤ/2` has the discriminant pairing
`⟨(t, d), (t', d')⟩ = 2tt'/3 + dd'/2 (mod 1)`. Charge quantisation in the Standard Model says
`Y ≡ φ(t, d) = -(t/3 + d/2) (mod 1)` on a state of class `(t, d)`. The paper proof (note §2)
has two steps:

* the character `φ` is `x ↦ -⟨s, x⟩` for exactly one class `s`, namely `(2, 1)` (colour `3̄`,
  doublet; shortest norm `2/3 + 1/2 = 7/6`): `glue_class_unique`, scaled by 6;
* self-duality gives `v ∈ Γ` of class `s` with orthogonal projection `Y`. For the shortest such
  `v`, `|v|² = 2n` is even and `|Y|² = 2n - 7/6`. So `|Y|² ≥ 5/6`, `k_Y = 2|Y|² = 5/3 + 4m`
  with `m ≥ 0`, and equality holds iff `v` is a root (`n = 1`): `norm_ge_five_sixths`,
  `kY_ladder`, `equality_iff_root`.
-/

namespace FourDStrings.HyperchargeGlue

/-- The only class `s = (ts, ds)` of `ℤ/3 × ℤ/2` with `-⟨s, x⟩ ≡ φ(x)` for every `x`.
Multiplied by 6, the condition `⟨s, x⟩ + φ(x) ≡ 0` reads `4·ts·t + 3·ds·d - 2t - 3d ≡ 0 (mod 6)`. -/
theorem glue_class_unique :
    ∀ ts : Fin 3, ∀ ds : Fin 2,
      (∀ t : Fin 3, ∀ d : Fin 2,
        (4 * ts.val * t.val + 3 * ds.val * d.val + 4 * t.val + 3 * d.val) % 6 = 0) ↔
      (ts.val = 2 ∧ ds.val = 1) := by
  decide

/-- An even norm `2n` minus the colour + doublet part `7/6`, if still positive, is
at least `5/6`. -/
theorem norm_ge_five_sixths (y : ℚ) (n : ℤ) (hy : y = 2 * n - 7 / 6) (hpos : 0 < y) :
    5 / 6 ≤ y := by
  have hn : (1 : ℤ) ≤ n := by
    by_contra h
    have h0 : n ≤ 0 := by omega
    have h1 : (n : ℚ) ≤ 0 := by exact_mod_cast h0
    linarith
  have h2 : (1 : ℚ) ≤ n := by exact_mod_cast hn
  linarith

/-- The ladder: `k_Y = 2|Y|² = 5/3 + 4m` with `m ≥ 0`. -/
theorem kY_ladder (y : ℚ) (n : ℤ) (hy : y = 2 * n - 7 / 6) (hpos : 0 < y) :
    ∃ m : ℤ, 0 ≤ m ∧ 2 * y = 5 / 3 + 4 * m := by
  have hn : (1 : ℤ) ≤ n := by
    by_contra h
    have h0 : n ≤ 0 := by omega
    have h1 : (n : ℚ) ≤ 0 := by exact_mod_cast h0
    linarith
  refine ⟨n - 1, by omega, ?_⟩
  rw [hy]
  push_cast
  ring

/-- Equality `|Y|² = 5/6` (`k_Y = 5/3`) holds exactly when the lift `v` is a root (`|v|² = 2`). -/
theorem equality_iff_root (y : ℚ) (n : ℤ) (hy : y = 2 * n - 7 / 6) :
    y = 5 / 6 ↔ n = 1 := by
  constructor
  · intro h
    have h1 : (n : ℚ) = 1 := by linarith
    exact_mod_cast h1
  · intro h
    subst h
    rw [hy]
    norm_num

end FourDStrings.HyperchargeGlue
