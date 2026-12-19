import Mathlib

/-!
# Hypercharge glue with a confining hidden group (R730–R731)

Author: opus-5.5-high (2026-12-17). Note: `notes/core-38.md`.
Code: `src/strings4d/core_thirtyeight.py`. Generalises `FourDStrings.HyperchargeGlue` (R720).

Setting. `Γ` is even and self-dual; `S = A2 ⊕ A1` (colour, `su(2)_L`) and `H` (hidden, level 1)
are root sublattices, and `Y ⊥ S ⊕ H`. Fractional charges are allowed only if the hidden centre
compensates them: there is a class `c ∈ H*/H` with `Y · x + t/3 + d/2 + ⟨c, x⟩ ∈ ℤ` for every
`x ∈ Γ`. As in R720, self-duality gives `v ∈ Γ` of class `((2, 1), c)` with orthogonal
projection `Y`, so `|v|² = 7/6 + μ(c) + |Y|²` (shortest representative) is even.

Integer units used below: `K = 6 k_Y = 12 |Y|²`, `H = 12 μ(c) = 24 h_c` (an integer for every
centre built from the primes 2 and 3 at level 1), `|v|² = 2N`, so `14 + H + K = 24 N`.
Equivalently `h_J = 1/3 + 1/4 + h_c + k_Y/4 = N` is an integer.

* `ladder`: `K = kmin6 H + 24 m`, `m ≥ 0`, with `kmin6 H = 24 - (14 + H) % 24`
  (`k_Y = k_min + 4 m`);
* `window`: `1.26 ≤ k_Y ≤ 1.7` forces `k_Y ∈ {4/3, 3/2, 5/3}` with `h_c ≡ 1/12, 1/24, 0`;
* `no_root_of_heavy_class`, `root_in_window`: the shortest `v` is a root (a gauge boson joining
  colour, `su(2)_L` and `H`, GUT-like) only for `c = 0`, `k_Y = 5/3` (SU(5), R720);
* `table`: `kmin6` for every class of su(2), su(3), su(4), su(6), so(2n), E6, E7;
* `d4e7e8_window`: at D4 + E7 + E8 (hidden su(3)₁³ × su(2)₁ × su(2)₃) the window glue is
  `h ≡ 0` (`k_Y = 5/3`) or one su(3) class with the su(2)₃ class (`h ≡ 1/12`, `k_Y = 4/3`);
* `astra_37_15`: the centre element found at the 37/15 point (colour, su(5) × su(5) of class ±1)
  has `h_J = 2`.
-/

namespace FourDStrings.HyperchargeGlueHidden

/-- `6 k_min` for a glue class with `24 h_c = H`. -/
def kmin6 (H : ℕ) : ℕ := 24 - (14 + H) % 24

/-- The ladder: `K ≥ 24 - (14 + H) % 24` and `K` lies in that class modulo 24. -/
theorem ladder (K H N : ℤ) (hJ : 14 + H + K = 24 * N) (hK : 0 < K) :
    24 - (14 + H) % 24 ≤ K ∧ (K - (24 - (14 + H) % 24)) % 24 = 0 := by
  omega

/-- The window `1.26 ≤ K/6 ≤ 1.7` (i.e. `756 ≤ 100 K ≤ 1020`). -/
theorem window (K H N : ℤ) (hJ : 14 + H + K = 24 * N) (h1 : 756 ≤ 100 * K)
    (h2 : 100 * K ≤ 1020) :
    (K = 8 ∧ H % 24 = 2) ∨ (K = 9 ∧ H % 24 = 1) ∨ (K = 10 ∧ H % 24 = 0) := by
  omega

/-- If the hidden class is heavier than `5/6` (`H > 10`), `|v|² ≥ 4`: no root, no GUT boson. -/
theorem no_root_of_heavy_class (K H N : ℤ) (hJ : 14 + H + K = 24 * N) (hK : 0 < K)
    (hH : 10 < H) : 2 ≤ N := by
  omega

/-- In the window a root (`N = 1`) needs the trivial class (`H = 0`, `k_Y = 5/3`), given that
a nontrivial class has `μ(c) ≥ 1/2` (`H ≥ 6`). -/
theorem root_in_window (K H N : ℤ) (hJ : 14 + H + K = 24 * N) (h1 : 756 ≤ 100 * K)
    (h2 : 100 * K ≤ 1020) (hH : H = 0 ∨ 6 ≤ H) (hN : N = 1) : H = 0 ∧ K = 10 := by
  omega

/-- `6 k_min` per class (`H = 24 h`): trivial 10 (5/3); su(2) 4 (2/3); su(3) 2 (1/3);
su(4) 1 (1/6) and 22 (11/3); su(6) 24 (4), 18 (3), 16 (8/3); so(2n) vector 22 (11/3);
spinors of so(10), so(14), so(16): 19 (19/6), 13 (13/6), 10 (5/3); E6 18 (3); E7 16 (8/3). -/
theorem table :
    kmin6 0 = 10 ∧ kmin6 6 = 4 ∧ kmin6 8 = 2 ∧ kmin6 9 = 1 ∧ kmin6 12 = 22 ∧
    kmin6 10 = 24 ∧ kmin6 16 = 18 ∧ kmin6 18 = 16 ∧ kmin6 15 = 19 ∧ kmin6 21 = 13 ∧
    kmin6 24 = 10 := by
  decide

/-- D4 + E7 + E8: `a` nontrivial su(3)₁ classes (`h = 1/3` each), the su(2)₁ class `b₁`
(`h = 1/4`) and the su(2)₃ class `b₂` (`h = 3/4`) give `24 h = 8 a + 6 b₁ + 18 b₂`; the window
needs `24 h % 24 ≤ 2`: either `h ≡ 0` (`k_Y = 5/3`) with `a ∈ {0, 3}` and `b₁ = b₂`, or
`h ≡ 1/12` (`k_Y = 4/3`) with one su(3) class and the su(2)₃ class only. -/
theorem d4e7e8_window :
    ∀ a : Fin 4, ∀ b₁ b₂ : Fin 2, (8 * a.val + 6 * b₁.val + 18 * b₂.val) % 24 ≤ 2 →
      ((a.val = 0 ∨ a.val = 3) ∧ b₁ = b₂) ∨ (a.val = 1 ∧ b₁.val = 0 ∧ b₂.val = 1) := by
  decide

/-- The 37/15 point of Astra's line: colour (1/3) + doublet (1/4) + su(5) class ±1 twice
(2/5 + 2/5) + `k_Y/4` is the integer 2. -/
theorem astra_37_15 : (37 / 15 : ℚ) / 4 + 1 / 4 + 1 / 3 + 2 / 5 + 2 / 5 = 2 := by
  norm_num

end FourDStrings.HyperchargeGlueHidden
