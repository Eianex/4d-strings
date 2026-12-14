import Mathlib

/-!
# FourDStrings.LeechSixA

Finite certificates for the 6A orbifold of the Leech lattice theory.
See `notes/leech-6a-orbifold.md`.

* The 24-bit words `golayGens` span the extended binary Golay code: the code they span has
  weight enumerator `1 + 759 x⁸ + 2576 x¹² + 759 x¹⁶ + x²⁴` (`golay_weight_enumerator`).
* `perm6A` is a permutation of `{0, …, 23}` that maps the code to itself (`perm6A_preserves`),
  so it lies in the Mathieu group `M24 = Aut(Golay)`. Its cycle shape is `1² 2² 3² 6²`
  (`perm6A_cycle_shape`): the class 6A.
* The multiplicity of the eigenvalue `e(a/6)` of the 6A permutation on `ℝ²⁴` is
  `8, 2, 4, 4, 4, 2` for `a = 0, …, 5` (`eigen_multiplicities`). These are exactly the numbers of
  invariant weight-one states found in the `gᵃ`-twisted sectors of the orbifold with the
  standard lift (numerical, `tests/test_leech_orbifold.py`).
* The Möller–Scheithauer bound (arXiv:1910.04947, Thm 5.3) for this cycle shape:
  the coefficients `c₆(m) = 12, -4, -3, 1` (`m = 1, 2, 3, 6`) solve `Σ_m c₆(m) gcd(t, m) = 6/t`
  for every `t ∣ 6` (`bound_coefficients`), and the bound is
  `24 + Σ_m c₆(m) · #cycles(gᵐ) = 48` (`dimension_bound`).
* With `dim V₁ = 48`, Schellekens' relation `h∨ / k = (dim V₁ - 24) / 24` gives `h∨ = k` for every
  simple factor; for `A₅, C₂, A₁` the dual Coxeter numbers are `6, 3, 2`, and
  `1/6 + 1/3 + 1/2 = 1` (`levels_sum`).
-/

namespace FourDStrings.LeechSixA

/-- Twelve generators of the extended binary Golay code (bit `i` = coordinate `i`), the extended
quadratic-residue code of length 24 in row-reduced form (`src/strings4d/leech.py`). -/
def golayGens : List ℕ :=
  [13062145, 4845570, 13938692, 7221256, 10170384, 11952160, 15515712, 2019456, 4038912,
   8077824, 11654144, 14919680]

/-- The codeword `Σ_{k ∈ s} golayGens[k]` for the bitmask `s < 2¹²`. -/
def word (s : ℕ) : ℕ :=
  (List.range 12).foldl (fun acc k => if s.testBit k then acc ^^^ golayGens.getD k 0 else acc) 0

/-- Hamming weight of a 24-bit word. -/
def weight (x : ℕ) : ℕ := ((List.range 24).filter fun i => x.testBit i).length

/-- Number of codewords of each weight `0, 4, 8, …, 24`. -/
def weightCounts : List ℕ :=
  (List.range 7).map fun j => ((List.range 4096).filter fun s => weight (word s) = 4 * j).length

theorem golay_weight_enumerator : weightCounts = [1, 0, 759, 2576, 759, 0, 1] := by
  decide +kernel

/-- An element of `M24` with cycle shape `1² 2² 3² 6²`: `i ↦ perm6A[i]`. -/
def perm6A : List ℕ :=
  [4, 0, 2, 10, 1, 6, 19, 7, 18, 20, 12, 16, 3, 17, 5, 13, 15, 23, 14, 8, 9, 22, 21, 11]

def applyPerm (x : ℕ) : ℕ :=
  (List.range 24).foldl (fun acc i => if x.testBit i then acc ||| 2 ^ perm6A.getD i 0 else acc) 0

theorem perm6A_is_perm : perm6A.Nodup ∧ ∀ i ∈ perm6A, i < 24 := by decide

/-- Certificate: the image of generator `k` is the sum of the generators listed here. -/
def certs : List (List ℕ) :=
  [[3, 4, 5, 11], [0, 3, 5, 8], [2, 3, 9, 11], [3, 8, 10], [1, 3, 8, 9, 11], [5, 6, 9, 11],
   [5, 8, 11], [3, 5, 7, 8, 9], [8, 9], [5, 8, 9], [3, 5, 9, 11], [11]]

def xorOf (ks : List ℕ) : ℕ := ks.foldl (fun acc k => acc ^^^ golayGens.getD k 0) 0

/-- `perm6A` maps every generator into the code, hence the code onto itself. -/
theorem perm6A_preserves :
    (List.range 12).all (fun k => applyPerm (golayGens.getD k 0) = xorOf (certs.getD k [])) := by
  decide +kernel

/-- Period of the point `i` under `perm6A` (searched up to 24). -/
def period (i : ℕ) : ℕ :=
  ((List.range 24).map (· + 1)).find? (fun k => (Nat.iterate (fun j => perm6A.getD j 0) k i) = i)
    |>.getD 0

/-- Number of points with period `ℓ`, for `ℓ = 1, …, 6`: `ℓ · m_ℓ` for shape `1² 2² 3² 6²`. -/
theorem perm6A_cycle_shape :
    (List.range 6).map (fun l => ((List.range 24).filter fun i => period i = l + 1).length)
      = [2, 4, 6, 0, 0, 12] := by
  decide +kernel

/-! ## Arithmetic of the 6A frame shape -/

/-- The 6A shape as `(ℓ, m_ℓ)` pairs. -/
def shape6A : List (ℕ × ℕ) := [(1, 2), (2, 2), (3, 2), (6, 2)]

/-- Multiplicity of the eigenvalue `e(a/6)` of a permutation with shape `shape6A`: an `ℓ`-cycle
contributes one eigenvector for each `ℓ`-th root of unity. -/
def eigenMult (a : ℕ) : ℕ :=
  (shape6A.filter fun p => 6 ∣ a * p.1).foldl (fun acc p => acc + p.2) 0

theorem eigen_multiplicities : (List.range 6).map eigenMult = [8, 2, 4, 4, 4, 2] := by decide

/-- Number of cycles of `gᵐ`: an `ℓ`-cycle splits into `gcd(ℓ, m)` cycles. -/
def cyclesOfPower (m : ℕ) : ℕ := shape6A.foldl (fun acc p => acc + p.2 * Nat.gcd p.1 m) 0

theorem cycles_of_powers : [1, 2, 3, 6].map cyclesOfPower = [8, 12, 16, 24] := by decide

/-- Coefficients `c₆(m)` of the second dimension formula, `m = 1, 2, 3, 6`. -/
def c6 : List (ℕ × ℤ) := [(1, 12), (2, -4), (3, -3), (6, 1)]

theorem bound_coefficients :
    [1, 2, 3, 6].map (fun t => (c6.map fun p => p.2 * (Nat.gcd t p.1 : ℤ)).sum)
      = [6, 3, 2, 1] := by decide

theorem dimension_bound :
    24 + (c6.map fun p => p.2 * (cyclesOfPower p.1 : ℤ)).sum = 48 := by decide

theorem levels_sum : (1 : ℚ) / 6 + 1 / 3 + 1 / 2 = 1 := by norm_num

end FourDStrings.LeechSixA
