import Mathlib

/-!
# FourDStrings.FrontB7 — from 24 families to 3 copies: the arithmetic of the glue

Author: opus-5.5-high (2026-12-17). Note: `notes/front-b-7.md` (R1260–R1266).
Python twin: `src/strings4d/front_b7.py`.

The lattice computations (ground-state groups, their right images, the chirality survey) are in
the Python tests. Formalised here:

* `paired_of_two_torsion`: if `2h ∈ S` then the coset `S + h` is closed under negation, so a
  shift of order 2 can never give an unpaired (chiral) 1/6 sector.
* `d1_table`: for the eight plane classes, `1296 · 12 = det K' · D₁²`, `12 · det K' = 1296 · i²`
  and `i · D₁ = 12` (D₁ = 12 / glue index).
* `d1_values`, `three_divides_iff`: `D₁ = 12 / i` with `i ∣ 12` takes the values 1, 2, 3, 4, 6, 12;
  `3 ∣ D₁ ↔ ¬ 3 ∣ i`; the smallest value divisible by 3 is 3.
* `geometric_sectors`: `24 = 2 + 12 + 6 + 4`, the E-bulk sectors give `s = 2 + 4 = 6`, the
  E-localised sectors `12 + 6 = 3 · 6`, so `s = δ = 6`; the 1/6 sector is `12 = 3 · 4` and the
  Leech one `3 = 3 · 1`.
-/

namespace FourDStrings.FrontB7

theorem paired_of_two_torsion {G : Type*} [AddCommGroup G] (S : AddSubgroup G) (h x : G)
    (h2 : (2 : ℤ) • h ∈ S) (hx : x - h ∈ S) : -x - h ∈ S := by
  have e : -x - h = -(x - h) - (2 : ℤ) • h := by rw [two_zsmul]; abel
  rw [e]
  exact S.sub_mem (S.neg_mem hx) h2

/-- (det K', D₁, glue index i) for Leech 1728, Leech 15552, A1 (1,1,2,3,3,6), A1 (6,6),
A1 (1,3,6,6), A1 (2,2,6,6), A2 (6), A2 (1,3,6). -/
def planeClasses : List (ℕ × ℕ × ℕ) :=
  [(1728, 3, 4), (15552, 1, 12), (432, 6, 2), (15552, 1, 12), (3888, 2, 6), (1728, 3, 4),
   (15552, 1, 12), (972, 4, 3)]

theorem d1_table : ∀ c ∈ planeClasses,
    1296 * 12 = c.1 * c.2.1 ^ 2 ∧ 12 * c.1 = 1296 * c.2.2 ^ 2 ∧ c.2.2 * c.2.1 = 12 := by
  decide

theorem d1_values : (Nat.divisors 12).image (fun i => 12 / i) = {1, 2, 3, 4, 6, 12} := by
  decide

theorem three_divides_iff : ∀ i ∈ Nat.divisors 12, (3 ∣ 12 / i ↔ ¬ 3 ∣ i) := by
  decide

theorem least_chiral_value : ∀ i ∈ Nat.divisors 12, 3 ∣ 12 / i → 3 ≤ 12 / i := by
  decide

theorem geometric_sectors :
    (2 + 12 + 6 + 4 : ℕ) = 24 ∧ (2 + 4 : ℕ) = 6 ∧ (12 + 6 : ℕ) = 3 * 6 ∧
      (12 : ℕ) = 3 * 4 ∧ (3 : ℕ) = 3 * 1 ∧ (6 + 3 * 6 : ℕ) = 4 * 6 := by
  norm_num

end FourDStrings.FrontB7
