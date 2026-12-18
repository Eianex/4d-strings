import Mathlib

/-!
# FourDStrings.TwistSelection — why the right twist is ⅙ + ⅓ + ½ (core of R1800–R1802)

Author: opus-5.5-b (2026-12-18). Registry: R5009–R5011 (task #638).
Formalises the arithmetic of front-b-36 (R1800–R1802), proved there on paper and checked by code.

* `fixes_all_powers_iff` (R5009): a right twist of order 6 acting on the three internal planes with
  angles `a/6, b/6, c/6` (`a, b, c ∈ ℤ/6` non-zero, so no plane is fixed by the twist itself, and
  `a + b + c = 0`, the usual supersymmetry-of-the-worldsheet condition) has *every* proper power
  `g², g³, g⁴` fixing some plane iff `{a, b, c}` is `{1, 2, 3}` or `{5, 4, 3}` (its conjugate): the
  angles `⅙, ⅓, ½`, with `⅙ + ⅓ + ½ = 1` — Z6-II. `z6i_fails`: Z6-I `(1, 1, 4)` has `g²`, `g⁴` with
  no fixed plane. By the lemma of R1800 (a power fixing a plane pairs the two helicities), this is
  "every non-trivial orbit of length > 1 is vector-like".
* `norm_ladder` (R5010): with the 6A left vacuum energies `E₀ = −1, E₁ = −⅙, E₂ = −⅓, E₃ = −½` and
  oscillator modes in `(1/m) ℕ` (`m = 1, 6, 3, 2`), a non-zero massless momentum has
  `p² = −2E_k`: `2, ⅓, ⅔, 1`. So a family charge (`q² = ⅓`) only lives in the sectors `±1`.
* `coset_vectorlike_iff` (R5011): for a shift class `h` in an abelian group, `−h = h` iff the order
  of `h` divides 2; `net_index`: the net index `D₁([q ∈ C] − [−q ∈ C])` is `D₁` or `0`, as in R1802.
-/

namespace FourDStrings.TwistSelection

/-- Does `g^d` fix some plane of the right twist `(a, b, c)/6`? -/
def FixesPlane (a b c d : ZMod 6) : Prop := d * a = 0 ∨ d * b = 0 ∨ d * c = 0

instance (a b c d : ZMod 6) : Decidable (FixesPlane a b c d) :=
  inferInstanceAs (Decidable (_ ∨ _ ∨ _))

/-- The angle multiset is `{1, 2, 3}` or its conjugate `{5, 4, 3}`. -/
def IsZ6II (a b c : ZMod 6) : Prop :=
  (a, b, c) ∈ ([(1, 2, 3), (1, 3, 2), (2, 1, 3), (2, 3, 1), (3, 1, 2), (3, 2, 1),
    (5, 4, 3), (5, 3, 4), (4, 5, 3), (4, 3, 5), (3, 5, 4), (3, 4, 5)] : List (ZMod 6 × ZMod 6 × ZMod 6))

instance (a b c : ZMod 6) : Decidable (IsZ6II a b c) := inferInstanceAs (Decidable (_ ∈ _))

/-- **R5009.** Every proper power fixes a plane ⇔ Z6-II. -/
theorem fixes_all_powers_iff : ∀ a b c : ZMod 6, a ≠ 0 → b ≠ 0 → c ≠ 0 → a + b + c = 0 →
    ((FixesPlane a b c 2 ∧ FixesPlane a b c 3 ∧ FixesPlane a b c 4) ↔ IsZ6II a b c) := by
  decide

/-- The twist itself (and `g⁵`) fixes no plane, so the `⅙` sectors are the only ones not paired. -/
theorem z6ii_generator_free : ¬ FixesPlane 1 2 3 1 ∧ ¬ FixesPlane 1 2 3 5 := by
  decide

/-- Z6-I `(1, 1, 4)`: `g²` and `g⁴` fix no plane. -/
theorem z6i_fails : ¬ FixesPlane 1 1 4 2 ∧ ¬ FixesPlane 1 1 4 4 ∧ FixesPlane 1 1 4 3 := by
  decide

theorem angles_sum : (1 / 6 + 1 / 3 + 1 / 2 : ℚ) = 1 := by norm_num

/-- The 6A sectors `0, ±1, ±2, 3`: left vacuum energy and oscillator mode denominator. -/
def sectors : List (ℚ × ℕ) := [(-1, 1), (-1 / 6, 6), (-1 / 3, 3), (-1 / 2, 2)]

/-- **R5010.** In every sector a non-zero massless momentum has `p² = −2 E_k`
(`p²/2 + N + E_k = 0`, `N ∈ (1/m) ℕ`). -/
theorem norm_ladder : ∀ s ∈ sectors, ∀ n : ℕ, ∀ p2 : ℚ,
    p2 = -2 * s.1 - 2 * n / s.2 → 0 < p2 → p2 = -2 * s.1 := by
  intro s hs n p2 hp hpos
  simp only [sectors, List.mem_cons, List.not_mem_nil, or_false] at hs
  rcases hs with rfl | rfl | rfl | rfl <;>
  · simp only at hp ⊢
    rcases Nat.eq_zero_or_pos n with h0 | h0
    · subst h0; simp at hp; linarith
    · have : (1 : ℚ) ≤ n := by exact_mod_cast h0
      rw [hp] at hpos
      norm_num at hpos
      linarith

/-- The ladder values `2, ⅓, ⅔, 1` (= `2 · (1, ⅙, ⅓, ½)`); the family norm `⅓` occurs only in the
`±1` sector. -/
theorem ladder_values :
    (sectors.map fun s => -2 * s.1) = [2, 1 / 3, 2 / 3, 1] ∧
      ((sectors.map fun s => -2 * s.1).filter (· = 1 / 3)).length = 1 := by
  norm_num [sectors]

/-- **R5011.** A coset `I* + h` equals `I* − h` iff the order of `h` divides 2. -/
theorem coset_vectorlike_iff {G : Type*} [AddCommGroup G] (h : G) :
    -h = h ↔ addOrderOf h ∣ 2 := by
  rw [addOrderOf_dvd_iff_nsmul_eq_zero, two_nsmul, neg_eq_iff_add_eq_zero]

/-- The net index per family charge, `D₁ ([q ∈ C] − [−q ∈ C])`: `0` for a vector-like coset
(both or neither) and `±D₁` otherwise. -/
theorem net_index (D : ℤ) (inq inmq : Bool) :
    D * ((inq.toNat : ℤ) - inmq.toNat) ∈ ({0, D, -D} : Set ℤ) := by
  cases inq <;> cases inmq <;> simp

end FourDStrings.TwistSelection
