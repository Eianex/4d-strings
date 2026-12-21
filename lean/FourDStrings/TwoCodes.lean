import Mathlib
import FourDStrings.Democracy

/-!
# FourDStrings.TwoCodes — the four-plane construction and A29 share one skeleton (R5021–R5022)

Author: opus-5.5-b (2026-12-21). Registry: R5021–R5022 (task #638). Answers the question of
`notes/panorama-4d.md` §24–25 (how the four-plane construction relates to the three permuted
blocks of A29) at the level of glue codes.

Both constructions are **four pieces glued by a length-4 code**, one piece carrying spacetime:

* construction 1 (front B, R2083–R2086, `Democracy`): four `A₂(2)` (spacetime `K` + three family
  lines), 2-part glue over `𝔽₄`, each touched piece contributes `½`; the democratic glue is the
  repetition code (all words of weight 4, `|H_P| = 1`), with `S₄` on the pieces (R5002–R5003);
* construction 2 (front A, A29, R2240–R2246): four `E₆` blocks (block 4 carries the spacetime plane
  `F`; blocks 1–3 are permuted by the 3-cycle), glue over `𝔽₃` (`E₆*/E₆ = ℤ₃`), each touched block
  contributes `4/3 mod 2`, so isotropy is "every weight ≡ 0 mod 3": the **tetracode**.

* `tetra_weights`, `tetra_hP` (R5021): every non-zero tetracode word has weight 3 (it misses exactly
  one block) and for each block `P` exactly 3 words (the zero word included) miss `P`.
* `tetra_S4` (R5021): every permutation of the four blocks is realised by a sign change preserving the
  tetracode (signed permutations: `GL(2, 3)`, order 48), so the blocks — spacetime block included —
  are as interchangeable as the four planes of the repetition glue.
* `cycle_signs` (R5022): the 3-cycle `1 → 2 → 3 → 1` fixing block 4 preserves the tetracode exactly
  for the signs `±(1, −1, −1, 1)` (reproduces front-a-29 `glue_signs`, R2240). So the A29 twist is an
  element of the stabiliser `S₃` of the spacetime block: the family permutation of construction 1
  (R2205), promoted to part of the orbifold.
* `isotropy_values`: `4/3 · 3 = 4` (even) while `4/3 · w` is not an even integer for `w = 1, 2, 4`;
  and `½ · 4 = 2` for the repetition code.

The exhaustive classification (of the 130 two-dimensional ternary codes of length 4, exactly 8 are
isotropic, all tetracodes with the full `S₄`; over `𝔽₄`, 13 isotropic glues of which only the
repetition one is democratic, R5000) is checked in `tests/test_opus_b_two_codes.py`.
-/

namespace FourDStrings.TwoCodes

abbrev Word := ZMod 3 × ZMod 3 × ZMod 3 × ZMod 3

def get (w : Word) : Fin 4 → ZMod 3 := ![w.1, w.2.1, w.2.2.1, w.2.2.2]

/-- The tetracode of `N(E₆⁴)` as used in front-a-29 (`niemeier_e6.TETRACODE`). -/
def T : List Word :=
  [(0, 0, 0, 0), (0, 1, 1, 1), (0, 2, 2, 2), (1, 0, 1, 2), (1, 1, 2, 0), (1, 2, 0, 1),
   (2, 0, 2, 1), (2, 1, 0, 2), (2, 2, 1, 0)]

def wt (w : Word) : ℕ :=
  (decide (w.1 ≠ 0)).toNat + (decide (w.2.1 ≠ 0)).toNat + (decide (w.2.2.1 ≠ 0)).toNat +
    (decide (w.2.2.2 ≠ 0)).toNat

/-- `T` is closed under addition and has 9 words. -/
theorem tetra_linear : T.length = 9 ∧ ∀ u ∈ T, ∀ v ∈ T, u + v ∈ T := by
  decide

/-- **R5021 (a).** Non-zero words have weight 3. -/
theorem tetra_weights : ∀ w ∈ T, w ≠ 0 → wt w = 3 := by
  decide

/-- **R5021 (b).** Exactly 3 words (zero included) miss each block. -/
theorem tetra_hP : ∀ P : Fin 4, (T.filter fun w => get w P = 0).length = 3 := by
  decide

/-- Apply a permutation (list of images, as in `Democracy.perms`) and signs to a word:
coordinate `i` of the image is `ε i · w (π⁻¹ i)`, i.e. block `π j` receives `w j`. -/
def act (π : List (Fin 4)) (ε : Word) (w : Word) : Word :=
  let src : Fin 4 → Fin 4 := fun i =>
    if π.getD 0 0 = i then 0 else if π.getD 1 0 = i then 1 else if π.getD 2 0 = i then 2 else 3
  (get ε 0 * get w (src 0), get ε 1 * get w (src 1), get ε 2 * get w (src 2),
    get ε 3 * get w (src 3))

def signs : List Word :=
  [(1, 1, 1, 1), (1, 1, 1, 2), (1, 1, 2, 1), (1, 1, 2, 2), (1, 2, 1, 1), (1, 2, 1, 2),
   (1, 2, 2, 1), (1, 2, 2, 2), (2, 1, 1, 1), (2, 1, 1, 2), (2, 1, 2, 1), (2, 1, 2, 2),
   (2, 2, 1, 1), (2, 2, 1, 2), (2, 2, 2, 1), (2, 2, 2, 2)]

def Preserves (π : List (Fin 4)) (ε : Word) : Prop := ∀ w ∈ T, act π ε w ∈ T

instance (π : List (Fin 4)) (ε : Word) : Decidable (Preserves π ε) :=
  inferInstanceAs (Decidable (∀ _ ∈ _, _))

/-- **R5021 (c).** Each of the 24 permutations of the blocks is realised by exactly two sign
vectors (`±ε`): 48 signed permutations, all of `S₄` on the blocks. -/
theorem tetra_S4 : ∀ π ∈ Democracy.perms,
    (signs.filter fun ε => decide (Preserves π ε)).length = 2 := by
  decide

/-- The 3-cycle `1 → 2 → 3 → 1` (0-indexed `0 → 1 → 2 → 0`) fixing block 4. -/
def cycle : List (Fin 4) := [1, 2, 0, 3]

/-- **R5022.** The signs (indexed by the *target* block) for which the 3-cycle preserves the
tetracode are `±(1, −1, 1, −1)` (`2 = −1` in `ZMod 3`). Indexed by the *source* block, as in
front-a-29 `glue_signs` (`ε_target(i) = e_source(π⁻¹ i)`), this is `±(1, −1, −1, 1)` (R2240). -/
theorem cycle_signs : signs.filter (fun ε => decide (Preserves cycle ε)) = [(1, 2, 1, 2), (2, 1, 2, 1)] := by
  decide

/-- Isotropy arithmetic: weight 3 is the only non-zero weight `≤ 4` with `4/3 · w` an even integer;
the repetition weight 4 gives `½ · 4 = 2`. -/
theorem isotropy_values :
    (4 / 3 * 3 : ℚ) = 2 * 2 ∧ (∀ w ∈ ({1, 2, 4} : Finset ℕ), ∀ n : ℤ, (4 / 3 * w : ℚ) ≠ 2 * n) ∧
      (1 / 2 * 4 : ℚ) = 2 := by
  refine ⟨by norm_num, ?_, by norm_num⟩
  intro w hw n h
  simp only [Finset.mem_insert, Finset.mem_singleton] at hw
  rcases hw with rfl | rfl | rfl <;> push_cast at h
  · have : (2 : ℚ) = 3 * n := by linarith
    have : (2 : ℤ) = 3 * n := by exact_mod_cast this
    omega
  · have : (4 : ℚ) = 3 * n := by linarith
    have : (4 : ℤ) = 3 * n := by exact_mod_cast this
    omega
  · have : (8 : ℚ) = 3 * n := by linarith
    have : (8 : ℤ) = 3 * n := by exact_mod_cast this
    omega

/-- **R5023 (determinants).** `det A₂(2)⁴ = 12⁴`. Gluing the 2-parts by the repetition code (index 4)
gives `1296 = det(A₂ ⊗ D₄)`; gluing the 3-parts by the tetracode (index 9) gives `256 = det E₈(2)`;
both (index 36) give `16 = det(D₄ ⊕ D₄)`. -/
theorem two_primes_dets :
    (12 : ℕ) ^ 4 = 20736 ∧ 20736 / 4 ^ 2 = 1296 ∧ 20736 / 9 ^ 2 = 256 ∧ 20736 / 36 ^ 2 = 16 ∧
      (1296 : ℕ) = 3 ^ 4 * 4 ^ 2 ∧ (256 : ℕ) = 2 ^ 8 ∧ (16 : ℕ) = 4 * 4 := by
  norm_num

/-- **R5026.** In a 6A fixed lattice `det S = 1296 / D_L²` with `D_L ∈ {1, 3}` (R1490, R2083), so
`det S ∈ {1296, 144}`: the extra (3-adic) glue among the four planes has order `D_L ≤ 3`, at most one
`ℤ/3`. The full tetracode (order 9) would give `det S = 16` (with the 2-adic glue) or `256` (without):
neither is a 6A fixed lattice. -/
theorem partial_three_glue : ∀ D ∈ ({1, 3} : Finset ℕ),
    (20736 / (4 * D) ^ 2 = 1296 / D ^ 2) ∧ 1296 / D ^ 2 ≠ 16 ∧ 1296 / D ^ 2 ≠ 256 ∧
      (∀ d : ℕ, 1296 = 16 * d ^ 2 → d = 9) := by
  intro D hD
  simp only [Finset.mem_insert, Finset.mem_singleton] at hD
  refine ⟨?_, ?_, ?_, ?_⟩
  · rcases hD with rfl | rfl <;> norm_num
  · rcases hD with rfl | rfl <;> norm_num
  · rcases hD with rfl | rfl <;> norm_num
  · intro d hd
    have h81 : d ^ 2 = 81 := by omega
    have hle : d ≤ 9 := by nlinarith
    interval_cases d <;> omega

/-- The eight tetracodes: the sign images `ε · T`. -/
def signImage (ε : Word) : List Word :=
  T.map fun w => (ε.1 * w.1, ε.2.1 * w.2.1, ε.2.2.1 * w.2.2.1, ε.2.2.2 * w.2.2.2)

/-- **R5027.** The family shift classes of front B are tetracode words. A line class
`t ∈ 𝔽₃³` (lines `L₁, L₂, L₃`) is level-matched and non-zero (`Σ tᵢ² = 0`, R5014) iff the word
`(0, t)` (no component on the spacetime plane `K`) is a non-zero isotropic vector of the planes'
3-adic form (weight 3), iff it lies in some tetracode; and then it lies in exactly two of the eight
tetracodes (4 of the 16 sign vectors). -/
theorem shifts_are_tetracode_words : ∀ t₁ t₂ t₃ : ZMod 3, (t₁, t₂, t₃) ≠ (0, 0, 0) →
    ((t₁ ^ 2 + t₂ ^ 2 + t₃ ^ 2 = 0 ↔ wt (0, t₁, t₂, t₃) = 3) ∧
     (t₁ ^ 2 + t₂ ^ 2 + t₃ ^ 2 = 0 ↔ ∃ ε ∈ signs, ((0, t₁, t₂, t₃) : Word) ∈ signImage ε) ∧
     (t₁ ^ 2 + t₂ ^ 2 + t₃ ^ 2 = 0 →
        (signs.filter fun ε => decide (((0, t₁, t₂, t₃) : Word) ∈ signImage ε)).length = 4)) := by
  decide

end FourDStrings.TwoCodes
