import Mathlib

/-!
# FourDStrings.Democracy — the four-plane democracy theorem (glue-code core)

Author: opus-5.5-b (2026-12-18). Registry: R5000–R5005 (task #638).
Formalises the combinatorial core of front-b-43 (R2083, R2084, R2086), which was proved there on
paper and checked by code.

**Setting (hypotheses carried from R2083, not re-derived here).** The fixed lattice `S` of the 6A
twist contains `K ⊕ L₁ ⊕ L₂ ⊕ L₃ = A₂(2)⁴` (the spacetime plane `K` and the three family lines) with
index 4. Each `A₂(2)` has 2-part discriminant group `𝔽₄ = (ℤ/2)²`, whose three non-zero elements all
have quadratic value `½ mod 1`. The 2-part of the glue is the graph `{(x, f₁ x, f₂ x, f₃ x)}` of an
additive map `𝔽₄ → 𝔽₄³` (every non-zero word touches `K`, because the gauge lattice is primitive).

* `Hom`, `Hom.app`: additive maps `𝔽₄ → 𝔽₄`, given by the images of `(1,0)` and `(0,1)`.
* `pattern_valid`, `pattern_realised`: the *contact pattern* of a map (which of the three non-zero
  `x` it sends to a non-zero element) never has exactly two zeros (the kernel is a subgroup), and
  every other pattern occurs. So a glue is, up to what matters here, a triple of valid patterns.
* `weight`: the number of planes a non-zero word touches (`K` always). A word of weight `w` has
  quadratic value `w/2`, so isotropy is "every weight is even".
* `classification` (R5000): an isotropic glue is of exactly one of three types — repetition (three
  words of weight 4), one line (three words of weight 2 through the same line), mixed (one word of
  weight 2, two of weight 4). `count_types`: 1, 3 and 9 contact patterns.
* `d1_of_det` (R5001): with `D₁² · det I = 15552` (Narain–Sarmadi–Vafa, R1490) and
  `det I = 1728 / h²`, `D₁ = 3 h`. `hP g P` is the number of words (zero included) that miss the
  plane `P`; `hP_spacetime`: it is 1 for `K`, so the spacetime plane always carries 3 families.
* `democracy` (R5002): for an isotropic glue the following are equivalent —
  (a) every one of the four planes, used as spacetime, gives `D₁ = 3`;
  (b) the glue is the repetition code;
  (c) no word has weight 2 (no roots of `S` come from the glue);
  (d) the multiset of word supports is invariant under the three adjacent transpositions of the four
      planes `K, L₁, L₂, L₃` (which generate `S₄`).
* `by_type` (R5003): the plane permutations preserving the glue number 24 (all of `S₄`), 4, 4, and
  the planes with `D₁ = 3` number 4, 2, 2 (the others have `D₁ = 12` or `6`): the R2085 table.
* `right_factor` (R5004): `∏ |1 − e^{2πi a}|² = 1 · 3 · 4 = 12` for the Z6-II angles
  `a = ⅙, ⅓, ½` (which add up to 1), and `1296 · 12 = 15552`, `15552 / 3² = 1728`.
* `families_and_levels` (R5005): `3³ = 27` family charges; levels `k₃ = k₂ = 6`, `k_Y = 10` give
  `k_Y / k₂ = 5/3` and `sin²θ_W = k₂ / (k₂ + k_Y) = 3/8` (R2020–R2026).
-/

namespace FourDStrings.Democracy

/-- `𝔽₄` as an additive group. -/
abbrev F4 := ZMod 2 × ZMod 2

/-- An additive map `𝔽₄ → 𝔽₄`, given by the images of `(1,0)` and `(0,1)`. -/
abbrev Hom := F4 × F4

def Hom.app (f : Hom) (x : F4) : F4 :=
  (x.1 * f.1.1 + x.2 * f.2.1, x.1 * f.1.2 + x.2 * f.2.2)

theorem Hom.app_add (f : Hom) (x y : F4) : f.app (x + y) = f.app x + f.app y := by
  simp only [Hom.app, Prod.fst_add, Prod.snd_add, Prod.mk_add_mk]
  ext <;> ring

/-- The three non-zero elements of `𝔽₄`. -/
def nz : Fin 3 → F4 := ![(1, 0), (0, 1), (1, 1)]

theorem nz_ne_zero (j : Fin 3) : nz j ≠ 0 := by
  fin_cases j <;> decide

theorem nz_cover (x : F4) (hx : x ≠ 0) : ∃ j, nz j = x := by
  revert x
  decide

/-- A contact pattern: for each non-zero `x` (indexed by `Fin 3`), does the word touch the line? -/
abbrev Pattern := Bool × Bool × Bool

def Pattern.at (p : Pattern) : Fin 3 → Bool := ![p.1, p.2.1, p.2.2]

/-- Number of non-zero `x` that the line misses (the non-zero part of the kernel). -/
def Pattern.zeros (p : Pattern) : ℕ := (!p.1).toNat + (!p.2.1).toNat + (!p.2.2).toNat

/-- A pattern is valid when the kernel is a subgroup: never exactly two non-zero zeros. -/
def Pattern.Valid (p : Pattern) : Prop := p.zeros ≠ 2

instance (p : Pattern) : Decidable p.Valid := inferInstanceAs (Decidable (_ ≠ _))

/-- The contact pattern of an additive map. -/
def Hom.pattern (f : Hom) : Pattern :=
  (decide (f.app (nz 0) ≠ 0), decide (f.app (nz 1) ≠ 0), decide (f.app (nz 2) ≠ 0))

/-- Every additive map has a valid contact pattern. -/
theorem pattern_valid : ∀ f : Hom, f.pattern.Valid := by
  decide

/-- Every valid pattern is the pattern of some additive map. -/
theorem pattern_realised : ∀ p : Pattern, p.Valid → ∃ f : Hom, f.pattern = p := by
  decide

/-- A glue: the contact patterns of the three family lines `L₁, L₂, L₃`. -/
abbrev Glue := Pattern × Pattern × Pattern

def Glue.line (g : Glue) : Fin 3 → Pattern := ![g.1, g.2.1, g.2.2]

def Glue.Valid (g : Glue) : Prop := g.1.Valid ∧ g.2.1.Valid ∧ g.2.2.Valid

instance (g : Glue) : Decidable g.Valid := inferInstanceAs (Decidable (_ ∧ _ ∧ _))

/-- Does word `j` touch plane `P` (`P = 0` is the spacetime plane `K`, `P = i + 1` is `Lᵢ₊₁`)? -/
def touches (g : Glue) (j : Fin 3) (P : Fin 4) : Bool :=
  Fin.cases true (fun i => (g.line i).at j) P

/-- The number of planes touched by the non-zero word `j`. -/
def weight (g : Glue) (j : Fin 3) : ℕ :=
  1 + ((g.line 0).at j).toNat + ((g.line 1).at j).toNat + ((g.line 2).at j).toNat

/-- Every non-zero element of an `A₂(2)` discriminant `𝔽₄` has value `½`, so a word of weight `w`
has value `w/2 mod 1`: the glue is isotropic iff every weight is even. -/
def Isotropic (g : Glue) : Prop := ∀ j, weight g j % 2 = 0

instance (g : Glue) : Decidable (Isotropic g) := inferInstanceAs (Decidable (∀ _, _))

def Repetition (g : Glue) : Prop := ∀ j, weight g j = 4

def OneLine (g : Glue) : Prop := (∀ j, weight g j = 2) ∧ ∃ i : Fin 3, ∀ j, (g.line i).at j = true

def Mixed (g : Glue) : Prop :=
  ∃ j, weight g j = 2 ∧ ∀ j', j' ≠ j → weight g j' = 4

instance (g : Glue) : Decidable (Repetition g) := inferInstanceAs (Decidable (∀ _, _))
instance (g : Glue) : Decidable (OneLine g) := inferInstanceAs (Decidable (_ ∧ _))
instance (g : Glue) : Decidable (Mixed g) := inferInstanceAs (Decidable (∃ _, _))



/-- **R5000.** An isotropic glue is of exactly one of the three types. -/
theorem classification : ∀ g : Glue, g.Valid → Isotropic g →
    (Repetition g ∧ ¬ OneLine g ∧ ¬ Mixed g) ∨ (¬ Repetition g ∧ OneLine g ∧ ¬ Mixed g) ∨
      (¬ Repetition g ∧ ¬ OneLine g ∧ Mixed g) := by
  -- split the glue into its nine contact bits and decide over Bool⁹ (512 cases)
  intro g; obtain ⟨⟨a, b, c⟩, ⟨d, e, f⟩, ⟨g₁, h, i⟩⟩ := g
  revert a b c d e f g₁ h i; decide

/-- The eight patterns, listed explicitly (so that counting does not unfold a `Fintype`). -/
def allPatterns : List Pattern :=
  [(false, false, false), (false, false, true), (false, true, false), (false, true, true),
   (true, false, false), (true, false, true), (true, true, false), (true, true, true)]

theorem mem_allPatterns : ∀ p : Pattern, p ∈ allPatterns := by
  intro p; obtain ⟨a, b, c⟩ := p
  revert a b c; decide

def allGlues : List Glue :=
  allPatterns.flatMap fun p => allPatterns.flatMap fun q => allPatterns.map fun r => (p, q, r)

theorem mem_allGlues (g : Glue) : g ∈ allGlues := by
  rcases g with ⟨p, q, r⟩
  simp only [allGlues, List.mem_flatMap, List.mem_map, Prod.mk.injEq]
  exact ⟨p, mem_allPatterns p, q, mem_allPatterns q, r, mem_allPatterns r, rfl, rfl, rfl⟩

set_option maxRecDepth 20000 in
/-- 512 = 2⁹ entries, and every glue occurs (`mem_allGlues`): one entry per glue. -/
theorem allGlues_length : allGlues.length = 512 := by
  decide

set_option maxRecDepth 20000 in
/-- Up to contact patterns there is 1 repetition glue, 3 one-line glues (one per line) and
9 mixed glues (the line touched by all words times the word of weight 2). The shape with weights
(2, 2, 4) never occurs, as in the hand proof. -/
theorem count_types :
    (allGlues.filter (fun g => decide (g.Valid ∧ Isotropic g ∧ Repetition g))).length = 1 ∧
    (allGlues.filter (fun g => decide (g.Valid ∧ Isotropic g ∧ OneLine g))).length = 3 ∧
    (allGlues.filter (fun g => decide (g.Valid ∧ Isotropic g ∧ Mixed g))).length = 9 ∧
    (allGlues.filter (fun g => decide (g.Valid ∧ Isotropic g))).length = 13 := by
  decide

/-- `hP g P`: the number of words of the glue code (the zero word included) that miss plane `P`.
The gauge lattice with `P` as spacetime has determinant `1728 / (hP)²`. -/
def hP (g : Glue) (P : Fin 4) : ℕ :=
  Fin.cases 1 (fun i => 1 + (!(g.line i).at 0).toNat + (!(g.line i).at 1).toNat +
    (!(g.line i).at 2).toNat) P

/-- Every word touches `K`, so `hP` of the spacetime plane is 1. -/
theorem hP_spacetime (g : Glue) : hP g 0 = 1 := rfl

/-- **R5001.** With `D₁² · det I = 15552` and `det I · h² = 1728`, `D₁ = 3 h`. -/
theorem d1_of_det (D h d : ℕ) (hD : D ^ 2 * d = 15552) (hd : d * h ^ 2 = 1728) : D = 3 * h := by
  have hdpos : 0 < d := by
    rcases Nat.eq_zero_or_pos d with h0 | h0
    · simp [h0] at hD
    · exact h0
  have key : D ^ 2 * d = (3 * h) ^ 2 * d := by
    have : (3 * h) ^ 2 * d = 9 * (d * h ^ 2) := by ring
    rw [this, hd, hD]
  have hsq : D ^ 2 = (3 * h) ^ 2 := Nat.eq_of_mul_eq_mul_right hdpos key
  exact (Nat.pow_left_injective (by norm_num : (2 : ℕ) ≠ 0)) hsq

/-- `D₁` with plane `P` as spacetime. -/
def d1 (g : Glue) (P : Fin 4) : ℕ := 3 * hP g P

/-- The spacetime plane always carries exactly 3 families. -/
theorem d1_spacetime (g : Glue) : d1 g 0 = 3 := rfl

/-- The support of word `j`, as a 4-bit vector `(K, L₁, L₂, L₃)`. -/
def support (g : Glue) (j : Fin 3) : Bool × Bool × Bool × Bool :=
  (touches g j 0, touches g j 1, touches g j 2, touches g j 3)

/-- Swap two of the four planes in a support vector. -/
def swap01 (s : Bool × Bool × Bool × Bool) : Bool × Bool × Bool × Bool :=
  (s.2.1, s.1, s.2.2.1, s.2.2.2)
def swap12 (s : Bool × Bool × Bool × Bool) : Bool × Bool × Bool × Bool :=
  (s.1, s.2.2.1, s.2.1, s.2.2.2)
def swap23 (s : Bool × Bool × Bool × Bool) : Bool × Bool × Bool × Bool :=
  (s.1, s.2.1, s.2.2.2, s.2.2.1)

/-- The number of words with a given support. -/
def supportCount (g : Glue) (s : Bool × Bool × Bool × Bool) : ℕ :=
  (decide (support g 0 = s)).toNat + (decide (support g 1 = s)).toNat +
    (decide (support g 2 = s)).toNat

/-- The multiset of supports is invariant under a permutation `σ` of the planes. -/
def Invariant (g : Glue) (σ : Bool × Bool × Bool × Bool → Bool × Bool × Bool × Bool) : Prop :=
  ∀ s, supportCount g (σ s) = supportCount g s

instance (g : Glue) (σ) : Decidable (Invariant g σ) := inferInstanceAs (Decidable (∀ _, _))

/-- **R5002, the democracy theorem.** For an isotropic glue: all four planes give `D₁ = 3` ⇔
repetition ⇔ no word of weight 2 (no roots from the glue) ⇔ the support pattern is invariant
under the adjacent transpositions of `K, L₁, L₂, L₃` (which generate `S₄`). -/
theorem democracy : ∀ g : Glue, g.Valid → Isotropic g →
    ((∀ P, d1 g P = 3) ↔ Repetition g) ∧ (Repetition g ↔ ∀ j, weight g j ≠ 2) ∧
      (Repetition g ↔ (Invariant g swap01 ∧ Invariant g swap12 ∧ Invariant g swap23)) := by
  -- split the glue into its nine contact bits and decide over Bool⁹ (512 cases)
  intro g; obtain ⟨⟨a, b, c⟩, ⟨d, e, f⟩, ⟨g₁, h, i⟩⟩ := g
  revert a b c d e f g₁ h i; decide

/-- Coordinate `i` of a support vector. -/
def sget (s : Bool × Bool × Bool × Bool) : Fin 4 → Bool := ![s.1, s.2.1, s.2.2.1, s.2.2.2]

/-- The 24 permutations of the four planes, as lists of images. -/
def perms : List (List (Fin 4)) :=
  [[0, 1, 2, 3],
   [0, 1, 3, 2],
   [0, 2, 1, 3],
   [0, 2, 3, 1],
   [0, 3, 1, 2],
   [0, 3, 2, 1],
   [1, 0, 2, 3],
   [1, 0, 3, 2],
   [1, 2, 0, 3],
   [1, 2, 3, 0],
   [1, 3, 0, 2],
   [1, 3, 2, 0],
   [2, 0, 1, 3],
   [2, 0, 3, 1],
   [2, 1, 0, 3],
   [2, 1, 3, 0],
   [2, 3, 0, 1],
   [2, 3, 1, 0],
   [3, 0, 1, 2],
   [3, 0, 2, 1],
   [3, 1, 0, 2],
   [3, 1, 2, 0],
   [3, 2, 0, 1],
   [3, 2, 1, 0]]

def permute (l : List (Fin 4)) (s : Bool × Bool × Bool × Bool) : Bool × Bool × Bool × Bool :=
  (sget s (l.getD 0 0), sget s (l.getD 1 0), sget s (l.getD 2 0), sget s (l.getD 3 0))

/-- The number of permutations of `K, L₁, L₂, L₃` that preserve the multiset of word supports. -/
def stab (g : Glue) : ℕ := (perms.filter fun l => decide (Invariant g (permute l))).length

/-- `perms` lists 24 distinct arrangements of `0, 1, 2, 3`, i.e. all of `S₄`. -/
theorem perms_spec : perms.length = 24 ∧ perms.Nodup ∧
    ∀ l ∈ perms, l.length = 4 ∧ l.Nodup := by
  decide

/-- The number of planes on which `D₁` takes the value `n`. -/
def planesWith (g : Glue) (n : ℕ) : ℕ :=
  (decide (d1 g 0 = n)).toNat + (decide (d1 g 1 = n)).toNat + (decide (d1 g 2 = n)).toNat +
    (decide (d1 g 3 = n)).toNat

set_option maxRecDepth 20000 in
/-- **R5003.** By type: the plane permutations preserving the glue are 24 (all of `S₄`),
4 and 4; the planes with `D₁ = 3` are 4, 2 and 2; the others have `D₁ = 12` (one line) or
`D₁ = 6` (mixed). This is the R2085 table (Leech, N(D₄⁶): 3, 3, 3, 3 with `S₄`; N(A₂¹²) with one
line: 3, 12, 12, 3; M24, mixed: 3, 3, 6, 6). -/
theorem by_type : ∀ g ∈ allGlues, g.Valid → Isotropic g →
    (Repetition g → stab g = 24 ∧ planesWith g 3 = 4) ∧
    (OneLine g → stab g = 4 ∧ planesWith g 3 = 2 ∧ planesWith g 12 = 2) ∧
    (Mixed g → stab g = 4 ∧ planesWith g 3 = 2 ∧ planesWith g 6 = 2) := by
  decide
/-- `|1 − e^{2πi a}|² = 2 − 2 cos (2π a)`. -/
theorem norm_sq_one_sub_exp (a : ℝ) :
    Complex.normSq (1 - Complex.exp (2 * Real.pi * a * Complex.I)) = 2 - 2 * Real.cos (2 * Real.pi * a) := by
  have h : Complex.exp (2 * Real.pi * a * Complex.I) =
      ⟨Real.cos (2 * Real.pi * a), Real.sin (2 * Real.pi * a)⟩ := by
    apply Complex.ext
    · rw [Complex.exp_re]; simp
    · rw [Complex.exp_im]; simp
  rw [h, Complex.normSq_apply]
  simp
  nlinarith [Real.sin_sq_add_cos_sq (2 * Real.pi * a)]

/-- **R5004.** The right-moving factor of the Narain–Sarmadi–Vafa count for the Z6-II angles
`⅙, ⅓, ½` (which add up to 1) is `1 · 3 · 4 = 12`; with the 6A factor 1296 it gives 15552, and
`D₁ = 3` is `det I = 1728`. -/
theorem right_factor :
    (1 / 6 + 1 / 3 + 1 / 2 : ℚ) = 1 ∧
    (2 - 2 * Real.cos (2 * Real.pi * (1 / 6))) = 1 ∧
    (2 - 2 * Real.cos (2 * Real.pi * (1 / 3))) = 3 ∧
    (2 - 2 * Real.cos (2 * Real.pi * (1 / 2))) = 4 ∧
    (1296 * 12 : ℕ) = 15552 ∧ (15552 / 3 ^ 2 : ℕ) = 1728 := by
  refine ⟨by norm_num, ?_, ?_, ?_, by norm_num, by norm_num⟩
  · have : 2 * Real.pi * (1 / 6) = Real.pi / 3 := by ring
    rw [this, Real.cos_pi_div_three]; norm_num
  · have : 2 * Real.pi * (1 / 3) = Real.pi - Real.pi / 3 := by ring
    rw [this, Real.cos_pi_sub, Real.cos_pi_div_three]; norm_num
  · have : 2 * Real.pi * (1 / 2) = Real.pi := by ring
    rw [this, Real.cos_pi]; norm_num

/-- **R5005.** `3³ = 27` family charges; the levels `k₃ = k₂ = 6`, `k_Y = 10` of R2020–R2026 give
`k_Y / k₂ = 5/3` and `sin²θ_W = k₂ / (k₂ + k_Y) = 3/8`. -/
theorem families_and_levels :
    (3 : ℕ) ^ 3 = 27 ∧ (10 / 6 : ℚ) = 5 / 3 ∧ (6 / (6 + 10) : ℚ) = 3 / 8 := by
  norm_num

end FourDStrings.Democracy
