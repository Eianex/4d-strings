/-
Readable restatement of the core of the Alpöge–Anonymous–Claude construction
(`math/alpoge-arithmetic`, pinned e4d4ff2, project-11), for `notes/math/one-definition-construction.md`.

STATUS: definitions only (no theorems, no `sorry`). Typechecked against the Mathlib of
`lean/` (toolchain in `lean/lean-toolchain`) with `lake env lean` from `lean/`; it is NOT part of
the `FourDStrings` library and is not built by CI. Every name has the obfuscated original in its
docstring so the correspondence can be checked with `git grep`.
-/
import Mathlib

open MeasureTheory ProbabilityTheory

noncomputable section

namespace OneDefinition

/-! ## 1. The combinatorial world (`P/M64137.lean`) -/

/-- `w855532`: an alphabet size `size n ≥ 2` for every coordinate `n : N`. -/
class Alphabet (N : Type) where
  size : N → ℕ
  two_le : ∀ n, 2 ≤ size n

/-- `v257026`: a point of the product space `Ω = ∏ₙ Fin (size n)`. -/
abbrev Omega (N : Type) [Alphabet N] : Type := (n : N) → Fin (Alphabet.size n)

/-- `w142571`: a combinatorial filtration, an `ℝ`-indexed family of partitions of `Ω`
(monotone in the source, `w892331`). Level `t` is "what is known at resolution `t`". -/
abbrev CombFiltration (N : Type) [Alphabet N] : Type := ℝ → Setoid (Omega N)

/-- `w911996`: a configuration: an integer matrix `v : ρ × κ`, filtrations `x i` and shifts
`β i`. Functionals on configurations play the role of "the dimension of the subspace spanned
by the integer combinations `∑ᵢ v j i · (step of x i at level b − β i)`". -/
structure Config (N : Type) [Alphabet N] (ρ κ : Type) where
  v : Matrix ρ κ ℤ
  x : κ → CombFiltration N
  β : κ → ℝ

/-- `w473935`: a real functional on all configurations (`J`, and `Δ ℓ` for each prime `ℓ`). -/
abbrev Functional (N : Type) [Alphabet N] : Type 1 := ∀ {ρ κ : Type}, Config N ρ κ → ℝ

/-- `w492976`: a transport plan `w` between the rows of `v` (mass 1 each) and its columns
(mass `sh i`), supported on the nonzero entries of `v`. -/
structure TransportPlan {ρ κ : Type} [Fintype ρ] [Fintype κ] (v : Matrix ρ κ ℤ) (sh : κ → ℝ)
    (w : Matrix ρ κ ℝ) : Prop where
  nonneg : ∀ j i, 0 ≤ w j i
  supp : ∀ j i, v j i = 0 → w j i = 0
  row : ∀ j, ∑ i, w j i = 1
  col : ∀ i, ∑ j, w j i = sh i

/-- `w082968`: the archimedean size of `v` seen through the plan `w`:
`∑ w log|v| + ∑ (−w log w)`; maximised over plans it bounds `log |permanent|`. -/
def planSize {ρ κ : Type} [Fintype ρ] [Fintype κ] (v : Matrix ρ κ ℤ) (w : Matrix ρ κ ℝ) : ℝ :=
  ∑ j, ∑ i, (w j i * Real.log |(v j i : ℝ)| + Real.negMulLog (w j i))

/-- `w049128`: `sh` is a subgradient of `β ↦ J (s with shifts β)` at the shifts of `s`. -/
def IsSubgradient {N : Type} [Alphabet N] {ρ κ : Type} [Fintype κ] (J : Functional N)
    (s : Config N ρ κ) (sh : κ → ℝ) : Prop :=
  ∀ β, J s + ∑ i, sh i * (β i - s.β i) ≤ J ⟨s.v, s.x, β⟩

/-- The `star` field of `w988133` (the arithmetic axiom, abc-shaped): for every finite set of
primes `P`, the ℓ-adic defects `J s − Δ ℓ s`, weighted by `log ℓ`, are bounded by the
archimedean size of the matrix of `s` (product formula / Hadamard–Minkowski type). -/
def StarInequality {N : Type} [Alphabet N] (J : Functional N) (Δ : ℕ → Functional N) : Prop :=
  ∀ {ρ κ : Type} [Fintype ρ] [Fintype κ] (s : Config N ρ κ) (P : Finset ℕ),
    (∀ ℓ ∈ P, ℓ.Prime) → ∀ ε > 0, ∃ (sh : κ → ℝ) (w : Matrix ρ κ ℝ),
      IsSubgradient J s sh ∧ TransportPlan s.v sh w ∧
      ∑ ℓ ∈ P, Real.log ℓ * (J s - Δ ℓ s) ≤ planSize s.v w + ε

/-! ## 2. The Gaussian law and the central limit step (`P/M64137`, `P/M45230`, `P/M73749`) -/

/-- `w585380`: `P(a ≤ p Z₁ ∧ b ≤ q Z₁ + r Z₂)` for independent standard normals `Z₁, Z₂`:
the joint "dimension" `dim (step_a(F x) ⊓ step_b(F x'))` of two filtrations of the model. -/
def gaussianPairLaw (p q r a b : ℝ) : ℝ :=
  ((gaussianReal 0 1).prod (gaussianReal 0 1)).real {z | a ≤ p * z.1 ∧ b ≤ q * z.1 + r * z.2}

/-- `w480239`: `E[max(d·Z − ϑ, 0)]`, the value of `J` on a pair at distance `d`
(axiom `pair` of `w887255`: `J (pair x x' ϑ) = ϑ + pairValue (dist x x') ϑ`). -/
def pairValue (d ϑ : ℝ) : ℝ := ∫ z, max (d * z - ϑ) 0 ∂gaussianReal 0 1

/-- `w816265`: a finite system of positive weights with `∑ w_c² = 1`. -/
structure WeightSystem where
  s : Finset ℕ
  w : ℕ → ℝ
  pos : ∀ c ∈ s, 0 < w c
  sq : ∑ c ∈ s, w c ^ 2 = 1

/-- `w816265.w514595`: the largest weight tends to 0 (Lindeberg-type condition). -/
def WeightSystem.Lindeberg (W : ℕ → WeightSystem) : Prop :=
  ∀ ε > 0, ∀ᶠ i in Filter.atTop, ∀ c ∈ (W i).s, (W i).w c ≤ ε

/-- `w816265.v008408`: the law of `∑_c w_c · Z_c` for i.i.d. copies `Z_c ∼ μ` on `ℝ²`.
In the construction, `μ` is the joint law of a pair of filtrations and the copies are the
images of the pair on disjoint blocks of coordinates (`W.v644959`), which are independent
by the product axiom `prod` (`w313321`). -/
def WeightSystem.sumLaw (W : WeightSystem) (μ : Measure (ℝ × ℝ)) : Measure (ℝ × ℝ) :=
  (Measure.pi fun _ : W.s => μ).map fun ω => ∑ c : W.s, W.w c • ω c

/-- The statement proved as `w816265.w514595.w767279` (`P/M45230`): a weighted central limit
theorem in `ℝ²`, by characteristic functions. Stated here as a `Prop` only. -/
def WeightedCLT : Prop :=
  ∀ (W : ℕ → WeightSystem), WeightSystem.Lindeberg W →
    ∀ (μ : Measure (ℝ × ℝ)) [IsProbabilityMeasure μ], MemLp id 2 μ → ∫ z, z ∂μ = 0 →
      ∃ p q r : ℝ, p ^ 2 = ∫ z, z.1 ^ 2 ∂μ ∧ p * q = ∫ z, z.1 * z.2 ∂μ ∧
        q ^ 2 + r ^ 2 = ∫ z, z.2 ^ 2 ∂μ ∧
        ∀ (f : ℝ × ℝ → ℝ) (C : ℝ), Continuous f → (∀ z, |f z| ≤ C * (1 + ‖z‖)) →
          Filter.Tendsto (fun i => ∫ z, f z ∂(W i).sumLaw μ) Filter.atTop
            (nhds (∫ z, f (p * z.1, q * z.1 + r * z.2)
              ∂(gaussianReal 0 1).prod (gaussianReal 0 1)))

/-! ## 3. The degree as a dual object (`P/M65603`, `P/M33392`) -/

/-- Shape of the degree constraints `w916145`: a list of linear inequalities `γ ≤ φ c` on
formal integer combinations `c` of generated subspaces (`v463352`). A degree is an additive,
symmetry-invariant `φ` satisfying all of them; `w079990` gets one from an invariant
Hahn–Banach / linear-programming extension once no positive combination of constraints sums
to `0` with positive right-hand side (`w033497.v700095`, proved by a tensor-power argument,
`v039129.w802280`). -/
structure DualDegree (G : Type) [AddCommGroup G] (Constraint : G → ℝ → Prop) where
  φ : G →+ ℝ
  dominates : ∀ c γ, Constraint c γ → γ ≤ φ c

end OneDefinition
