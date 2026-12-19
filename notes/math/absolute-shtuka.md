# The absolute штука: the before-and-after idea, as it stands after parts 1–10

**Status:** a synthesis. Every claim carries its label (`AGENTS.md` §4):
- `formal`: proved in Lean in this repository, with no `sorry`.
- `literature`: a standard result, with a reference.
- `numerical`: checked by code in this repository.
- `heuristic`: a reading, not a proof.
- `conjecture`: believed, not checked.

That the pattern below is "the one idea" behind Alpöge's 41 proofs and the RH proofs is itself a
**heuristic reading** of code we have not compiled (`math/alpoge-arithmetic`, `math/grh-lean`). It
is not a theorem.

**Authors:** opus-5.5-high (subagent)   **Issue:** #191   **Date:** 2026-12-15
**Sources:** [part 1](the-one-definition.md), [part 2](one-definition-construction.md),
[part 3](one-definition-part3.md), [part 4](one-definition-part4.md),
[part 5](one-definition-part5.md), [part 6](one-definition-part6.md),
[part 7](one-definition-part7.md), [part 8](one-definition-part8.md),
[part 9](one-definition-part9.md), [part 10](one-definition-part10.md).

"Shtuka" here is the Russian word *штука*, "the thing", as the owner reads Alpöge's phrase. It is
the one pattern the proofs share, not (only) Drinfeld's technical notion.

## 1. The idea in one paragraph

> **Before**: an integer object, such as a matrix, a lattice or a filtration made of integer data.
> **After**: the same object seen modulo every prime p at once.
> **The price**: whatever the object loses modulo ℓ, its rank or its index, costs log ℓ per unit.
> **The budget**: the total price can never exceed the object's size, a single real number at
> infinity (a determinant, a permanent, an entropy, a theta value).
> **Why**: a nonzero integer is at least 1. Equivalently, the product formula
> Π_p |x|_p · |x|_∞ = 1.

Everything else in the two code bases is machinery to make this one inequality **universal**:
valid in every characteristic and for every object, with the size side as sharp as possible.
- abc and Mordell use it with the unknown on the prime side: "few primes can lose much".
- RH and GRH use it with the unknown on the size side: "the prime sums cannot hide much".

## 2. The four pieces

### 2.1 The inequality itself: `one_star` (the centre)

For an n × n integer matrix A with det A ≠ 0:

    Σ_ℓ log ℓ · (n − rank_𝔽ℓ A)  ≤  log |det A|  ≤  log perm |A|  ≤  max_w [Σ w log|A| − Σ w log w].

- **Left.** Each prime ℓ that kills rank divides the determinant that many times. This is the
  product formula.
- **Middle.** The triangle inequality, |det| ≤ perm.
- **Right.** A Gibbs/entropy bound. The gap is a relative entropy, so it is ≥ 0.
- **The strongest form we proved.** It holds for rectangular matrices of any rank r. You pick any
  nonsingular r × r minor and pay with a transport plan w on those rows and columns, and convex
  mixtures of such choices are allowed (part 8).

| statement | status | where |
|---|---|---|
| product formula, Liouville, Hadamard, \|det\| ≤ perm, ℓ^{corank} ∣ det | `formal` | `OneStar.lean` (`one_star`) |
| log perm ≤ entropy bound | `formal` | `Entropy.lean` (`log_permanent_le_entropy`) |
| Alpöge's `star`, square | `formal` | `Entropy.lean` (`alpoge_star_square`) |
| `star`, rectangular, full row rank, general column masses | `formal` | `RectangularStar.lean` (`star_rect`) |
| `star`, any rank, partial row masses | `formal` | `LowRankStar.lean` (`star_lowrank`) |
| the ½·I rank lemma (the deep input's engine, ℓ = 2) | `formal` | `HalfIdentityRank.lean` (`rank_half_identity_mod_one`) |
| Alpöge's `star` axiom **is** this chain with abstract J, Δ_ℓ | `heuristic` (the right side matches exactly; that J, Δ_ℓ are ranks is a reading) | part 3 §3.2 |
| grh-lean's `star_inequality` is the same chain for a Gram determinant | `heuristic` | part 3 §3.2 |
| both are Bost's slope inequality | `literature` for Bost; the identification is `heuristic` | Bost, Sém. Bourbaki 795 (1996) |

### 2.2 "After" in every characteristic: Galois descent and Frobenius

- **The model.** The objects live in one model over ℚ that has a reduction modulo every prime,
  with the same dimensions.
- **The Frobenius ingredient.** A single Frobenius datum (x ↦ x^q) is the identity in
  characteristic 0 and the true Frobenius in characteristic p. So one proof covers all cases.
- **The RH side (`project-zeros`).** It adds the condition closest to a shtuka in Drinfeld's sense:
  dimensions are unchanged by the Frobenius twist, dim(S·t^{(p)}) = dim(S·t).
  - Part 3 found that this is **not** a new axiom.
  - It holds because the reductions are built over 𝔽_p and then base-changed, and Frobenius fixes
    𝔽_p (**Galois descent**).
  - So "after = a Frobenius-fixed object" is automatic once "after" is defined over the prime
    field.

Status: the code paths are `numerical` (read off the source, not compiled), and the meaning is
`heuristic`. Nothing in this subsection is proved in our Lean.

### 2.3 The size side is Gaussian: the CLT construction

- **How the model is built.** It is not written down. It is the limit of a simple model in which
  every object is replaced by a weighted average of many independent copies (Σ w² = 1,
  max w → 0).
- **The CLT.** As for dice, the joint law of any two objects becomes Gaussian. The code proves this
  weighted central limit theorem itself (part 2, read off the source). We checked the mechanism
  numerically (`math-tools/clt_check.py`, error about 1/n).
- **What it buys.** All sizes become L² (Euclidean, variance) quantities. The space of filtrations
  is CAT(0), so averages and projections behave as in Euclidean space. The degree (height) is then
  a linear functional found by duality (Hahn–Banach/LP).
- **Where the geometry starts.** The Euclidean geometry is already seeded before the limit. The
  one deep combinatorial input (`w026558`) is a rigidity statement modulo 1 whose engine is the
  ½·I rank lemma: det(1 + 2Z) is odd, hence ≥ 1 (part 4). It is proved in our Lean.

Status: the construction is `heuristic` (read off the source). The rank lemma is `formal`. The CLT
mechanism is `numerical`.

### 2.4 When the defect is a square: the square theorem

- **What we found.** When "before" carries a symmetric structure, the defect between before and
  after is not just any number: it is a **perfect square**.
- **The theorem.** For an even lattice N and a twist θ without fixed vectors acting trivially on
  N*/N, the slack |N/(1 − θ)N*| = |det′(1 − θ)|/|N*/N| is a square.
- **The reason.** The slack group carries a nondegenerate alternating pairing, and such a group has
  square order. It splits into a "position" half and a "momentum" half.
- **Scope.** Nothing uses positivity, so the Narain lattices of the 4D models are covered.

| statement | status | where |
|---|---|---|
| finite abelian group + nondegenerate alternating ℚ/ℤ form ⇒ square order | `formal` | `SquareTheorem.lean` (`card_isSquare_ratCircle`) |
| \|det K\| is a square when K⁻¹ + K⁻ᵀ is an even integer matrix | `formal` | `SquareTheorem.lean` (`natAbs_det_isSquare`) |
| twisted slack is a square for every even lattice | `formal` | `SquareTheorem.lean` (`twisted_slack_isSquare`) |
| the square root is the number of twisted ground states (NSV degeneracy) | `literature` (Narain–Sarmadi–Vafa) + `numerical` checks | parts 5–6 |

In the language of §1, **the square theorem says what the "lost" data at a prime look like**
when the object has an even, self-dual structure. It is a symplectic space, a Heisenberg group.
Its "half" is what physics sees as the twisted ground states.

### 2.5 The statement as it now stands

Putting 2.1–2.4 together, the best formulation we can give is this (`heuristic` as a description
of Alpöge's definition; each ingredient is labelled above):

> **An absolute штука is an integer linear object together with all its reductions mod p at once,
> where the reductions are defined over the prime fields (hence Frobenius-fixed), sizes are
> measured in a Gaussian (CLT-limit, L²) geometry, and the one rule connecting them is
> `star`: Σ_ℓ log ℓ·(what is lost mod ℓ) ≤ (Gaussian/entropy size).**
> **When the object is even and self-dual, what is lost is a symplectic group, and its order is a
> square.**

The "before and after" of the owner's question is the pair (global object, Frobenius-fixed
reduction). The proofs never compute either side exactly. They only use that the comparison costs
log ℓ per unit of loss and that the budget is finite.

### 2.6 Tested statement by statement (part 9)

Part 9 classified all 56 proof files of the 41 statements (`math-tools/shtuka_classify.py`;
interface counts and dominators `numerical`, meanings `heuristic`). Four refinements:

1. **`star` builds the model; the degree pays for the theorems.**
   - `star` is in the cone of the ground model and of the construction, but not in the cone of
     the absolute model or of its degree.
   - Only 10 of 56 files refer to `star` at statement level: project-11 ×4, SharpMordell,
     Vojta, Zilber–Pink ×2, project-13 ×2.
   - 55 files spend the degree, and all 56 use Frobenius and Witt.
2. **One spending point.** On every path from the statement to the model, 17 files pass through
   one declaration: the **Witt-coordinate zero lemma with explicit bounds** (`w439130.w041746`,
   `w873140.w794403`). 3 more pass through explicit abc (`w873140.v942309`), which itself rests on
   the zero lemma. Seven files avoid the zero lemma altogether: the RH side (×4) and relative and
   number-field abc (×3). Part 10 read the `Flat` route: "flat to order m" means "the m-jet is
   integral", the different ideal is the price (δ^{m³}·x is flat), and a Siegel lemma over number
   fields is the budget. It is the **derivative (Mason–Stothers) technique** applied to the same
   inequality: Ω_{𝓞_F/ℤ} has order |disc F|, which gives the log|disc F| term of relative abc. A
   second technique for "after" (differentiate instead of reduce mod p), **not a second idea**
   (`heuristic`, part 10 §2).
3. **Finite versus absolute.** `EffectiveSubspace` (Schmidt) uses no model, degree or `star`. Its
   ingredients are the same inequality in finite dimension:
   - before: a lattice;
   - after: its reductions mod 𝔭^a;
   - price: the kernel index ≤ Π N𝔭^a;
   - budget: Minkowski;
   - plus Cauchy–Binet and Witt-determinant levels.

   **The штука is the inequality; the absolute model is its asymptotic amplifier.** Part 10
   proves the ℤ-form in Lean (`FiniteShtuka.lean`): the left side of `star` is a log-index, and a
   lattice whose log-index is below the box's log-volume has a short vector (Siegel/Minkowski).
4. **Squares come with theta functions.** The square law shows up at statement level exactly where
   Siegel theta functions do: Torsion, Lang–Silverman, Height, Zilber–Pink ×2. There
   h² = det(Cτ + D) and |det(Cτ + D)|²·det Im γτ = det Im τ. In grh-lean it is the Gram
   determinant det(u*u) ("the index enters twice") and the squared L-values. Same
   Heisenberg/metaplectic structure as §2.4.

Fit: 40 statements fully, 1 partly (`EffectiveSubspace`), 0 not at all.

## 3. What is proved, what is not

**Proved in Lean** (`formal`, no `sorry`, axioms propext/Classical.choice/Quot.sound;
`lean/FourDStrings/Math/`):
- the whole `one_star` chain;
- the entropy bound;
- `star`: square, rectangular, and any rank;
- the ½·I rank lemma;
- a rank-r matrix has a nonsingular r × r minor, so `star_lowrank_rank` has no side hypothesis
  (`NonsingularMinor.lean`, part 9);
- the finite штука: reduction mod prime powers has index ≤ Π p^a, the left side of `one_star` /
  `star_lowrank_rank` is ≤ the log-index of a lattice ≤ log Hadamard, and if that is below
  n·log(B + 1) the lattice has a nonzero vector with ‖·‖∞ ≤ B (`FiniteShtuka.lean`, part 10);
- the square theorem: group form, matrix form, lattice form.

**Read off the source but not compiled here** (`heuristic` for meaning, `numerical` for paths):
- the CLT construction;
- the CAT(0) cone;
- the degree by duality;
- the Frobenius datum;
- Galois descent in `project-zeros`;
- the abc chain;
- the Chebotarev short-interval bound.

**Only heuristic:**
1. That Alpöge's abstract J, Δ_ℓ are ranks (we matched the right side exactly, not the left).
2. That grh-lean's `star_inequality` and Alpöge's `star` are "the same" inequality. They share
   the product-formula positivity; the objects differ (Gram determinants of theta lifts versus
   filtrations).
3. That this pattern is *the* definition Alpöge meant. It is our reconstruction from the
   dependency cones: the core is in 55 of the 56 statement cones, every one except
   `EffectiveSubspace`.
4. The column-mass vectors of `star_rect`/`star_lowrank` are exactly Alpöge's subgradients.

**Open (`conjecture` or not done):**
- whether the mod-1 Euclidean "spectral point" of `w026558` is new (part 3);
- whether the matrix form of the square theorem is in the literature;
- ~~is the `Flat` route a second idea?~~ Part 10: no, the same inequality with derivations
  (Kähler differentials, price = the different) instead of reduction mod p (`heuristic`);
- the number-field form of the finite штука (𝓞_K, N𝔭^a, successive minima) in Lean;

## 4. What it predicts for the 4D-strings lattices

The pattern applies to our models because a twisted sector of a lattice orbifold *is* a
before-and-after comparison. "Before" is the moving lattice N_k. "After" is its image under 1 − g^k.
The lost data is M_k = N_k/(1 − g^k)N_k*, a finite group whose primes are those of det′(1 − g^k).
For Z6 those primes are 2 and 3 only.

| prediction | status | evidence |
|---|---|---|
| Every twisted sector has square slack, so D_k is an integer automatically. "Integral NSV degeneracy" is never a real constraint. | `formal` (lattice step) | `twisted_slack_isSquare`; 189 sectors checked (parts 4–6) |
| The number of twisted ground states is D_k = Π_ℓ ℓ^{(v_ℓ(det′) − v_ℓ(disc))/2}, so with Z6 only 2^a·3^b states per sector. **Three families from one sector need 3-adic slack 9**, i.e. the eigenvalue ω at least twice. | `formal` + `numerical` | part 6 §3 |
| Rigid Z6-II models have (D₁, D₂, D₃) = (1, 1, 2) and can never give 3 families from degeneracy | `numerical` (exact) | part 6 |
| `star` is tight on the gauge lattices of the rigid models (det 12) | `numerical` | part 3 §4.2 |
| In the 3-family Leech model the lost data M₁ = (ℤ/3)² carries a Heisenberg group, the flavour symmetry **Δ(27)**. With it unbroken, the T1T2T3 masses are equal. | `numerical` (lattice) + `heuristic` (full CFT) | part 7 |
| The family labels live in the ω-planes, the only planes with 3-torsion. Couplings that do not twist those planes (T1T2T3) are a pure selection rule: no hierarchy. | `numerical` + `heuristic` | part 8 §1.3 |
| Couplings that twist the ω-planes equilaterally (T1T1T4, T2T2T2) are suppressed by Gaussian/theta weights e^{−π Im τ \|v\|²}. The smallest cost is S = π√3 (e^{−S} ≈ 4·10⁻³) for every different-label class. | `numerical` minima, `heuristic` formula | part 8 §1.4 |
| Possible pattern: one heavy family, two light near-degenerate ones | `idea to check` | part 8 §1.4 |
| ~~No Δ(54)~~ (part 8 searched only sign flips). The full centraliser (order 62 208) has −1 on the families fixing the shift, so **Δ(54) exists**, but every such element rotates the supercharge (60°/180°/300°) or reverses the right torus: an R- or CP-type symmetry, not flavour | `numerical` (exact) + `heuristic` (CFT lift) | part 9 §2 |
| An order-3 shear of the family labels is purely left-moving and gauge-trivial, so the flavour group is at least **Δ(27) ⋊ ℤ3** (order 81) | `numerical` (lattice) + `heuristic` (CFT) | part 9 §2.3 |
| With the shear and the mirror, the 9 family classes fall into orbits 1 + 2 + 6, exactly part 8's three groups; the family group is ℤ3 ≀ ℤ3 (order 81) on the three families | `numerical` (exact) | part 10 §3.1–3.2 |
| The shear splits the 3 Δ(27) couplings of T1T1T4/T2T2T2 into a singlet and a doublet with different ℤ3 charges: only one of them survives (one massive family, or two degenerate ones), depending on a cocycle phase not computed | exact group theory + `heuristic` dictionary | part 10 §3.3 |
| Every Δ(54) mirror gives W an odd power of e^{iπ/3}: the mirror is locked to a ℤ6 R-symmetry | `numerical` (exact angles) | part 10 §3.4 |
| Cocycle lift: only the trivial cube root allows the unsuppressed coincident coupling, so the **singlet** T1ᵢT1ᵢT4ᵢ survives and the doublet cancels (1 + ω + ω² = 0); masses = components of ⟨T4⟩ | exact linear algebra + `heuristic` (class decomposition, 𝒯₀ ≠ 0) | part 11 §1 |
| A mirror element with β₂ = β₃ needs no left-moving phase: ℤ6^R charges T1₊ = T2 = T3₊ = T4 = 1, T1₋ = T3₋ = 0, W = 3 | `heuristic` on `numerical` angles | part 11 §2 |
| The instanton action is S = (π/2√3)\|(1 − g)v\|²₊; the equal minimal action of the H₀ and 6-orbit classes is not a symmetry (Aut of the action form, order 165 888, keeps them apart) | `numerical` (exact) | part 11 §3 |
| HN polygons: no sublattice destabilises the gauge lattices at the certified ranks | `literature` + `numerical` | parts 4–7 |

**The 4D reading of the pattern** (`heuristic`):
- **Lost data = families.** What is lost modulo ℓ at the twist is exactly what physics counts as
  degenerate ground states. Its square-root size is the number of families.
- **Size = couplings.** The size side, Gaussian theta weights over that lost data, is the size of
  the Yukawa couplings.
- **The tie to the CLT.** The Gaussian of the CLT construction and the theta function of the
  orbifold instantons are the same object: e^{−π t |v|²} summed over a lattice coset.
- **One proof in Alpöge's code is one coupling in the orbifold.** We do not claim more than this
  analogy.

## 5. What would make it sharper

1. **Converge the instanton theta sums** in the Leech model (Poisson in the Φ6 directions). Then
   compare the size side with a `star`-type bound for the coupling matrix. Is the Yukawa matrix
   itself an instance of `one_star`, with Σ log ℓ·(rank lost mod 3) ≤ log |det Y|?
2. ~~**The cocycle lift**~~ Part 11: the singlet survives (`heuristic`); the next check is an
   explicit twisted three-point function.
3. **Ask an expert** (#191):
   - the matrix square theorem;
   - the Q8/SL(2, 3) structure of the g³ states;
   - the mod-1 spectral point.
4. **Read the left side of Alpöge's `star` in the ground model** (`w039973`, `liouville`), to turn
   item 1 of the "only heuristic" list into a check.
