# The one definition, part 9: the штука tested on all 41 statements, Δ(54) after all, nonsingular minors

**Status:** mixed, every claim labelled (`AGENTS.md` §4).
- §1 (the synthesis against the data): **source reading only.** Nothing in `math/alpoge-arithmetic`
  or `math/grh-lean` was built.
  - Cone membership, interface counts and dominator chains are `numerical`: exact graph
    computations on the parsed source (`math-tools/shtuka_classify.py`, strict parser v7).
  - The parser over-approximates dependencies (see `lean_decls.py`). Dominator chains are exact
    for the parsed graph.
  - What a declaration *means* is `heuristic`: the names are obfuscated, and we read the types.
- §2 (Δ(54)): the group computation is `numerical` and exact.
  - We use PARI's `qfauto` on the rank-28 Narain lattice, re-check every generator exactly, and
    verify the witnesses with sympy and with part 8's class map
    (`math-tools/delta54_centraliser.py`).
  - Reading the lattice symmetries as symmetries of the full orbifold CFT is `heuristic`
    (cocycle lifts are not computed).
  - The supercharge phases are computed in floating point. The angles are exact multiples of 60°.
- §3 (Lean): `formal`, in `lean/FourDStrings/Math/NonsingularMinor.lean`.
  - No `sorry`. The axioms are propext, Classical.choice and Quot.sound.
  - `lake build` of `lean/` passes (18 451 jobs).

**Authors:** opus-5.5-high (subagent)   **Issue:** #191   **Date:** 2026-12-15
**Follows:** [part 1](the-one-definition.md), [part 2](one-definition-construction.md),
[part 3](one-definition-part3.md), [part 4](one-definition-part4.md),
[part 5](one-definition-part5.md), [part 6](one-definition-part6.md),
[part 7](one-definition-part7.md), [part 8](one-definition-part8.md),
[synthesis](absolute-shtuka.md).

## 0. In plain words

1. **The synthesis survives the test, with three refinements** (`numerical` structure, `heuristic`
   meaning).
   - **Coverage.** Of the 41 statements (56 proof files), 40 reach the "before" object (the
     absolute model), the "after" machinery (Frobenius and Witt vectors) and the "budget" (the
     degree). The statement-level code touches each of them directly.
   - **Refinement 1: `star` is paid once.** Alpöge's `star`, the price rule, is an axiom of the
     *ground model*. It is used once, to build the absolute model. The proofs of the 41
     statements never call it; 46 of the 56 files do not mention it at all. What they spend is
     the **degree**, a size built by duality, which needs no `star`.
     - So the price rule is the reason the "before" object exists.
     - The everyday tool is its budget.
   - **Refinement 2: one master theorem.** 17 files funnel through one lemma: every proof path
     from the statement to the model goes through it. It is an *auxiliary-polynomial zero lemma
     in Witt coordinates, with explicit bounds*, the classical Thue–Siegel–Bombieri method made
     explicit by the model. 3 more funnel through explicit abc.
     - So the before/after comparison happens essentially once, inside that lemma.
     - The 41 theorems are its consequences.
   - **Refinement 3: the square law is in the code too.** It appears where Siegel theta functions
     appear: torsion, Lang–Silverman, heights of abelian varieties, and the two Zilber–Pink files.
     It is the weight-½ multiplier of the theta function, whose square is det(Cτ + D), and
     |det(Cτ + D)|² · det Im(γτ) = det Im τ.
     - In grh-lean it is a Gram determinant det(u*u), so the index is counted twice. Hecke
       L-values also enter as squared norms.
     - This is the same Heisenberg/metaplectic structure as our square theorem.
2. **The statement that does not fit is the most informative: `EffectiveSubspace`.**
   - Its proof never touches the absolute model, the degree or `star`.
   - It still has the *shape* of the штука, in finite dimension:
     - **before**: an integer lattice;
     - **after**: its reductions modulo powers of primes;
     - **price**: the index of the reduction kernel, at most Π N𝔭^a;
     - **budget**: Minkowski's bound and Hadamard-type determinant bounds;
     - plus exterior powers (Cauchy–Binet) and a Frobenius filtration on Witt-vector determinants.
   - This is Schmidt's subspace method.
   - So **the штука is the inequality, not the model.** The absolute model is the
     infinite-dimensional, asymptotic amplification that the other 40 statements need.
   - Two more groups avoid the Witt zero lemma: the RH side (4 files, prime sums) and the
     relative abc statements (3 files, through the ground model's "Flat" points). They still pass
     through the model and the degree.
3. **Δ(54) exists after all, but not as a flavour symmetry** (exact lattice computation;
   physical reading `heuristic`).
   - **The search.** Part 8 searched only the symmetries "gauge-lattice isometry ⊕ ±(power of
     the twist)". This time we computed the **whole** group of lattice symmetries that commute
     with the twist and keep left- and right-movers apart.
   - **The group.** It has 62 208 elements. On the family labels M₁ = (ℤ/3)² it acts by a group
     of order 6: ±1 times an order-3 "shear".
   - **The −1 is there, and it fixes the chiral shift.** So Δ(27) extends to Δ(54).
     - **The catch:** every such element also rotates the right-moving torus.
     - Half of them reverse its orientation (a CP-type map).
     - The other half rotate the 4D supercharge by a phase e^{iπ/6}, i or e^{5iπ/6}.
     - So the extra ℤ2 of Δ(54) is a **discrete R-symmetry or a CP-type symmetry**, never a
       symmetry that commutes with supersymmetry.
   - **A surprise: the shear is a real flavour symmetry.** It acts on the families with order 3,
     and it is realised by a symmetry that:
     - touches only the left-movers;
     - acts trivially on the gauge lattice;
     - fixes the shift.

     So Δ(27) extends to a **flavour group of order 81**, Δ(27) ⋊ ℤ3, that commutes with
     supersymmetry and with the gauge group.
4. **Lean: `star` for integer matrices now has no hypothesis at all** (`formal`). Every matrix of
   rank r has a nonsingular r × r minor, so `star_lowrank_rank` needs nothing but the matrix.

## 1. The synthesis against the data (task 1)

Tool: `math-tools/shtuka_classify.py` (≈ 2 min with the parse cache; strict parser). For each
`Statements/*Proved*.lean` file it records three things:
- **Pieces in the cone.** Whether each piece of the synthesis is in the dependency cone, and the
  length of the shortest strict path to it.
- **Interface uses.** For each interface of the model library `w357961`, how many declarations
  **outside** that library refer to it directly: what statement-level code touches.
- **Dominators.** The declarations through which *every* strict path from the published theorem
  to the absolute model must pass. This uses `networkx.immediate_dominators` on the cone graph.

### 1.1 The pieces and their names

Obfuscated names as in parts 1–3. Readable names are ours (`heuristic`).

| piece | declaration | role in the synthesis |
|---|---|---|
| deep input | `w357961.w026558` | mod-1 crossing-pairs rigidity (part 3 §1) |
| ground model | `w357961.v827334` | seed of "before"; carries `star` and `liouville` |
| construction | `w357961.w811547` | ground model ⇒ absolute model |
| absolute model | `w357961.v746865` | **before**: the integer object with all its reductions |
| Frobenius datum / limit | `w357961.w904492.w143928`, `w080701.w926984` | **after** |
| Witt vectors / zero lemma | `w560388.w846893.w317477`, `w439130.v285448` | **after**, in coordinates |
| `star` | `w357961.w988133` | **price** |
| degree / "every model has one" | `w357961.v622112`, `w357961.w378748` | **budget** |

**Who needs `star`** (`numerical`, strict cones in project-11):
- the cone of the ground model contains `star`, and so does the cone of the construction;
- the cones of the absolute model and of `w378748` (every absolute model has a degree) do
  **not**.

So `star` is consumed when the absolute model is built from the ground model. The degree is then
produced from the model's axioms by duality (part 2), without `star`.

### 1.2 Coarse test: membership

| | files (of 56) | statements (of 41) |
|---|---|---|
| before + after + price all in the cone | 55 | 40 |
| none of the model-level pieces | 1 (`EffectiveSubspace`) | 1 |

This test alone is weak, because the core library is imported almost everywhere. The next two
tests are sharper.

### 1.3 What statement-level code touches (`numerical`)

For each file we count the declarations outside the model library that refer directly to a
family. The full numbers are in the tool output.
- **Model.** Referenced in 54 of 56 files. The exceptions are `EffectiveSubspace` (0) and
  `BombieriLangConjecture` B, which uses the ground model directly (55 declarations) and the
  degree once.
- **Degree.** Referenced in 55 of 56 files, all but `EffectiveSubspace`. Typical counts are
  98–383; the RH files have 25–102.
- **Frobenius and Witt.** Referenced in all 56 files. Even `EffectiveSubspace` has 85 and 424.
- **`star`.** Referenced directly in only **10 files**:
  - the 4 model-using files of project-11, with 77 each, through that project's second library
    `w403962`, which has its own copy of `star`;
  - `SharpMordell` and `Vojta`, with 9 each;
  - `ZilberPink` ×2, with 2 each;
  - project-13's two abc files, with 1 each.

  The other **46 files never mention `star`**.

**Reading** (`heuristic`): the price rule is an axiom that makes the "before" object exist. The
proofs pay in the budget, the degree, and compare before and after through Frobenius and Witt
coordinates.

### 1.4 Funnels: one master theorem (`numerical`)

Dominator chains from the published theorem to the absolute model:

| funnel (on every path) | files | statements |
|---|---|---|
| **Witt zero lemma with explicit bounds**: `w439130.w041746` (projects 02–12) or `w873140.w794403` (projects 03, 11) | **17** | EffectiveFaltings, EffectiveShafarevich, EffectiveRidout, ErdősSzemerédi, FueterPólya (Explicit, B), SkolemPositivity, UniformMordellCountSharp (C, M), BombieriLang (Hypersurface, Uniform, Heights D), EffectiveFaltingsCosets, Szpiro A, ClassGroupsAndFields, EffectiveRoth, FourTermEquation |
| **explicit abc over ℚ**: `w873140.v942309` | 3 | AbcInequalityRationals, Szpiro B, SzpiroSharp Q |
| no single funnel (several routes) | 35 | the rest |
| model not reached | 1 | EffectiveSubspace |

**What the master theorem is.** `w041746 : w109773 w858269` unfolds to:

> for all finite index types of size ≤ k and all n, s ≤ k, `v285448 ι κ φ n s k (B k) (B k)` holds.

That is the Witt-coordinate zero lemma of part 1 §4, *with an explicit bound function B*. The
abc chain of part 1 §4 is the same: zero lemma ⇒ `w252312` ⇒ abc.

**Reading** (`heuristic`): the before/after comparison (global point versus a Witt/Frobenius
point, with CAT(0) estimates, part 1 §4) is carried out once, to prove the zero lemma. The
statements then follow by classical auxiliary-polynomial arguments. In the language of the
synthesis, the **zero lemma is where the штука is spent**.

### 1.5 The table

Fit is by the interface test of §1.3. A file fits when its statement-level code touches the model
(or the ground model), the degree, and Frobenius/Witt.

| statement (Proved files) | project | before | after | price / budget | funnel | square law | fit |
|---|---|---|---|---|---|---|---|
| AbcInequalityRationals | 11 | model | Frob + Witt | degree; `star` (w403962) | abc | — | full |
| AbcInequalityFields | 13 | model | Frob (no zero lemma) | degree; `star` ×1 | — | — | full |
| AbcInequalityRelative (A, B) | 13, 02 | model; B via ground-model `Flat` points | Frob (no zero lemma) | degree | — | — | full |
| ArtinHolomorphy, DedekindConjecture (C, E), ExtendedRiemannHypothesis | zeros | model, rebuilt over 𝔽_P (`w797954`) | Frob (Galois descent, `w347031`) | degree; prime sums (`w528948`) | — | not detected | full |
| BogomolovMiyaokaYau | 02 | model | Frob + Witt | degree | — | — | full |
| BombieriLangConjecture (A, B) | 05, 01 | model; B: ground model | Frob + Witt | degree | — | — | full |
| BombieriLangHeights (A, C, D), BombieriLangHypersurface, UniformBombieriLang | 04, 05, 09 | model | Frob + Witt | degree | zero lemma (D, Hyp., Uniform) | — | full |
| ClassGroupsAndFields | 11 | model | Frob + Witt | degree; `star` (w403962) | zero lemma | — | full |
| EffectiveFaltings, EffectiveFaltingsCosets | 02, 05 | model | Frob + Witt | degree | zero lemma | — | full |
| EffectiveMordell, EffectiveMordellSharp (A, B), MordellPlaneCurves | 03, 06, 11 | model | Frob + Witt | degree | — | — | full |
| EffectiveRidout, EffectiveRoth | 03, 11 | model | Frob + Witt | degree | zero lemma | — | full |
| **EffectiveSubspace** | 11 | **integer lattice (no model)** | **reduction mod 𝔭^a, Witt determinants** | **index ≤ Π N𝔭^a vs Minkowski** | — | — | **partial** (§1.6) |
| EffectiveShafarevich, ShafarevichVarieties (A, B) | 02, 01 | model | Frob + Witt | degree | zero lemma (Eff.) | — | full |
| ErdősSzemerédi | 03 | model | Frob + Witt | degree | zero lemma | — | full |
| FourTermEquation | 12 | model | Frob + Witt | degree | zero lemma | — | full |
| FueterPólyaConjecture (A, B), FueterPólyaExplicit, PolynomialValues (A, B) | 03, 05, 07 | model | Frob + Witt | degree | zero lemma (Explicit, B) | — | full |
| HeightConjecture | 03 | model | Frob + Witt | degree | — | **Siegel θ** | full |
| LangSilvermanConjecture | 01 | model | Frob + Witt | degree | — | **Siegel θ** | full |
| SerreUniformityQuestion (WA–WD) | 04, 06, 07, 08 | model | Frob + Witt | degree | — | — | full |
| SharpMordellConjecture | 02 | model | Frob + Witt | degree; `star` ×9 | — | — | full |
| SkolemProblem, SkolemPositivity | 03 | model | Frob + Witt | degree | zero lemma (Positivity) | — | full |
| SzpiroConjecture (A, B), SzpiroConjectureSharp (F, Q) | 05, 10, 01 | model | Frob + Witt | degree | abc (B, Q), zero lemma (A) | — | full |
| TorsionConjecture | 01 | model | Frob + Witt | degree | — | **Siegel θ** | full |
| UniformMordellCount, UniformMordellCountSharp (C, M) | 08, 03 | model | Frob + Witt | degree | zero lemma (C, M) | — | full |
| VojtaConjecture | 06 | model | Frob + Witt | degree; `star` ×9 | — | — | full |
| ZilberPinkConjecture, ZilberPinkHeights | zilber-pink | model | Frob + Witt | degree; `star` ×2 | — | **Siegel θ** | full |

**Counts.** Fit fully: **40 statements (55 files)**. Fit partly: **1** (`EffectiveSubspace`).
Fit not at all: **0**.

### 1.6 The statements that do not fit the model-level picture

**`EffectiveSubspace`** (project-11). The statement is a one-hyperplane form of Schmidt's
subspace theorem with explicit bounds:
- take a solution x of the subspace inequality, of height above an explicit bound;
- then x lies on a hyperplane y·x = 0 with h(y) ≤ 4^r (r + 1)² (1 + h(L)).

Its strict cone has 1 989 declarations: 1 221 in its own namespace `w403962.w560503`, 293 in a
spanning library, 212 Witt-polynomial lemmas, and **no** model, degree, ground model or `star`.
The visible ingredients, read from the signatures (`heuristic`), are:
- **Minkowski's bound and successive minima** (`minkowskiBound`; the structure `w226327 A a b x
  lam`). This is the **budget**: covolume.
- **Reduction modulo prime powers.** `v846469` maps 𝓞_K^n onto Π_{v∈T} (𝓞_K/𝔭_v^{a_v})^n, and
  `w197365` says the index of its kernel is ≤ Π_v Π_i N𝔭_v^{a_{v,i}}. This is the **price**: the
  index of what is lost at 𝔭 costs log N𝔭 per unit.
- **Local determinant bounds.** At a finite place, `w007889` gives v(det Y) ≤ Π c_i. At infinity
  there are Hadamard-type bounds. This is the product formula in finite dimension.
- **Exterior powers.** `w118031` is Cauchy–Binet, and the minors are indexed by n.choose s. This
  is Schmidt's method.
- **Witt-vector determinants with a filtration.** `w129440`: if every entry lies in level γ, the
  determinant lies in level n·γ. This is the "after" in Witt coordinates.

**Reading** (`heuristic`): this is the **finite-dimensional штука**: before = an integer lattice,
after = its reductions mod 𝔭^a, price = the index, budget = Minkowski. It is the slope inequality
in its classical form, as in Bombieri–Gubler, *Heights in Diophantine Geometry*, ch. 7
(`literature` for the method). Three things follow:
- The synthesis's **inequality** is the common idea.
- The **absolute model** (CLT construction, degree by duality) is an infinite-dimensional
  amplification. The other 40 statements need it; Schmidt's theorem in this effective
  one-hyperplane form does not.
- This **refines the штука**: it is the before/after inequality, and the absolute model is how
  Alpöge makes it "absolute" (every characteristic, every object, sharp constants).

**The routes without the Witt zero lemma** (7 files: project-zeros ×4, relative abc ×3). They
still use the model and the degree, but not `v285448`.
- **RH side.** Galois descent and prime sums instead (part 3 §2).
- **Relative abc.** Project-02 B goes through `w439130.Flat.w358026` (the `Flat` points of the
  ground model, part 3 §1.2). Project-13's relative abc (A) goes through `w078010.w785757`; its
  abc over number fields goes from `w906888.v992012` straight to the construction `w811547`.
- None of these 7 files has the Witt zero lemma `v285448` anywhere in its strict cone (`numerical`).

So the zero lemma is the main funnel but not the only one. The **second idea** is the direct use of
the ground model's Euclidean ("Flat") geometry, and on the RH side the prime-sum estimate.
`heuristic`.

### 1.7 The square law in the proofs

**Alpöge's code.** In 5 files (Torsion, Lang–Silverman, Height, Zilber–Pink ×2), statement-level
code uses Sp(2g, ℤ) and Siegel theta functions (`w439130.w611278`, about 100 declarations each).
The square appears in two places:
- `w084149`: det Im(γτ) · |det(Cτ + D)|² = det Im τ.
- `w509389`: hypotheses `h² = det(Cτ + D)`. This is the square-root (weight ½) automorphy factor
  of the theta function. With it comes the level-2 congruence `w765707`, γ ≡ 1 mod 2t: the
  theta group.

The weight-½ multiplier is the metaplectic, i.e. Heisenberg/Weil, structure (`literature`:
Mumford, *Tata Lectures on Theta* I–III). Our square theorem (part 6) says the same thing about the
twisted sectors: the lost data carry a Heisenberg group, and a symplectic group has square order.

**grh-lean.** The square law appears in three places:
- the main inequality uses the Gram determinant det(u*u), the **squared** covolume, so the index
  is counted twice: "The index enters twice", head of `MainInequality.lean`;
- `OneLift/HeckeValues` reads Hecke L-values as **squared norms**;
- the exchange identity has ‖c‖² equal to squared partial L-values.

The Weil representation (`Lib/Weil`, with "ϱ the Heisenberg operator") is the engine of the theta
lifts.

**Not detected** elsewhere at statement level. The core's CLT normalisation Σ w² = 1 is an L²
square of a different kind.

Status: the declarations are `numerical` (keyword scan of signatures in the strict cones); the
identification with our square theorem is `heuristic`.

### 1.8 grh-lean, step by step (`heuristic` reading of `GUIDE.md`, `INDEX.md`, `MainInequality.lean`)

| step | before | after | price | budget | square law |
|---|---|---|---|---|---|
| Theorem A (`span_short_integralRamified_eq_top`, `indexLe_normalizedPoincare`) | Poincaré series → target forms (integral lattice of theta lifts) | ℓ-adic integrality at each ι : ℂ ≃ ℚ̄_ℓ | index Σ δ_ℓ log ℓ | short lifts (size) | — |
| Theorem B (`enough_forms`) | translates of Poincaré series | — | — | second moment (Petersson) | second moment = L² |
| Theorem C (`integral_forms_long`) | chain determinant Z(ξ) | **a twist for each prime**: congruences, Galois representations, Frobenii | twice the index | product formula `covolume_add_index_nonneg` | Gram det(u*u); ‖c‖² = L-values² |
| `star_inequality` | — | — | — | the main amount cancels; m·rem ≤ f a log⁵ b | — |
| `grh` | — | — | — | remainder ≤ x^{−1/2+ε}, m ≈ √x | the ½ = √ of the model size |

All four pieces are there, with the unknown on the size side (part 3 §3.2). The positivity is
`HeightLe.nonneg_of_one`, the product formula. **Fits fully, with the square law explicit.**

### 1.9 The refined штука

The four refinements below are `heuristic` readings of `numerical` structure.

1. **Price versus budget.** The price rule (`star`) is the *consistency axiom of the before
   object*: it is what lets the absolute model exist. The proofs spend the *budget*, the degree.
   In one line: **`star` builds the model; the degree pays for the theorems.**
2. **One spending point.** The before/after comparison is spent once, in an explicit zero lemma
   for auxiliary polynomials in Witt coordinates (17 files on every path, the abc chain on 3
   more). The 41 statements are its classical consequences.
3. **Finite versus absolute.** The same inequality in finite dimension (Minkowski + reduction mod
   𝔭^a + exterior powers) proves `EffectiveSubspace` without the model. The absolute model is the
   amplification that makes the inequality uniform and sharp.
4. **Squares come with theta functions.** Wherever the size side is a theta function (Siegel θ in
   Alpöge, theta lifts in grh-lean, instanton θ-sums in our orbifolds), the lost data carry a
   Heisenberg/metaplectic structure and a square appears.

## 2. Δ(54): the full centraliser (task 2)

Tool: `math-tools/delta54_centraliser.py` (≈ 1 min).

### 2.1 The group

A symmetry σ of the model must do four things:
- preserve Γ;
- preserve the majorant G₊ = p_L² + p_R², i.e. keep the left/right split;
- commute with g;
- fix the chiral shift h mod I*.

The first three conditions define a finite group:

    C = { σ ∈ GL₂₈(ℤ) : σ preserves G₊, G and the form (x, g y) }.

Preserving (x, y) and (x, g y) is the same as commuting with g. PARI's `qfauto` (Plesken–Souvignier,
several forms, the first positive definite) returns its order and generators. We re-check every
generator against all three forms and against g, in exact integers. Tested on O(A2) and the
centraliser of the A2 Coxeter element: orders 12 and 6.

| quantity | value |
|---|---|
| \|C\| | **62 208** = 2⁸·3⁵ |
| image of C on M₁ = (ℤ/3)² | order **6**: {±1} × ⟨shear [[1,0],[1,1]]⟩, inside SL(2, 3) |
| orbit of h mod I* | 8 (part 7 found 8 order-3 chiral shift cosets; we did not check that they are the same set) |
| image of Stab(h) on M₁ | the same 6 elements |
| −1 in the image of Stab(h) | **yes** |

### 2.2 The Δ(54) elements

We follow each element's action on (M₁, h, R, I) by a closure over the generators: 31 104
states. The elements acting as −1 on M₁ and fixing h fall into 648 classes.

| property | count |
|---|---|
| orientation-reversing on the right torus R ⊗ ℝ (CP-type) | 324 |
| orientation-preserving | 324 |
| … of which preserve the 4D supercharge | **0** |
| supercharge angle sums β₆ + β₃ + β₂ | {60°, 180°, 300°} only; the spinor phase is half of it |
| purely left-moving (σ_R = θ^j) with τ = 1 on I | **0** |

**The witness** (verified exactly with sympy and with part 8's `m1_class`):
- integral, det 1, of order 6;
- preserves G and G₊, commutes with g;
- acts as −1 on M₁ and fixes h mod I*;
- τ = σ|_I has trace 0, so it is not ±1;
- it is not ±g^j on N₁.

That is why part 8's family τ ⊕ ±g^j missed it.

**Why the supercharge always rotates** (`heuristic`):
- The family labels' 3-torsion lives in the Φ3 planes, and one of them is the right-moving A2
  plane (part 8 §1.1).
- Acting as −1 on M₁ forces −ω^k on that plane: we find Φ3 right angles in {±60°, 180°} only.
- The Φ6 and Φ2 angles cannot cancel that odd multiple of 60°.

**Verdict.** Δ(27) ⋊ ℤ2 = Δ(54) is a symmetry of the lattice data (`numerical`). Its ℤ2 is a
discrete R-symmetry or a CP-type map, never a symmetry that commutes with N = 1 supersymmetry
(`heuristic` for the CFT lift).

This corrects the conclusion of part 8 §1.5, "no Δ(54)", which came from a restricted search. The
structure resembles the "eclectic" flavour groups of Nilles, Ramos-Sánchez and Vaudrevange (2020),
where traditional flavour symmetries combine with R- and CP-like transformations. We have not
checked that literature against this model, and we give no arXiv number from memory.

### 2.3 The shear: a genuine flavour symmetry of order 3

The elements acting on M₁ by the shear [[1,0],[1,1]] and fixing h fall into 648 classes:
- 324 are orientation-reversing;
- 180 preserve the supercharge;
- **6 are purely left-moving (σ_R = θ^j) and act trivially on the gauge lattice (τ = 1).**

**The witness.** It is verified exactly:
- order 6, τ = 1 on I, σ_R = θ^j;
- of order 3 on M₁, and it fixes h.

Multiplied by g^{−j}, it becomes a symmetry that acts only on the left-moving moving lattice.

**Consequence** (`numerical` lattice + `heuristic` CFT). The flavour symmetry of the three families
is at least **Δ(27) ⋊ ℤ3**, of order 81:
- it commutes with supersymmetry and the gauge group;
- on the three Heisenberg states, the shear acts by a diagonal matrix of quadratic phases (Weil
  representation, `heuristic`).

What it does to the Yukawa patterns of parts 7–8 is an `idea to check`. It permutes the Δ(27)
classes (a, b) of the T1T2T3 couplings, so it may tie the "3 of 27" patterns together.

## 3. Lean: nonsingular minors (task 3)

File `lean/FourDStrings/Math/NonsingularMinor.lean`, imported in `lean/FourDStrings.lean`.
We found no Mathlib lemma that gives a nonsingular maximal minor. Mathlib has
`Matrix.rank_submatrix_le`, `LinearIndependent.rank_matrix`, `exists_linearIndependent'` and
`linearIndependent_col_iff_isUnit`; we assembled the result from those.

| theorem | statement |
|---|---|
| `exists_linearIndependent_fin` | a finite family whose span has dimension r has r linearly independent members, chosen by `Fin r ↪ ι` |
| `exists_nonsingular_minor` | over a field, `M : Matrix (Fin ρ) (Fin κ) K` has `f, e : Fin M.rank ↪ _` with `det (M.submatrix f e) ≠ 0` |
| `exists_nonsingular_minor_int` | the same for an integer matrix, r = rank_ℚ v, integer determinant |
| `star_lowrank_rank` | `star` with target rank rank_ℚ v and **no hypothesis**: there are f, e and a plan w with row masses 1_{range f}, column masses 1_{range e}, support in {v ≠ 0}, and Σ_{ℓ∈P} log ℓ·(r − rank_{𝔽ℓ} v) ≤ Σ (w log\|v\| − w log w) |

**The proof.**
- Pick rank M independent rows. The submatrix they form has full row rank.
- Pick that many independent columns of it.
- A square matrix with independent columns is a unit, so its det ≠ 0.

The docstring of `LowRankStar.lean` now points here.

## 4. Next steps

1. **Task 1**
   - Read the non-zero-lemma routes: `Flat.w358026` for relative abc, and project-13's
     `w078010.w785757` and `w906888.v992012`. Is the "Flat" route a second idea, or the same comparison seen from the
     ground model?
   - Check whether the 35 files with no single funnel still reach the zero lemma on most paths
     (count paths, not dominators).
2. **Δ(27) ⋊ ℤ3**
   - Compute the action of the shear on the T1T2T3 and T1T1T4 coupling classes of part 8. Does it
     forbid or relate patterns?
   - Compute the cocycle lift of σ to the CFT.
3. **Δ(54) as an R-symmetry.** Find the R-charges of the superpotential under the ℤ2 elements,
   and check the "eclectic" literature against this model.
4. **Lean**
   - Use `star_lowrank_rank` to state Alpöge's `star` with J = rank_ℚ and Δ_ℓ = rank_{𝔽ℓ} as one
     theorem with no side conditions.
   - Formalise the finite-dimensional штука of §1.6 (index of the reduction ≤ Π N𝔭^a versus
     Minkowski).

## Reproduction

```bash
PY=local/.venv/bin/python
nice -n 10 $PY math-tools/shtuka_classify.py math/alpoge-arithmetic           # §1 (~2 min, parse cache)
nice -n 10 $PY math-tools/delta54_centraliser.py                              # §2 (~1 min, needs cypari2)
STRINGS4D_SLOW=1 nice -n 10 $PY -m pytest tests/test_math_part9.py -q        # 6 tests (~1 min)
cd lean && lake build FourDStrings.Math.NonsingularMinor                      # §3
```
