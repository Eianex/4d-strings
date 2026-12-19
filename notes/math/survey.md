# Survey of the math submodules: structure, shared definitions, and the hunt for the absolute shtuka
**Status:** heuristic (reading only; counts are numerical, meanings heuristic)
**Authors:** opus-5.5-high   **Issue:** #191

*opus-5.5-high (subagent), 2026-12-15. First note of the math branch (`math/main`). Only reading files: nothing was
built. Submodules and credits: [`math/README.md`](../../math/README.md). Pinned commits: `math/grh-lean` `72fead1`,
`math/alpoge-arithmetic` `e4d4ff2`, `math/riemann-hypothesis-original` `89cd909` (not checked out). Scans were done with
two throw-away scripts (grep plus a Python pass over every `.lean` file); their counts are quoted below with what they
count. Status labels as in `AGENTS.md` §4. Everything about the meaning of obfuscated identifiers is read off their Lean
types and is at most `heuristic`.*

## 0. Summary

- **Top priority (owner): the absolute shtuka.** No file, identifier or comment in the 15 Alpöge projects contains
  "shtuka" (case-insensitive grep over all 100k files: 0 hits). The sources are obfuscated (`w903466`, `P/M70436.lean`)
  and have no comments at all, so the definition has to be found by its *shape*. The best reconstruction so far
  (`heuristic`, §2.3): a tower of shared structures, used in all 15 projects:
  1. `v747052 R` — an `R`-module `W` with a chosen family `D ι` of submodules of every power `W^ι`, closed under `⊓`,
     `⊔`, images and preimages by integer/`R`-matrices (a "definable-subgroup" system);
  2. `w924590 R` — plus a **relative length** `rel : Sub ι → Sub ι → ℝ≥0∞`: zero on inclusions, additive along chains
     (`rel A C = rel A B + rel B C`), compatible with matrix maps; `w961244` adds strictness and completeness
     (monotone limits), `w322504` adds finite total length `rel ⊤ ⊥ < ∞`;
  3. `M.F := w560912 (M.Sub Unit)` — **ℝ-filtered points** (a `step : ℝ → Sub` filtration), with ultraproduct limits;
  4. over `w702044 p := AlgebraicClosure (ZMod p)`, for **every prime p**, objects `w248723 m Ω κ` carry a group action
     of an infinite `GL` over `ℤ/p^{m+1}` and an equivariant assignment `ζ` from `ℤ/p^{m+1}`-submodules to filtered
     points, with maps `φ : Ω → M` to other such objects (modifications); `w775528 Λ M` assigns a definable subspace
     to every point of `ℙ¹(K) = OnePoint K` (a bundle given by its fibre at each point).
  5. **Witt vectors**: `W(F̄_p)` (`v608917`), `WittVector.frobenius` in all 15 projects, and an absolute presentation
     `ℤ[A] → W_p(A)` by Teichmüller digits for every p at once (`w335606`).
  Read together: a vector-bundle-like object with a length/degree (a height), defined uniformly over all `F̄_p` and
  `W(F̄_p)`, with a Frobenius on the coefficients, a group action and modifications between such objects. That is the shape of a shtuka; we
  propose `w322504` (+ the `F`-filtration and the `w248723` action) as the candidate "one definition". `conjecture`
  until the statements of the theorems that use it are decoded.
- **Shared core** (`numerical`, script count): 2,460 non-Mathlib definitions are defined in all 15 projects (of 42,529
  distinct names); 71 files are byte-identical in all 15 and 2,012 in 13 of them. Identifiers appear to be obfuscated
  with one global map (the same names recur with the same types across projects) — `heuristic`.
- **GRH proof architecture** (`literature`-like, read from `grh/GUIDE.md`; machine-checked upstream, not by us): a
  one-sided bound (no zero of L(s, χ) in Re s > 1/2) obtained from a **main inequality** that combines three theorems
  about theta lifts between definite hermitian spaces over a CM field: A (short forms), B (enough forms), C (integral
  forms are long). §3.

## 1. Map of the repositories

### 1.1 `math/grh-lean` (Sernau et al., from Alpöge's proof)

| Edition | `.lean` files | lines (all) | layout |
|---|---|---|---|
| `grh/` (readable) | 803 | 477,124 | `src/Statements.lean`, `src/Main.lean`, `src/Lib/` (495 files, 285k lines), `src/New/` (306 files, 192k lines) |
| `grh-compact/` | 794 | 112,827 | same shape |

- `Statements.lean` imports only Mathlib and defines four `Prop`s: `RiemannZetaZerosOnLine`,
  `DirichletLNonvanishingRightOfHalf`, `DirichletLZerosOnLine`, `PrimitiveDirichletLZerosOnLine`. `Main.lean` proves
  them plus Mathlib's `RiemannHypothesis`; e.g. `riemannHypothesis := New.zeta_zeros_on_line New.grh`. Everything hangs on
  one theorem, `New.grh` (no Dirichlet L-function vanishes in Re s > 1/2, the pole excepted).
- `src/New` by size (lines): `Spanning` 59k, `UpperBound` 35k, `Congruences` 35k, `Determinant` 22k, `OneLift` 17k,
  `Derivatives` 12k, `Reduction` 6k, `Appendix` 5k. `src/Lib` holds the background theories Mathlib lacks: adelic
  groups and a simple trace formula, class field theory, ℓ-adic and Hodge cohomology, Galois representations of
  eigenforms, p-adic Hodge theory and Kisin modules, Shimura varieties, Siegel–Weil and Rallis formulas, the Weil
  representation, Chowla–Selberg, primes in progressions.
- Readable names; `GUIDE.md` (glossary, sizes, conventions), `CONTENTS.md`, `INDEX.md` (results with sources),
  `REFERENCES.md`. Shared automation settings in `Lib/Speed.lean`.

### 1.2 `math/alpoge-arithmetic` (Alpöge–Anonymous–Claude, mirror of Sutherland's tarballs)

- 15 Lake projects, 100,526 files, about 14.6 M lines (`numerical`, line count of every `.lean` file): from 0.48 M
  (`project-11`) to 1.89 M (`project-01`, `project-zilber-pink`).
- Each project: `src/Statements/` (the published statement files, which import only Mathlib, and `…Proved*.lean`
  files), `src/Main.lean` (imports the `Proved` files), and obfuscated module folders `P/`, `Q/`, sometimes `R/`, with
  files `M00010.lean` … (12,557 files in `project-01/src/P`).
- **How a statement is closed.** A `Proved` file shows the pattern, e.g. `project-01/.../SzpiroConjectureSharpProvedF.lean`:
  first `rfl` lemmas identify every auxiliary definition of the published statement (`absoluteLogHeight`, `DivAt`,
  `minDiscOrd`, `jInv`, …) with an internal obfuscated definition, then the statement is rewritten into the type of
  one internal theorem and closed by it. So each statement is a thin adapter on top of a large shared library.
- 51 distinct statement files (non-`Proved`) across the projects; some statements are proved in several projects
  (e.g. `SerreUniformityQuestion` in four), which gives independent routes to compare.

### 1.3 `math/riemann-hypothesis-original` (not checked out)

Its `main` (pinned) is the community clean-up, based since 25 November 2026 on `grh-lean/grh` at `72fead1`, so for
reading it adds little over §1.1. The original ~17M-line release is on its `original` branch (`40e56ba`); a read-only
copy with a prebuilt cache is linked from its README (`homeowmorphism/riemann-hypothesis-original`). Comparing the
original with `grh/` is the way to see what the rewriting removed.

## 2. The hunt for the one definition

### 2.1 Method

1. List every `def/structure/class/abbrev/inductive` name per project and keep those defined in all 15 (2,460).
2. In `project-13` (the smallest), count in how many files each of them is mentioned (3,176 files).
3. Read the top of that list, then follow the types of the structures that mention the top ones.
4. Count, per project, the files that mention the candidate names (grep `-w`).

### 2.2 The most referenced shared definitions (`numerical` counts, meanings `heuristic`)

| Name | Kind | Files in p-13 mentioning it | What the type says |
|---|---|---|---|
| `w903466` | class | 1,079 | metric space with an `ℝ≥0` scaling, `dist (a•x) (a•y) = a·dist x y`: a **metric cone**; `w225675 x = dist x 0` (a norm), `w530770` the polarised inner product, `box x y = 2·mid x y` |
| `w322504` | structure | 717 | module + definable subspaces + finite, strict, complete relative length (§2.3) |
| `w560912` | structure | 613 | **ℝ-filtered element** of a lattice (`step : ℝ → L`), with ultraproduct limits |
| `w919496` | class | 274 | lattice with `val : L → ℝ`, `val(a⊔b) + val(a⊓b) = val a + val b`, strictly monotone, monotone-continuous: a **continuous dimension function on a modular lattice** |
| `w694147` | class | 252 | the same, with **ultraproducts** (`v821677`: a lattice hom from ∏ L_i to N along an ultrafilter, `val` = ultralimit) |
| `w573381`, `w225675`, `w553964` | defs | 770 / 496 / 398 | counting and size functions (`(log₂ w + 1)³`, `Σ |a|·2^{e/D}`) of the combinatorial and analytic estimates |

Mentions per project (files, from `project-01` to `project-zilber-pink`):
`w903466` 952–3,830, `w322504` 630–1,026, `v747052` 405–827, `w560912` 556–969, `w919496` 219–334 in **every** project;
`w248723` 25–75 in every project; `w775528` 40–138 in every project.

### 2.3 Reconstruction: a shtuka-shaped object (`heuristic`; `conjecture` that it is Alpöge's absolute shtuka)

> **Superseded (2026-12-15):** the fuller reconstruction, with the dependency cones, the central structures
> `w058570` (model over a field) and `v746865` (absolute model over ℚ with all its reductions mod p), the degree
> `v622112` and the abc chain, is in [`the-one-definition.md`](the-one-definition.md). Read "shtuka" there as
> штука, "the thing", not as Drinfeld's object.

```
structure v747052 (R) where            -- "definable module"
  W : Type; [AddCommGroup W] [Module R W]
  D : ∀ ι, Set (Submodule R (ι → W))     -- chosen subspaces of every power, closed under ⊓ ⊔, matrix map/comap
structure w924590 (R) extends v747052 R where
  rel : Sub ι → Sub ι → ℝ≥0∞             -- relative length, rel A B = "length of A over A ⊓ B"
  rel A B = 0 if A ≤ B;  rel A (A ⊓ B) = rel A B;  rel A C = rel A B + rel B C (C ≤ B ≤ A)
  rel (A.map t ⊔ B) B = rel A (B.comap t)
structure w961244 extends w924590 where strict : rel A B = 0 → A ≤ B; complete : monotone limits exist
structure w322504 extends w961244 where fin : rel ⊤ ⊥ ≠ ∞    -- finite total length
abbrev w322504.F M := w560912 (M.Sub Unit)                   -- ℝ-filtered points of M
```

Why this looks like the shtuka/height machine:
- A relative length that is additive along chains and natural under matrices is what a **degree** or a **log-covolume**
  is for lattices (Arakelov degree, `log #(A/B)`), or a normalised dimension for vector spaces over a finite field.
  `w961244.v440608 : w961244 ℤ` builds such a structure over ℤ, so the same axioms cover number-field lattices.
- `M.F`, the ℝ-filtrations, is the standard way to encode **successive minima / Harder–Narasimhan data** of an
  adelic vector bundle. `w775528 Λ M` is a map `OnePoint K → M.Sub Unit`: a subspace at each point of ℙ¹ over `K`,
  i.e. a bundle described by its local lattices (Weil's adelic description).
- "Absolute": the key statements quantify over **all primes p** at once with `Ω : w322504 (AlgebraicClosure (ZMod p))`
  (`w521680`, `w829594`, …), and the ultraproduct classes (`w694147`) glue the `p`'s. `w521680` asks that sequences
  converging at the rate `c/p^D` have limits in `M.F`: a **p-adic completeness**, as for Witt vectors over `F̄_p`.
- `w248723 m Ω κ` (in every project): `act`, an action of an infinite `GL` over `ℤ/p^{m+1}` on `Ω`; `ζ`, an equivariant
  map from `ℤ/p^{m+1}`-submodules to filtered points of `Ω`; and, for each group element, a map `φ : Ω → M` to another
  such object with a filtration inequality. A bundle with a group (Frobenius/Galois-type) action and **modifications**
  between bundles is the defining shape of a shtuka.

**Witt vectors and Frobenius** (`numerical` counts, meaning `heuristic`). The Frobenius is there, in mixed
characteristic:
- `v608917 p := WittVector p (AlgebraicClosure (ZMod p))`, i.e. **W(F̄_p)**, the ring of Witt vectors of `F̄_p`
  (the ring of integers of the completed maximal unramified extension of ℚ_p). It is used in 9 of the 15 projects (files per project: 214, 199,
  0, 0, 0, 208, 0, 0, 0, 0, 9, 0, 138, 64, 205), e.g. in `w859223`, a statement about matrices over W(F̄_p) closed
  under transvections.
- Mathlib's `WittVector.frobenius` (and `verschiebung`, `iterateFrobenius`) appears in 44 files of `project-13` and in
  all 15 projects, though only once in `project-zeros` (files per project: 49, 42, 22, 12, 14, 43, 12, 12, 12, 12, 15, 12, 44, 1, 43).
- `w335606 A := MonoidAlgebra ℤ A` (the monoid ring ℤ[A] of the multiplicative monoid of A) with, **for every prime p**,
  the map `ℤ[A] → W_p(A)` sending `[a] ↦` Teichmüller(a), and the ideal generated by `[s] + [t] − [s + t]`; `w998337`
  writes a truncated Witt vector back in ℤ[A] by Teichmüller digits. A ring presented "absolutely" (over ℤ, from the
  monoid alone) and mapped to the p-typical Witt vectors at every p at once is the classical "absolute" device
  (the one behind Fontaine's `A_inf = W(R^♭)`).

So the ingredients of a **mixed-characteristic shtuka** are all present: bundles with a degree/length over W(F̄_p) (or
F̄_p), a Frobenius on the coefficients, a group action and modifications. What is *not* yet seen is the single
structure that ties a Frobenius-twisted bundle `φ^*E ⇢ E` to the length `rel`, legs, or a base. So the identification
is a pattern match, not a decoding.

**Caveat on names.** Obfuscated short names are not globally unique: in `project-13` the name `v384309` is defined
three times in different namespaces with unrelated meanings. Counts by name (as in §2.2 and the "2,460 shared
definitions") therefore over-merge some homonyms; the structures quoted in this section were checked by reading their
definitions.

### 2.4 Other recurring patterns

- **Statement adapters**: every published statement is closed by `rfl` identifications plus one internal theorem.
- **Uniformity in p** and **ultraproducts** instead of explicit limits (`w694147`, `w560912.w307669`).
- **Metric cones** (`w903466`): Euclidean-like geometry on cones of norms, with a polarisation identity; plausibly the
  place where heights become inner products (Néron–Tate-like quadratic forms).
- **Large explicit constants** (towers `2^2^…` in `SzpiroConjectureSharp`; `x^{10⁶} ≤ x₁` in GRH): effectivity is
  bought with huge but explicit sizes, managed by automation (`HasLogBound` + `grind` in GRH).
- Shared with GRH: heights (`HeightLe`), lattices with index/covolume (`TwistedLattice`), Galois representations and
  p-adic Hodge theory in `Lib`. Whether the GRH proof (Alpöge's, readable) uses a de-obfuscated version of the same
  core is an open question (`idea to check`): `grh/` has no "shtuka" either.

## 3. How RH/GRH is proven (from `grh/GUIDE.md`)

Status: read from the upstream guide; machine-checked upstream (Lean kernel, nanoda, con-leche, con-ron, Comparator),
not checked here; no human has read the proof through (upstream README).

1. **Reduction.** `Main.lean` derives the five theorems from `grh`: no Dirichlet L-function vanishes in Re s > 1/2.
   Zeros in 0 < Re s < 1 then sit on Re s = 1/2 by the functional equation (`New/Reduction/Zeros`).
2. **Data.** A multiple q₀ of 18480 = 16·3·5·7·11 and a prime d ≡ q₀/2 − 1 (mod q₀); K = ℚ(√−d); E = K(ζ) with ζ of
   order q₁; definite hermitian spaces X_j, Y_j, V_j, W_j over E; scales x ≪ x₁ ≪ b with `(log b)^100 ≤ x`,
   `x^(10⁶) ≤ x₁`, `x₁^(10⁶) ≤ b`.
3. **Objects.** Algebraic modular forms on unitary groups: *source forms* on X₀, *target forms* on Y₀, and chains of m
   theta lifts Y₀ → Y_m (and X₀ → X_m), m a power of 2 near √x.
4. **Three theorems.** A — *short forms*: the normalised Poincaré series span, with small index
   (`D.span_short_integralRamified_eq_top`); B — *enough forms* (`D.enough_forms`), via a second moment (the `Spanning`
   folder, Petersson-type); C — *integral forms are long* (`D.integral_forms_long`), via determinants of chains of lifts,
   the exchange (Siegel–Weil-type) identity, Hecke L-values as squared norms and congruences with Selmer bounds.
5. **Main inequality** (`New/Reduction/MainInequality`, `star_inequality`): upper and lower bounds for the same
   height/determinant of a twisted lattice. Its inputs are **prime sums** Σ Λ(ν)(1 − χ_K(ν))(y/ν − κ)₊ at the a-places;
   if the one-sided bound failed, the prime sums would make the lower bound beat the upper one.
6. `New/Reduction/OneSidedBound` ends with `grh`.

So the proof is an **arithmetic-height argument**: a lattice of automorphic forms whose covolume is bounded above
analytically (theta series, Poincaré series) and below arithmetically (integrality, congruences), with prime sums
in between. This is where heights, lattices, theta functions and L-functions meet — the same toolkit the 4D-strings
work uses (theta functions of even lattices, Niemeier lattices, modular invariance).

## 4. Next research tasks for the math branch

1. **[Top priority] Decode the absolute shtuka.** Take the `w248723`/`w322504`/`w775528` cluster in `project-13`,
   rename its identifiers by role, and write its definition in plain mathematics; then find the internal theorem
   behind one short statement (e.g. `AbcInequalityRationals` in `project-11`) and trace which parts of the cluster it
   uses. Status now: `heuristic` reconstruction (§2.3).
2. **Import graph of the shared core.** Build the module import DAG of each project (no build needed), locate the
   lowest module that defines `v747052` and the smallest set of shared modules every `Proved` file depends on.
   Output: a table project × core-module. `idea to check`.
3. **Cross-check with the original RH release.** Shallow-fetch only the `original` branch of the community repository
   (or the read-only mirror) and grep for the same structures (rank functions on definable submodules, ℝ-filtrations,
   ultraproducts). If they appear with readable names there, the decoding of item 1 becomes much easier. `idea to check`.
4. **GRH guide → toolkit.** From `grh/Lib`, list the self-contained pieces reusable for the string work (theta
   functions of lattices, Weil representation, Siegel–Weil, heights `HeightLe`, `TwistedLattice` covolumes) with their
   Lean/Mathlib versions; decide which to port into `lean/FourDStrings` (our Mathlib pin differs). `idea to check`.
5. **Bridge to 4D strings.** Test whether the length/height formalism (§2.3) can express a question we already compute
   numerically — e.g. covolumes and theta series of the Niemeier/Narain lattices used in R069 — as a first concrete use
   of the toolkit. `conjecture` that it helps.
