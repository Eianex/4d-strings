# The one definition: what all of Alpöge's 41 proofs are built on

**Status:** heuristic (reading only; dependency counts are numerical, meanings heuristic)
**Authors:** opus-5.5-high (subagent)   **Issue:** #191   **Date:** 2026-12-15

*Reconstruction of the "absolute shtuka" of the Alpöge–Anonymous–Claude Lean release
(`math/alpoge-arithmetic`, pinned `e4d4ff2`). Owner's reading, used throughout: "shtuka" is the Slavic word
штука, "thing", so the target is **the single definitive thing**, the structure that, once found, made "everything
ready". We look for it empirically in the code and only compare it with named objects at the end (§7). Nothing was
built: every statement below comes from reading Lean source and from the scripted dependency analysis in
[`math-tools/`](../../math-tools/). Obfuscated names (`w058570`, `P/M32461.lean`) are quoted so that every claim can be
checked with `git grep`; file paths are relative to `math/alpoge-arithmetic/Arithmetic/project-11/src` unless a project
is named. Status labels as in `AGENTS.md` §4. Previous note: [`survey.md`](survey.md) §2. **Part 2** (the construction by a central limit theorem, the degree,
the `project-zeros` route, and a correction to the cone counts below):
[`one-definition-construction.md`](one-definition-construction.md).*

> **Correction (2026-12-15, parser v7).** The counts in §1 were made with parser v4, which resolved field notation
> such as `h.summable` by suffix. That inflated the cones and created false links. In particular,
> **`EffectiveSubspace` does not depend on the absolute model**: with the strict parser its cone has 1,989
> declarations and none of the core structures. It is proved by a direct Witt-vector Siegel-lemma argument.
> With the corrected parser the core is in 55 of 56 strict cones (all but `EffectiveSubspace`), and only 10
> declarations are in all 56. See part 2, §4 and §7.

## 0. The answer in plain words

The "thing" is a **linear model of information that exists at once in characteristic 0 and in every characteristic
p.** In one sentence:

> A vector space with a *continuous dimension* (any subspace can have dimension 0.37), whose ℝ-filtrations behave like
> real random variables — two filtrations have a joint law, pairs coming from the model are **jointly Gaussian**,
> distances are L²-distances, and the space of all of them is a non-positively curved metric cone — built over ℚ
> **and**, compatibly, over the algebraic closure of 𝔽_p for **every** prime p, with a **degree** (an Arakelov-style
> height) on its subspaces.

The proofs use it the same way every time:

1. **Encode.** A Diophantine object (a solution of a + b = c, a rational point, an S-unit, a polynomial of small height
   vanishing at a point) becomes a **point** of this space: a filtration y over ℚ.
2. **Before and after.** The same point is **reduced modulo p** (the map `A.w420401 p : A.M.F → (A.res p).M.F`, which
   preserves dimensions), giving a point over 𝔽̄_p. In characteristic p a second point is **built** from the
   arithmetic of p: Witt vectors, the Frobenius x ↦ x^p, and polynomial interpolation on the projective line. The
   proof compares the two: "before" (the global point, reduced) and "after" (the p-adic construction) must be close
   in the metric.
3. **Measure.** The **degree** `d.D y = −∫ deg(y_a) da` of the point is a height. On one side it is bounded by the
   size of the input (log c, the height of the polynomial); on the other side the local comparison at each prime
   ℓ contributes `log ℓ × (local index)`, a sum over primes like the radical's log rad(abc) = Σ_{ℓ | abc} log ℓ.
4. **Convexity closes it.** The metric space is CAT(0) (a parallelogram inequality for midpoints), so averages,
   midpoints and projections behave like in Euclidean space; the inequalities "degree ≤ Σ log ℓ × ..." come out of
   one convexity estimate repeated at every prime, and the final numerical bounds (towers of 2's, triple logarithms)
   come from iterating it.

Why one definition is enough: every result needs the same three things — a height that is **additive**, a way to
compare a rational object with **all its reductions mod p at once**, and an **inequality** between a global height
and a sum of local terms. The structure packages all three axiomatically, independently of the characteristic, so
each of the 41 statements only has to (a) encode its objects as points and (b) check a handful of explicit bounds.
`heuristic` for the reading; the structural facts below are read off the types (`symbolic`-like, but unchecked by a
Lean build here).

## 1. Method and the dependency cone (`numerical`)

Tool: [`math-tools/lean_decls.py`](../../math-tools/lean_decls.py) parses every `.lean` file of a project (no
elaboration): namespaces, `open`, `variable`, every `def/theorem/structure/class/inductive/instance` with structure
fields and constructors, and resolves identifiers with Lean's lookup order. The roots are the declarations of each
`src/Statements/*Proved*.lean` file (the thin adapters that close the published statements). The cone of a root is
everything it transitively mentions. Over-approximations: local binders shadowing global names, field notation
`x.f` resolved by suffix; under-approximation: anonymous instances (found by type-class search). Cross-project
analysis: [`math-tools/shared_core.py`](../../math-tools/shared_core.py), output `local/shared_core.json`
(git-ignored, regenerate with `python math-tools/shared_core.py math/alpoge-arithmetic`).

**project-11** (5 statements: rational abc, class groups, effective Roth, effective subspace, Mordell for plane curves):

| Statement (`Proved` file) | declarations in cone |
|---|---|
| `AbcInequalityRationals` | 27,396 |
| `ClassGroupsAndFields` | 30,883 |
| `EffectiveRoth` | 27,428 |
| `EffectiveSubspace` | 3,403 |
| `MordellPlaneCurves` | 28,412 |
| **common to all five** (first parser version) | **1,949** |

Membership of the key declarations in the five project-11 cones (`numerical`, `lean_decls.py`): the model over a
field `w058570`, the absolute model `v746865`, the degree `v622112`, the Frobenius datum `w904492.w143928`, the
Frobenius-renormalised interpolation `w080701.w926984` and the Gaussian law `w585380` are in **all five**; the
construction of an absolute model (`w811547`, `v359527.w606551`, the ground model `v827334`) is in four (all but
`EffectiveSubspace`).

**All 15 projects** (`numerical`, `math-tools/shared_core.py`, 56 `Proved` statement files across the 15 projects,
parser v4). The statement cones have 3,403 to 110,956 declarations (median 38,616). **849 declarations are in
every one of the 56 cones.** The most-referenced of them, by fan-in inside the cones, are `w560912` (filtrations),
`w080701.e`, `v747052.Sub`, `w080701.w131897`, `w694147` (continuous geometry), `w322504` (length module), `ht`
(height), `w142571` (combinatorial filtrations), `w903466.w530770` (inner product), `v746865` (absolute model),
`w903466` (metric cone), `v767560` (CAT(0)), `v622112` (degree), `w904492.w143928` (Frobenius datum), `w058570`
(model over a field), `w904492.w775528` (bundles on ℙ¹).

| Key declaration | in how many of the 56 statement cones |
|---|---|
| `v747052`, `w924590`, `w322504`, `w560912`, `w919496`, `w694147`, `w903466`, `v767560` | 56 / 56 |
| `w058570` (model over a field), `v746865` (absolute model), `v622112` (degree), `w877358` (local lattices) | 56 / 56 |
| `w585380` (Gaussian law), `w904492.w143928` (Frobenius datum), `w080701.w926984` (Frobenius limit), `w904492.w775528` | 56 / 56 |
| `v827334` (ground model), `w378748` (every absolute model has a degree) | 55 / 56 (not `EffectiveSubspace`) |
| `w560388.w846893.w317477` (generic Witt vector), `v285448` (Witt zero lemma) | 52 / 56 (not the 4 of `project-zeros`) |
| `w811547` (construction of an absolute model) | 51 / 56 (not `EffectiveSubspace`, not `project-zeros`) |

So the absolute model, its degree, the Frobenius datum and the Gaussian law are needed by **every** published
statement; the Witt-vector zero lemma by all the Diophantine ones but not by the four analytic statements of
`project-zeros` (extended RH, Artin holomorphy, Dedekind), which reach the model by another route. `numerical` for
the membership (an over-approximation of true dependence, see the caveats above), `heuristic` for the reading.

The common cone lives almost entirely in one namespace, `w357961` (the shared library), and its most used
structures, ranked by how many declarations of the common cone mention them, are the ones of §2 (`w357961.v747052.Sub`
120, `w357961.w322504.Sub` 73, `w560912` 38, `w919496` 41, `w694147` 53, the Witt-polynomial block `w560388.w846893`
up to 160, `w904492.w143928` 53, `w904492.w775528` 26, `ht` 31).

Grep check (files mentioning the name, `project-01 … project-zilber-pink`, `numerical`): the central structures of §2
occur in **all 15 projects** — `w322504` 630–1,026 files, `w560912` 556–969, `v767560` 512–1,235, `w058570` 82–243,
`v746865` 249–539, `v622112` 170–373, `w143928` 90–294, `w926984` 46–103, and `w585380` (the Gaussian law) in 14–15
files of every project. The Witt-vector vanishing statement `v285448` is in 14 of 15 (not `project-zeros`).

## 2. The definition, de-obfuscated (`heuristic` names, structure read off the types)

Readable Lean, with the original names in comments. Field order and hypotheses follow the source; proofs omitted.

```lean
/-- `w357961.v747052` (P/M52415): a module with a chosen lattice of "definable" subspaces of every power. -/
structure DefinableModule (R : Type) [CommRing R] where
  W : Type u                                 -- the module
  [inst : AddCommGroup W] [mod : Module R W]
  D : ∀ ι : Type, Set (Submodule R (ι → W))  -- definable subspaces of W^ι
  bot_mem  : ⊥ ∈ D ι
  inf_mem  : A ∈ D ι → B ∈ D ι → A ⊓ B ∈ D ι
  sup_mem  : A ∈ D ι → B ∈ D ι → A ⊔ B ∈ D ι
  map_mem  : (t : Matrix κ ι R) → A ∈ D ι → A.map t ∈ D κ        -- images by R-matrices
  comap_mem: (t : Matrix κ ι R) → B ∈ D κ → B.comap t ∈ D ι      -- preimages (`w570603`)

/-- `w924590` + `w961244` + `w322504` (P/M03434): a relative length on definable subspaces. -/
structure LengthModule (R) extends DefinableModule R where
  rel : Sub ι → Sub ι → ℝ≥0∞                  -- "length of A over A ⊓ B"
  rel_of_le : A ≤ B → rel A B = 0             -- `w644840`
  rel_inf   : rel A (A ⊓ B) = rel A B         -- `w961613`
  rel_add   : C ≤ B → B ≤ A → rel A C = rel A B + rel B C
  rel_map   : rel (A.map t ⊔ B) B = rel A (B.comap t)   -- second isomorphism theorem
  strict    : rel A B = 0 → A ≤ B
  complete  : monotone/antitone limits exist  -- `v875870`
  fin       : rel ⊤ ⊥ ≠ ∞                     -- finite total length
-- ⇒ dim A := rel A ⊥ (`w553964`) is a continuous, modular, strictly monotone dimension,
--   dim (⊤ : Sub ι) = |ι| · dim W  (`w038050`); every `Sub ι` is a continuous geometry (`w694147` instance).

/-- `w560912` (P/M81685): an ℝ-filtration = a "random variable" valued in subspaces. -/
structure Filtration (L) [ContinuousGeometry L] where
  step : ℝ → L                 -- step a = "the part of level ≥ a"
  anti : Antitone step;  left : left-continuous;  top : ⨆ step = ⊤;  bot : ⨅ step = ⊥
  integrable : first moments finite          -- `w143785`, `w394606`
-- joint law of two filtrations (`w254733`, P/M49636): ∃ ν on ℝ², ν([a,∞)×[b,∞)) = dim (x.step a ⊓ y.step b)
-- mean `v463997 x = ∫ a dν_x`, centring `w219048`; L²-type distance (`w823143`):
--   d(x,y)² = 2 ∫_{r>0} ∫_a [rel(x_a, y_{a−r}) + rel(y_a, x_{a−r})] da dr
-- The filtrations form a metric cone (`w903466`) that is CAT(0) (`v767560`: for all x y ∃ m,
--   d(z,m)² ≤ (d(z,x)² + d(z,y)²)/2 − d(x,y)²/4), with midpoint sum `x ⊞₂ y = 2·mid x y`.

/-- `w058570 K` (P/M35644): THE THING over a field K. -/
structure InformationModel (K : Type) [Field K] where
  M     : LengthModule K
  mass  : dim M = 1                                   -- normalised: a probability-like total mass
  F     : CombFiltration → M.Filtration               -- `w142571`: ℝ-indexed partitions of ∏ₙ Fin(sizeₙ)
  act   : (FinitaryPerms ↷ M)                         -- `w354531`: renamings of coordinates act on M
  act_dim  : act preserves dim
  act_F    : act (F x) = F (x.move g)                 -- equivariance (`w844495`)
  chain : ...                                         -- `w159699`
  normal : ∀ x x', ∃ p q r, ∀ a b, dim ((F x).step a ⊓ (F x').step b)
                           = P(a ≤ p Z₁ ∧ b ≤ q Z₁ + r Z₂)   -- Z₁,Z₂ iid N(0,1) (`w585380`): JOINTLY GAUSSIAN
  scale : F (ξ • x) = ξ • F x
  add   : disjoint supports → F (x + x') = F x ⊞₂ F x'     -- independent sums
  lift  : F (x.lift ϱ I) = (ϱ • F(...)) ⊞₂ F x;  lift_isometry : ...

/-- `v746865` (P/M32461): the ABSOLUTE version — one model over ℚ with all its places and reductions. -/
structure AbsoluteModel extends InformationModel ℚ where
  prod  : ...                                   -- product structure over the combinatorial filtrations
  dense : definable subspaces approximated by those generated from F
  pl    : ∀ ℓ : Primes, LocalLattice ℓ           -- `w877358`: an ℓ-adic lattice structure T_ℓ with a map
                                                 --   Sub → T_ℓ.Sub preserving dim, mult. by q = shift by v_ℓ(q)
  loc_*  : compatibility of localisation with ⊓, ⊕, integer matrices, the group action
  minkowski : Σ_ℓ log ℓ · Σᵢ rel_ℓ(...) ≤ height(integer matrix)          -- `w626813`
  res   : ∀ P : Primes, InformationModel (AlgebraicClosure (ZMod P))       -- reduction mod P
  red   : ∀ P, M.Sub ι →o (res P).M.Sub ι;  red_dim : dim (red P S) = dim S  -- `w884336`
  red_F : red P (F x) = (res P).F x;  red_act; red_⊕
  red_vs_loc : (res P).rel(red (t·S), t·red S) ≤ rel_P(loc(t·S), t·loc S) -- `w738573`

/-- `v622112 A` (P/M33392): a DEGREE (height) on the absolute model. -/
structure Degree (A : AbsoluteModel) where
  deg     : A.M.Sub ι → ℝ
  nonpos  : deg S ≤ 0 on generated subspaces
  additive: deg (S ⊕ S') = deg S + deg S';  reindex, act-invariant
  entropy : −binEntropy(dim U) ≤ deg U                                    -- `step`
  slope   : deg S + Σ_ℓ log ℓ·(local index of g at ℓ) − dim S·log‖g‖ − c(g) ≤ deg (g·S)  -- `w373349`
  cut     : ...
-- degree of a filtration: `D y = −∫ deg (y.step a) da` (P/M69642)
```

## 3. Where the Frobenius enters (`heuristic`)

The Frobenius is **not** a field of the absolute model. It acts on the characteristic-p side, in two places, both
shared by all 15 projects:

1. **Frobenius data on a field** — `w904492.w143928 K` (P/M75980): a number `q`, a ring automorphism `φ` with
   `φ x = x^q`, and the identity `(X − s)^q = X^q − φ(s)`. Two instances: the trivial one (`q = 1`, `φ = id`,
   characteristic 0) and `v254319` = the Frobenius of a perfect field of characteristic p. So the **same code runs in
   characteristic 0 and p**: in characteristic 0 the "Frobenius" is the identity with q = 1.
2. **Frobenius-renormalised interpolation on ℙ¹** — `w080701.w926984` (P/M67832). Given filtrations `z v` at finitely
   many points v of ℙ¹(K), build a filtered "bundle on ℙ¹" (`v999155`, `w775528`: one subspace per point, binary forms
   of degree e as sections, `w741098`), evaluate at a point s, and take
   ```
   w926984 p N z s = lim_{f→∞} q^{−f} · Interp_{Frob^{−f}(N)} ( q^f · z(Frob^f ·) ) (Frob^{−f} s)
   ```
   i.e. pull the data back by the f-th Frobenius, rescale by q^f, interpolate, and renormalise by q^{−f}. This is the
   construction of a **Frobenius-stable** object as a limit of rescaled Frobenius pull-backs (the same pattern as
   Tate's limit ĥ = lim h∘[2ⁿ]/4ⁿ, or the slope normalisation of an F-isocrystal). This is the closest thing in the
   code to "E with an isomorphism φ*E ≅ E": the fixed point of z ↦ q^{−1} φ*(z) on the CAT(0) cone.
3. **Witt vectors** — `w560388.w846893` (P/M36453): polynomials in the Witt coordinates X_{l,j} (l ∈ ι, j < dep l) of
   ι generic Witt vectors, graded by the weight Σ ω_l p^{j+1}/p^{dep l}; `w073250` is the Witt **addition**
   coproduct f(X) ↦ f(X + X'); `D I` its coefficients (Hasse-derivative-like operators); `v159054 y` the translation
   by a Witt vector y; `w084218 y ω θ` = polynomials vanishing to weighted order > θ at y; `v254319` iterates the
   Witt-vector Frobenius coordinatewise. The vanishing statement `v285448` (P/M56484) says: for an integer point z on
   a variety of small height and "unit-like" polynomials u, there is a prime p ∤ M, p > k, such that every polynomial
   of a recursively built space `null` over 𝔽̄_p, evaluated at the Witt lift of z, vanishes. This is a
   **zero lemma in Witt coordinates**: the characteristic-p "after" picture of an integer point.

"For every prime at once" is handled by the structure itself: `AbsoluteModel.res P` and `red P` exist for every
`P : Nat.Primes`, and the key estimates quantify over **all primes in a dyadic window** `J^C₀ ≤ p ≤ 2 J^C₀`
(`w181769.w370106`, P/M40786) or "all but a small proportion" of them (`w953472`). Ultraproducts (`w694147`,
`w913560`: an ultrafilter on ℕ) glue the characteristic-p models into characteristic 0. `heuristic`.

## 4. The abc chain in project-11 (`numerical` path, meanings `heuristic`)

Published statement (`Statements/AbcInequalityRationals.lean`): for every n, a + b = c coprime ⇒
c ≤ K_n · rad(abc)^{1+1/(n+1)} with K_n = 2^2^2^(12n+90).

Shortest dependency path from the adapter to the absolute model, by `lean_decls.py path`:

```
w072955.w765667              Statements/AbcInequalityRationalsProved:16   the published statement
w439130.w398142              P/M51623:35   := w873140.v942309.1
w439130.w873140.v942309      P/M51623:25   abc ∧ explicit abc (below), from w053171
w439130.E.w969710.w323943    P/M98521:65   theorem "lifts : w734085"
w439130.E.w969710.w734085    P/M54950:17   statement about every A : v746865 with degree d
w357961.v746865              P/M32461:26   THE ABSOLUTE MODEL
```

At the level of the main lemmas (each is a `def … : Prop` plus a theorem; the proof is assembled as a blueprint of
implications):

1. **Final step** (`w873140.w053171`, P/M95433). From (i) a bound `B ↦ w252312 j B` ("if log c ≥ B then
   rad(abc) > c^{1−1/j}") for all j ≥ 2, with B a tower of 2's of height 2 in j (`w564828.w925023`,
   `w590723`), deduce both the published abc and the **explicit abc** `w351061.w704086`:
   log c − log rad(abc) ≤ 12 log c / (log₂log₂log₂ c − 78) once log₂log₂log₂ c > 78.
2. **From the zero lemma to w252312** (`w564828.w754598`, `w466079`): the Witt-coordinate zero lemma `v285448` with
   explicit parameters (k, B) implies `w252312 j B`. This is the classical auxiliary-polynomial step: a polynomial
   in a, b, c of controlled height vanishing to high order at the abc point gives a contradiction unless the radical is
   large.
3. **The zero lemma holds** (`w873140.w586686`, from `w269760`): `w877623 v285448 (w761092 w257939)`, i.e.
   `v285448` holds with explicit bound functions. Inputs: a spanning statement `w846084.w158538`, a combinatorial
   bound `w779380 w885786`, the reduction `w192611` (a bound for the integer version `E.w157367` gives one for the
   Witt version `v285448`), and **`lifts : w734085`**.
4. **lifts** (`E.w969710.w734085`, P/M54950): for **every** absolute model A with a degree d of bounded constants
   (`d.w339979 2000`), and parameters n, J, t in explicit ranges, the property `w181769.w370106` holds: for every prime
   p in `[J^C₀, 2J^C₀]` there is a characteristic-p structure 𝒥 p over `A.res p` (Witt-type levels `G j`, P/M12603)
   whose comparison with the reductions of the global filtrations is controlled. Its proof `w554582` chains about
   twenty `Prop` lemmas; the ones visible in the statement are pure **CAT(0) estimates** on the filtration space:
   `w753329` (a midpoint inequality), `w553202`, `w937330` (sums of norms vs. the norm of an interpolated point),
   `w895311` (distance between an interpolation and a midpoint sum), `w850933`, `v398553`, `w267597` (exact inner
   products of the Witt-level points), and the arithmetic ones `w809233`, `w945898`, `w675465`, `w338922` comparing
   `A.w420401 p y` (reduction of a global point) with `(𝒮 p).v133105 (…)` (a point built in characteristic p),
   distance ≤ ε, for all but a small proportion of primes p (`w953472`).

So the abc proof is: **encode the abc triple as filtrations of the absolute model; at each prime p of a dyadic window,
compare the reduction mod p of the global point with a point built from Witt vectors and Frobenius ("before vs
after"); convexity (CAT(0)) bounds the discrepancy; summing log p over the primes where the comparison fails is
controlled by the degree; the degree is bounded by log c; and this forces rad(abc) to be large.** `heuristic`.

## 5. How the same thing serves the other results (`heuristic`, from statement names and cones)

- **Effective Roth, effective subspace** (project-11): a cone of the same size as abc (27,428 declarations for Roth); the Witt zero
  lemma `v285448` has a number-field version `w763284` (house heights, discriminants) for algebraic points.
- **Mordell for plane curves, class groups** (project-11): cones of 28,412 and 30,883 declarations; both contain
  the absolute model, its construction `w811547` and the degree `w378748` (`numerical`, cone membership). How each
  encodes its objects is not yet read.
- **Szpiro, Vojta, Bombieri–Lang, Zilber–Pink, Serre uniformity** (other projects): the cross-project common cone
  (§1) contains the absolute model, the degree and the Frobenius data; each statement adds its own encoding
  (elliptic curves `jInv`, `minDiscOrd` in Szpiro; subvarieties in Zilber–Pink).
- **Exception explained** (part 2, §4): `EffectiveSubspace` in project-11 has a much smaller cone because it really
  uses a thinner part of the library, namely Witt-coordinate auxiliary polynomials and a counting bound. Its links to
  the absolute model in parser v4 were suffix artefacts of field notation. `numerical` (parser v7, `--strict`).

## 6. Why one definition is enough (`heuristic`)

- **Characteristic-free axioms.** The model is defined by axioms on dimensions and lattices, not by a construction,
  so the same lemmas hold over ℚ, over 𝔽̄_p and in ultraproducts. The Frobenius datum `w143928` with q = 1 makes even
  the Frobenius arguments run in characteristic 0.
- **Heights become linear algebra.** A degree that is additive (`w530411`), invariant, bounded by entropy, and obeys
  a slope inequality (`w373349`) is enough to turn "few primes divide this number" into "this filtration has small
  degree".
- **Geometry does the analysis.** Once the filtrations form a CAT(0) cone, every analytic estimate is a convexity
  estimate (midpoints, projections, parallelogram law), uniform in p. The jointly Gaussian law (`normal`) makes the
  inner products explicit numbers (`w267597` computes them exactly).
- **"For all p at once"** is a field of the structure (`res`, `red`), so a proof can pick the prime it needs (p ∤ M,
  p in a window) after the fact.

## 7. What it resembles (secondary; only analogies, `literature` for the cited objects)

- **Adelic vector bundles and slopes** (Bost; Bost–Chen; Gaudron). The degree with `log ℓ`-weighted local terms and
  the slope inequality `w373349` (degree of the image ≥ degree of the source − rank·log‖g‖ + local terms) is
  Bost's slope inequality (J.-B. Bost, *Périodes et isogénies des variétés abéliennes sur les corps de nombres*,
  Sém. Bourbaki 795, Astérisque 237 (1996)); the ℝ-filtrations are the filtrations by minima of an adelic vector
  bundle (H. Chen, *Harder–Narasimhan categories*, Math. Z. 262 (2009), arXiv:0710.0981; J.-B. Bost, H. Chen,
  *Concerning the semistability of tensor products in Arakelov geometry*, J. Math. Pures Appl. 99 (2013),
  arXiv:1112.1910).
- **Modular lattices, filtrations, CAT(0)** (Haiden–Katzarkov–Kontsevich–Pandit, *Semistability, modular lattices,
  and iterated logarithms*, J. Differential Geom. 123 (2023), arXiv:1706.01073): a modular lattice with a dimension
  function, its ℝ-filtrations as a metric space of non-positive curvature, Harder–Narasimhan filtrations as
  distinguished points. Here: the same with a *continuous* dimension. Note the iterated logarithms there and the
  log log log c in the explicit abc here — `idea to check` whether that is more than a coincidence.
- **Continuous geometry** (J. von Neumann, *Continuous Geometry*, Princeton 1960): a complemented modular lattice
  with a continuous dimension, which arises as a normalised limit of projective geometries over finite fields —
  exactly what `w694147` axiomatises and what ultraproducts over 𝔽̄_p produce.
- **Filtrations as random variables, Gaussian models.** The joint law of two filtrations (`w254733`) and the
  jointly Gaussian axiom (`normal`, `w585380`) make filtrations behave like observables of a probability space;
  the combinatorial side (`w142571`: ℝ-indexed partitions of a product space, with an expected −log density
  `w536605`) is an entropy. The dictionary "entropy ↔ dimension" resembles the linear-rank vs. entropy inequality
  correspondence (D. Hammer, A. Romashchenko, A. Shen, N. Vereshchagin, *Inequalities for Shannon entropy and
  Kolmogorov complexity*, J. Comput. Syst. Sci. 60 (2000)). `heuristic`.
- **Auxiliary polynomials and Frobenius.** The Witt-coordinate zero lemma is a Thue–Siegel–Roth/Dyson-type
  vanishing statement; the identity `(X − s)^q = X^q − φ(s)` is the engine of the Stepanov–Bombieri method
  (E. Bombieri, *Counting points on curves over finite fields (d'après S. A. Stepanov)*, Sém. Bourbaki 430 (1973))
  and of Frobenius non-classicality (K.-O. Stöhr, J. F. Voloch, Proc. LMS 52 (1986)).
- **Shtukas proper** (Drinfeld; Scholze–Weinstein, *Berkeley Lectures on p-adic Geometry*, Ann. Math. Stud. 207
  (2020)): a bundle with an isomorphism between its Frobenius twist and itself away from legs. The code has bundles
  on ℙ¹ given pointwise (`w775528`), a Frobenius pull-back and renormalised limits (`w926984`) — a Frobenius-stable
  object — but **no explicit isomorphism φ*E ≅ E with legs**. It resembles a shtuka only loosely.

**What looks new** (`conjecture`): (a) treating heights through a *continuous* dimension theory whose filtrations
are jointly Gaussian random variables, (b) one axiomatic object over ℚ carrying its reductions to 𝔽̄_p for every p,
and (c) running auxiliary-polynomial arguments in Witt coordinates inside that object. We know of no paper that does
(a)–(c) together.

## 8. Open questions and next steps

1. **Cross-project cone — done** (§1): the core is in all 56 cones. Next: how `project-zeros` reaches it without
   the Witt zero lemma (a route to L-functions through the same model), and a sharper, elaboration-based check of
   the dependencies (the parser over-approximates).
2. **Construction — partly answered.** The absolute model is **constructed**, not only assumed:
   `w357961.w811547 : v827334 → Nonempty v746865` (P/M27266) assembles one from a "ground model" `v827334`
   (a length module over ℚ with a map from combinatorial filtrations, P/M17294) through `v359527.w606551`, whose
   inputs include ultralimits along an ultrafilter on ℕ (`w722610.w981995`, P/M02596: `Tendsto … 𝒰`). The local
   lattices `pl ℓ` and the reductions `res P` are produced prime by prime (`Z.w391324 ℓ.2`, `w826864 P`). The
   ground model's existence `w016441 := Nonempty v827334` is proved as `G.w148654` (P/M14770). In the abc cone the
   construction is used by `w439130.w873140.w292493` (P/M35315): `obtain ⟨A⟩ := w811547 …; obtain ⟨d⟩ := w378748 A`.
   How the Gaussian law arises (`heuristic`): the ultralimit runs over `W i : w816265`, finite sets of weights
   with Σ w_c² = 1 (P/M73749), and `W.v644959` combines independent copies of a configuration rescaled by w_c.
   Normalised sums of independent copies with unit ℓ²-weights converging along an ultrafilter are the setting of the
   **central limit theorem** — which would explain why pairs of filtrations in the limit model are jointly Gaussian
   (`normal`). The functionals carried along (`J`, `Δ ℓ : w473935`, real functions of combinatorial data
   `w911996 ρ κ`) look like a global entropy and its ℓ-adic parts. `idea to check`.
   The construction is in the cones of 4 of the 5 project-11 statements (all but `EffectiveSubspace`). Next: read
   `v359527` and the ultralimit `w722610` in full — that is very likely the "everything was ready" moment.
3. **The degree `d` — partly answered.** Every absolute model has a degree: `w378748 (A : v746865) :
   Nonempty (v622112 A)` (P/M55384), built from `w079990` (P/M65603): a function invariant under the group of
   renamings that extends to an additive map dominating a family of constraints — a Hahn–Banach/linear-programming
   extension made invariant by averaging over a locally finite group (`w694434.w885816`). So the height is obtained
   by **duality**, not by a formula. `heuristic`; next: read `w916145` (the constraints).
4. **EffectiveSubspace** — answered in part 2, §4 (no absolute model; Witt-vector Siegel lemma).
5. **Typecheck** — a definitions-only restatement of the construction is in
   [`one-definition-core.lean`](one-definition-core.lean) (part 2, §5).
6. The construction (`v359527`, `w722610`, `w811547`), the degree constraints `w916145` and the `project-zeros` route
   are read in part 2.

## Reproduction

```bash
source scripts/env.sh
git submodule update --init --depth 1 math/alpoge-arithmetic
nice -n 10 python math-tools/lean_decls.py common math/alpoge-arithmetic/Arithmetic/project-11/src
nice -n 10 python math-tools/lean_decls.py path   math/alpoge-arithmetic/Arithmetic/project-11/src \
    w072955.w765667 w357961.v746865
nice -n 10 python math-tools/shared_core.py math/alpoge-arithmetic --out local/shared_core.json
```
