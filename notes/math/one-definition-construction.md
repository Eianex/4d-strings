# The one definition, part 2: how the absolute model is built, the degree, the analytic route

**Status:** mixed, every claim labelled (`AGENTS.md` §4). Reading of Lean source only: nothing from
`math/alpoge-arithmetic` was built. Dependency counts are `numerical` (`math-tools/`, parser v7).
**Authors:** opus-5.5-high (subagent)   **Issue:** #191   **Date:** 2026-12-15
**Follows:** [`the-one-definition.md`](the-one-definition.md) (part 1: what the shared structure is).

*File paths are relative to `math/alpoge-arithmetic/Arithmetic/project-11/src` unless another project is named.
Obfuscated names are kept so that every statement can be checked with `git grep`. "Readable" names are ours.*

## 0. In plain words

1. **"Everything was ready" is a central limit theorem.** The absolute model is not written down. It is
   obtained as a **limit**: start from any model that satisfies a short list of linear-algebra axioms,
   replace every object by a normalised sum of many independent copies of itself (weights w_c with
   Σ w_c² = 1 and max w_c → 0), and pass to the limit along an ultrafilter. Two things survive, the
   axioms (they are stable under the operation) and the distances. The joint law of any two
   objects becomes **exactly Gaussian**. The Lean code proves the weighted CLT it needs
   (`w816265.w514595.w767279`, `P/M45230.lean`, by characteristic functions). The guess of part 1 is
   therefore confirmed: `literature`-grade mathematics, read off the source (`heuristic` only in
   that nothing was compiled here). We also checked the mechanism numerically (`numerical`,
   `math-tools/clt_check.py`).
2. **The arithmetic is put in by one axiom, before the limit.** The functional J (a "dimension of
   the span" of integer combinations) and its ℓ-adic versions Δ_ℓ satisfy the inequality `star`:
   Σ_{ℓ∈P} log ℓ · (J − Δ_ℓ) ≤ (archimedean size of the integer matrix). Every prime is in it at once,
   in the abc shape "Σ log ℓ over bad primes ≤ log of the size". The limit keeps it.
3. **The degree (height) is a dual object.** It is any additive, symmetry-invariant function that
   dominates six families of linear constraints (`w916145`). One exists by an invariant
   Hahn–Banach/LP extension. The only real input is a consistency check, proved by a
   tensor-power trick.
4. **The analytic projects reach the same model by a different door.** `project-zeros` (Extended
   RH, Artin holomorphy, Dedekind) needs no Witt-vector zero lemma. It uses the absolute model,
   its degree and a base change to a Galois field L, adds one condition (dimensions are invariant
   under the Frobenius twist t ↦ t^(p)), and derives a **one-sided bound for Chebotarev prime sums
   in short intervals with error x^{−δ} for every δ < 1/2**. A standard argument turns this into
   "no zeros of (s − 1)ζ_K(s) with Re s > 1/2". `math/grh-lean` follows the same skeleton: a
   one-sided prime-sum bound from a **determinant inequality**, Σ_ℓ log ℓ·(ℓ-adic index) ≤
   archimedean covolume. In grh-lean the lattices are made of theta lifts of modular forms; in
   Alpöge's code they are made of filtrations of the Gaussian model.
5. **`EffectiveSubspace` does not use the absolute model at all.** Its earlier link to the core was a
   parser artefact: field notation such as `h.summable` or `h.injective` had been resolved by suffix
   to unrelated declarations. With a strict parser its cone has 1,989 declarations and contains none
   of the core structures. It is proved by a direct **Witt-vector auxiliary-polynomial** argument
   (a Siegel lemma in Witt coordinates plus a counting bound). This changes one statement of
   part 1: the core is in **every Diophantine/analytic cone that needs a global height**, but not
   in literally all 56. With the corrected parser the core is in **55 of the 56** statement cones,
   all except `EffectiveSubspace` (§4, §7).

## 1. The construction, step by step

The chain in Lean is `w811547 (m : v827334) : Nonempty v746865` (`P/M27266.lean`):

```
ground model v827334 ─w879574→ w915910 w656522 ─w347637→ w915910 v642603 ─w457598→ w722610
   ─w912216 (CLT + ultralimit)→ v359527 (Gaussian) ─w606551 (local lattices, reductions)→ v746865
```

### 1.1 The combinatorial world (`P/M64137.lean`, `numerical` reading of definitions)

- Coordinates n ∈ N, each with a finite alphabet {0, …, size(n) − 1}, size(n) ≥ 2. A point is
  ω ∈ Ω = ∏_n {0, …, size(n) − 1}, with the uniform measure on every finite block I of coordinates.
  Two index sets are used: `w656522 = ℕ` with all sizes 2 (bits), and `v642603 = ℕ × ℕ` with size
  (a, b) ↦ a + 2 (every alphabet size occurs).
- A **combinatorial filtration** `w142571 N` is a monotone family t ↦ x_t of partitions of Ω (x_t says
  "what is known about ω at resolution t"). It lives on a finite block I, is trivial for t ≤ 0 off I
  and total for large t (`w892331`).
- **Entropy as dimension.** `w536605 I Y` = E[−log(density of the Y-class of ω)]: the Shannon entropy
  of the partition Y restricted to I, in nats. The quantile `v538031 x I h` = sup{t : h ≤ H(x_t)} is the
  level at which x reaches entropy h. The inner product of two filtrations is
  ⟨x, x'⟩ = ∫₀^{H(I)} q_x(h) q_{x'}(h) dh (`w401833`), and their distance is the L² distance of the
  quantile functions (`w368385`). These are the "covariances" fed into the Gaussian law below.
- A **configuration** `w911996 N ρ κ` is s = (v, x, β): an integer matrix v (ρ × κ), filtrations x_i and
  shifts β_i. A **functional** `w473935` is a real function of configurations.
- For a model F (a map from combinatorial filtrations to ℝ-filtrations of a length module M over ℚ),
  the functional it induces is (`w445076`, `P/M17294.lean`)

  J_F(s) = ∫_ℝ [ dim( Σ_j Σ_i v_ji · F(x_i)_{b−β_i} ) − |ρ|·𝟙_{b<0} ] db,

  the integrated dimension of the subspace spanned by the integer combinations of the levels.

### 1.2 The axioms that every stage keeps (`w887255`, `w988133`, `v602443`; `P/M64137.lean`)

A pair (J, Δ), with Δ_ℓ one functional per prime ℓ, is admissible when:

| field | content (readable) |
|---|---|
| `v602443` (for J and each Δ_ℓ) | additive on block sums; J(diagonal) = Σ β; monotone under row/column operations with unimodular p; superadditive under gluing (`w881442`); invariant under renamings of coordinates (`move`) and under adding independent context (`context`); J(β + c) = J + |ρ|·c (`raise`) |
| `prime` | Δ_ℓ is unchanged when a column of v is multiplied by ℓ (an ℓ-adic unit condition) |
| `le` | Δ_ℓ ≤ J (reduction mod ℓ can only lose rank) |
| **`star`** | for every finite set of primes P and ε > 0 there are a subgradient sh of β ↦ J(s with shifts β) and a transport plan w (rows of mass 1, columns of mass sh, support on v ≠ 0) with **Σ_{ℓ∈P} log ℓ · (J(s) − Δ_ℓ(s)) ≤ Σ_{j,i} [w_ji log\|v_ji\| − w_ji log w_ji] + ε** |
| `unit`, `scale`, `convex` | J unchanged by integer column scalings; J(ξ·s) = ξ J(s); β ↦ J(s with shifts β) convex |
| **`pair`** | for two comparable filtrations x, x' on one block: J(pair x x' ϑ) = ϑ + E[max(d·Z − ϑ, 0)], Z ~ N(0,1), d = dist(x, x') |

`star` is where the primes enter. Read with v a square integer matrix, J − Δ_ℓ is the rank lost
modulo ℓ and the right side is an entropy-weighted log size of v; this has the shape of
**v_ℓ(det v) summed with weights log ℓ ≤ log|det v| ≤ log(permanent bound)**, a product-formula /
Hadamard inequality (`heuristic` reading; the inequality itself is `numerical`-grade text in the
source). It is the same shape as the abc inequality "Σ_{ℓ|abc} log ℓ vs log c" and as the GRH
`star_inequality` of `math/grh-lean` (§4).

### 1.3 The stages

1. **Ground model** (`v827334`, `P/M17294.lean`). A length module M over ℚ of total mass 1, a map F
   from bit filtrations to ℝ-filtrations of M, invariant under renamings, with `normal` (pairs of
   comparable filtrations are jointly Gaussian with the covariance of §1.1), `add` (disjoint blocks:
   F(x + x') = F(x) ⊞₂ F(x')), `prod` (dimensions multiply over disjoint blocks, i.e.
   **independence**), and functionals Δ_n satisfying `w988133` (in particular `star`). Its
   existence `w148654` (`P/M14770.lean`) goes through the combinatorial statement `w026558`
   (`P/M32970.lean`): for N large, the 4-tensor 𝟙[x₀ = x₂ ∧ x₁ = x₃] on (2^N)⁴, multiplied by θ,
   **cannot be approximated modulo integers** by J ≤ 2^{δN} sums of "4-cycle" contractions of sign
   tables. That is a rank/rigidity lower bound modulo 1 (`heuristic` reading; proved by
   contradiction in `P/M91195.lean`).
2. **Larger alphabets** (`w347637`, `P/M17735.lean`): re-index bits ℕ into blocks to get all
   alphabet sizes (`v642603`).
3. **Stabilisation** (`w425382`, `P/M36796.lean`): J(s) := lim_{ϱ→∞} J_F(s with every filtration
   lifted by ϱ on its block), along an ultrafilter; the limit satisfies all axioms `w887255`.
4. **Representation theorem** (`w887255.v153612`, `P/M59794.lean`): from an admissible (J, Δ), build
   a length module M over ℚ and F with J_F = J and with M generated by the levels of F. This is the
   "GNS step" of the construction: a functional becomes a concrete space (`heuristic` name).
   Result: `w722610` (`P/M64361.lean`), a model whose pairs need not be Gaussian.
5. **Gaussianisation** (`w722610.w912216`, `P/M35659.lean`; details `P/M30154.lean`):
   - choose weight systems W_i (`w211254`, `P/M81179.lean`): finite sets of positive weights with
     Σ_c w_c² = 1 and max_c w_c → 0;
   - W·x (`w816265.v644959`) places one copy of x on each of the disjoint blocks c ∈ W.s, rescales
     copy c by w_c and adds them. By `prod` the copies are independent, so (`w934922`)
     **law of (F(W·x), F(W·x')) = law of Σ_c w_c·(X_c, Y_c)** for i.i.d. copies (X_c, Y_c) of the
     pair (F x, F x');
   - J_∞(s) := lim_{i→𝒰} J(s ∘ W_i), Δ_∞ likewise, along a non-principal ultrafilter 𝒰 ≤ atTop
     (`w706105`); the axioms pass to the limit (`w981995.w218559`); apply the representation
     theorem again;
   - **the weighted CLT** (`w767279`, `P/M45230.lean`): if μ is a centred law on ℝ² with finite
     second moments, the laws of Σ_c w_c Z_c (Z_c i.i.d. ~ μ) converge, against continuous
     test functions of linear growth, to the Gaussian (p Z₁, q Z₁ + r Z₂) whose covariance is that
     of μ (p² = E X², pq = E XY, q² + r² = E Y²). The proof is by characteristic functions: the
     second-order Taylor expansion of charFun (`w717598`, `P/M81645.lean`) and
     Π_c φ(w_c t) → e^{−t²σ²/2} under Σ w_c² = 1, max w_c → 0;
   - hence in the limit model **every pair is jointly Gaussian** (`v666667`), distances are
     unchanged (`v930172`), and `add`, `lift`, `prod` survive (`w981995.add`, `.lift`, `.v227210`).
     Result: `v359527` (`P/M02596.lean`) = `w722610` + `normal` + tensor-power invariance of J and
     Δ_ℓ (`w275510`).
6. **Local lattices and reductions** (`v359527.w606551`, `P/M27266.lean`). For every prime ℓ, data
   `v349236 ℓ` (from `Z.w391324`, `P/M53721.lean`) give an ℓ-adic lattice module T. They are built
   from the functional Δ_ℓ by **the same representation step** `w714102` that builds M from J,
   so the ℓ-adic picture is the "GNS space" of Δ_ℓ as M is that of J (`heuristic` name; the call is
   explicit in the source). T is a `w738040` (sublattices of every
   power, closed under integer matrices, with a continuous shift s ↦ ℓ^s) and a map from subspaces
   over ℚ to T preserving dimension. Filtrations become points of an ℓ-adic metric space T.X
   (`w530795.w480488`), our reading: a **continuous Bruhat–Tits-building analogue**. For every
   prime P, reductions `res P`, `red P` to a model over F̄_P (`w826864`). The field `w626813` (Minkowski)
   is `Z.w909562 D`, our reading: the `star` axiom seen through the local lattices (`heuristic`). Result: `v746865`.

### 1.4 The CLT test (task 1 of #191)

*Question:* is the jointly Gaussian law of the absolute model the CLT limit of normalised sums?
*Answer:* **yes, and this is literally how the code proves `normal`** (`heuristic` only because
nothing was compiled here; the chain `w934922` → `w767279` → `w468427` → `v666667` is explicit in
`P/M30154.lean`). The Gaussian is the fixed point of x ↦ ⊞_c w_c·x_c with Σ w_c² = 1, which is the
same invariance that characterises the normal law (if Z₁, Z₂ are i.i.d. N(0,1), (Z₁ + Z₂)/√2 ~ N(0,1)).
The `pair` axiom is the only place where J sees a pair, through E[max(D − ϑ, 0)] with D the
difference of levels. In the limit D becomes d·Z.

Numerical check (`numerical`, `math-tools/clt_check.py`, exact convolution, tested in
`tests/test_math_tools.py::test_weighted_sums_converge_to_the_gaussian_pair_law`): for the
non-Gaussian difference law P(D = ±2) = 1/8, P(D = 0) = 3/4 (d = 1), the value
E[max(n^{−1/2} Σ_{c<n} D_c − ϑ, 0)] tends to the Gaussian pair value d·φ(ϑ/d) − ϑ(1 − Φ(ϑ/d)) with
error about 1/n (the law is symmetric, so the Edgeworth n^{−1/2} term vanishes):

| ϑ | n = 1 | n = 16 | n = 256 | Gaussian |
|---|---|---|---|---|
| 0 | 0.250000 | 0.389269 | 0.398357 | 0.398942 |
| 0.5 | 0.187500 | 0.189623 | 0.197295 | 0.197797 |
| 1 | 0.125000 | 0.078379 | 0.083001 | 0.083315 |

*Why the Gaussian matters for the proofs* (`heuristic`): with jointly Gaussian pairs, every inner
product, midpoint and distance on the filtration space is an explicit Gaussian integral
(`w267597` computes them exactly). The CAT(0) inequalities of the abc chain therefore become
identities up to explicit errors. In effect the CLT turns the space of filtrations into a Hilbert
space of Gaussian variables, with all primes still recorded through Δ_ℓ.

## 2. The degree, in readable form (task 2)

Definition (`v622112`, `P/M33392.lean`). A degree on an absolute model A assigns a real number
deg S to every "generated" subspace S ⊆ M^ι (one built from the levels of F by the operations
of the model, `v968609`). It must satisfy:

1. deg S ≤ 0;
2. deg(S ⊕ S') = deg S + deg S'; it is invariant under re-indexing and under the renaming group;
3. **entropy floor:** for a level U of a filtration, deg U ≥ −h(dim U), with
   h(t) = −t log t − (1 − t) log(1 − t) the binary entropy (`step`);
4. **slope inequality:** for an injective integer matrix g,
   deg(g·S) ≥ deg S + Σ_ℓ log ℓ · i_ℓ(g, S) − dim S · log‖g‖_∞ − Σ_k log(1 + #{i : g_ki ≠ 0}),
   where i_ℓ(g, S) is the ℓ-adic index of g·(S ⊗ ℤ_ℓ) inside (g·S) ⊗ ℤ_ℓ (`w884184`) (`w373349`);
5. **cut inequality:** for S ⊆ M^{ι⊕κ}, deg(S ∩ (0 ⊕ M^κ)) + deg(pr_ι S) ≥ deg S + Σ_ℓ log ℓ · i_ℓ(pr_ι, S)
   − |ι ⊕ κ| log 2 (`cut`).

The constraints `w916145` (`P/M65603.lean`) are exactly these six families (neg, step, add, sub,
w373349, cut) written as inequalities γ ≤ φ(c) on formal ℤ-combinations c of generated subspaces.
The existence theorem `w079990` takes the free abelian group on generated subspaces, the
renaming group acting on it, and the constraint cone, and finds an **invariant additive φ dominating
all constraints** (`w694434.w885816`, `P/M20111.lean`: an invariant Hahn–Banach extension for a group whose
finitely generated subgroups are finite, `w354531.w621416`). Its only hypothesis is consistency: a combination of constraints that sums to 0
cannot have positive total γ (`w033497.v700095`). This is reduced to one inequality,
`v039129.w802280` (`P/M56691.lean`), proved by a **tensor-power trick**: if a cycle had value
c > 0, its k-fold tensor power would have value k·c while a counting bound caps it by
2B + O(log k), a contradiction for large k (`heuristic` reading of a short proof).

So the height used by every Diophantine statement is **the best linear function compatible with
the slope inequalities at all primes**: Arakelov's degree is characterised by duality rather than
written as a formula. `heuristic`.

## 3. The analytic route: `project-zeros` (task 3)

Path (`numerical`, `lean_decls.py path`, project-zeros):

```
w493061.w765667 (Extended RH)  =  w920300.w591126.w012975  :=  w551064 (Dedekind ζ continuation) w578280
w578280 : w697485             := w442776 w257672
w257672 : w568843             := ⟨model, degree, constants, w356041, base change⟩
```

- `w697485` (`P/M87040.lean`): for every number field K, (s − 1)ζ_K(s) extends holomorphically and has
  **no zeros in Re s > 1/2**. Together with the continuation/functional equation `w230043` this
  gives the published statement (zeros with Re s > 0 lie on Re s = 1/2).
- `w568843` (`P/M66326.lean`) bundles what is used:
  - `arith`: an absolute model A with `w230002` (ℓ-adic localisation commutes with ⊔ on levels) and
    **`w347031`: dim(red_P S · t^{(P)}) = dim(red_P S · t)**, i.e. after reduction mod P,
    replacing the matrix entries by their P-th powers (the Frobenius twist) does not change
    dimensions. This is the closest the code comes to a **shtuka-type condition φ*E ≅ E**
    (`heuristic`);
  - `degree`, bounded constants `w339979 2000`;
  - `w356041`: normalisations of the Witt-digit block (no Witt zero lemma);
  - `baseChange` `w370318` (`P/M03944.lean`): for a Galois field L with an integral basis, a model W
    over L extending A, with ℓ-adic index of multiplication by a equal to v_ℓ(N(a))·dim. This is the
    product formula over L.
- `w991270` builds from these, for every Galois L and every c₀, an object `w178017 L` (a model over
  L with per-prime "cores" over F̄_P and p-adic digit systems `v873289`) with parameter ≥ c₀.
- `w528948` derives `w536640`: for primes p split completely in L (Frobenius trivial, `w844987`) and
  the Chebotarev weights sh = `w761053`, a **one-sided short-interval bound**

  Σ_{p ≤ Z} sh(c, p) log p · (ψ(x/p)/x − ψ(x'/p)/x') ≤ (4/|Γ|) log q + C x^{−δ},
  with q x (1 − x^{−δ}) ≤ x' ≤ q x, for every δ < 1/2;

  `w979540` and `w085564` (`P/M98999.lean`, `P/M58923.lean`) convert this into the zero-free
  half-plane Re s > 1/2 for every K (going to the Galois closure).

**What replaces the Witt zero lemma** (`heuristic`): the Diophantine proofs need an auxiliary
polynomial that vanishes at one point to high order (Witt zero lemma `v285448`). The analytic proof
needs equidistribution of Frobenius over many primes at once, with square-root error. It gets this
from the same comparison "reduction mod P vs point built in characteristic P"
(`w178017.w016761`: the distance between points built from two functions mod P^n is
≤ 4ϱ|σ|·√(3τ^{3/4} + τ·n log P), τ the fraction of points where the two functions differ,
`w001460`), summed over primes against the degree. The Frobenius
invariance `w347031` plays the role that the Witt-vector Frobenius plays in the Diophantine branch.

**Comparison with `math/grh-lean`** (`grh/GUIDE.md`; `literature` for the GUIDE's descriptions,
`heuristic` for the comparison):

| | Alpöge, `project-zeros` | `math/grh-lean` (Dirichlet L) |
|---|---|---|
| target of the reduction | one-sided bound on prime sums in short intervals, error x^{−δ}, all δ < 1/2 | one-sided bound R_{q₀}(x) ≤ C x^{−1/2+6ε} (`OneSidedBound`) |
| main inequality | `star` axiom: Σ_ℓ log ℓ·(J − Δ_ℓ) ≤ archimedean size; degree slope inequality | `star_inequality`: m·(remainder) ≤ f a (log b)⁵, from covolume and index of many short integral forms vs a determinant lower bound |
| heights | degree `v622112`, local terms Σ log ℓ · i_ℓ | `HeightLe`: α + Σ h_ℓ log ℓ ≤ c, product formula ⇒ c ≥ 0; `TwistedLattice.IndexLe` = Σ δ_ℓ log ℓ |
| Gaussians / theta | jointly Gaussian filtrations (CLT) | theta functions and theta lifts, Siegel–Weil, Weil representation |
| Frobenius | dim invariant under t ↦ t^{(P)} after reduction | Galois representations of eigenforms, crystalline Frobenius |

**Shared idea** (`heuristic`): both prove RH-type statements by the **determinant (slope) method
with positivity**. Build many integral objects, bound their volume above at the infinite place by a
Gaussian/theta computation, bound it below by divisibility at every prime, and read off a one-sided
inequality for a prime sum. The names even coincide: both main inequalities are called `star`.
Theta functions are Gaussians summed over a lattice, and the Gaussian is the CLT fixed point; the
Alpöge model looks like a **lattice-free** version of the theta machinery, in which the Gaussian
appears as a limit law instead of a kernel. `conjecture` beyond the structural match.

## 4. Why `EffectiveSubspace` has a small cone (task 4)

Finding (`numerical`, `math-tools/lean_decls.py`, parser v6/v7): the earlier link from
`EffectiveSubspace` to the absolute model was a **parser artefact**. Following the shortest path
and cutting every edge that enters a structure field shows that each link came from generalized
field notation resolved by suffix: `h.summable` → `v622112.summable` (`P/M56745.lean:75`),
`h.injective` → `w954849.injective` (about 40 places), `x.cast` → `v746865.w494126.cast`,
`h.reindex` → `v622112.reindex`. After 44 such cuts no path remains. The new parser has two fixes:

- **import filter** (always on): a reference to a declaration whose module is not in the import
  closure of the referring module is dropped (12,092 references in project-11);
- **`--strict`**: references found only by a suffix guess (`Decl.weak`) are ignored.

- **`_root_` names** (parser v7): `theorem _root_.a.b` inside a namespace is now stored as `a.b`
  (before, the namespace was prepended, so such declarations were only reachable by suffix guesses).

| project-11 statement | cone, parser v4 | v7 | v7 `--strict` | core in strict cone? |
|---|---|---|---|---|
| `AbcInequalityRationals` | 27,396 | 25,711 | 15,482 | yes |
| `ClassGroupsAndFields` | 30,883 | 29,618 | 19,162 | yes |
| `EffectiveRoth` | 27,428 | 25,742 | 15,511 | yes |
| `EffectiveSubspace` | 3,403 | 2,325 | 1,989 | **no** |
| `MordellPlaneCurves` | 28,412 | 26,653 | 16,298 | yes |

("core" = `v746865`, `v622112`, `w058570`, `w585380`, `w811547`, `v767560`, `w322504`, `w560912`,
`w904492.w143928`, `w080701.w926984`; for abc all ten are in the strict cone. The project-11 cut list
above was made with v6; the v7 numbers differ slightly because of the `_root_` fix.)

What `EffectiveSubspace` uses instead (strict cone, top fan-in): the Witt-polynomial block
`w560388.w846893` (polynomials in Witt coordinates of weight p^{l+1}/p^{m+1}), matrices over
`WittVector p K` (`w722405`), a counting statement on p-adic digit sums (`w849243`) and an
exponential-moment bound (`w340040`: G(c) ≤ e^{2c/θ} c^{−(m+1)} G(1), a Chernoff/saddle-point
estimate). The proof `w268253` ← `w399254` ← `w230480 (w142011 (w148056 w518264)) (w899092 w900008)` is
a **Siegel lemma in Witt coordinates**: an auxiliary polynomial over W(K) of controlled weight,
whose existence is a counting argument, then a vanishing/extrapolation step. Reading
(`heuristic`): the subspace theorem with explicit bounds needs only the **characteristic-p "after"
half** of the method. The global model is needed when one must compare one object over ℚ with its
reductions at many primes and sum log p, as in abc, Roth with the radical, class groups and
Mordell.

All-project recount with v7 and `--strict`: §7.

## 5. Typecheck of a readable restatement (task 5)

[`one-definition-core.lean`](one-definition-core.lean) restates, with readable names and the
obfuscated originals in docstrings: the alphabet and combinatorial filtrations, configurations and
functionals, transport plans and `planSize`, the **`star` inequality**, the Gaussian pair law and
`pairValue`, weight systems with the Lindeberg condition and their sum law, the **weighted CLT as a
`Prop`**, and the shape of the dual degree. Definitions only, no theorem, no `sorry`. **Status: typechecked** (`lake env lean notes/math/one-definition-core.lean` from `lean/`, local Mathlib,
toolchain v4.37.0-rc2, 2026-12-15: no errors, no warnings). This checks only that the definitions are
well-formed Lean/Mathlib. It does **not** check that they match the obfuscated originals, which is a
reading (`heuristic`).

## 6. Toolkit: reusable techniques and where they could meet 4D strings (`heuristic` throughout)

| technique (where in the code) | what it does | possible use in the 4D-strings project |
|---|---|---|
| **CLT Gaussianisation** (`w912216`, `w767279`) | replace a model by normalised sums of independent copies, keep the axioms, get Gaussian laws | Gaussian = Fourier-self-dual measure; theta series of a lattice Λ are Gaussians summed over Λ. Large-N / many-copies limits of partition functions (sums over Narain moduli: the Siegel–Weil average of Narain lattices is an Eisenstein series, Maloney–Witten arXiv:2006.04855, Afkhami-Jeddi–Cohn–Hartman–Tajdini arXiv:2006.04839) are averages of Gaussians over lattices. `idea to check` |
| **Filtrations as L² geometry, CAT(0)** (`w560912`, `v767560`, `w823143`) | ℝ-filtrations of a modular lattice with a dimension form a non-positively curved metric space; midpoints and projections are canonical | moduli of lattices: Narain moduli O(d,d;ℤ)\O(d,d)/O(d)×O(d) is a locally symmetric space of non-positive curvature, the global version of the same geometry; filtrations by norm (successive minima) of a lattice ↔ points of the building/symmetric space. `idea to check` |
| **Degree by duality + slope inequality** (`v622112`, `w079990`) | a height is the best additive function compatible with local index terms | heights / covolumes of rigid Narain lattices and of the Niemeier lattices (R069): log covolume = Σ_ℓ log ℓ · (local index) is the Arakelov degree of the lattice; a "slope" bound for sublattices = successive-minima bounds (Minkowski) |
| **Product-formula `star` inequality** | Σ_ℓ log ℓ·(rank loss mod ℓ) ≤ log size of the integer matrix | discriminant bounds for even lattices: det Λ = Π ℓ^{v_ℓ}, i.e. which primes can divide the discriminant of a lattice built from given vectors; constraints on orbifold/level structure |
| **Frobenius datum with q = 1 in char 0** (`w143928`) | one code path for char 0 and char p | the q → 1 limit of q-series: η(τ), θ(τ) and characters as q-expansions; "q = 1" is the classical limit |
| **One-sided prime-sum bound ⇒ zero-free region** (`w979540`, grh `OneSidedBound`) | positivity converts inequalities on prime sums into RH-type statements | modular-bootstrap style positivity (spectral gaps from one-sided inequalities on partition functions; Hellerman arXiv:0902.2790) |

None of these is claimed to give a new 4D-strings result. They mark where the language matches:
lattices, Gaussians/theta functions, heights as log-covolumes, positivity. The most concrete next
test is the third row: compute the Arakelov degree (log covolume with local index terms) of the
Narain and Niemeier lattices we already handle and compare with the slope inequality.

## 7. All-project recount (parser v7)

`numerical`: `math-tools/shared_core.py`, all 15 projects, 56 `Proved` statement files, output
`local/shared_core_v7*.json` (git-ignored). "Strict" ignores suffix-guessed references.

| | parser v4 (part 1) | v7 | v7 `--strict` |
|---|---|---|---|
| statement cones (min – max, median) | 3,403 – 110,956, 38,616 | 2,325 – 108,036, 35,583 | 1,989 – 94,776, 25,949 |
| declarations in **all 56** cones | 849 | 208 | 10 |

Membership of the key declarations (number of the 56 cones):

| declaration | v7 | v7 strict | missing in strict |
|---|---|---|---|
| `v747052`, `w322504`, `w560912`, `w694147`, `v767560` (length module, filtrations, CAT(0)) | 56 | 55 | `EffectiveSubspace` |
| `w058570`, `v746865`, `v622112`, `w877358`, `w585380` (model, absolute model, degree, local lattices, Gaussian law) | 56 | 55 | `EffectiveSubspace` |
| `w904492.w143928`, `w080701.w926984`, `w904492.w775528` (Frobenius datum, Frobenius limit, bundles on ℙ¹) | 55 | 55 | `EffectiveSubspace` |
| `v827334` (ground model), `w378748` (degree exists) | 55 | 55 | `EffectiveSubspace` |
| `w811547` (construction) | 51 | 51 | `EffectiveSubspace`, the 4 `project-zeros` statements |
| `w560388.w846893.w317477` (generic Witt vector) | 52 | 52 | the 4 `project-zeros` statements |
| `v285448` (Witt zero lemma) | 51 | 49 | 4 `project-zeros`, `AbcInequalityRelativeB` (p02), `AbcInequalityFields`, `AbcInequalityRelativeA` (p13) |

Reading:
- The core (model, absolute model, degree, Gaussian law, Frobenius datum) is in **55 of 56** strict cones.
  The exception is `EffectiveSubspace`. The 10 strict declarations common to all 56 are basic
  combinatorics and heights (`ht`, `v257026`, `v973332`, `w855532`, `w919496`, …). At least 400
  declarations are in 55 of 56 strict cones (`near_common` is capped at 400). The "849 in all 56" of
  part 1 was mostly a suffix artefact.
- `project-zeros` uses the model, the degree and the ground model `v827334`, but not the
  construction lemma `w811547` (the existence of a model is an *assumption field* `arith` of `w568843`,
  discharged in `w257672` by another route; `idea to check`: which one) and not the generic Witt vector.
- Three relative/number-field abc statements do not reach `v285448` in strict mode; they may use the
  number-field zero lemma `w763284` instead (`idea to check`).

## 8. Next steps

1. **Ground model**: read `w026558` (the rigidity bound modulo 1 for the "identity 4-tensor") in full. It
   is the one genuinely combinatorial input of the whole construction and may be its deepest
   step.
2. **Local lattices**: partly answered (§1.3, stage 6). The ℓ-adic side comes from Δ_ℓ by the same
   representation step `w714102`. Still open: read `w738040` and the map to T.X in full, and
   check the "continuous Bruhat–Tits building" reading.
3. **project-zeros**: trace `w528948` (how the model gives the short-interval Chebotarev bound) and
   the role of `w347031` (Frobenius-invariant dimensions).
4. Rerun the cross-project cones with an elaborated dependency graph when a machine with Mathlib and
   cores is available (the parser is still an approximation).
5. Toolkit: Arakelov degree of Narain/Niemeier lattices (R069) vs the slope inequality (§6, row 3).

## Reproduction

```bash
git submodule update --init --depth 1 math/alpoge-arithmetic math/grh-lean
PY=local/.venv/bin/python
nice -n 10 $PY math-tools/lean_decls.py roots math/alpoge-arithmetic/Arithmetic/project-11/src --strict
nice -n 10 $PY math-tools/lean_decls.py path  math/alpoge-arithmetic/Arithmetic/project-zeros/src \
    w493061.w765667 w357961.v746865
nice -n 10 $PY math-tools/shared_core.py math/alpoge-arithmetic --strict --out local/shared_core_v7_strict.json
$PY math-tools/clt_check.py
(cd lean && lake env lean ../notes/math/one-definition-core.lean)
```
