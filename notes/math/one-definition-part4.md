# The one definition, part 4: how the mod-1 bound is proved, one `star` in Lean, twisted sectors and HN polygons

**Status:** mixed, every claim labelled (`AGENTS.md` §4). We only read the Lean source of the
releases; nothing in `math/alpoge-arithmetic` or `math/grh-lean` was built. The Lean results of §2
are `formal` in this repository (`lean/FourDStrings/Math/OneStar.lean`, `lake build` passes, no
`sorry`, axioms `propext`, `Classical.choice`, `Quot.sound`). The lattice numbers of §3–§4 are exact
(integer and rational arithmetic, `math-tools/lattice_degree.py`, tests in
`tests/test_math_lattice_degree.py`).
**Authors:** opus-5.5-high (subagent)   **Issue:** #191   **Date:** 2026-12-15
**Follows:** [part 1](the-one-definition.md), [part 2](one-definition-construction.md),
[part 3](one-definition-part3.md).

*Paths are relative to `math/alpoge-arithmetic/Arithmetic/project-11/src`. We keep the obfuscated
names so that every statement can be checked with `git grep`. The readable names are ours.*

## 0. In plain words

1. **The deep input is proved by a rank argument, and its last step is the same `star`.**
   - The mod-1 statement `w026558` of part 3 is proved by contradiction (`v211985`).
   - Assume the crossing pairs *can* be wired cheaply along the ring, modulo integers. Then the
     proof builds a small, translation-invariant "sum–product formula" on the Boolean cube
     𝔽₂^T. Up to integers and a tiny error, it computes **half the identity matrix**,
     ½·[x = y], on a set of 2ⁿ inputs.
   - Such formulas give matrices of **low rank**: their exponents are reduced mod (2d+1), and the
     formula is split along a cut of the cube.
   - A matrix that equals ½·identity modulo integers must have **high rank**. If |A| ≤ 2^h, then
     rank A ≥ N / (h + log₂ N + 8). The proof doubles the matrix: 2(A + E) = 1 − 2Z with Z an
     integer matrix, and det(1 − 2Z) is **odd**, hence a nonzero integer, hence ≥ 1 in absolute
     value. The determinant is then bounded above in terms of the rank, by expanding it row by
     row. The two bounds contradict each other.
   - So the technique is a **rank argument** (a "rigidity of the identity modulo 1" lemma). Its
     engine is a **determinant/Liouville argument at the prime 2**: the product formula plus a size
     bound. That is the one `star` of part 3 again. Status: read off the source (`numerical`
     reading of a `formal` release, not built here). The identification with `star` is
     `heuristic`.
2. **One `star` is now a Lean theorem** (`formal`). For an integer square matrix A with det A ≠ 0:
   Σ_ℓ log ℓ·(rank lost mod ℓ) ≤ Σ_ℓ ord_ℓ(det A)·log ℓ = log|det A|. Moreover 0 ≤ log|det A|,
   log|det A| ≤ log Π_j ‖column j‖ (Hadamard), and log|det A| ≤ log perm|A|. The ℓ = 2 Liouville
   step that closes the rank lemma of item 1 is also proved. Only the entropy (Gibbs) bound for the
   permanent is left `STATUS: open`. It is still checked numerically.
3. **The twisted-sector pattern is general for even lattices with a "Weyl-type" twist.** We tested
   eleven standard Z_N twists of T⁶ (Z3, Z4, Z6-I, Z6-II, Z7, Z8-I, Z8-II, Z12-I, Z12-II), every
   sector. Take an even lattice N and a twist θ^k that acts trivially on the discriminant group of
   the moving lattice N_k. Then in all 19 such cases the slack [N_k : (1 − θ^k)N_k*] =
   det′(1 − θ^k)/|N_k*/N_k| is a **perfect square**: 1, 4 or 9. So it is always the square of an
   integer degeneracy, as the Narain–Sarmadi–Vafa formula requires. The `star` inequality for the
   map 1 − θ^k is **always tight** (squarefree Smith invariants), even when the sector is
   degenerate. So the guess "star tight ⇔ all twisted sectors non-degenerate" is **false**. The
   pattern fails, as it should, when θ is an outer (G2-type) rotation, and on odd lattices (Z8-II
   on B4: slack 2, not a square). Status: values `numerical` (exact). The general statement is a
   `conjecture` (it should follow from the NSV/lattice-VOA theory; see §3.3).
4. **HN polygons of the five rigid gauge lattices.**
   - **E8 E8 D4 A2**: the polygon is exact at every rank. Its filtration is E8² ⊂ E8² ⊕ D4 ⊂ I,
     with slopes 0, −log 4/8, −log 3/4.
   - **E8 E7 D6**: the filtration is E8 ⊂ (E8 ⊕ E7)^sat ⊂ (E8 E7 D6)^sat ⊂ I.
   - **E7 E7 E7**: the first step is the saturated E7³ (det 8), whose slope −log 8/42 is larger
     than that of I.
   - **E8 E6 E6**: E8 ⊂ I.
   - **E6 D5 A4 A4**: I looks **semistable** (a single segment).

   For the last four models the candidate polygons are certified at most ranks. The ranks left
   open are listed in §4. Status: `numerical` (exact) for the points. The polygon is exact for
   E8 E8 D4 A2, and a certified lower bound with listed gaps for the others.

## 1. How the mod-1 bound is proved (task 1)

### 1.1 The two consequences of the negation

`¬w026558 → w499401 ∧ w159696` (part 3 §1.2). Both are in `P/M95262.lean`. Readable:

- **`w499401` (crossing pairs are cheap mod 1).** For every ρ > 0 there are n₀ and β such that,
  for all n large compared with the constants, the crossing tensor E_n(x) = [x₀ = x₂][x₁ = x₃] on
  [2ⁿ]⁴ satisfies the following. It is a sum of at most 2^{n/ρ} ring networks (bond sizes 2^p and
  2^{n−p}, entries in {−1, 0, 1}), with dyadic weights 2^{h_j}, plus an error of size
  ≤ 2^{−Cn}, plus 2^{(C+β)n}·(an integer function). Here `v092584` is "a = Σ_j 2^{h_j} t_j +
  E/2^{lo} + 2^{hi} Z".
- **`w159696` (every permutation is cheap along a Cayley graph of the cube).** There are K and,
  for infinitely many k, D ≤ 2^{k/ν} generators g of 𝔽₂^k (spanning) such that for every
  permutation π of 𝔽₂^k the "wiring" tensor [x_v.2 = x_{π v}.1 for all v] is a sum, modulo
  integers and small errors, of tensor networks **along the edges v — v + g_i** with bond size
  2^{ld·n}, where ld·D ≤ K·β.

The second statement is the first one *iterated*. One crossing (a swap of two registers on a
4-cycle) is cheap, so a routing network on the cube made of such swaps implements any
permutation. The routing lemma is `w087509` (`P/M22174.lean`): an injective, load-balanced
assignment ψ of B·π items into slots, computed by a formula of size c·q²·Bπ·(|K_v| + (T+1)⁴). That
is a Valiant/Beneš-type permutation routing on the hypercube. Status: `heuristic` reading of the
types.

### 1.2 Uniform formulas on the cube and their rank

The objects of the proof (`P/M77116.lean`, `P/M24896.lean`):

- 𝔽 = ZMod 2 (`W.F`), v188849 T = 𝔽₂^T (the cube).
- Values live in `w654877 = AddMonoidAlgebra ℤ (ℕ →₀ ℤ)`. These are Laurent-type polynomials in
  formal variables, evaluated at dyadic points (`w310899`: coefficient a at exponent e contributes
  a·2^{−Σe}). They keep track of the dyadic precision levels exactly.
- `w851932 s Θ`: Θ is a **translation-invariant sum–product formula on the cube** of size s:

      Θ(x) = Σ_{u : 𝔽₂^T → A → 𝔽}  Π_{g ∈ 𝔽₂^T}  Π_{c}  rel_c( x(g + shift), u(g + shift) ),

  i.e. the partition function of a local, translation-invariant tensor network (a #CSP) on the
  Cayley graph of 𝔽₂^T, with |A|, |constraints| ≤ s.
- `w217070 ε a b`: |a − b − z| ≤ ε for some integer z. This is **closeness modulo 1**.

Two rank lemmas turn formulas into low-rank matrices:

- `w703483`/`w493864` (`P/M48715.lean`, `P/M02841.lean`): if T(x, y) = Σ_{m∈M} A_m(x)·B_m(y) with
  polynomial values whose exponents lie in a box of degree ≤ d on i variables, then the rational
  matrix [w310899 P (T x y)] has rank ≤ (2d + 1)^i·|M|. Proof: reduce the exponents mod 2d + 1.
  The box injects into (ℤ/(2d+1))^i, so evaluation factors through the group algebra of a finite
  group of size (2d + 1)^i. That is a **group-algebra (polynomial-method) trick**.
- `v468098` (`P/M02841.lean`): a formula whose variables are split by a cut `sd` into an x-side
  and a y-side has a flattening of rank ≤ 2^b. Rank is multiplicative under products and additive
  under sums (`w459961.mul`, `.w982453`). This is the classical **flattening-rank** bound across a
  cut.

The naive flattening argument of part 3 §1.1 fails because rank is not stable modulo integers. The
next lemma is what makes it stable.

### 1.3 The engine: ½·identity modulo 1 has high rank

> **Lemma (`w056803` = `w522606`, `P/M48715.lean`).** Let A be an N × N rational matrix with
> |A_xy| ≤ 2^h and, for all x, y, A_xy ≡ ½[x = y] (mod ℤ) up to 1/(16N). Then
>
>     N ≤ rank(A) · (h + ⌊log₂ N⌋ + 8).

*Proof, as in the source:*

1. Write A + E = ½·I − Z with Z an integer matrix and |E_xy| ≤ 1/(16N). Then 2(A + E) = I − 2Z.
2. **Liouville at ℓ = 2** (`w761184`): det(I − 2Z) ≡ det I = 1 (mod 2), so it is an odd integer,
   hence |det(I − 2Z)| ≥ 1, i.e. |det(A + E)| ≥ 2^{−N}.
3. **Size bound by the rank** (`w214486`): expand det(A + E) multilinearly in the rows. A term
   takes the rows in S from A and the others from E. It vanishes if #S > rank A, because those
   rows of A are then dependent (`w141190`). The surviving terms are bounded by
   N!·ε^N·(2^h/ε)^{rank A} (`w337850`: |det| ≤ N!·Π_x r_x, the permanent-type bound). There are
   2^N subsets S.
4. Combining: 1 ≤ 2^N·|det(A + E)| ≤ 4^N·N^N·ε^N·(2^h/ε)^{rank A} with ε = 1/(16N). This gives
   4^N ≤ (2^h·16N)^{rank A}, i.e. N ≤ rank A·(h + log₂N + 8). ∎

This is the shape of `star`: a **nonzero integer determinant** (the product formula / Liouville at
the prime 2) against an **archimedean size bound** (Leibniz/permanent, with the rank in the
exponent). It is the interpolation-determinant method of part 3 §3.2 run once, at ℓ = 2.

### 1.4 The chain of `v211985`, in order

`v211985` (`P/M22157.lean`) puts the pieces together. Status: a `heuristic` reading of the
obfuscated statements; constants omitted.

1. From `w499401`, `w159696` get the constants (`v538031`). Fix the routing `w087509` and the
   parameters `w284305`, `v092244`, `w717044`, `w425586`, `v879284`, `w270791`.
2. Build a **list model** `v853187 𝓛 x` (`P/M36468.lean`). It is a family of x candidate local
   rules (`good κ`, `w758493 κ`) on 𝔽₂^T. Hypothesis `w542889` (supplied by `v205952`) says:
   every small uniform formula f (`w851932 y f`) is approximated modulo 1, against every test
   functional L of bounded norm, by Σ_κ good(κ)·val(κ). This is where the cheap ring
   approximations are used, through `w159696`.
3. `w400053` (`P/M04558.lean`): build one specific formula U of size y (`w655722.w917690`). It
   simulates H + 1 "cells" (stages of the computation, `w274266`) and satisfies

       w403448(1, h·U(δ, x_l, x_r)) = ½·[x_l = x_r] + (the list-model expression).

   The truncation lemma `w736997` (`P/M02841.lean`) makes each stage exact up to 2/2^s. It uses
   an Option-Bool "carry/pole" bookkeeping: `w279396` with the fields `small`, `pole`, `div`. So
   the error is controlled modulo integers.
4. Telescoping over cells (`w222753`, `w134147`) and `w341364` (`P/M76981.lean`) gives a matrix A
   on a set X of size 2ⁿ. It has rank ≤ ρ₁ + ρ₂ ≤ R·|X|/2^Δ, with
   R = 4r(2Dh + 1)^r|Γ| (from the group-algebra rank bound), entries ≤ 2^{h+1+r}, and
   A ≡ ½·I (mod ℤ) up to 2r/2^s.
5. `w415100` applies the lemma of §1.3. Then 2ⁿ ≤ rank A·(h + r + n + 9) ≤ R·2ⁿ(h + r + n + 9)/2^Δ,
   which contradicts the parameter choice R(h + r + n + 9) < 2^Δ. **False.**

**Name of the technique** (`heuristic`): a **rank-rigidity argument modulo 1**. Low-rank
representations come from formulas (flattening across a cut of the cube, plus a group-algebra
reduction of exponents). They are played against the **approximate-rank lower bound for ½·I
modulo ℤ**, which is proved by an odd-determinant (2-adic Liouville) argument and a
multilinear/permanent size bound.

- It is close in spirit to Alon's lemma: a perturbed identity matrix has rank ≥ c·log N/log(1/ε)
  (N. Alon, *Perturbed identity matrices have high rank: proof and applications*, Combin. Probab.
  Comput. 18 (2009) 3–15). The novelty here is "modulo integers", and the proof through det mod 2.
- The overall structure (routing + uniform formulas + a counting/rank contradiction) is that of a
  complexity-theoretic lower bound.
- `conjecture`: the mod-1 rank lemma with the ½·I target and the det(1 − 2Z) proof may be
  folklore in matrix-rigidity work. We did not find it stated in this form. An expert should
  check.

## 2. One `star` in Lean (task 2)

File: [`lean/FourDStrings/Math/OneStar.lean`](../../lean/FourDStrings/Math/OneStar.lean),
imported from `lean/FourDStrings.lean`. All `formal` (no `sorry`):

| theorem | statement | proof idea |
|---|---|---|
| `product_formula_log` | d ≠ 0 ⇒ Σ_{p ∣ d} ord_p(d)·log p = log\|d\| | `Nat.prod_factorization_pow_eq_self`, `Real.log_prod` |
| `liouville` | d ≠ 0 ⇒ 0 ≤ log\|d\| | \|d\| ≥ 1 |
| `hadamard` | \|det A\| ≤ Π_j (Σ_i A_ij²)^{1/2} for A real n × n | Mathlib's `Orientation.abs_volumeForm_apply_le` on `EuclideanSpace ℝ (Fin n)` (Mathlib has no matrix-form Hadamard) |
| `abs_det_le_permanent` | \|det A\| ≤ perm \|A\| | triangle inequality on the Leibniz sum |
| `prime_pow_corank_dvd_det` | ℓ prime ⇒ ℓ^{n − rank_{𝔽ℓ}(A mod ℓ)} ∣ det A (A integer) | Gaussian elimination over 𝔽_ℓ by transvections (`Matrix.Pivot`), **lifted to ℤ** (det 1). The c zero diagonal entries give c rows divisible by ℓ, and ℓ^c factors out of det. |
| `mem_primeFactors_of_corank_pos` | a prime that loses rank divides det A | the above with c ≥ 1 |
| `det_one_add_two_smul_odd` | det(1 + 2Z) is odd | reduce mod 2 |
| `one_star` | the chain below | the pieces above |

> **`one_star`.** For A ∈ M_n(ℤ) with det A ≠ 0, with sums over the primes dividing det A,
>
>     Σ_ℓ log ℓ·(n − rank_{𝔽ℓ} A) ≤ Σ_ℓ ord_ℓ(det A)·log ℓ = log|det A|,
>     0 ≤ log|det A|,   log|det A| ≤ log Π_j ‖A_{·j}‖₂,   log|det A| ≤ log perm|A|.

**How both `star`s instantiate it** (`heuristic`, as in part 3 §3):

- **Alpöge's `star`** (`w988133`) is the first line plus the permanent line. With J = rank over ℚ and
  Δ_ℓ = rank over 𝔽_ℓ, its left side is Σ_ℓ log ℓ·(J − Δ_ℓ). Its right side is the Gibbs/entropy
  bound G(v) ≥ log perm|v| (part 3 §3.2). That last step, log perm ≤ G, is **not** formalised.
  STATUS: open (#191). It is checked numerically in
  `test_star_holds_for_true_rank_functionals_on_random_integer_matrices`.
- **grh-lean's `star_inequality`** is the second and third lines for a Gram determinant: the index
  term is the ℓ-adic side, the covolume term is Hadamard, and positivity is `liouville`
  (`HeightLe.nonneg_of_one`).
- **The rank lemma of §1.3** is `det_one_add_two_smul_odd` + `liouville` at ℓ = 2, against a
  permanent-type bound. So the deep input of the abc chain uses the same inequality.

Build: `cd lean && lake build` (the whole project, 2 min 47 s on one shared CPU). `#print axioms
FourDStrings.Math.OneStar.one_star` gives `[propext, Classical.choice, Quot.sound]`.

## 3. Twisted sectors of other twists (task 3, part 1)

### 3.1 What is computed

The twisted-sector quantity of part 3 §4.3 depends **only on the right lattice N and the twist θ**.
For the rigid models, Γ^{g^k} has determinant |det N_k|, where N_k = N ∩ (fixed space of θ^k)^⊥ is
the moving (coinvariant) lattice. So it can be computed for any twist, with no full model.

For each θ^k, `twisted_sector_data` computes the following:

- det′(1 − θ^k) = |det(1 − θ^k)| on N_k, the **Lefschetz number** (number of fixed points);
- disc = |N_k*/N_k|;
- whether 1 − θ^k maps N_k* into N_k, i.e. whether θ^k acts trivially on N_k*/N_k (the condition
  for a left-trivial asymmetric orbifold);
- if it does, the index [N_k : (1 − θ^k)N_k*] = det′/disc (the slope-inequality slack), the Smith
  invariants of 1 − θ^k : N_k* → N_k, and the `star` slack of that map.

The lattices are the standard Lie-lattice realisations (Coxeter elements; J. Erler, A. Klemm,
Commun. Math. Phys. 153 (1993) 579, hep-th/9207111; D. Bailin, A. Love, Phys. Rept. 315 (1999)
285). The G2 twist is the order-6 rotation of the A2 lattice, and F4 is scaled by 2 to be
integral. Run `python math-tools/lattice_degree.py --twists`.

### 3.2 Results (`numerical`, exact)

Even lattices, θ^k trivial on the discriminant (19 sectors):

| twist (lattice) | sectors k: det′ / disc = slack | Smith of 1 − θ^k (≠ 1) | star slack |
|---|---|---|---|
| Z3 (A2³) | k=1: 27/27 = 1 | — | 1 |
| Z4 (A3²) | k=1: 16/16 = 1; k=2: 16/16 = 1 | — | 1 |
| Z6-I (G2² × A2) | k=2: 27/27 = 1 | — | 1 |
| Z6-II (A2 × D4, repo) | k=1: 12/12 = 1; k=2: 9/9 = 1; k=3: 16/4 = **4** | [2, 2] at k=3 | 1 |
| Z6-II (G2 × A2 × A1²) | k=2: 9/9 = 1 | — | 1 |
| Z7 (A6) | k=1, 2, 3: 7/7 = 1 | — | 1 |
| Z12-I (E6) | k=1, 2, 5: 3/3 = 1; k=3: 4/4 = 1; k=4: 27/3 = **9**; k=6: 16/4 = **4** | [3, 3], [2, 2] | 1 |
| Z12-II (F4(2) × A1²) | k=3: 16/16 = 1; k=6: 16/4 = **4** | [2, 2] | 1 |

Other cases:

- **Outer twists** (the G2 rotation acts by −1 on A2*/A2 = ℤ/3): Z6-I k = 1, 3; Z6-II (G2 × A2 ×
  A1²) k = 1, 3; Z12-II k = 1, 2, 4, 5. Here 1 − θ^k does *not* map N_k* into N_k. The ratio is
  not an integer (1/9, 16/9, 1/3, 4/3, 1/4, 9/4).
- **Odd lattices**:
  - Z4 on B2² × A1² gives ratios 4, 16;
  - Z8-I on B4 × B2 gives 4, 16, 4, 16;
  - **Z8-II on B4 × A1²** gives **2**, 4, 2, 16. The 2 is not a square.

### 3.3 Reading

- **The pattern is general where the asymmetric orbifold exists.** In every one of the 19 sectors
  with N even and θ^k trivial on N_k*/N_k, the slack is a perfect square (1, 4 or 9). So it is the
  square of an integer NSV degeneracy: 1, 2 or 3 ground states. Status: `numerical` (exact). The
  general claim is a `conjecture`.
  - It should be a theorem. N_k/(1 − θ^k)N_k* carries a nondegenerate alternating commutator form
    (the finite Heisenberg group of the twisted lattice vertex algebra), so its order is a
    square. That is the structure behind the twisted modules of lattice VOAs (J. Lepowsky,
    Proc. Natl. Acad. Sci. USA 82 (1985) 8295; B. Bakalov, V. G. Kac, *Twisted modules over
    lattice vertex algebras*, arXiv:math/0402315).
  - `idea to check`: whether this form is non-degenerate exactly under "N even, θ trivial on the
    discriminant".
- **The guess "star tight ⇔ no degenerate twisted sector" is false.** The Smith invariants of
  1 − θ^k are always squarefree ([2, 2], [3, 3]), so `star` is tight in every sector. The
  degeneracy lives in the *size* of the cokernel (a square), not in its exponent. In the language
  of part 3: `star` (the ℓ-adic side) sees only radicals, while the slope slack sees the full
  index. Status: `numerical`.
- **Outer automorphisms and odd lattices fall outside the pattern, as expected** (`heuristic`). For
  an outer twist, (1 − θ)N* ⊄ N: the left-trivial asymmetric orbifold does not exist, and the
  symmetric orbifold needs a left action too. On an odd lattice the alternating form is not
  forced, and Z8-II gives a non-square slack 2.

## 4. Harder–Narasimhan polygons of the rigid gauge lattices (task 3, part 2)

### 4.1 Method

For a Euclidean lattice L, the HN polygon is the upper concave envelope of the points
(rk F, deg F) over all sublattices F, with deg F = −½ log det F. `hn_polygon` does three things:

1. **Candidates.** It takes the saturations (ℚ-span ∩ L) of every sum of irreducible root
   components of I, and I itself. Their envelope is a lower bound for the HN polygon. These are
   the natural candidates: low-determinant sublattices of an even lattice are generated by short
   vectors.
2. **Certificate.** Every sublattice of an even lattice is even. Let e_r be the minimal
   determinant of an even lattice of rank r: 2, 3, 4, 4, 4, 3, 2, 1 for r ≡ 1, …, 8 (mod 8), from
   A1, A2, A3, D4, D5, E6, E7, E8 (`literature`: Conway–Sloane, SPLAG ch. 15–16). If
   −½ log e_r ≤ envelope(r), then rank r is certified.
3. **Corank 1 exactly.** By duality, the maximal degree of a rank-(n−1) sublattice is
   deg L − ½ log λ₁(L*)². It is computed from the exact minimum of the dual.

Run `python math-tools/lattice_degree.py --hn` (about 40 s).

### 4.2 Results (`numerical`, exact points)

For all five models μ(I) = −log 12/44 = −0.0565.

| model | HN vertices (rank, deg) | filtration (candidate) | λ₁(I*)² | ranks not certified |
|---|---|---|---|---|
| E8 E8 D4 A2 | (0,0) (16,0) (20, −½log4) (22, −½log12) | E8² ⊂ E8²D4 ⊂ I (I = its root lattice) | 2/3 | **none** (21 settled by corank 1) |
| E8 E7 D6 | (0,0) (8,0) (15, −½log2) (21, −½log8) (22, −½log12) | E8 ⊂ (E8E7)^sat ⊂ (E8E7D6)^sat ⊂ I | 2/3 | 16–20 |
| E7 E7 E7 | (0,0) (21, −½log8) (22, −½log12) | (E7³)^sat ⊂ I | 2/3 | 8, 9, 14–20 |
| E8 E6 E6 | (0,0) (8,0) (22, −½log12) | E8 ⊂ I | 1 | 15–20 |
| E6 D5 A4 A4 | (0,0) (22, −½log12) | I semistable | 1 | 7–10, 13–20 |

What is open: a rank-r sublattice with determinant below the threshold e^{−2·envelope(r)}. The
thresholds are between 2.2 and 10.7. For example, rank 16 in E8 E7 D6 needs det < 2.52. Even
unimodular lattices of rank 16 are E8² and D16⁺, and neither root system is in I. An even
lattice of det 2 has rank ≡ ±1 (mod 8). So rank 16 is in fact settled, and so is rank 8 of E7³.
These two use the signature rule for discriminant forms, `literature`, applied by hand. The other
open ranks need an enumeration of small-determinant even sublattices, which we did not do.

**Reading** (`heuristic`):

- The HN filtration orders the gauge factors by **slope**. Unimodular factors (E8) come first at
  slope 0. Then come the saturated sums with the smallest determinant per rank.
- In **E7 E7 E7** the root lattice E7³ is already saturated in I (det 2³ = 8: no glue is added).
  It destabilises I: −log 8/42 = −0.0495 > −0.0565.
- **E6 D5 A4 A4** (from E6⁴) is the only model whose candidate polygon is a single segment, so I
  is semistable at every certified rank. Its intermediate saturations have large determinants
  (25, 100, 300) because the A4's are glued.
- Physically, semistability means no gauge sector splits off in the Arakelov sense: there is no
  hidden factor at all. This is compatible with part 3's link between μ_max = 0 and a hidden E8.

## 5. Next steps

1. Formalise log perm|A| ≤ G(A) (entropy subadditivity, the Gibbs principle) to close Alpöge's
   `star` completely in Lean. Mathlib has `Real.negMulLog` and convexity, but no permutation
   entropy yet.
2. Formalise the ½·I rank lemma (§1.3) itself in `lean/`. It is short: `w761184`, `w214486`,
   `w142693`, about 150 lines, all Mathlib-level. It would be a self-contained, checkable piece of
   the deep input.
3. Prove the square-slack statement of §3.3 from the alternating commutator form. Find the exact
   reference in the asymmetric-orbifold / lattice-VOA literature.
4. Finish the HN certification for the four remaining models: enumerate the even sublattices of
   determinant below the listed thresholds (they are generated by vectors of norm ≤ 4).
5. Ask in #191 for an expert check of §1.3: is the mod-ℤ rank lemma for ½·I known?

## Reproduction

```bash
git submodule update --init --depth 1 math/alpoge-arithmetic math/grh-lean
PY=local/.venv/bin/python
git -C math/alpoge-arithmetic grep -n "theorem w056803\|lemma w761184" -- Arithmetic/project-11   # §1.3
(cd lean && lake build)                                                    # §2, needs Mathlib
nice -n 10 $PY math-tools/lattice_degree.py --twists                       # §3 (< 1 s)
nice -n 10 $PY math-tools/lattice_degree.py --hn                           # §4 (~40 s)
nice -n 10 $PY -m pytest tests/test_math_lattice_degree.py -q
```
