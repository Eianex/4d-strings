# The one definition, part 3: the deep input, the analytic step, one `star`, and lattices of the strings line

**Status:** mixed, every claim labelled (`AGENTS.md` §4). Reading of Lean source only: nothing in
`math/alpoge-arithmetic` or `math/grh-lean` was built. The lattice computations of §4 are exact
(integer/rational arithmetic, `math-tools/lattice_degree.py`, tests in
`tests/test_math_lattice_degree.py`).
**Authors:** opus-5.5-high (subagent)   **Issue:** #191   **Date:** 2026-12-15
**Follows:** [`the-one-definition.md`](the-one-definition.md) (part 1) and
[`one-definition-construction.md`](one-definition-construction.md) (part 2).

*Paths are relative to `math/alpoge-arithmetic/Arithmetic/<project>/src`. Obfuscated names are kept
so every statement can be checked with `git grep`. Readable names are ours.*

## 0. In plain words

1. **The deep input is a "two crossing pairs cannot be wired on a ring" theorem, modulo 1.** The
   ground model of the whole construction exists because of one combinatorial statement,
   `w026558`. Take four parties 0, 1, 2, 3 sitting on a ring. Party 0 shares a perfectly
   correlated N-bit string with party 2, and party 1 shares one with party 3: two pairs that
   *cross* the ring. The theorem says this tensor cannot be approximated, **up to integers**, by
   a sub-exponential number of tensors wired along the ring (0–1–2–3–0). Through a
   Strassen-type duality, this is the same as the existence of a "spectral point": a measure of
   correlation cost that is monotone, additive under tensor products, and for which the two
   crossing pairs cost *strictly more* than either pairing along the ring. The code then upgrades
   that point to one where parties sit in the **Euclidean plane** and the cost of a shared pair
   is their **distance**. That is where the L² (Gaussian) geometry of the model is seeded, before
   the CLT of part 2. Status: the statement is `formal` in the release (proved there, not built
   here). The duality reading is `heuristic` (read off the types). We found **no published
   result** of exactly this form (§1.3).
2. **The analytic step gets square-root cancellation from a model of size m² ≈ x.** In
   `project-zeros` the prime-sum bound `w528948` comes from one estimate (`w621260`). It bounds a
   Chebotarev-weighted prime sum at scale m² by (4/|G|) log q + C·(log)^k / m. The final
   step takes m = ⌈√x⌉, so the error is x^{-1/2+o(1)}: every δ < 1/2. `project-zeros` does
   **not** skip the construction. It re-runs the same chain from `w026558` and swaps only the
   last stage. The reductions mod P are first built over 𝔽_P and then base-changed to 𝔽̄_P, so
   the Frobenius-twist invariance `w347031` holds **by Galois descent**. Status: path
   `numerical`/read off the source; readings `heuristic`.
3. **The two `star`s are one inequality: the product formula for a nonzero integral determinant,
   plus a size bound.** For an integer matrix v with det v ≠ 0,

       Σ_ℓ log ℓ · (rank_ℚ v − rank_𝔽ℓ v)  ≤  Σ_ℓ log ℓ · ord_ℓ(det v)  =  log|det v|  ≤  max_w [Σ w log|v| − Σ w log w].

   Alpöge's `star` is exactly this chain read with abstract rank functionals, and **its right-hand
   side is exactly the Gibbs/permanent bound** (we prove the identification in §3.2). grh-lean's
   `star_inequality` rests on the same chain for a Gram determinant of theta lifts. There the ℓ-adic
   terms are index denominators and the size bound is Hadamard's. Both are instances of Bost's
   slope inequality and of Liouville's inequality: a nonzero integer has absolute value ≥ 1. The
   ground model even has a field named `liouville`. Status: the inequality for genuine
   matrices is `literature` (and `numerical`, tested). That both `star`s are instances of it is
   `heuristic`. That this is "the one idea" behind abc and RH is a `conjecture`.
4. **On the lattices of the strings line the inequalities become exact equalities, with physical
   meaning.**
   - In every rigid Z6-II model, the twist-invariant gauge lattice I = Γ^g has Arakelov degree
     exactly −½ log 12. The `star` inequality is **tight** on it, and gluing I with
     N = A2 + D4 into the Narain lattice is the **equality case** of the slope inequality.
   - In each twisted sector k, the slack of the slope inequality for 1 − θ^k is the
     Narain–Sarmadi–Vafa degeneracy squared: 1, 1, 4 for k = 1, 2, 3.
   - The maximal slope is 0 exactly when an unbroken E8 is present.
   - Status: `numerical` (exact integer computation) for the values, `literature` for the
     facts used, `heuristic` for the physical reading.

## 1. The deep input `w026558` (task 1)

### 1.1 The statement, readable

Source: `project-11/src/P/M32970.lean` (identical copies in every project). Definitions:

- `w747749 N x = 1 if x₀ = x₂ ∧ x₁ = x₃ else 0` on x ∈ [2^N]^4: two crossing "EPR pairs" (0–2 and 1–3) of N bits.
- `w737099 N`: a **ring tensor network** with bond sizes 2^p and 2^{N−p}, four sign tables
  A^i : [2^N] × [2^p] × [2^{N−p}] → {−1, 0, 1}, and a scale 2^{−h}. Its value is

      t(x) = 2^{−h} Σ_{a,b ∈ [2^p]} Σ_{c,d ∈ [2^{N−p}]} A⁰(x₀,a,c) A¹(x₁,a,d) A²(x₂,b,d) A³(x₃,b,c),

  so the bonds join 0–1 (a), 1–2 (d), 2–3 (b) and 3–0 (c): a ring 0–1–2–3–0. The target pairs
  0–2 and 1–3 are its **diagonals**.
- `w746401 N J θ acc`: some J ring tensors t_j and an integer function Z have
  |θ·E(x) − Σ_j t_j(x) − Z(x)| ≤ acc for all x.

> **Theorem (`w026558`, proved as `v810778.w423685`, `P/M91195.lean`).** There are δ > 0 and
> C ∈ ℕ such that for infinitely many N, with θ = 2^{−CN}: for every J ≤ 2^{δN}, every J ring tensors
> t_1, …, t_J as above and every Z : [2^N]^4 → ℤ, some x has
>
>     | θ·[x₀ = x₂][x₁ = x₃] − Σ_j t_j(x) − Z(x) | > θ².
>
> In words, the crossing tensor, scaled down by θ, is not within θ² of (sums of
> sub-exponentially many ring networks) + (integers).

A stronger variant with θ = 1/2 and accuracy 2^{−CN} (`w856709`) implies it by rescaling with 2^k:
`w746401.w765033` and `w856709.v905047`. Status: `formal` in the release (we did not build it);
the readable form is our transcription (`heuristic` only in the naming).

*Why "mod 1" is not a cosmetic choice* (`heuristic`). Without Z the ring terms can carry large
integer parts. With Z, only the fractional parts matter, so the statement is about a preorder
on ℝ/ℤ-valued tensors. The naive flattening bound does not settle it. A ring term has rank
≤ 4^{N−p} across {0,1}|{2,3} and ≤ 4^p across {1,2}|{3,0}. The target has rank 4^N across both,
but terms with p = 0 and p = N already reach 4^N on one side each. The proof
(`v211985`, `P/M22157.lean`, a long chain) is by contradiction (next section).

### 1.2 What it is used for: a separating "spectral point", then the Euclidean plane

The proof path, all in `project-11/src/P`, is:

```
w026558 ─w481863 (M84683)→ w219943 v233276 ─w284285→ w303269 (a Flat point) ─w549186 (M59042)→ w039973 ─v452872→ ground model w016441
¬w026558 ─w457423 (M37296)→ ¬ w303269 w630478 → w499401 ∧ w159696 ─v211985 (M22157)→ False
```

- `v412880 P` (`P/M64375.lean`) is a functional `val` on tensors whose parties carry labels
  y_v ∈ P. It vanishes on 0 (`zero`) and is **monotone under restriction**
  S(x) = Σ_y Π_v A_v(x_v, y_v) T(y) (`mono`). It is **additive under tensor product** (`mul`),
  natural under relabelling (`push`), subadditive up to the GHZ cost (`add`), and **free when all
  parties sit at one point** (`w995867`). `d p q = val(GHZ on {p,q})/log 2` is the cost of one
  shared bit between p and q.
- `v974137 O`: `val` is monotone under **asymptotic restriction modulo 1** (`w451035`: for all
  η, approximations of θ·S^{⊗n} by e^{ηn} signed restrictions of T^{⊗n} up to integers, error
  e^{−Cn}).
- `w219943 O`: there is such a `val` with four parties for which
  **d(0,2) + d(1,3) > max(d(0,1) + d(2,3), d(0,3) + d(1,2))**. The diagonals of the ring cost
  strictly more than either pairing along it. A tree metric, or a "star" metric
  d(p,q) = a_p + a_q, cannot do this. The four corners of a Euclidean square can.
- `w404808` proves ¬w219943 ⇒ approximations exist, and `w481863` turns `w026558` into
  w219943. Together this is a **duality theorem of Strassen type**: either a monotone
  multiplicative functional separates the two tensors, or one is an asymptotic restriction
  of the other (V. Strassen, *The asymptotic spectrum of tensors*, J. Reine Angew. Math. 384
  (1988) 102–152). `heuristic` reading of `literature`-shaped statements.
- `Flat` (`P/M82827.lean`): such a functional with parties placed in **ℝ²** (`EuclideanSpace ℝ (Fin 2)`)
  and `d p q = dist p q`, i.e. the cost of a shared bit is the Euclidean distance. The same file
  defines `w844658 y = ½ ∫₀^{2π} max_v ⟨y_v, (cos t, sin t)⟩ dt`. By Cauchy's formula this is half
  the perimeter of the convex hull of the parties, which is exactly the distance for two points
  (`literature`, L. A. Santaló, *Integral Geometry and Geometric Probability*, 1976). That it
  is the GHZ cost of a `Flat` point is an `idea to check`.
- `w039973` (the input of the ground model): a closed set K of scale-invariant `Flat` points, a
  minimal F ∈ K, and a field **`liouville`**. That field is a Liouville inequality: an
  integral tensor x whose m-th power is ≡ y_p mod p^{b_p} for p ∈ S, and whose entries satisfy
  |x^{⊗m}| e^{cm} ≤ Π p^{b_p}, has value controlled by s. This is the "integer ≠ 0 ⇒ |integer| ≥ 1"
  input that later becomes `star` (§3).

**Reading** (`heuristic`): the ground model is a correlation-cost functional in which correlations
cost **Euclidean length**. That is the first place where the L² geometry appears. The CLT of part 2
then makes the laws Gaussian, and Gaussians are the natural measures of a Euclidean metric.
`w026558` is what makes such a functional exist at all.

### 1.3 Is it known?

- **Asymptotic spectrum and duality** (`literature`): Strassen 1988 (above). The four-party
  functionals of `v412880` are spectral points in Strassen's sense, with values that depend on the
  positions of the parties.
- **Quantum functionals** (M. Christandl, P. Vrana, J. Zuiddam, *Universal points in the
  asymptotic spectrum of tensors*, J. Amer. Math. Soc. 36 (2023) 31–79, arXiv:1709.07851). These are
  the known explicit spectral points over ℂ. On a shared pair between p and q the functional
  F^θ (θ a probability vector on the parties) takes the value log F^θ = θ_p + θ_q. Both marginals
  are maximally mixed, so the maximum in the definition is θ_p + θ_q. This is a star metric, which
  gives **equality** d(0,2) + d(1,3) = d(0,1) + d(2,3). So the known points do **not** separate
  crossing pairs from the ring, and the strict inequality of `w219943` needs something else. That
  value is our computation from the definition (`heuristic`, not checked in code).
- **Graph tensors** (`literature`): M. Christandl, P. Vrana, J. Zuiddam, *Asymptotic tensor rank of
  graph tensors: beyond matrix multiplication*, Comput. Complexity 28 (2019) 57–111,
  arXiv:1609.07476, study tensors made of EPR pairs on the edges of a graph, including cycles.
- **What we did not find**: a statement *modulo integers* (ℝ/ℤ-valued tensors, accuracy θ²), or a
  spectral point realising a Euclidean metric on the parties. `conjecture`: `w026558` is new,
  and its role is to produce a "Euclidean" spectral point that no known (quantum) functional gives.
  An expert in tensor rank or Diophantine approximation should check this. We do not claim
  completeness of the search.

## 2. The analytic step (task 2)

### 2.1 How `project-zeros` gets its absolute model

`w257672 : w568843` (`project-zeros/src/P/M26845.lean`) fills `arith` with `w883580.w579531`
(`P/M20829.lean`):

```
w569298 : w016441            -- the ground model, same proof as project-11's w148654: from w026558 (w423685.w549186)
  .w879574 .w347637 .w457598 -- bits → all alphabets → stabilised functional → representation (part 2, §1.3 stages 1–4)
  .w912216                   -- Gaussianisation (CLT)
  .w797954                   -- NEW last stage (P/M65951.lean), replacing w606551
```

`v359527.w797954` builds the same absolute model as `w606551`, with the same local lattices and
`w626813 := Z.w909562 D`. It differs in one step. For each prime P it takes the reduction r over
**ZMod P** (`v760493 … (ZMod P)`) and base-changes it to 𝔽̄_P (`v760493.w789077`, via a base
change `B` of length modules). Then (`B.w266793`)

    dim((red_P S)·t^{(P)}) = dim((red_P S)·t)       (w347031)

holds because the subspace is defined over 𝔽_P and x ↦ x^P is a field automorphism of 𝔽̄_P
fixing 𝔽_P: **Galois descent**. So the "shtuka-like" condition of part 2 §3 is not a new
axiom. It records that the reductions are defined over the prime field. The second property,
`w230002` (localisation commutes with ⊔ on levels), comes from `v349236.w984169`. Status:
`numerical` path (read off the source), meaning `heuristic`.

So `project-zeros` does not avoid the construction lemma `w811547` in substance. It inlines
the same chain and needs the stronger last stage. That is why `w811547` is absent from its cones
(part 2 §7).

### 2.2 `w528948`: from the model to the prime-sum bound

`w528948 L hw δ` (`P/M13249.lean`) chains nine `Prop`s about the objects `w178017 L` (a model over
the Galois field L with per-prime cores and digit systems, produced by `w991270`):

```
w331626 → w420295 → w127755 → w661193 → w222413 → w020674 → w694777 → w416668
w099663 (w222413, w107639, w127755) → w796216
w525077 (hw, w416668, w796216, w354439, w327258, w782170) → w536640 (w761053 L) (w844987 L) δ
```

- `w782170` (`P/M71675.lean`), the local inequality. For primes p whose Frobenius is σ
  (`p.ι (σ • a) = p.ι a ^ P`), the ℓ-adic distance between the global point and the point built
  from p-adic digits is at most Σ_α s_α(p)·(log P + log|Θ_α| + 3η) plus a small error. That is
  "local discrepancy ≤ log P × weight": the shape of `star`.
- `w621260` (`P/M56340.lean`), the main estimate. For every model w, every m and split prime q₀,

      Σ_{p ≤ (q₀ m²)², p prime} sh_σ(p) log p · ( ψ̃(m²/p)/m² − ψ̃(x′/p)/x′ ) ≤ (4/|Gal|) log q₀ + C ℓ^{2c+8} / m,

  with x′ = e^{L_p η} m² ∈ [q₀ m²(1 − 6/m), q₀ m²(1 − 4/m)]. Here ψ̃(y) = ∫₀^y (1 − max(1 − u, 0)⁴)/u du
  (`w873176`) is a smoothed Chebyshev-type weight, and ℓ = O(log m).
- `w525077` (`P/M62381.lean`): set **m = ⌈√x⌉**. Then C·ℓ^{2c+8}/m ≤ C′ x^{−δ} for every δ < 1/2,
  which gives `w536640`. `w979540` and `w085564` then turn this one-sided short-interval bound into
  the zero-free half-plane Re s > ½ (part 2 §3).

**Where the ½ comes from** (`heuristic`): the error is 1/m for a model of size m² ≈ x. Square-root
cancellation appears as an L²/Gaussian normalisation: m independent directions, fluctuations of
size √(m²) = m. The same 1/2 is the exponent of the CLT normalisation Σ w_c² = 1.

## 3. One `star` (task 3)

### 3.1 Side by side

| | Alpöge `star` (`w988133`, part 2 §1.2) | grh-lean `star_inequality` (`grh/src/New/Reduction/MainInequality.lean`) |
|---|---|---|
| integral object | integer matrix v (ρ × κ) acting on filtrations; J, Δ_ℓ = rank-type functionals | Gram determinant of the theta lifts y of n short integral target forms |
| ℓ-adic side | Σ_{ℓ∈P} log ℓ·(J − Δ_ℓ): rank lost mod ℓ | index `IndexLe`: Σ δ_ℓ log ℓ, denominators cleared by an ℓ-adic matrix |
| archimedean side | Σ w log|v| − Σ w log w over transport plans w | covolume `CovolumeLe` ≤ Σ log‖y_i‖² (Hadamard, `covolumeLe_of_normSqAt_le`) |
| the positivity | axiom, kept by the limit; source: the `liouville` field of `w039973` | `covolume_add_index_nonneg`, from `HeightLe.nonneg_of_one` = **product formula** |
| what it bounds | the radical-type sum Σ_{ℓ bad} log ℓ (abc) | the remainder of prime sums inside the archimedean size (RH) |

### 3.2 The common inequality, and the identification of Alpöge's right-hand side

> **Proposition (one `star`).** Let v be an n × n integer matrix with det v ≠ 0. Then
>
>     Σ_ℓ log ℓ · (n − rank_𝔽ℓ v)  ≤  Σ_ℓ log ℓ · ord_ℓ(det v)  =  log|det v|  ≤  log perm|v|  ≤  G(v),
>
>     G(v) := max { Σ_{ij} w_ij log|v_ij| − Σ_{ij} w_ij log w_ij : w doubly stochastic, supp w ⊆ supp v },
>
> and conversely log perm|v| ≥ G(v) + log(n!/nⁿ), so G is within n nats of log perm|v|.

*Proof.*
- (i) n − rank_𝔽ℓ v is the number of invariant factors of v divisible by ℓ, which is at most
  ord_ℓ(det v).
- (ii) The middle equality is the product formula for the integer det v.
- (iii) |det| ≤ perm|v|.
- (iv) Gibbs: log perm|v| = log Σ_σ Π_i |v_{iσ(i)}| = max_p [E_p Σ_i log|v_{iσ(i)}| + H(p)] over laws
  p of a random permutation σ. With w_ij = P(σ(i) = j) (doubly stochastic, supported on v ≠ 0), the
  energy is Σ w log|v|. Subadditivity gives H(p) ≤ Σ_i H(σ(i)) = −Σ w log w.
- (v) Lagrange duality: the maximiser is the Sinkhorn scaling w = diag(x)|v|diag(y), and
  G = −Σ log x_i − Σ log y_j. Since perm of a doubly stochastic matrix is ≥ n!/nⁿ (van der
  Waerden: G. P. Egorychev, Adv. Math. 42 (1981) 299–305; D. I. Falikman, Math. Notes 29 (1981)
  475–479), perm|v| = perm(w)/(Πx Πy) ≥ (n!/nⁿ) e^{G}. ∎

Status: `literature` for the ingredients, our assembly, `numerical`. It is checked on 120 random
integer matrices (seed 191): divisibility Π ℓ^{corank} | det exactly; log|det| ≤ log perm ≤ G and
G + log(n!/nⁿ) ≤ log perm to 1e-9 (`test_star_holds_for_true_rank_functionals_on_random_integer_matrices`).

**Alpöge's `star` is this proposition with abstract functionals.** It reads
Σ_{ℓ∈P} log ℓ·(J(s) − Δ_ℓ(s)) ≤ Σ_{j,i}[w_ji log|v_ji| − w_ji log w_ji] + ε, with w a transport
plan with row masses 1 and column masses sh (a subgradient of J in the shifts). For J = rank,
Δ_ℓ = rank mod ℓ and v square, the column masses are 1 and the right side is G(v). So the axiom
is the first and last terms of the chain, with the product formula hidden inside.
The ε and the subgradient handle non-square v and the filtration shifts. Status: the matching of
the right side is exact (`symbolic` by inspection of the definitions, part 2 §1.2). That the
abstract J, Δ_ℓ come from such ranks in the ground model is `heuristic` (the `liouville` field is
the visible source).

**grh-lean's `star_inequality` is the same chain for a Gram determinant.**
`covolume_add_index_nonneg` writes Gram(1) as a product of three factors. Their heights add, and
`HeightLe.nonneg_of_one` (the product formula, `log_product_formula`) makes the total ≥ 0:

    0 ≤ (log Gram at ∞, ≤ Hadamard) + 2 Σ δ_ℓ log ℓ (index) + (completion terms).

The positivity is the same "nonzero algebraic number has height ≥ 0".

**The one inequality** (`heuristic`): both are **Bost's slope inequality** for an injective map
of hermitian lattices φ : Ē → F̄,

    deg Ē ≤ Σ_ℓ log ℓ · (local index of φ at ℓ) ... ≤ rk E · (μ_max(F̄) + log‖φ‖),

i.e. the product formula for the nonzero determinant of φ (J.-B. Bost, *Périodes et isogénies des
variétés abéliennes sur les corps de nombres*, Sém. Bourbaki 795, Astérisque 237 (1996); É. Gaudron,
*Pentes des fibrés vectoriels adéliques sur un corps global*, Rend. Sem. Mat. Univ. Padova 119
(2008)). grh-lean cites Bost 2001 and Laurent 1994 for the same "size versus divisibility of a
determinant".
- In **abc** the unknown sits on the ℓ-adic side: the rank lost at the primes dividing abc is
  bounded below, so Σ_{ℓ|abc} log ℓ, i.e. log rad(abc), must be large.
- In **RH** the unknown sits on the archimedean side: the prime-sum remainder is inside the
  covolume, so a lower bound from divisibility bounds it from above.

`conjecture`: this two-sided use of one positivity, the **interpolation-determinant method made
asymptotic** (Gaussian/theta for the size, CLT/ultralimit for "all primes at once"), is the
"one idea" behind both releases.

## 4. Toolkit test: Arakelov degree of the lattices of the strings line (task 4)

Tool: [`math-tools/lattice_degree.py`](../../math-tools/lattice_degree.py). Conventions: for a
lattice with Gram G, deg = −½ log det G, slope μ = deg/rank. For the indefinite lattices of
§4.3 we use |det|, which is the degree of the definite orthogonal complement. "star"
means the proposition of §3.2 for G: P = Π_ℓ ℓ^{corank_ℓ(G)} divides det G, and slack = det/P.
Every number below is exact (`numerical`, integer arithmetic). Run
`python math-tools/lattice_degree.py --minima`.

### 4.1 Niemeier lattices

| lattice | rank | det | μ | L*/L | P | star slack | minima λᵢ² |
|---|---|---|---|---|---|---|---|
| E8³, A8³, E6⁴, Leech (Niemeier) | 24 | 1 | 0 | 0 | 1 | 1 | E8³, A8³, E6⁴: all 2 (roots of full rank); Leech: all 4 |
| root lattice of E8³ | 24 | 1 | 0 | 0 | 1 | 1 | |
| root lattice of A8³ | 24 | 729 | −log 729/48 = −0.137 | (ℤ/9)³ | 27 | **27** | |
| root lattice of E6⁴ | 24 | 81 | −log 81/48 = −0.092 | (ℤ/3)⁴ | 81 | 1 | |

Leech: no vector of norm 2 and an LLL basis of 24 vectors of norm 4, so all λᵢ = 2.
That is the most "spread" unimodular lattice in dimension 24 (H. Cohn, A. Kumar, *Optimality and
uniqueness of the Leech lattice among lattices*, Ann. of Math. 170 (2009) 1003–1050,
arXiv:math/0403263). Every integral lattice has μ_max ≤ 0, because every sublattice has integer
Gram determinant ≥ 1: that is the `star`/Liouville positivity. So all unimodular lattices are
**semistable** of slope 0 (`literature`-level fact, our phrasing).

The star slack of the root lattice R measures how far its discriminant is from being squarefree.
For A8³, R*/R = (ℤ/9)³ and the slack is 27 = 729/3³ (the glue code L/R has order 27 as well);
for E6⁴, R*/R = (ℤ/3)⁴ is elementary and star is tight. For a
1 × 1 matrix (d) the product P is rad(d), the abc radical
(`test_star_on_a_number_is_the_radical`).

### 4.2 Rigid Z6-II models: the invariant gauge lattice I = Γ^g

Five Wilson-line backgrounds (four on E8³ and one on E6⁴; plane data from `tests/test_rigid_wilson_lines.py`):

| Niemeier | unbroken roots of I | #roots | root rank r | U(1)s = 22 − r | minima λᵢ² | Σ log λᵢ (Minkowski window −27.07 … 21.40) | μ_max(I) |
|---|---|---|---|---|---|---|---|
| E8³ | E8 E8 D4 A2 | 510 | 22 | 0 | 2 (×22) | 7.625 | 0 (E8²) |
| E8³ | E8 E7 D6 | 426 | 21 | 1 | 2 (×21), 4 | 7.971 | 0 (E8) |
| E8³ | E7 E7 E7 | 378 | 21 | 1 | 2 (×21), **6** | 8.174 | < 0 |
| E8³ | E8 E6 E6 | 384 | 20 | 2 | 2 (×20), 4, 4 | 8.318 | 0 (E8) |
| E6⁴ | E6 D5 A4 A4 | 152 | 19 | 3 | 2 (×19), 4, 4, 4 | 8.664 | < 0 |

For **every** model (`numerical`):

- det I = 12, L*/L = ℤ/2 × ℤ/6, so deg I = −½ log 12 and μ(I) = −log 12/44 = −0.0565.
- star is **tight**: P = 2²·3 = 12 = det.
- [Γ : I ⊕ N(−1)] = 12. So deg(I) + deg(N) + log[Γ : I ⊕ N] = −½log12 − ½log12 + log12 = 0 = deg Γ.
  This is the **equality case of the slope inequality** for I ⊕ N → Γ, i.e. Nikulin's
  gluing (V. V. Nikulin, *Integral symmetric bilinear forms and some of their applications*,
  Math. USSR Izv. 14 (1980) 103–167) in Arakelov language.

The degree is the same for all backgrounds, so it does not distinguish them. What does:

- **μ_max and the hidden E8** (`literature` facts, our assembly). Since I is even, μ_max(I) = 0
  exactly when I has a unimodular orthogonal summand. Every even unimodular lattice of rank 8 or 16
  is E8, E8² or D16⁺ (J. H. Conway, N. J. A. Sloane, *SPLAG*, ch. 16), and each is spanned by its
  roots. So μ_max(I) = 0 **iff the unbroken gauge group contains E8** (or D16, impossible in
  rank 22 with det 12 here). The HN filtration then starts with the E8 factors:
  - E8 E8 D4 A2, E8 E7 D6, E8 E6 E6: μ_max = 0. The E8's are the maximal destabilising
    sublattice.
  - E7 E7 E7 and E6 D5 A4 A4: μ_max < 0. Every sublattice then has det ≥ 2, so
    −log 12/44 = μ(I) ≤ μ_max(I) ≤ −log 2/44.
  - Physical reading (`heuristic`): an unbroken E8 is a sector that splits off in the Arakelov
    sense (slope 0, "free"), the usual hidden sector.
- **Minima beyond the roots.** λᵢ² = 2 for the first r = rank of the root system, then λᵢ² = 4
  for the 22 − r directions of the U(1) factors (table). The exception is **E7 E7 E7**: no norm-4
  vector leaves the root span, and the U(1) direction has λ₂₂² = 6. This is exact: the enumeration
  to norm 4 is complete, and `min_norm_off_span` solves the closest-vector problem in the coset
  (float enumeration with a 1e-6 margin, norms rechecked exactly). These are the lightest charged non-root
  vectors of I. Minkowski's second theorem holds in every case, with a wide window (table).

### 4.3 Twisted sectors: the slack of the slope inequality is the NSV degeneracy

For θ^k (k = 1, 2, 3) let I_k = Γ^{g^k} and let N_k be the moving part of N (the coinvariant
lattice), with det N_k = ±det I_k. Then 1 − θ^k maps N_k* into N_k, because θ acts trivially on the
discriminant. The index is

    log [N_k : (1 − θ^k) N_k*] = log det′(1 − θ^k) − log|N_k*/N_k| = log det′(1 − θ^k) + 2 deg(I_k),

i.e. the slack of the slope inequality for φ = 1 − θ^k : N_k* → N_k. Here det′(1 − θ^k) is the
**Lefschetz number**, the number of fixed points (tori) of θ^k on the torus ℝ⁶/N. The quotient
det′(1 − θ^k)/|I_k*/I_k| is the square of the Narain–Sarmadi–Vafa twisted-sector degeneracy
(K. S. Narain, M. H. Sarmadi, C. Vafa, *Asymmetric orbifolds*, Nucl. Phys. B288 (1987) 551).
Computed exactly (E6⁴ model; the E8³ model E8 E7 D6 gives the same numbers):

| k | rank I_k | \|det I_k\| | L*/L | det′(1 − θ^k) (fixed points) | NSV² = slack | star slack |
|---|---|---|---|---|---|---|
| 1 | 22 | 12 | ℤ/2 × ℤ/6 | 12 | 1 | 1 |
| 2 | 24 | 9 | (ℤ/3)² | 9 | 1 | 1 |
| 3 | 24 | 4 | (ℤ/2)² | 16 | **4** | 1 |

Reading (`heuristic`, values `numerical`): in the asymmetric orbifold, **the twisted sector has a
unique ground state exactly when the slope inequality for 1 − θ^k is an equality**. The θ³ sector
has degeneracy 2, from the slack 4 = 16/4. This is the same bookkeeping as Weil's proof of RH for
curves, where #Fix(Frobⁿ) = det(1 − Fⁿ | H¹) (Lefschetz). Here the twist θ plays the Frobenius and
the degree of the invariant lattice measures its fixed points. It is also the lattice shadow of
`w347031`, invariance of dimensions under the Frobenius twist. `idea to check`: whether the NSV
formula is literally a case of the slope inequality in the asymmetric orbifold literature.

### 4.4 Does the one definition say anything new about these lattices?

Honest answer (`heuristic`):

- On these lattices the inequalities are **sharp but classical**. `star` is the product formula
  (tight exactly for squarefree Smith invariants). The slope inequality is Nikulin's gluing (an
  equality) and the NSV degeneracy (its slack). μ_max = 0 detects E8 factors.
- The nontrivial content of the Alpöge model is **asymptotic**: tensor powers, ultralimits, all
  primes at once. A single lattice does not see it.
- The bridge worth pursuing is the dictionary itself:
  - Lefschetz number = fixed points = exp(−2 deg) × slack;
  - Gaussian/theta = CLT limit;
  - Narain moduli = CAT(0) space of filtrations.

## 5. Next steps

1. Read `v211985` (`P/M22157.lean` and its ~20 inputs `v538031`, `w284305`, `v092244`, …) to see
   *how* the mod-1 bound is proved. Is it a Fourier/character-sum argument, a rank
   argument, or Diophantine approximation of θ?
2. Ask in issue #191 for an expert check of §1.3: is the ℝ/ℤ ring statement known? Is there a
   published spectral point with a Euclidean (non-tree) metric on the parties?
3. Make §3.2 formal: the proposition "Π ℓ^{corank_ℓ v} | det v" and the Gibbs bound are within
   reach of Mathlib (Smith normal form, `Matrix.det`, entropy). That would be a self-contained
   `lean/` file.
4. Lattices: compute the full HN polygons of the five I's (needs the minimal determinants of
   sublattices per rank). Extend §4.3 to the Z6-I, Z4, Z8 twists, where the Smith invariants of
   1 − θ are not all squarefree. Test whether "star tight ⇔ all twisted sectors non-degenerate"
   holds.

## Reproduction

```bash
git submodule update --init --depth 1 math/alpoge-arithmetic math/grh-lean
PY=local/.venv/bin/python
nice -n 10 $PY math-tools/lattice_degree.py --minima      # §4 tables (~ several minutes, 1 CPU)
nice -n 10 $PY -m pytest tests/test_math_lattice_degree.py -q
git -C math/alpoge-arithmetic grep -n "def w026558" -- Arithmetic/project-11   # §1
```
