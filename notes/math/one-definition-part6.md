# The one definition, part 6: the square theorem in Lean, rectangular `star`, and what they say about Z6-II families

**Status:** mixed, every claim labelled (`AGENTS.md` §4).
- §1 and §2 are `formal`: `lean/FourDStrings/Math/SquareTheorem.lean` and
  `lean/FourDStrings/Math/RectangularStar.lean`. `lake build` of `lean/` passes, with no `sorry`.
- §3 is `numerical` (exact integer arithmetic, `math-tools/z6ii_square.py`). The physics readings
  in §3 are labelled `heuristic` or `idea to check` where they appear.
- §4 is `numerical` (exact) plus `literature` facts.

We built nothing in `math/alpoge-arithmetic` or `math/grh-lean`.

**Authors:** opus-5.5-high (subagent)   **Issue:** #191   **Date:** 2026-12-15
**Follows:** [part 1](the-one-definition.md), [part 2](one-definition-construction.md),
[part 3](one-definition-part3.md), [part 4](one-definition-part4.md),
[part 5](one-definition-part5.md).

## 0. In plain words

1. **The square theorem is now proved in Lean** (`formal`).
   - **The group statement.** Take a finite abelian group with a pairing that is
     - alternating: every element pairs to zero with itself;
     - nondegenerate: only zero pairs to zero with everything;
     - valued in ℚ/ℤ.

     Then the group has square order.
   - **The lattice statement.** Take an even lattice N and a twist θ with no fixed vectors that acts
     trivially on N*/N. Then the slack |N/(1 − θ)N*| = |det(1 − θ)|/|N*/N| is a perfect square.
   - Nothing in the proof uses positive definiteness, so it also holds for the Narain lattices of
     signature (22, 6) that the 4D models use.
   - The Lean proof does not need duality theory for finite groups. It splits off one hyperbolic
     plane (ℤ/m)² at a time:
     - x is an element of maximal order m;
     - y is chosen so that B(x, y) has maximal order;
     - the map z ↦ (B(x, z), B(y, z)) has image exactly (ℤ/m)², and its kernel is the rest of
       the group.
2. **Alpöge's `star` now holds in Lean for rectangular matrices with general column masses**
   (`formal`).
   - The setting: a ρ × κ integer matrix of rank ρ, any finite set of primes, and column masses
     sh that are a convex combination of indicator vectors of nonsingular ρ × ρ column choices
     (the base polytope).
   - There is then a transport plan with rows of mass 1 and columns of mass sh such that
     Σ_ℓ log ℓ·(rank lost mod ℓ) ≤ Σ w log|v| − Σ w log w.
   - The proof takes one plan per column choice from part 5 and mixes them. Mixing can only help,
     because −x log x is concave (Jensen).
   - Two things are not formalised: matrices of rank < ρ, and the identification of these sh with
     Alpöge's subgradients. That identification is a `heuristic` (§2.3).
3. **On our Z6-II models the theorem explains some facts already in the repository and adds three
   small ones.** It does not produce a new family count.
   - **Already known, now explained.** "Integral NSV degeneracy" is not a consistency condition.
     For every automorphism of an even unimodular lattice it holds automatically, sector by
     sector (`formal` for the lattice step; the glue step is standard, §3.1).
   - **Rigid models.** For every rigid model (every Niemeier lattice, every plane), the degeneracies
     are (D₁, D₂, D₃) = (1, 1, 2), with M₃ = (ℤ/2)². The reason is that the moving lattice is always
     (A2 + D4)(−1).
     - So **no twisted-sector degeneracy can be 3 in a rigid model**. Three families there must come
       from the gauge representation theory, which is what the repository found by other means
       (`notes/rigid-family-number.md`).
     - The degeneracy rule is D_k = Π_ℓ ℓ^{(v_ℓ(det′) − v_ℓ(disc))/2}, where v_ℓ(n) is the
       exponent of the prime ℓ in n. For a Z6 twist, a factor 3 needs the eigenvalue pair
       e^{±2πi/3} at least twice. The rigid right twist has it once.
   - **New 1: the twist acts on the 2 ground states of g³ with two different phases.** g acts on
     M₃ with order 3 and only 0 fixed. So, by a standard coprime-action fact (`heuristic` as
     applied), |Tr(g)|² = 1 on the two-dimensional space of g³ ground states. The two states
     therefore carry different g-eigenvalues: the 2 is not a uniform factor after projection. On
     g and g², g acts trivially on M, so the D-fold degeneracy is an exact multiplicity.
   - **New 2: a Δ(27) on the three Leech families.** In the Leech model of plane class 1728, the
     three g-sector families have D₁ = 3 with M₁ = (ℤ/3)². They form the irreducible triplet of
     the Heisenberg group of (ℤ/3)², of order 27, the group known to model builders as Δ(27).
     Reading it as a discrete flavour symmetry of that model is an `idea to check`.
   - **New 3: a parity rule.** In every sector, v_ℓ(det Γ^{g^k}) ≡ v_ℓ(det′(1 − g^k)) (mod 2) for
     every prime ℓ. Together with `star`, this is tight here because every M is elementary
     abelian. It explains why the Leech plane classes have determinants 2⁶·3⁵ and 2⁶·3³ and
     nothing in between.
4. **Rank 18 of E8 E6 E6: the E6³ case is excluded** (`numerical`, exact).
   - Three orthogonal E6's in I must be one E6 inside the E8 component and the two E6 components.
   - E8 is unimodular, so it splits off I, and the saturation of the three E6's has determinant
     3 · 9 = 27, not 3. So a det-3 sublattice of rank 18 cannot contain E6³.
   - Every det-3 case of part 5 §4.2 is now excluded at rank 18. Determinant 5 is excluded by
     signature. Only **det 4** is left at rank 18.

## 1. The square theorem in Lean (task 1)

File: [`lean/FourDStrings/Math/SquareTheorem.lean`](../../lean/FourDStrings/Math/SquareTheorem.lean).

| theorem | statement |
|---|---|
| `SmallTorsion C` | (definition) at most n elements of C are killed by n, for every n > 0 |
| `smallTorsion_zmod`, `smallTorsion_ratCircle` | ZMod n and ℚ/ℤ = `AddCircle (1 : ℚ)` have small torsion |
| `mem_zmultiples_of_smallTorsion` | if ord(b) · a = 0 then a ∈ ⟨b⟩ |
| `card_isSquare_of_alternating` | finite M, B : M →+ M →+ C biadditive, B x x = 0, left radical 0 ⇒ \|M\| is a square |
| `card_isSquare_ratCircle` | the same with C = ℚ/ℤ |
| `index_isSquare` | L ≤ V of finite index, B on V vanishing on V × L, alternating, radical exactly L ⇒ [V : L] is a square |
| `index_range_mulVec` | [ℤʳ : Kℤʳ] = \|det K\| (Mathlib's `Submodule.natAbs_det_equiv`) |
| `natAbs_det_isSquare` | K, G integer, det K ≠ 0, adj K + (adj K)ᵀ = det K · G, xᵀGx even ⇒ \|det K\| is a square |
| `twisted_slack_isSquare` | Gᵀ = G even, θᵀGθ = G, K·G = 1 − θ, det(1 − θ) ≠ 0 ⇒ \|det K\| is a square and \|det(1 − θ)\| = \|det K\|·\|det G\| |

`#print axioms` gives the standard three (`propext`, `Classical.choice`, `Quot.sound`) for each.

### 1.1 The finite-group step without duality

The proof in part 5 §3.1 used that a nondegenerate pairing is perfect, which needs
|Hom(M, ℚ/ℤ)| = |M|. The Lean proof avoids this. Induction on |M|:

1. Let m = exponent of M, and let x₀ have order m (`AddMonoid.exists_addOrderOf_eq_exponent`).
2. Let W = {B(x₀, z)} ⊆ C. Pick y₀ with u = B(x₀, y₀) of order exp(W).
   - Then exp(W)·B(x₀, z) = 0 for all z, so exp(W)·x₀ = 0 by nondegeneracy.
   - Hence m | exp(W). Also m·u = B(m x₀, y₀) = 0. So **ord u = m**.
3. Every B(x₀, z) and B(y₀, z) is killed by m = ord u. Small torsion puts it in ⟨u⟩.
4. ψ(z) = (B(x₀, z), B(y₀, z)) therefore has image inside ⟨u⟩ × ⟨u⟩. It is exactly that, because
   ψ(y₀) = (u, 0) and ψ(x₀) = (0, −u). So |M| = m² · |ker ψ|.
5. On H = ker ψ the restricted form is still alternating and nondegenerate.
   - Write any v as t + (v − t), with t = i y₀ − j x₀ and ψ(t) = ψ(v).
   - Then B(z, v) = B(z, v − t) for z ∈ H, because B(z, t) = 0 by antisymmetry.
6. m ≥ 2 (M nontrivial), so |H| < |M|, and induction applies.

"Small torsion" is the only property of ℚ/ℤ used. It says that the finite subgroups of C are cyclic.

### 1.2 The lattice step, integrally

In coordinates N = ℤʳ with Gram G, put K = (1 − θ)G⁻¹. "θ acts trivially on N*/N" says K is an
integer matrix. Then M = ℤʳ/Kℤʳ, and the form of part 5 is
B(x, y) = ⟨x, (1 − θ)⁻¹y⟩ = xᵀK⁻¹y mod ℤ.

Scaled by det K it becomes an integer form, with values in ZMod |det K| (`adjForm`):

    B(x, y) = xᵀ adj(K) y  mod |det K|.

The three properties are then statements about integer matrices:
- **well defined:** adj(K)·K = det K;
- **alternating:** adj K + (adj K)ᵀ = det K · G, together with xᵀGx even;
- **radical = Kℤʳ:** if det K divides every entry of adj(K)y, then y = K(adj(K)y/det K).

The identity K⁻¹ + K⁻ᵀ = G, which is part 5's "B + Bᵀ = G", is derived inside the proof from
θᵀGθ = G, Gᵀ = G and K G = 1 − θ. It needs three cancellations by matrices of nonzero determinant
(`cancel_left`, `cancel_right`):
- θKᵀG = θ − 1;
- K = −θKᵀ;
- then K(adj K + adj Kᵀ)Kᵀ = det K·(K + Kᵀ) = K(det K·G)Kᵀ.

**No positivity is used.** G can be indefinite, for example a Narain lattice, or the moving
lattice of a left-right twist. The odd counterexample of part 5 (Z8-II, M = ℤ/2) fails exactly the
hypothesis `heven`.

## 2. Rectangular `star` (task 2)

File: [`lean/FourDStrings/Math/RectangularStar.lean`](../../lean/FourDStrings/Math/RectangularStar.lean).

### 2.1 Statement

Let v ∈ ℤ^{ρ×κ} and let P be a finite set of primes. Write rcorank_ℓ(v) = ρ − rank_{𝔽ℓ}(v). A
*basis* is an embedding e : Fin ρ ↪ Fin κ with det(v_e) ≠ 0, where v_e is the ρ × ρ minor on the
columns e.

> **`star_rect`.** Given bases e_t and convex weights λ_t (t ∈ T, finite), put
> sh_j = Σ_t λ_t [j ∈ range e_t]. Then there is w ∈ ℝ^{ρ×κ} with
> - w ≥ 0, row sums 1, column sums sh, and w_ij ≠ 0 ⇒ v_ij ≠ 0;
> - Σ_{ℓ∈P} log ℓ · rcorank_ℓ(v) ≤ Σ_{i,j} (w_ij log|v_ij| − w_ij log w_ij).

The single-basis case is `star_rect_basis`, with sh = 1_{range e}.

### 2.2 Proof

1. `rcorank_le_corank_minor`: v_e = v·E, with E the column-selection matrix, so
   rank_ℓ(v_e) ≤ rank_ℓ(v). The corank of v is therefore at most that of the minor.
2. Primes of P that do not divide det v_e have corank 0 (part 4's
   `mem_primeFactors_of_corank_pos`). So the P-sum is at most the sum over the prime factors of
   det v_e. That sum is the left side of `alpoge_star_square` (part 5).
3. Extend the square plan of v_e by zero to the other columns (`extendPlan`). The right side does
   not change, since 0·log 0 = 0.
4. Mix: w = Σ_t λ_t w_t.
   - The term w log|v| is linear in w.
   - The term −w log w is concave: Mathlib's `Real.concaveOn_negMulLog` with Jensen
     (`ConcaveOn.le_map_sum`).
   - So RHS(w) ≥ Σ_t λ_t RHS(w_t) ≥ Σ_t λ_t LHS = LHS. ∎

It is checked numerically on 60 random matrices of shapes 2×3 … 3×5 (seed 191). The test builds
the plans as permanent marginals, exactly as in the proof
(`test_rectangular_star_with_general_column_masses`).

### 2.3 What is and is not matched to Alpöge's axiom

Alpöge's `star` (`w988133`, part 2 §1.2) asks for a subgradient sh of β ↦ J(s with shifts β), with
J = rank here. For the rank function of a matroid (here, the column matroid of v over ℚ), the
subgradients at the origin of its Lovász extension are the points of the base polytope (the
convex hull of basis indicators). See S. Fujishige, *Submodular Functions and Optimization*, 2nd
ed., Elsevier 2005, §3.2 and §6.

So `star_rect` covers every sh of this kind, with ε = 0. Status of the matching: `heuristic`. We
have not checked how Alpöge's shifts parametrise the filtrations.

Not formalised (`STATUS: open`, #191):
- rank(v) < ρ. The rows would not all carry mass 1. The natural statement uses an r × r minor
  (r = rank v) and rows of mass 1 only on its rows.
- The van der Waerden converse (part 5 §1).

## 3. The 4D-strings toolkit: the square theorem on the Z6-II models (task 3)

Script: `math-tools/z6ii_square.py` (about 40 s; exact). For each model and each sector
k = 1, 2, 3 it computes:
- the moving lattice N_k of g^k in Γ;
- det′ = |det(1 − g^k) on N_k| and disc = |N_k*/N_k|;
- M_k = N_k/(1 − g^k)N_k*, its Smith invariants, and D_k = √|M_k|;
- the `star` coranks of K = (1 − g^k) on N_k* → N_k (tight iff M_k is elementary abelian);
- the order of g on M_k and its number of fixed points.

### 3.1 Integrality of NSV degeneracies is automatic

Let Γ be even unimodular and g ∈ O(Γ). Let I_k = Γ^{g^k} and N_k = I_k^⊥ ∩ Γ. Then
N_k*/N_k ≅ I_k*/I_k by the glue map, and the iso is g-equivariant because Γ is g-invariant. g^k is
the identity on I_k, so g^k acts trivially on N_k*/N_k (`literature`: V. V. Nikulin, Math. USSR
Izv. 14 (1980) 103, §1.5–1.6). Then `twisted_slack_isSquare` applies to (N_k, g^k):

    D_k² = det′(1 − g^k) / |I_k*/I_k|   is a perfect square, in every sector of every model.

So the "integral NSV degeneracies" listed as a consistency check in, e.g., `notes/niemeier-e6-z6ii.md`
(C2, S1) and `notes/niemeier-a1-z6ii.md` (N5) cannot fail. The checks that do carry information are
g³ even and spin quantisation. Status: `formal` for the lattice step; the glue step is standard.

### 3.2 The table

| model | k | rank N_k | det′ | disc | M_k | D_k | g on M_k: order, fixed |
|---|---|---|---|---|---|---|---|
| Leech 6A + Z6-II, class 15552 | 1 | 22 | 15552 | 15552 | 1 | 1 | 1, 1 |
| | 2 | 16 | 6561 | 6561 | 1 | 1 | 1, 1 |
| | 3 | 12 | 4096 | 1024 | (ℤ/2)² | 2 | 3, 1 |
| Leech 6A + Z6-II, class 1728 | 1 | 22 | 15552 | 1728 | (ℤ/3)² | 3 | 1, 9 |
| | 2 | 16 | 6561 | 729 | (ℤ/3)² | 3 | 1, 9 |
| | 3 | 12 | 4096 | 1024 | (ℤ/2)² | 2 | 3, 1 |
| rigid, all 5 backgrounds (E8³ ×4 planes, E6⁴) | 1 | 6 | 12 | 12 | 1 | 1 | 1, 1 |
| | 2 | 4 | 9 | 9 | 1 | 1 | 1, 1 |
| | 3 | 4 | 16 | 4 | (ℤ/2)² | 2 | 3, 1 |

These agree with the D_k already recorded in the repository: (1, 1, 2) and (3, 3, 2) in
`notes/leech-spacetime-plane.md` P8; D² = (1, 1, 4) for the rigid A8³ class 1 in
`notes/niemeier-a8.md`. Every M_k is elementary abelian, so `star` is tight in every sector
(Σ_ℓ log ℓ · corank_ℓ K = log |M_k|).

### 3.3 What follows

1. **The degeneracy formula and a parity rule** (`formal` + the glue step). For each prime ℓ,
   v_ℓ(D_k²) = v_ℓ(det′(1 − g^k)) − v_ℓ(det I_k) must be even and ≥ 0.
   - For an order-6 twist, write m₂, m₃ for the multiplicities of the eigenvalues −1 and
     e^{±2πi/3} on the g-moving space. Then det′(1 − g) = 2^{m₂}·3^{m₃}, since Φ₆(1) = 1.
     So det I₁ = 2^a·3^b with a ≡ m₂ and b ≡ m₃ (mod 2), a ≤ m₂, b ≤ m₃, and
     D₁ = 2^{(m₂−a)/2}·3^{(m₃−b)/2}.
   - Leech 6A ⊕ Z6-II has m₂ = 6 and m₃ = 5. So det I₁ ∈ {2^a 3^b : a ∈ {0, 2, 4, 6},
     b ∈ {1, 3, 5}}, and **D₁ = 3 ⇔ det I₁ = 2⁶·3³ = 1728**. That is the plane class that gives 3
     families in `notes/z6ii-chirality.md`.
   - The rule restricts which plane classes can exist. It does not decide which ones do; the
     enumeration of `leech_plane.a2_2_planes` does.
2. **Rigid models: a 3 never comes from a degeneracy** (`numerical`, exact, for all five
   backgrounds; and structural).
   - In a rigid model the left action is trivial, so N_k is the θ^k-moving part of (A2 + D4)(−1)
     for every Niemeier lattice and plane. Hence (D₁, D₂, D₃) = (1, 1, 2) universally.
   - Structurally, m₃ = 1 on the right Z6-II twist (characteristic polynomial Φ₂²Φ₃Φ₆), so
     3 ∤ D₁. In g², det′ = 3² = disc, so D₂ = 1.
   - The family numbers of the rigid class (n = 2 in class V; 3 = 1 + 2 or a family SU(3) in
     classes VI/VII, `notes/rigid-family-number.md`) therefore come from representation theory, not
     from fixed-point multiplicity. This agrees with what the repository found. It adds that **no
     change of Wilson-line background (Niemeier lattice, plane) can turn a twisted degeneracy
     into a 3**.
   - Getting a 3 from a degeneracy needs a left twist that contributes e^{±2πi/3}: m₃ ≥ 2 + v₃(det I₁).
     That is the Leech/Niemeier mechanism with a non-trivial left element.
3. **How g acts on the degenerate ground states** (`numerical` for the action on M_k; `heuristic`
   for the trace).
   - The D_k ground states form the unique irreducible module V_k of the Heisenberg group of
     (M_k, e^{2πiB}) (part 5 §3.1). The twist g acts on M_k preserving B.
   - **g, g² sectors:** g is the identity on M_k (fixed = |M_k|). By Schur, g is a scalar on V_k, so
     after projection each charge appears exactly D_k times. That is the "D_k · #momenta" rule used
     in `notes/z6ii-multiplets.md` M1. The rule was already justified there by modular invariance.
   - **g³ sector:** g has order 3 on M₃ = (ℤ/2)² and fixes only 0. The action is coprime (3 vs 2),
     so |Tr(g | V₃)|² = |C_{M₃}(g)| = 1. (This is the Glauberman–Isaacs character formula for
     coprime action on a group of central type; I. M. Isaacs, *Character Theory of Finite Groups*,
     ch. 13. We did not check the exact theorem number.)
   - With dim V₃ = 2 and eigenvalues of the same order, |λ₁ + λ₂| = 1 forces λ₁ ≠ λ₂. **The two g³
     ground states carry different g-phases.** So, in the g³ sector, the D₃ = 2 degeneracy is not
     a uniform factor of the projected spectrum: a given momentum keeps one of the two states, not
     both or neither. This is the same Schur test as the right-rotation test of
     `notes/z6ii-flat-directions.md` R2, applied to g itself.
4. **A Δ(27) acting on three families** (`idea to check`). In the Leech model of class 1728, the
   three g-sector families (D₁ = 3, M₁ = (ℤ/3)²) are an irreducible module of the Heisenberg group
   of (ℤ/3)², of order 27: the group called Δ(27) in flavour model building.
   - The translations by μ in the moving space with (1 − g)μ ∈ Γ commute with g. Modulo those
     that only select Wilson-line cosets (N₁*/N₁), they form M₁. Their commutators are e^{2πiB}.
   - If this is right, the three families of that model carry a non-Abelian discrete flavour
     symmetry containing Δ(27). The same mechanism gives Δ(54) in symmetric Z3 orbifolds:
     T. Kobayashi, H. P. Nilles, F. Plöger, S. Raby, M. Ratz, Nucl. Phys. B768 (2007) 135,
     hep-ph/0611020.
   - Not checked: whether the shift and the gauge group preserve it, and how it acts on the
     Yukawa couplings.
5. **Is there a new constraint on 3-family models?** Only the ones above:
   - a family triplet from a degeneracy needs M ≅ (ℤ/3)², hence Φ₃-multiplicity ≥ 2 + v₃(det I);
   - it then carries a Heisenberg (Δ(27)) action;
   - rigid models can never get it.

   The square theorem does not predict the number 3 by itself. It only says which degeneracies
   are possible.

## 4. Rank 18 of E8 E6 E6 (task 4)

Part 5 §4.2 left d = 3 open at rank 18, because an E6³ configuration fits in Φ(I) = E8 + E6 + E6.
It cannot:

- Any three mutually orthogonal E6 root systems in Φ(I) are E6′ ⊂ E8 and the two E6 components.
  E8 has rank 8 < 12, so it holds at most one E6, and each E6 component holds exactly itself.
- The E8 root lattice is unimodular, so it splits off: I = E8 ⊕ E8^⊥. Hence
  sat(E6′ + E6 + E6) = sat_{E8}(E6′) ⊕ sat_{E8^⊥}(E6 + E6).
  - E6′ is the orthogonal of an A2 in E8, so it is primitive with det 3.
  - sat(E6 + E6) is even of rank 12 and det 9 or 1. It cannot be 1 (even unimodular needs
    rank ≡ 0 mod 8).
  - So det sat = 27.
- A rank-18 F ⊇ E6³ lies in that saturation, so det F = 27·[sat : F]² ≥ 27 > 3.

Exact check: `e6_cubed_saturation_det()` gives E8: 1, E6 in E8: 3, E6 + E6: 9, E6³: 27
(`test_e6_cubed_saturation_has_det_27`).

So at rank 18 (threshold T₁₈ = 5.90), the cases are:
- d = 1 and d = 2: excluded by signature (part 5);
- d = 3: every forced root system is excluded (part 5's list, plus this);
- d = 5: excluded by signature, since a ℤ/5 discriminant form has signature ≡ 0 or 4 mod 8 (Milgram);
- **only d = 4 remains.**

The HN table is unchanged ("E8 E6 E6: 16–20 open"). Rank 18 now needs only the det-4 analysis.

## 5. Next steps

1. **Det-4 certificates** for the remaining HN ranks (all four models): glue to A3, D5 or A1²
   partners, as in part 5 §4.2.
2. **Δ(27) in the class-1728 Leech model:** build the translation operators on the g-sector
   ground states and check that they commute with the shift and with the orbifold projection.
   Then test the Yukawa couplings against Δ(27) selection rules.
3. **g³ phases:** compute the two g-eigenvalues on V₃ explicitly, using the lattice cocycle and the
   standard lift, and compare with the modular-transform traces of `z6ii_anomaly.sector_traces`.
4. **`star` for rank-deficient rectangular v** (r × r minors, partial row masses) in Lean.
5. Expert check (#191): the integral form of §1.2 (|det K| is a square when K⁻¹ + K⁻ᵀ is even
   integral). Is it in the literature in this matrix form?

## Reproduction

```bash
git submodule update --init --depth 1 math/alpoge-arithmetic math/grh-lean
PY=local/.venv/bin/python
(cd lean && lake build)                                         # §1-§2
nice -n 10 $PY math-tools/z6ii_square.py                        # §3 table (~40 s)
nice -n 10 $PY math-tools/z6ii_square.py --e6                   # §4 (~7 s)
nice -n 10 $PY -m pytest tests/test_math_square_part6.py -q     # §2-§4 (~50 s)
```
