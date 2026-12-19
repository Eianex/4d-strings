# The one definition, part 10: the finite штука in Lean, the "Flat" route, and the order-81 family group

**Status:** mixed, every claim labelled (`AGENTS.md` §4).
- §1 (Lean): `formal`, in `lean/FourDStrings/Math/FiniteShtuka.lean`.
  - No `sorry`. The axioms are propext, Classical.choice and Quot.sound.
  - `lake build` of `lean/` passes (18 453 jobs).
- §2 (the routes that avoid the zero lemma): **source reading only**. Nothing in
  `math/alpoge-arithmetic` was built. What the declarations say is read off their types:
  - the types themselves are exact;
  - the readable names and what they mean are `heuristic`.
- §3 (Δ(27) ⋊ ℤ3):
  - the group theory is exact (monomial matrices over ℤ[ω]);
  - the lattice side is `numerical` and exact: PARI `qfauto` on the rank-28 Narain lattice, the
    class tables of part 8, and the witnesses of part 9;
  - the dictionary "lattice symmetry ⇒ symmetry of the CFT couplings" is `heuristic` (the
    cocycle lift is not computed);
  - the plane angles are computed in floating point, and they are exact multiples of 60°.
  - Script: `math-tools/delta81_couplings.py`. Tests: `tests/test_math_part10.py`.

**Authors:** opus-5.5-high (subagent)   **Issue:** #191   **Date:** 2026-12-15
**Follows:** [part 1](the-one-definition.md), [part 2](one-definition-construction.md),
[part 3](one-definition-part3.md), [part 4](one-definition-part4.md),
[part 5](one-definition-part5.md), [part 6](one-definition-part6.md),
[part 7](one-definition-part7.md), [part 8](one-definition-part8.md),
[part 9](one-definition-part9.md), [synthesis](absolute-shtuka.md).

## 0. In plain words

1. **The finite штука is now a theorem in Lean** (`formal`).
   - **The setting.** Take the integer lattice ℤⁿ and reduce it modulo prime powers p^a along
     some integer linear forms.
   - **The price.** The vectors that reduce to zero form a sublattice whose index is at most
     Π p^a. In logarithms, the price is Σ a·log p.
   - **The budget.** The box |xᵢ| ≤ B holds (B + 1)ⁿ integer points.
   - **The theorem.** If the price is smaller than the budget, two points of the box have the
     same reduction. Their difference is then a nonzero short vector of the sublattice. This is
     Siegel's lemma, the pigeonhole form of Minkowski's bound.
   - **The link to `star`.** For a lattice Aℤⁿ the same theorem reads:

         (left side of one_star) ≤ log index ≤ log (Hadamard bound).

     If the Hadamard bound is below the box, there is a short vector. With a nonsingular minor
     (part 9), this holds for every integer matrix and the left side of `star_lowrank_rank`.

   So **`star`'s left side is the price, the log-index of a lattice**, and Minkowski/Siegel is
   the budget.
2. **The "Flat" route is the same штука with a different "after"** (source reading, `heuristic`).
   - **The statement.** The relative abc files (project-02) prove a uniform abc over every number
     field: h(x) ≤ (2 + ε)·(conductor of x and 1 − x) + (2 + ε)·log|disc F|/[F : ℚ] + C.
   - **What "Flat" is.** It is not Euclidean geometry, as part 9 guessed. "Flat to order m"
     means that the Taylor expansion of an element agrees, to order m, with an integer
     polynomial in every presentation of the ring: the element is "constant to order m".
   - **The four ingredients.**
     - **Ring:** these elements form a ring.
     - **Different:** the different ideal δ makes everything flat: δ^{m³}·x is flat to order m.
     - **Frame:** a Siegel lemma over number fields. For Δ ≠ 0 there is a short basis divisible
       by Δ once the box size beats ~[F : ℚ]·|Δ|.
     - **Basis:** Minkowski's successive minima.
   - **The same synthesis.** This "slope" step is fed by the absolute model, with Galois descent
     and the construction.
   - **The reading.**
     - The Witt route measures what is lost **modulo p**: a p-derivation, the Frobenius.
     - The Flat route measures what is lost **under differentiation**: Kähler differentials, whose
       obstruction is the different. Its order is |disc F|, and that is where log|disc| in the
       inequality comes from.
     - In both routes the price is Σ log p·(what is lost) and the budget is a Siegel/Minkowski box.
   - **Verdict.** This is a second *technique*, the derivative method of Mason–Stothers rather
     than Thue–Siegel vanishing, applied to the **same inequality**. It is not a second idea.
     The RH side's prime sums are the same inequality with the unknown on the size side
     (part 3).
3. **What the order-81 family group does** (exact group theory and lattice computation; the CFT
   reading is `heuristic`).
   - **The group.** On the three families, the part-9 shear acts as diag(1, 1, ω) in a suitable
     basis. Together with Δ(27) it gives **every** diagonal cube-root phase plus the cyclic shift:
     the group ℤ3 ≀ ℤ3 = (ℤ3)³ ⋊ ℤ3, of order 81. With the Δ(54) mirror, the order is 162.
   - **It explains part 8's pattern exactly.**
     - The shear fixes, one by one, the three classes of the special line H₀ (where the cheapest
       triangles are right-moving). It permutes the other six classes in two cycles of three.
     - Adding the mirror, the 9 classes fall into orbits of sizes **1, 2 and 6**: precisely the
       three groups of part 8 ("same label", "H₀", "the rest").
     - The minimal action, the number of cheapest triangles and the partial theta sums are
       constant on each orbit, for T1T1T4 and for T2T2T2.
     - So part 8's degeneracies are symmetry, not accident. The one accident left: for T1T1T4 the
       H₀ classes and the six others have the same minimal action π√3. No symmetry relates them.
   - **It cuts the couplings.**
     - **Before the shear.** Under Δ(27), a T1·T1·T4 (or T2·T2·T2) coupling has 3 independent
       entries (part 7).
     - **The split.** The shear splits them into one "singlet" and a "doublet" whose ℤ3 charges
       differ by one unit. So an exact order-81 symmetry allows **either** the singlet **or** the
       doublet, never both. Which one depends on one overall cube root, the phase of the shear on
       the twisted ground states. That phase is not computed.
     - **The mass pattern.** Give the T4 triplet a vacuum value along one family:
       - the singlet gives **one massive family and two massless ones**;
       - the doublet gives **two degenerate massive families and one massless one**.
     - Either way, the "one heavy, two light" hierarchy of part 8 would come from symmetry
       breaking, not from the instanton areas.
   - **R-charges under Δ(54)** (exact multiples of 60°).
     - **The phase of W.** The superpotential W picks up the phase e^{i(β6+β3+β2)}, where the β's
       are the right-moving rotation angles.
     - **The values.** Every element acting as the Δ(54) mirror gives W a phase e^{iπ/3},
       e^{iπ} or e^{5iπ/3}: an **odd** power of e^{iπ/3}. Every element trivial on the families
       gives an even power.
     - **The lock.** So the mirror is locked to a ℤ6 R-symmetry. Δ(54) exists only as "Δ(27)
       flavour × discrete R-symmetry", the structure the eclectic-flavour papers describe.
     - **The roles swap.** In the symmetric Z3 orbifold the mirror is the ordinary flavour
       symmetry, and the modular T-type transformation acts with R-type weights. Here the
       T-like shear is the ordinary flavour symmetry and the mirror is the R-type one.
   - **What the right-movers alone cannot decide.**
     - For T1T1T4 and T1T2T3, the right-moving R-charges of the three fields add up exactly to
       W's charge.
     - For T2T2T2 they do not; the mismatch is e^{i(β3 − β2)}.
     - The same mismatch already occurs for the orbifold twist g itself, which acts trivially on
       physical states. So in this asymmetric model the left-moving twisted vacua must carry
       compensating phases.
     - A field-by-field R-charge table needs those phases. That is the cocycle computation, not
       done.

## 1. The finite штука in Lean (task 1)

File `lean/FourDStrings/Math/FiniteShtuka.lean`, imported in `lean/FourDStrings.lean`.

| theorem | statement |
|---|---|
| `exists_short_mem_ker` | φ : ℤⁿ →+ A, A finite, \|A\| < (B + 1)ⁿ ⇒ ∃ x ≠ 0, φ x = 0, ‖x‖∞ ≤ B |
| `index_ker_le`, `index_ker_pos` | 0 < [ℤⁿ : ker φ] ≤ \|A\| |
| `reduction`, `mem_ker_reduction` | x ↦ (L_j·x mod q_j)_j; x ∈ ker ⇔ q_j ∣ L_j·x for all j |
| `card_reduction_target`, `log_prod_pow` | \|Π_j ℤ/q_j\| = Π q_j; log Π p_j^{a_j} = Σ a_j log p_j |
| `finite_shtuka_mod` | reduction mod p_j^{a_j}: index ≤ Π p_j^{a_j}; log index ≤ Σ a_j log p_j; if Σ a_j log p_j < n log(B + 1), a nonzero x with ‖x‖∞ ≤ B and p_j^{a_j} ∣ L_j·x |
| `finite_shtuka_lattice` | A square, det A ≠ 0: Σ_ℓ log ℓ·corank_ℓ(A) ≤ log [ℤⁿ : Aℤⁿ] ≤ log Π_j ‖A_{·j}‖₂; if Π_j ‖A_{·j}‖₂ < (B + 1)ⁿ, Aℤⁿ has a nonzero vector with ‖·‖∞ ≤ B |
| `finite_shtuka_rank` | any integer v, r = rank_ℚ v: a nonsingular r × r minor M with `primeSideR v r P` ≤ log [ℤʳ : Mℤʳ] ≤ log Hadamard(M), and the short-vector conclusion |

**The proofs.**
- **Pigeonhole.** Map the box {0, …, B}ⁿ to A. Since |A| < (B + 1)ⁿ, two points collide
  (`Fintype.exists_ne_map_eq_of_card_lt`), and their difference is in the kernel.
- **The index.** It is |range φ| (`AddSubgroup.index_ker`), which is at most |A|.
- **The lattice form.** We combine three pieces:
  - [ℤⁿ : Aℤⁿ] = |det A| (`SquareTheorem.index_range_mulVec`, part 6);
  - `one_star` (part 4) for the price and Hadamard for the budget;
  - pigeonhole on the finite quotient ℤⁿ/Aℤⁿ.
- **Any rank.** `exists_nonsingular_minor_int` and `primeSideR_le_minor` (parts 8–9).

**What this does and does not formalise.**
- **What `EffectiveSubspace` uses.** Its "price" is `w197365`: the kernel of 𝓞_K^n → Π_v
  (𝓞_K/𝔭_v^{a_v})^n has index ≤ Π N𝔭^a. Its "budget" is Minkowski with successive minima.
- **What we proved.** The ℤ-version of the first (`finite_shtuka_mod`) and the pigeonhole
  (Siegel) form of the second.
- **Still missing:**
  - the number-field version, with 𝓞_K, norms N𝔭 and the house;
  - Minkowski's second theorem (successive minima);
  - the exterior-power (Cauchy–Binet) step.

  Mathlib has Minkowski's convex-body theorem and a Siegel lemma
  (`Mathlib/NumberTheory/SiegelsLemma.lean`). Connecting them is the next step.

## 2. The routes that avoid the zero lemma (task 2)

Part 9 found 7 files whose strict cone never contains the Witt zero lemma `v285448`:
- `project-zeros` ×4: the RH side;
- relative abc in project-02 (B) and project-13 (A);
- abc over number fields in project-13.

### 2.1 What the "Flat" namespace is (project-02, `w439130.Flat`)

Read off the types (exact). The readable names are ours.

| declaration | type, paraphrased | our name |
|---|---|---|
| `w780992 m z` (in `R`) | for every surjection ℤ[x₁..x_r] ↠ R, x ↦ s, there is an integer polynomial P with aeval(s + X)(P) ≡ z in all coefficients of degree < m | z is **flat to order m**: its m-jet is integral |
| `w343613` ("ring", "flat") | flat-to-order-m elements contain ℤ, are closed under +, −, ×, and are monotone in m | the flat elements form a ring |
| `w437652` | δ ∈ different(𝓞_F) ⇒ δ·D(x) = 0 in Ω_{𝓞_F/ℤ} | the different kills Kähler differentials |
| `w225708` | δ ∈ different ⇒ δ^{m³}·x is flat to order m | **the price**: the different |
| `w569765 F` | different · radical(different) | the price ideal |
| `w701390` ("frame") | Δ ∈ 𝓞_F, Δ ≠ 0, G ≥ 16·[F:ℚ]·c_F·house(Δ) ⇒ a basis b with house(b_i) ≤ 2G, a dual basis of size ≤ 4/G, and Δ ∣ b_i | **Siegel's lemma over F** (the finite штука, §1) |
| `w095931` ("basis") | a basis of a lattice with weights λ_a > 0 … | Minkowski's successive minima |
| `w297938 A B C E` | h(x) ≤ A·cond(x, 1 − x) + B·log\|disc F\|/[F:ℚ] + C(1 + log[F:ℚ])^E for x ≠ 0, 1 | uniform abc over all number fields |
| `w780692 C E` | `w297938` with A = B = 2 + 1/(t + 1) for all t | abc with exponent 2 + ε, ε = 1/(t + 1) |

`w647290 x` is (Σ over primes where x or x − 1 is not a unit of log N𝔭)/[F : ℚ]: the conductor
of the λ-line point x.

**The chain.** `Flat.w358026 (ring) (different) (frame) : w482458` calls `w022723`. That calls
`w628089 ring slope`, and the slope `w175935` comes from `v992012.w014521`. Its hypotheses
include:
- `arith : ∃ A : v746865, w347031 A`: an **absolute model with Galois descent**;
- the construction `w811547`;
- `w343613`, `w225708`, `w701390` and `w095931` again.

So this route still passes through the absolute model and Frobenius/Galois descent. What it does
*not* use is the Witt-coordinate auxiliary-polynomial zero lemma.

### 2.2 Second idea, or the same штука? (`heuristic`)

**The same inequality, with a different "after".** In the Witt route, "after" is the reduction
modulo p in Witt coordinates. Witt vectors are the universal home of *p-derivations*
(δ_p(x) = (x^p − φ(x))/p; Buium, *Arithmetic Differential Equations*, AMS 2005), so the Witt
route is a derivative *in the arithmetic direction*. In the Flat route, "after" is the
*geometric* derivative: Kähler differentials over ℤ and m-jets.

**The price is again a log-index.** The module Ω_{𝓞_F/ℤ} ≅ 𝓞_F/𝔇 has order N(𝔇) = |disc F|
(`literature`: Neukirch, *Algebraic Number Theory*, III.2). So "what is lost under
differentiation" costs Σ_p ord_p(disc)·log p = log|disc F|. That is exactly the
log|disc F|/[F : ℚ] term of the relative abc inequality `w297938`.

**The budget is again Siegel/Minkowski** (`w701390`, `w095931`), the number-field form of §1.

**Verdict.**
- The Flat route is the **Mason–Stothers technique**: abc for polynomials by differentiating.
  The Witt route is the **Thue–Siegel–Roth technique**: vanishing of an auxiliary polynomial to
  high order at a point, measured mod p.
- Both are instances of the same price/budget inequality. The derivative lowers the rank exactly
  at the bad primes or points, and the loss is paid in log p.
- We find **no second idea**. There is a second *technique* for the "after" map: differentiation
  instead of reduction mod p. The two are the geometric and arithmetic faces of one derivation.
- On the RH side (`project-zeros`, part 3) the "after" is again a reduction (over 𝔽_p, Galois
  descent). The unknown sits on the size side (prime sums), so it is the same inequality read the
  other way.
- Project-13's relative abc (A) (`w078010.w785757`) is built from abstract structure fields
  (`s.linear`, `s.small`, `s.normal`, …). Its cone also contains `differentIdeal` declarations
  (5 files match). We did not unfold it further.

**What would make this a theorem rather than a reading:** formalise the Mason–Stothers inequality
in Lean as a `one_star`-type statement: rank lost under d/dt ≤ degree of the Wronskian. Then put
it next to `finite_shtuka_lattice`.

## 3. The order-81 family group (task 3)

Script `math-tools/delta81_couplings.py` (≈ 80 s, one `qfauto` run plus two class tables). Small
additive edits to the part-8/9 tools:
- `class_minima` now also returns a representative of each class and the class denominator;
- `run()` now also returns the right-moving plane angles over Stab(h) (`plane_angles`).

### 3.1 The group (exact)

On Δ(27) = ⟨X, Z⟩ with X: e_i ↦ e_{i+1} and Z: e_i ↦ ω^i e_i:
- the shear of M₁ is realised by a Weil operator D, unique up to a scalar by Schur;
- in the basis where the shear's fixed line acts diagonally, D = diag(ω^{i(i−1)/2}) =
  diag(1, 1, ω).

| check | result |
|---|---|
| \|⟨X, Z, D⟩\| | **81** |
| D Z D⁻¹ = Z, D X D⁻¹ = (centre)·X·Z^k with k ≠ 0, D ∉ Δ(27) | yes |
| diagonal subgroup of ⟨X, Z, D⟩ | all 27 matrices diag(ω^a, ω^b, ω^c) |
| \|⟨X, Z, D, P⟩\|, P: e_i ↦ e_{−i} (the Δ(54) mirror) | **162** |

So the family group is **ℤ3 ≀ ℤ3 = (ℤ3)³ ⋊ ℤ3**:
- each family has its own ℤ3 phase, up to the overall one;
- the families are permuted cyclically.

As an abstract group this is the wreath product; its GAP SmallGroup ID was not checked here.

### 3.2 The coupling classes (`numerical`, exact)

Use the part-9 witnesses:
- σ_S: order 3 on M₁, purely left-moving, τ = 1 on I, fixes h;
- σ_−: −1 on M₁, fixes h.

Map each class representative of part 8's tables by them.

| | M₁ (T1T1T4 connecting lattice) | M₂ (T2T2T2) |
|---|---|---|
| classes | 9 | 9 |
| fixed by the shear | 3 = {0} ∪ H₀ \ {0} (H₀ is the shear's fixed line) | 3 = {0} ∪ H₀ \ {0} |
| shear orbits | 1, 1, 1, 3, 3 | 1, 1, 1, 3, 3 |
| ⟨shear, −1⟩ orbits | **1, 2, 6** | **1, 2, 6** |
| σ_− | c ↦ −c | c ↦ −c |
| (Q_min, # shortest) per orbit | (0, 1), (2, 3), (2, 12) | (0, 1), (2, 3), (10/3, 81) |
| Q_min, count, theta partial sum constant on orbits | yes | yes |

**Reading.**
- Part 8's three groups of classes are exactly the orbits of the order-162 group generated by
  Δ(27), the shear and the mirror.
- For T2T2T2 every data difference is explained by symmetry.
- For T1T1T4 the H₀ orbit (3 shortest vectors, all right-moving) and the 6-orbit (12, mixed) have
  the same minimal action π√3 without being related by symmetry. That equality is an "accident"
  of the instanton action, or of a symmetry of the action that is not a symmetry of the model.

### 3.3 What the shear does to the couplings (exact group theory, `heuristic` dictionary)

**The invariants.** The three Δ(27) invariants of 3 ⊗ 3 ⊗ 3 (T1T1T4) are, in the basis of §3.1,

    Y_d = Σ_i e_i ⊗ e_{i+d} ⊗ e_{−2i−d},   d = 0, 1, 2,

where d is the difference of the two T1 labels. For T2T2T2 (3̄ ⊗ 3̄ ⊗ 3̄) we use the complex
conjugates.

**How D ⊗ D ⊗ D acts on them:**

| coupling | basis | ℤ3 charges of the 3 invariants | eigenvectors |
|---|---|---|---|
| T1T1T4 | D diagonal (fixes Z) | **(0, 1, 1)** | Y₀ (charge 0), Y₁ and Y₂ (charge 1) |
| T1T1T4 | D' = F D F⁻¹ (fixes X) | (0, 1, 1) | a Fourier combination |
| T2T2T2 | D diagonal | **(0, 2, 2)** | Y₀, then Y₁ and Y₂ |
| T2T2T2 | Fourier | (0, 2, 2) | — |

**Consequence.**
- **The selection rule.** Suppose the order-81 group is exact and the shear acts on the three
  sectors by D up to scalars with product χ (a cube root of 1, fixed by the cocycle lift, not
  computed). Then:
  - **either** χ = 1 and only the singlet survives,
  - **or** χ = ω² (T1T1T4; ω for T2T2T2) and only the doublet survives,
  - **or** χ = ω and both vanish.

  (These are the T1T1T4 values; for T2T2T2 the roles of ω and ω² swap.) So the 3 couplings of
  part 7 drop to 1 or 2, or to none.
- **Relating the doublet.** The Δ(54) mirror exchanges Y₁ and Y₂ (d ↦ −d), up to the R-phase of
  §3.4. So the two surviving doublet couplings have equal size.
- **Mass matrices** (`mass_patterns`, T4 vacuum value v = e₀, singular values):

  | surviving couplings | masses |
  |---|---|
  | singlet Y₀ | (1, 0, 0): one massive family |
  | doublet Y₁ + e^{iφ} Y₂ | (1, 1, 0): two degenerate, one massless |

  In the singlet case the coupling is T1_i·T1_i·T4_i: diagonal and "same label".

**Caveat.** Which physical basis is "the one where D is diagonal" depends on how the Heisenberg
elements of H₀ act on the families. Part 8's "position basis" problem is the same problem.
Whatever the answer, the 1 + 2 split of the invariants does not depend on the basis.

### 3.4 R-charges under the Δ(54) elements (`numerical` angles, `heuristic` charges)

`plane_angles` gives the rotation angles (β6, β3, β2) of σ_R on the Φ6, Φ3 and Φ2 planes of the
right-moving torus:
- the Φ3 and Φ6 planes are oriented by θ;
- the Φ2 plane is oriented by convention.

The 4D supercharge turns by (β6 + β3 + β2)/2, so W picks up e^{i(β6+β3+β2)}. Over Stab(h) we
find (`numerical`):

| elements | W phases (deg) | angle triples |
|---|---|---|
| acting as −1 on M₁ (Δ(54) mirror), orientation-preserving | **{60, 180, 300}** | 54 triples, β3 ∈ {60, 180, 300} |
| acting trivially on M₁ | {0, 120, 240} | 54 triples, β3 ∈ {0, 120, 240}; contains g = (60, 120, 180) |

Flipping the Φ2 orientation changes the sum by 2β2, which is a multiple of 120°. So "odd versus
even multiple of 60°" does not depend on the convention.

**Reading** (`heuristic`):
- **The mirror is a ℤ6^R element.** The family mirror is locked to an odd power of e^{iπ/3} on
  W. Composing with family-trivial elements cannot remove it, because their phases are even.
  - The symmetry is therefore "Δ(27) ⋊ ℤ3 (flavour, commutes with SUSY) extended by an R-symmetry
    whose odd elements act on the families as the Δ(54) mirror".
  - On the supercharges this is ℤ12 (phases e^{iπ/6}, i, e^{5iπ/6}); on W it is ℤ6.
- **The right-moving H-momenta.** Take the standard Z6-II H-momenta of the boson in each
  left-chiral ground state:

  | sector | q_sh on (Φ6, Φ3, Φ2) |
  |---|---|
  | T1 | (1/6, 1/3, ±1/2) |
  | T2 | (1/3, 2/3, 0) |
  | T3 | (1/2, 0, ±1/2) |
  | T4 | (2/3, 1/3, 0) |

  Summed per plane over each coupling:

  | coupling | sum |
  |---|---|
  | T1T1T4 | (1, 1, 1) |
  | T1T2T3 | (1, 1, 1) |
  | T2T2T2 | (1, 2, 0) |

  W needs (1, 1, 1). So for T1T1T4 and T1T2T3 the right-moving phases reproduce W's phase
  exactly, under every element. For T2T2T2 there is a mismatch e^{i(β3 − β2)}.
- **Why the mismatch is not a selection rule.** For g itself it is 120° − 180° = −60°. Yet g acts
  trivially on every physical state, so g-invariance of physical couplings forces the left-moving
  ground-state phases to cancel it. In this asymmetric orbifold (6A on the left, Z6-II on the
  right) the symmetric-orbifold "H-momentum rule" therefore does **not** hold for the right-movers
  alone.
- **What is needed.** The R-charges of the fields need the left-moving twisted-vacuum phases of
  each σ, i.e. the cocycle lift. That is the same missing input as χ in §3.3.

### 3.5 Comparison with the eclectic-flavour literature (`literature` for the papers, `heuristic` for the comparison)

**The papers.**
- H. P. Nilles, S. Ramos-Sánchez, P. K. S. Vaudrevange, *Eclectic flavor groups*, JHEP 02 (2020)
  045, arXiv:2001.01736.
- Same authors, *Lessons from eclectic flavor symmetries*, Nucl. Phys. B 957 (2020) 115098,
  arXiv:2004.05200.
- A. Baur, H. P. Nilles, A. Trautner, P. K. S. Vaudrevange, *Unification of flavor, CP, and
  modular symmetries*, Phys. Lett. B 795 (2019) 7, arXiv:1901.03251.
- The symmetric Z3 orbifold's Δ(54): hep-ph/0611020 (part 8).

**What they find** in the symmetric T²/Z3 orbifold, as we recall it: the twisted fields carry:
- a traditional flavour group Δ(54), which commutes with SUSY;
- a finite modular group T′ ≅ SL(2, 3). Its T-generator acts on the three twisted fields by a
  diagonal matrix of quadratic phases (a Weil representation), and its S² acts as the ℤ2 of
  Δ(54);
- a discrete R-symmetry and CP.

They combine all of these into one "eclectic" group.

**Here.**
- The family labels M₁ = (ℤ/3)² also carry SL(2, 3) = Sp(2, 𝔽₃) (part 6's Heisenberg/Weil
  structure). The model's lattice symmetries realise the subgroup {±1} × ⟨T⟩ ≅ ℤ6 (part 9).
- Our shear **is** the T-type transvection, and our D = diag(1, 1, ω) is the corresponding Weil
  matrix.
- The asymmetric model has no torus modulus, so the shear is linearly realised. It is an ordinary
  flavour symmetry (it commutes with SUSY and is purely left-moving).
- The ±1 (the analogue of S²) is the part that is R-type.

So the same pieces appear with the R-type role moved from T to S². We have not checked the papers'
group orders and R-charges against this model, and we quote no group order from them.

## 4. Next steps

1. **Cocycle lift.** Compute the phases of σ_S and σ_− on the twisted ground states, from the
   lattice cocycle ε(λ, μ) and the left-moving twist fields. This fixes:
   - χ in §3.3: which of singlet and doublet survives;
   - the field R-charges in §3.4.

   It is the single most informative computation left in the physics line.
2. **Lean, number-field finite штука.** State `finite_shtuka_mod` for 𝓞_K with norms N𝔭^a, and
   connect it to Mathlib's `SiegelsLemma` and Minkowski convex-body theorem.
3. **Lean, Mason–Stothers as a `one_star`.** A polynomial version: rank lost under d/dt is at
   most the degree of the Wronskian. It would make §2.2 a theorem.
4. **The accidental equality.** Why do the H₀ orbit and the 6-orbit of T1T1T4 have the same
   minimal action? Look for a symmetry of the instanton action (an isometry of the weighted form
   Σ_d A_d|E_d v|²₊) that is not in C.

## Reproduction

```bash
PY=local/.venv/bin/python
nice -n 10 $PY math-tools/delta81_couplings.py                               # §3 (~80 s, cypari2)
STRINGS4D_SLOW=1 nice -n 10 $PY -m pytest tests/test_math_part10.py -q      # 8 tests (~85 s)
cd lean && lake build FourDStrings.Math.FiniteShtuka                         # §1
```
