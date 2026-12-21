# The one definition, part 8: Yukawa classes in the Leech model, lower-rank `star`, and the synthesis

**Status:** mixed, every claim labelled (`AGENTS.md` §4).
- §1 (Yukawa couplings): the lattice data are `numerical`. They use the exact class-1728 lattice
  and an exact LLL-reduced Gram matrix. Short vectors are enumerated in floating point, tolerance
  1e-9. The script is `math-tools/yukawa_leech.py`.
  - That these numbers are the classical instanton actions of the couplings is `heuristic`. The
    formula is standard for symmetric orbifolds; here we apply it to an asymmetric one (§1.2).
  - The Δ(54) search is exact, but it covers only a restricted family of symmetries (§1.5).
- §2 (lower-rank `star`): `formal`, in `lean/FourDStrings/Math/LowRankStar.lean`. There is no
  `sorry`; the axioms are propext, Classical.choice and Quot.sound. `lake build` of `lean/` passes
  (18 449 jobs).
- §3: the synthesis lives in its own note, [absolute-shtuka.md](absolute-shtuka.md).
- We built nothing in `math/alpoge-arithmetic` or `math/grh-lean`.

**Authors:** opus-5.5-high (subagent)   **Issue:** #191   **Date:** 2026-12-15
**Follows:** [part 1](the-one-definition.md), [part 2](one-definition-construction.md),
[part 3](one-definition-part3.md), [part 4](one-definition-part4.md),
[part 5](one-definition-part5.md), [part 6](one-definition-part6.md),
[part 7](one-definition-part7.md).

## 0. In plain words

1. **Where the size of a Yukawa coupling comes from** (`heuristic`).
   - **Couplings need a worldsheet "triangle".** A coupling of three twisted strings is the
     amplitude for three strings, each stuck at a fixed point of the twist, to join. The string
     sweeps a triangle between the three fixed points.
     - The angles of the triangle are set by the twists.
     - The amplitude falls like e^{−S}, where S is proportional to the area of the triangle.
     - "Same fixed point" couplings have area 0 and are of order 1.
     - "Different fixed points" couplings are exponentially small.

     This is the standard mechanism for mass hierarchies in orbifolds.
   - **Three kinds of plane.** In our model the twist g rotates the internal space in three kinds
     of plane:
     - by a half turn (eigenvalue −1);
     - by a third of a turn (eigenvalue ω = e^{2πi/3});
     - by a sixth of a turn (e^{iπ/3}).

     For each coupling and each kind of plane the three twisted fields fix three angles. Three
     things can then happen:
     - **a real triangle**: exponential suppression;
     - **a squashed triangle with no area**: no suppression;
     - **a forbidden triangle**: a strict selection rule.
2. **The three couplings of part 7** (`heuristic` reading of `numerical` data).
   - **T1·T2·T3, the "equal masses" coupling.** In the ω-planes, which carry the three families,
     it is a *selection rule*: the two family labels must match. That is exactly the "one entry
     per row and column" matrix that Δ(27) forced in part 7. No other plane suppresses it.
     - So the 9 family entries, the 228 charge triples and all three masses have **the same size,
       of order 1**.
     - Nothing classical breaks the degeneracy.
   - **T1·T1·T4, the "3 couplings out of 27" coupling.** In the ω-planes the triangle is
     equilateral, exactly as in the classic Z3 orbifold. We computed the smallest triangle for each
     of the 9 classes of family labels:
     - same label: area 0, coupling of order 1;
     - **any different label: the smallest action is S = π√3 ≈ 5.44, so e^{−S} ≈ 4·10⁻³.**
       - On 2 of the 8 classes the cheapest triangle lies entirely in the right-moving A2 plane,
         the "geometric" plane of the Z6-II twist (3 triangles each).
       - On the other 6 it is a mixed left/right triangle (12 each).
   - **What that would mean for masses** (`idea to check`). Suppose the T4 triplet gets a vacuum
     value along one family direction. The mass matrix then has one entry of order 1 and two of
     order 10⁻². That is **one heavy family and two light ones**, the pattern of the real quarks.
     It is a classical estimate only: the full sums do not converge in our truncation (§1.4).
   - **T2·T2·T2**: the same picture with two equilateral planes. The off-line classes cost
     S = 5π√3/3 ≈ 9.07, so e^{−S} ≈ 10⁻⁴.
3. **Δ(54)? Not from the obvious candidates** (exact, restricted search).
   - Δ(54) needs a mirror symmetry of the lattice that reverses the family labels (m ↦ −m) and
     fixes everything else.
   - The candidates have the form "isometry τ of the gauge lattice I glued to ±g^j on the rest".
     The gauge lattice is I = A2(2)³, with 10 368 isometries.
   - Only τ = −1 reverses the glue, and it turns the chiral shift h into −h. Since h has order 3,
     −h ≠ h.
   - So **no Δ(54) in this family**. This differs from the symmetric Z3 orbifold of
     hep-ph/0611020. There the reflection of the torus commutes with the gauge shift because the
     shift lives in E8 × E8, away from the torus.
   - The classical areas *are* symmetric under m ↦ −m (a triangle and its mirror have the same
     area). So the hierarchy of §2 is Δ(54)-symmetric **at the classical level only**.
   - The mirror −1 acts on the whole model as a CP-type map, sending h to −h (`heuristic`). It
     fits the known link between Δ(54) outer automorphisms and CP in string models, for which we
     have no verified reference (§1.5).
4. **Lean: `star` now holds for integer matrices of any rank** (`formal`).
   - When the rank r is smaller than the number of rows, pick any r rows and r columns whose
     r × r minor is nonzero.
   - Then there is a transport plan carrying mass 1 on exactly those rows and those columns such
     that Σ_ℓ log ℓ·(r − rank mod ℓ) ≤ Σ w log|v| − Σ w log w.
   - Mixing several such choices with convex weights also works, which gives partial row masses.
   - This closes the last open case of part 6 (`star_lowrank`).
5. **The synthesis** is in [absolute-shtuka.md](absolute-shtuka.md). Its one-line version:
   *before = an integer object; after = its reductions at every prime; what is lost at a prime ℓ
   costs log ℓ; the total cost is paid by a size that is a Gaussian (entropy/theta) quantity.*
   This part adds one more instance: the family labels are the "lost" mod-3 data, and the
   Yukawa sizes are Gaussian (theta) weights over them.

## 1. Yukawa couplings in the class-1728 Leech model (task 1)

Model: `strings4d.z6ii_chirality.model(1728)`.
- Γ is even unimodular of signature (22, 6), and g = 6A ⊕ Z6-II.
- I = Γ^g = **A2(2)³**: the LLL-reduced Gram is block-diagonal with blocks [[4, −2], [−2, 4]],
  det 1728.
- The chiral shift is h = a·b₁/6 with a = (0, 1, 1, 0, 0, 2), as in part 7.

Script: `math-tools/yukawa_leech.py` (≈ 50 s); tests: `tests/test_math_part8.py`.

### 1.1 Eigen-planes of the moving lattice (`numerical`, exact)

g has minimal polynomial Φ1 Φ2 Φ3 Φ6 on Γ ⊗ ℚ. The CRT projectors E_d = e_d(g) are rational
polynomials in g. They split the moving space N₁ ⊗ ℝ (dimension 22) as:

| plane type | eigenvalues of g | real dim (left + right) | torsion of 1 − g |
|---|---|---|---|
| Φ2 | −1 | 6 (4 + 2) | 2 |
| Φ3 | ω, ω² | 10 (8 + 2) | 3 (\|1 − ω\|² = 3) |
| Φ6 | e^{±iπ/3} | 6 (4 + 2) | none (\|1 − e^{iπ/3}\| = 1) |

So the 3-torsion of M₁ = N₁/(1 − g)N₁* = (ℤ/3)², which labels the three families, comes from the
Φ3 planes. This is the lattice reason why the families "live" in the ω-planes.

### 1.2 Angles and areas (`heuristic` formula, exact arithmetic)

For fields of sectors g^{k₁}, g^{k₂}, g^{k₃} (Σk ≡ 0 mod 6), a plane of type d sees the angles
θ_r = k_r/d mod 1. If they sum to 2 we replace them by 1 − θ_r.
- **The action.** If they sum to 1, the classical solution is a triangle with angles πθ_r. A
  connecting vector v between the first two vertices gives
  S = 2π·A(θ)·|v|²₊, with A = sin πθ₁ sin πθ₂/(2 sin πθ₃).
- **The norm.** |v|²₊ = p_L² + p_R² is the majorant norm. We use α' = 2, which matches the modulus
  picture S = π Im τ |v|²₊ with Im τ = √3/2 for Z3.
- **References** for the symmetric case: L. Dixon, D. Friedan, E. Martinec, S. Shenker,
  Nucl. Phys. B282 (1987) 13; S. Hamidi, C. Vafa, Nucl. Phys. B279 (1987) 465;
  J. A. Casas, F. Gómez, C. Muñoz, Int. J. Mod. Phys. A8 (1993) 455 (hep-th/9110060).
- **Degenerate cases.**
  - θ₃ = 0: the third field does not twist the plane, so the first two labels must agree there
    (v = 0 in that plane).
  - θ₁ = 0 or θ₂ = 0: the triangle is squashed, with area 0 and no suppression.

| coupling | Φ2 plane | Φ3 plane (families) | Φ6 plane |
|---|---|---|---|
| T1 T1 T4 | (½, ½, 0): **rule** v = 0 | (⅓, ⅓, ⅓): equilateral, A = √3/4 | (⅙, ⅙, ⅔): A = √3/12 |
| T1 T2 T3 | (½, 0, ½): area 0 | (⅓, ⅔, 0): **rule** v = 0 | (⅙, ⅓, ½): A = √3/8 |
| T2 T2 T2 | (0, 0, 0): rule | (⅓, ⅓, ⅓): A = √3/4 | (⅓, ⅓, ⅓): A = √3/4 |

**Asymmetric caveat** (`heuristic`).
- **No positions.** The Φ3 plane is 8 left + 2 right dimensions. A Narain lattice of signature
  (8, 2) has no rank-5 isotropic ("winding", "position") sublattice. So there is no canonical
  "fixed-point position" basis.
- **What we computed.** The Narain-covariant majorant action on each class of M₁ (and M₂).
- **Where this over-counts.** In a symmetric orbifold the momentum classes become phases after
  Poisson resummation, so this weighting over-counts suppression there.
- **What it is.** The numbers below are the classical actions of the shortest connecting vectors
  in each class, not finished couplings. The quantum prefactor (the twist-field normalisation) is
  not computed.

### 1.3 T1 T2 T3: a selection rule and no suppression (`heuristic`)

- **The Φ3 rule.** In the Φ3 plane, g³ acts trivially (ω³ = 1), so θ₃ = 0. The connecting vector
  must vanish there: the g- and g²-labels must match in the plane that carries all the 3-torsion.
  This is the monomial structure Y_ij = y·δ_{j,i+a}·ω^{bi} of part 7, now obtained geometrically.
- **No suppression.** The Φ6 plane has no torsion, so v = 0 is allowed there, and the Φ2 plane has
  area 0.
- **Consequence.** |y| is of order 1 and has the same size on the 9 entries and on all 228 charge
  triples (the gauge momenta lie in I, orthogonal to the moving planes, so they do not enter S).
  The three families from T1T2T3 are **degenerate and unsuppressed**.

### 1.4 T1 T1 T4 and T2 T2 T2: class minima (`numerical`)

Connecting lattice:
- T1T1T4: {v ∈ N₁ : E₂v = 0}, rank 16;
- T2T2T2: N₂ (Φ2 is not moving for g²), rank 16.

For each class of M_k the script gives the smallest Q = S/(2π·√3/4) and the number of shortest
vectors, with the left/right norms of the shortest vectors in each plane.

| coupling | classes | Q_min | S_min | e^{−S} | # shortest | where the shortest vector lives |
|---|---|---|---|---|---|---|
| T1T1T4 | 0 | 0 | 0 | 1 | 1 | — |
| | 2 (a line H₀ minus 0) | 2 | π√3 ≈ 5.441 | 4.33·10⁻³ | 3 each | Φ3, purely right-moving (norm 2): the roots of the right-moving A2 |
| | 6 (the rest) | 2 | π√3 | 4.33·10⁻³ | 12 each | Φ3 (⅔ left, ⅔ right) + Φ6 (2 left) |
| T2T2T2 | 0 | 0 | 0 | 1 | 1 | — |
| | 2 (the line H₀) | 2 | π√3 | 4.33·10⁻³ | 3 each | right-moving A2 roots |
| | 6 (the rest) | 10/3 | 5π√3/3 ≈ 9.069 | 1.15·10⁻⁴ | 81 each | Φ3 (5/3 left, ⅔ right) + Φ6 (1 left) |

**Observations.**
- **The line H₀.** The distinguished line H₀ ⊂ M_k is the image of the right-moving A2(−1) ⊂ Γ,
  the ω-plane of the Z6-II right twist (A2 Coxeter element). In a *symmetric* Z3 orbifold this
  plane alone would give the three geometric fixed points and the familiar equilateral
  instantons. The left-moving 6A part adds the other six classes.
- **The values.**
  - T1T1T4: every nonzero class costs the same minimal action π√3.
  - T2T2T2: the classes off H₀ cost 5/3 times more.
- **Theta sums are not converged.** The partial sums Θ_m = Σ e^{−S} up to Q ≤ 4 change by a factor
  of about 2.5 between Q ≤ 3 and Q ≤ 4 for T1T1T4. The cheap Φ6 plane (A = √3/12) contributes very
  many vectors. So we quote only minima and multiplicities. A converged sum needs a Poisson
  resummation in the Φ6 directions.
- **Mass pattern** (`idea to check`).
  - **The matrix.** Give the T4 triplet a vacuum value along one family. Then
    M_ij = Y_{ij l} has one nonzero entry per row, from the three Δ(27) orbits: same-label (order
    1) and two different-label (≈ 3–12 × 4·10⁻³ at leading order).
  - **The pattern.** One heavy and two light, nearly degenerate families. The light pair is
    exactly degenerate if the m ↦ −m symmetry of the classical data holds in the full theory.
  - **Caveat.** Which classes are "same" and "different" depends on the basis. We assumed the
    natural basis, the one diagonal along H₀.

### 1.5 Δ(27) → Δ(54)? (`numerical`, restricted search)

**The candidates.** Δ(54) = Δ(27) ⋊ ℤ2, where the ℤ2 inverts both generators, so it acts on M₁ as
−1. Take σ = τ ⊕ εg^j on I ⊕ N₁, with τ ∈ O(I) and ε = ±1.
- σ commutes with g, and it acts on M₁ as ε, because g is trivial on M₁.
- σ preserves Γ iff τ acts on I*/I as ε. This is because the glue Γ/(I ⊕ N₁) is a g-equivariant
  isomorphism of discriminant groups, and g fixes I.
- σ is a symmetry of the orbifold iff, in addition, τh ≡ h mod I*.

**The result** (`delta54_search`, all 10 368 elements of O(I) = (D₁₂)³ ⋊ S₃):

| condition | number of τ |
|---|---|
| τ acts as +1 on I*/I | 1 (τ = 1) |
| τ acts as −1 on I*/I | 1 (τ = −1) |
| τh ≡ h mod I* | 1296 |
| −1 on I*/I **and** fixes h | **0** |

h has order 3 modulo I*, so −h ≢ h (`shift_order`). So **no σ of this form gives Δ(54)**.

**What is not searched.**
- **Larger symmetries.** σ acting on N₁ by a non-trivial element of the centraliser of g in
  O(L_mov) × O(N), not a power of g.
- **Why it is finite.** σ must preserve the left/right split, so the group is finite. Computing
  it needs the centraliser of 6A on the rank-16 left moving lattice, which we did not do.

**Comparison with hep-ph/0611020** (T. Kobayashi, H. P. Nilles, F. Plöger, S. Raby, M. Ratz,
Nucl. Phys. B768 (2007) 135). In the symmetric Z3 orbifold the permutation ℤ2 is a reflection of
the torus. It commutes with the gauge embedding because the shift V lives in E8 × E8, orthogonal to
the torus. Here the shift lives in I, which is glued to the moving lattice. The only sign flip
that respects the glue is the global −1, and that one also flips h.

**What −1 is instead** (`heuristic`). The global −1 maps the model with shift h to the model with
−h, its CP conjugate (−1 composed with charge conjugation). This matches the general expectation
that the extra ℤ2 of Δ(54) behaves as a CP-type outer automorphism in string models. We do not give
a reference for that statement; it needs a literature check.

**What survives.** The classical instanton data are exactly symmetric under m ↦ −m on every
M_k. That follows from S(−v) = S(v), and the table confirms it: classes come in ± pairs with equal
minima and counts.

## 2. Lower-rank `star` in Lean (task 2)

File `lean/FourDStrings/Math/LowRankStar.lean`, imported in `lean/FourDStrings.lean`.

| theorem | statement |
|---|---|
| `rank_submatrix_le` | over any field, rank (M.submatrix f e) ≤ rank M (f, e injective) |
| `lcorank_le_corank_minor` | r − rank_{𝔽ℓ} v ≤ corank of the r × r minor v_{f,e} |
| `primeSideR_le_minor` | Σ_{ℓ∈P} log ℓ·(r − rank_{𝔽ℓ} v) ≤ Σ_{ℓ ∣ det v_{f,e}} log ℓ·corank_ℓ(v_{f,e}) |
| `star_lowrank_basis` | for det v_{f,e} ≠ 0: there is a plan w ≥ 0 with row masses 1_{range f}, column masses 1_{range e}, support in {v ≠ 0}, and Σ_{ℓ∈P} log ℓ·(r − rank_{𝔽ℓ} v) ≤ Σ (w log\|v\| − w log w) |
| `star_lowrank` | the same for any convex combination of such (f_t, e_t): row masses Σ λ_t 1_{range f_t}, column masses Σ λ_t 1_{range e_t} |
| `lcorank_self_eq_rcorank` | with r = ρ the left side is part 6's (full row rank) |

**How the proof goes.**
- **The minor.** Reduce to the square minor; selecting rows and columns is multiplication by 0/1
  matrices on both sides.
- **The square case.** Apply `alpoge_star_square` (part 5) to the minor. Extend its plan by zero
  to the other rows and columns.
- **Mixing.** Mix plans with Jensen (−x log x is concave), as in part 6.

**What is not proved here.** Every integer matrix of rank r has a nonzero r × r minor. That is
standard linear algebra (`literature`) and is not formalised, so `star_lowrank` takes the
nonsingular minors as hypotheses. With r = rank_ℚ v, the left side is Alpöge's J − Δ_ℓ.

## 3. Synthesis (task 3)

See [absolute-shtuka.md](absolute-shtuka.md). The plain-words section of `math/README.md` is
updated to match it.

## 4. Next steps

1. **Yukawa**
   - Converge the theta sums: Poisson-resum the cheap Φ6 directions.
   - Compute the quantum prefactor (twist-field normalisation) for (⅓, ⅓, ⅓) and (⅙, ⅙, ⅔).
   - Fix the "position" basis from the full four-point function.
2. **Δ(54)**: compute the centraliser of 6A on the rank-16 left moving lattice, then search the
   full left/right-preserving centraliser of g for an element acting as −1 on M₁ and fixing h.
3. **Lean**: formalise "rank r ⇒ a nonsingular r × r minor exists", which removes the hypothesis
   of `star_lowrank`.
4. **HN**: the det 5–9 cases of part 7 §3.4.

## Reproduction

```bash
PY=local/.venv/bin/python
nice -n 10 $PY math-tools/yukawa_leech.py                                 # §1 (~50 s)
STRINGS4D_SLOW=1 nice -n 10 $PY -m pytest tests/test_math_part8.py -q     # 6 tests (~40 s)
cd lean && lake build FourDStrings.Math.LowRankStar                       # §2
```
