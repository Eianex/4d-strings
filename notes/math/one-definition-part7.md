# The one definition, part 7: Δ(27) in the Leech model, the g³ phases, and det 4 at the HN ranks

**Status:** mixed, every claim labelled (`AGENTS.md` §4).
- §1 (Δ(27)): the lattice statements are `numerical` (exact rational arithmetic,
  `math-tools/delta27_flavour.py`). That they define a symmetry of the orbifold *theory* is
  `heuristic` (a Schur-lemma argument, §1.3). The selection rules are `numerical` (group theory).
- §2 (g³ phases): `numerical` (modular traces, complex floating point, tolerance 1e-6,
  `math-tools/g3_phases.py`), plus a `literature` group-theory explanation.
- §3 (HN, det 4): `literature` facts (discriminant forms, Niemeier lattices, root subsystems),
  exact enumeration of their consequences (`math-tools/hn_det4.py`), and one exact lattice search.
- No Lean this time (task 4 not reached). We built nothing in `math/alpoge-arithmetic` or
  `math/grh-lean`.

**Authors:** opus-5.5-high (subagent)   **Issue:** #191   **Date:** 2026-12-15
**Follows:** [part 1](the-one-definition.md), [part 2](one-definition-construction.md),
[part 3](one-definition-part3.md), [part 4](one-definition-part4.md),
[part 5](one-definition-part5.md), [part 6](one-definition-part6.md).

## 0. In plain words

1. **Δ(27) is a symmetry of the 3-family Leech model** (lattice part `numerical`; the step "it is
   a symmetry of the full theory" is `heuristic`).
   - **The operators.** The parent string theory can be shifted by any constant vector μ of the
     internal torus. That is a "translation" T_μ, and it multiplies a state of momentum p by
     e^{2πi μ·p}. It survives the orbifold when it commutes with the twist g, i.e. when
     (1 − g)μ is a lattice vector.
   - **What they form.** The surviving translations make a finite group of order 2⁶·3⁵. On the
     three g-sector families its 3-part acts as two 3×3 matrices:
     - a cyclic **shift** e₁ → e₂ → e₃ → e₁;
     - a **phase** diag(1, ω, ω²), with ω = e^{2πi/3}.

     These two do not commute; they commute up to ω. Together they generate the group of order
     27 that model builders call Δ(27).
   - **The checks.**
     - The translations commute with the shift and with the orbifold projection in every sector.
     - They commute with the gauge group U(1)⁶ and with supersymmetry.
     - Their **centre**, the phase ω, is the sector number mod 3. That is an exact symmetry of any
       orbifold, so the group closes consistently on every coupling.
     - The rest of the translation group acts on all massless states as a gauge rotation times a
       sector phase. So **Δ(27) is the only new flavour symmetry** from translations.
   - **What it does to Yukawa couplings.** Read each sector's states as Δ(27) multiplets: the three
     g-families are a triplet **3**, the g² sector gives triplets **3̄**, and the g³ states are
     singlets.
     - A coupling T1·T1·T4 (g, g, g⁴) or T2·T2·T2 keeps **3 independent couplings out of 27** family
       combinations.
     - A coupling T1·T2·T3 keeps **1 out of 9**. Its family matrix has one non-zero entry per row
       and column, all of the same size.
     - So, **while Δ(27) is unbroken, the three families have equal masses.** A hierarchy needs
       fields that are triplets of Δ(27) to get vacuum values.
   - **Literature.** This is the asymmetric-orbifold version of the Δ(54) found in the symmetric Z3
     orbifold by Kobayashi, Nilles, Plöger, Raby and Ratz (hep-ph/0611020). There the
     "space-group selection rule" plays the role of our translations.
2. **The two g³ ground states carry two different phases** (`numerical`, exact pattern).
   - On every one of the 72 massless g³ fibres over a charged g-fixed momentum, the modular traces
     give eigenvalues ζ·ω and ζ·ω², with ζ a cube root of unity. They are never equal.
   - A closed formula fits all 72 fibres: ζ = exp 2πi(½ − 2h·p − r·v).
   - So in each fibre exactly one state survives the projection, or none. This confirms the
     `heuristic` of part 6.
   - **Why.** The two states carry the quaternion group Q8. The twist g acts as an element of order
     3 of SL(2, 3), the binary tetrahedral group, whose 2-dimensional representation has
     eigenvalues {ω, ω²}.
3. **Determinant 4 is excluded at every open HN rank** (`literature` + exact enumeration + one
   exact search). Twelve more ranks are now settled.
   - **The method.** A det-4 even lattice F can be glued to D_{24−r} (or to A1 ⊕ E7) to make a
     Niemeier lattice. So F must contain all the root components of that Niemeier lattice that the
     partner does not touch. Then three checks:
     - those roots must fit inside the gauge roots of I;
     - when they do, the saturation inside I has determinant ≥ 16 (or ≥ 27), not 4;
     - one case (rank 15 of E7³) needs an explicit search of the 49 896 norm-4 vectors of I. It
       finds nothing.
   - **Settled ranks.**
     - E8 E7 D6: 19.
     - E7³: 15, 16, 17, 18.
     - E8 E6 E6: 16, 17, 18.
     - E6 D5 A4 A4: 13, 14, 15.
   - **Still open:** the ranks that need det 5–9 excluded (table in §3.4). No sublattice that
     destabilises I was found, so there is **no new polygon vertex**.

## 1. Δ(27) in the class-1728 Leech model (task 1)

Model: `strings4d.z6ii_chirality.model(1728)`. Γ is the even unimodular Narain lattice (signature
(22, 6), Gram G in the basis `coords`), and g = 6A ⊕ Z6-II. The chiral shift is
h = a·b/6 ∈ I ⊗ ℝ with a = (0, 1, 1, 0, 0, 2) (the first non-trivial coset of `shift_cosets`), and
I = Γ^g. N_k is the g^k-moving lattice. Script: `math-tools/delta27_flavour.py` (≈ 25 s).

### 1.1 The translation group

T_μ acts on untwisted states by e^{2πi μ·p}.
- It commutes with g' = g·e^{2πi h·p} iff (1 − g)μ ∈ Γ (translations commute with the shift).
- For μ in the moving space this means (1 − g)μ ∈ N₁.
- T_μ is trivial on the untwisted sector iff μ ∈ N₁.

So the group is Q = (1 − g)⁻¹N₁/N₁ ≅ N₁/(1 − g)N₁, of order det′(1 − g) = 15552.

| quantity | value (exact) |
|---|---|
| Smith invariants of 1 − g on N₁ | 2, 6, 6, 6, 6, 6: Q ≅ ℤ/2 × (ℤ/6)⁵, Q₃ = (ℤ/3)⁵, Q₂ = (ℤ/2)⁶ |
| image of Q₃ on the g-sector ground states (χ₁) | rank 2 = all of M₁ = (ℤ/3)² |
| image of Q₃ on the g²-sector ground states (χ₂) | rank 2 = all of M₂ = (ℤ/3)², same kernel K₃ (joint rank 2) |
| image on the g³-sector ground states (χ₃) | 0 (also for Q₂) |
| commutator on the g^k sector | ω_k(μ, ν) = ⟨μ, (g^k − g⁻ᵏ)ν⟩ = k·ω₁(μ, ν) mod 1, values 0, ⅓, ⅔ |
| ω₁ on Q₃/K₃ | nondegenerate (rank 2 mod 3) |

**How T_μ acts on twisted ground states.** The untwisted zero modes e^λ act on the D_k-dimensional
ground-state space through the Heisenberg group of M_k = N_k/(1 − g^k)N_k*. T_μ must satisfy
T_μ e^λ T_μ⁻¹ = e^{2πi μ·λ} e^λ. By Schur, T_μ is fixed up to a scalar: it is the Heisenberg element
whose character is λ ↦ μ·λ.
- **The kernel K₃.** K₃ = ker χ₁ acts on the g- and g²-sector ground states as scalars.
- **Why χ₃ = 0.** The character on N₃ is g-invariant, since μ·g⁻¹λ = gμ·λ ≡ μ·λ. But g fixes only 0
  on M₃ (part 6). So it is trivial.

**The commutator identity.** Put ν = (g − 1)μ′ ∈ Γ. Then ⟨μ, g^{±j}ν⟩ ≡ ⟨μ, ν⟩ mod 1, because
g^{∓j}μ − μ ∈ Γ. Summing over j gives ω_k = 2k⟨μ, (g − 1)μ′⟩ = k·ω₁. The script checks it on all
pairs of generators.

### 1.2 The flavour group on the massless spectrum

The 3-part Q₃/K₃ ≅ (ℤ/3)² acts on the three g-families (D₁ = 3) as X: e_i → e_{i+1} and
Z: e_i → ω^i e_i (in a suitable basis). These satisfy ZX = ωXZ. The group they generate is the
Heisenberg group of order 27, **Δ(27)**. Its centre acts on the g^k sector as ω^k (from ω_k = k ω₁).
That is the ℤ3 inside the ℤ6 sector grading, an exact symmetry of every orbifold.

**The other translations** (K₃ and Q₂, 9 generators):
- **Lifting the momenta.** T_μ acts on a twisted state of momentum p by e^{2πi μ·λ}, with λ ∈ Γ any
  lift of p minus the shift. Because μ ∈ K₃ pairs integrally with N_k, the phase does not depend
  on the lift.
- **Result** (`kernel_is_gauge`, exact). For each of the 9 generators there is a gauge rotation
  ν ∈ I ⊗ (1/ℓ)ℤ and sector constants c_k = k·c₁ with μ·λ ≡ ν·p + c_k on every massless state of
  the sectors g⁻¹, g⁻², g⁻³ (85 + 27 momenta). So on the massless spectrum they are gauge × sector
  grading: they add no selection rule.
- **Cross-check.** Among the gauge-invariant momentum triples (48 of type T1T1T4, 228 of type
  T1T2T3, 16 of type T2T2T2), all also conserve these phases (`coupling_census`).

### 1.3 Is it a symmetry of the orbifold theory? (`heuristic`, argued, not computed)

1. **Commutes with the shift and with g in the parent theory.** This is exact: μ ⊥ h, and
   (1 − g)μ ∈ Γ.
2. **Commutes with the projection in every twisted sector.** In the g^k sector, U_g T_μ U_g⁻¹ has
   the same character as T_μ, since gμ ≡ μ mod Γ. So it equals s_k(μ)·T_μ, with s_k a character of
   Q₃, valued in cube roots of unity. Also U_g^k ∝ e^{2πi(L₀ − L̄₀)} on the g^k sector, and T_μ
   commutes with it. So s_k^k = 1. This gives s_k = 1 for k = 1, 2, 4, 5.
3. **The g³ sector.** At the g-fixed momentum p = 3h, T_μ is a scalar on the ground states
   (χ₃ = 0), so s₃ = 1.
4. **Gauge group and supersymmetry.** T_μ commutes with U(1)⁶ (that is T_ν, ν ∈ I ⊗ ℝ) and with
   the right-moving supercurrent ψ·∂X (no momentum). So it commutes with N = 1 supersymmetry.

What is not computed: the full OPE coefficients. A residual sector-dependent phase is possible,
but it is a power of the sector grading, which already holds in every coupling.

### 1.4 Selection rules for Yukawa couplings (`numerical`, group theory)

**Δ(27) content of the left-chiral superfields:**

| sector | content |
|---|---|
| T1 (g) | 27 charges × **3** (centre ω) |
| T2 (g²) | at each momentum, a **3̄** (centre ω²) |
| T4 (g⁴) | **3** |
| T3 (g³) | singlets 1_{(a,b)} (a character of (ℤ/3)², from the momentum lift) |
| untwisted | singlets (neutral) |
| T5 | none: the g sector is purely left-handed |

Allowed trilinears have Σk ≡ 0 mod 6. For them (`invariant_count`, `invariant_cubic_couplings`):

| coupling | Δ(27) invariants | family structure |
|---|---|---|
| T1 T1 T4 (3·3·3) | 3 | Y_{ijl} ≠ 0 only if i + j + l ≡ c mod 3 (9 of 27 entries), and constant along the cyclic shift: 3 independent couplings |
| T2 T2 T2 (3̄·3̄·3̄) | 3 | the same pattern |
| T1 T2 T3 (3·3̄·1) | 1 | Y_{ij} = y·δ_{j, i+a}·ω^{b i}: one entry per row and column, all of size \|y\| |
| T2 T4 U, T3 T3 U | 1 when the characters match | |

**Physics reading** (`heuristic`):
- With Δ(27) unbroken, a T1T2T3 Yukawa gives three families of **equal mass**. Mass hierarchies
  need Δ(27)-breaking vacuum values, for example of the T4 triplets in T1T1T4.
- This is the standard behaviour of Δ(27) flavour models; see the review by Ishimori, Kobayashi,
  Ohki, Shimizu, Okada and Tanimoto (arXiv:1003.3552).
- Δ(27) from magnetised/intersecting branes: Abe, Choi, Kobayashi, Ohki (arXiv:0904.2631).
- In the symmetric Z3 orbifold the same Heisenberg group, extended by a permutation, gives Δ(54)
  (hep-ph/0611020). We did not look for the extra ℤ2 here, i.e. an automorphism of Γ that commutes
  with g′ and acts as −1 on M₁.

## 2. The two g³ ground-state phases (task 2)

Script: `math-tools/g3_phases.py` (≈ 3 min). It uses `strings4d.z6ii_anomaly.sector_traces` for
the sector g⁻³, with y = 1, 2; the traces count states, with the fermion sign removed.

**Lattice side** (part 6 §3.3 and `literature`):
- M₃ = (ℤ/2)², and g acts on it with order 3, fixing only 0.
- The Heisenberg group of M₃ is extraspecial of order 8. g acts on it by an automorphism of
  order 3. Aut(D8) ≅ D8 has no element of order 3, so the group is **Q8**.
- ⟨Q8, g⟩ acts on V₃ (dim 2) through SL(2, 3) = Q8 ⋊ ℤ3, the binary tetrahedral group. Its
  2-dimensional representations are 2, 2′ and 2″ = 2 ⊗ (1, 1′, 1″).
- Every element of order 3 in them has eigenvalues ζ·{ω, ω²}, with ζ a cube root of unity
  (trace −ζ) (`literature`: the character table of SL(2, 3); Isaacs, *Character Theory of Finite
  Groups*).
- **Prediction:** on each fibre, Tr g = −ζ and Tr g² = −ζ².

**Modular side** (`numerical`):
- There are 72 massless fibres (q, r) over the 18 charged g-fixed momenta (4 R ground states r
  each). Each fibre has dimension 2 (= D₃, no left oscillator).
- |Tr g| = 1 on all of them.
- Solving the Newton identities for the two eigenvalues gives cube roots of unity, always
  distinct:

  | eigenvalue pair | fibres | states that survive the projection |
  |---|---|---|
  | {ω, ω²} | 36 | 0 |
  | {1, ω} | 18 | 1 |
  | {1, ω²} | 18 | 1 |

- **The overall phase.** ζ = exp 2πi(½ − 2h·p − r·v) reproduces Tr g and Tr g² on **all 72**
  fibres, with h·p = Σ aᵢqᵢ/6 and v = (0, 1/6, 1/3, −1/2):
  - ½ is the sign of the R ground state;
  - −r·v is the right-moving phase;
  - −2h·p is the shift phase in the g⁻³ convention.

**Conclusion.** The part 6 `heuristic` "|Tr g| = 1, the two g³ states carry different g-phases"
is now `numerical`, with the explicit eigenvalues. The "standard lift" is the determinant-1 lift of
order 3; in it the two ground states have g-eigenvalues ω and ω². The rest of the phase is
momentum, shift and right-moving.

Q8 itself is **not** a symmetry: its elements are translations that do not commute with g. So this
is not a T′ (= SL(2, 3)) flavour symmetry, only the shape of g's action.

## 3. Determinant 4 at the open HN ranks (task 3)

Script: `math-tools/hn_det4.py` (instant; `--e7` adds the 1-minute search of §3.3).

### 3.1 Forms and partners (`literature`)

Let F be even, of rank r and det 4.
- **r odd.** F*/F = ℤ/4 with q = a/8, a odd. Milgram: r ≡ a (mod 8).
- **r even.** F*/F = (ℤ/2)², with one of these forms:

  | form | values of q | signature |
  |---|---|---|
  | u | 0, 0, ½ | 0 |
  | v | ½, ½, ½ | 4 |
  | (¼, ¼) | ¼, ¼, ½ | 2 |
  | (¼, −¼) | ¼, −¼, 0 | 0 |
  | (−¼, −¼) | −¼, −¼, ½ | 6 |

D_m has q = m/8 (ℤ/4) for m odd, and (m/8, m/8, ½) for m even. So **D_{24−r} has the form −q_F**
in every case except r ≡ 0 (mod 8) with q_F = (¼, −¼). There A1 ⊕ E7 (¼ ⊕ ¾) has it.

Then F ⊕ G glues to an even unimodular lattice U of rank 24 with F = G^⊥ (V. V. Nikulin, Math.
USSR Izv. 14 (1980) 103, Prop. 1.6.1). G is spanned by roots, so U is a Niemeier lattice with
roots (not Leech), and Φ(F) = Φ(U) ∩ G^⊥.

### 3.2 Root systems, then saturation

For each of the 23 Niemeier root systems and each placement of G (D_m inside a D_n with n ≥ m,
or inside E6, E7, E8; A1 and E7 in different components), Φ(F) is:
- every untouched component;
- the roots of the touched component orthogonal to G: D_{n−m} in D_n; in E8: D4, A3, A1², ∅, ∅ for
  m = 4…8; in E7: A1³, A1, A1 for m = 4, 5, 6; in E6: ∅.

These orthogonal systems are the standard ones (Dynkin's classification of root subsystems). With
them left out (`minimal=True`) the argument uses no classification, but it settles fewer cases.

**Step 1 (root systems).** If Φ(F) does not fit in Φ(I) (`lattice_degree.can_embed`), the placement
is impossible. This alone settles det 4 at E8 E6 E6 ranks 16, 17 and at E6 D5 A4 A4 ranks 13–20.

**Step 2 (saturation inside I).** In E8 E7 D6, E7³ and E8 E6 E6, the gauge root lattice R is
saturated in I. That is part 4 (det sat = det R = 8, 8, 9), using that E8 splits off.
- **The bound.** Then sat_I(Φ(F)) = ⊕_X sat_X(S_X), where S_X are the roots placed in the component
  X. Its determinant is at least the product of the lower bounds in `SAT_MIN`. They follow from
  three facts:
  - a full-rank S_X has saturation X;
  - in E8, det sat(P) = det(P^⊥) ≥ the smallest even det of that rank;
  - A1², A3, D4, D5, D6 and E6 have no even overlattice without new roots.
- **Rank of Φ(F) = r.** F ⊂ sat_I(Φ(F)), so 4 = det F ≥ that bound, which is 16 (or 64). This is
  a contradiction.
- **Rank of Φ(F) < r**, with Φ(F) the untouched components of U (G inside one component X₀ with
  nothing left over). Then F̃ = F ∩ span Φ(F) is those components plus the glue words of U that
  vanish on X₀.
  - The glue code has order √(Π det), and at most |X₀*/X₀| words differ on X₀. So
    det F̃ ≤ det X₀ ∈ {3, 4}.
  - But F̃ ⊂ sat_I(Φ(F)), with determinant ≥ 16, 27 or 64. Contradiction.
  - Cases: D6⁴ with D5 ⊂ D6; A7²D5² with D4 ⊂ D5; E6⁴ with D4 or D5 ⊂ E6.

Every survivor of Step 1 is certified by Step 2, except one (`certify_survivor`, test
`test_det4_excluded_at_every_open_rank`).

### 3.3 The last case: E7³, rank 15 (exact search)

- **The candidate.** U = N(D10 E7²) with G = D9 ⊂ D10. Φ(F) = E7² has rank 14 < 15, and the glue
  code {0, (s,1,0), (c,0,1), (v,1,1)} has no nonzero word that vanishes on D10. So
  F = E7_a ⊕ E7_b ⊕ ⟨u⟩ + (e_a + e_b + u/2), with |u|² = 4 and e_a, e_b the nontrivial classes of
  E7*/E7.
- **What I would have to contain.** If F ⊂ I, then I contains a vector x of norm 4 with
  |π_a x|² = |π_b x|² = 3/2, where π_a, π_b project onto two E7 components of I; and
  x_⊥ = x − π_a x − π_b x of norm 1 with 2x_⊥ ∈ I.
- **The search.** `e7_rank15_search` goes through all 49 896 norm-4 vectors of I (and its 378
  roots) and finds **none**. So det 4 is excluded at rank 15 too.

The same section settles **d = 3 at rank 18 of E7³**. The only forced root system that fits is E6³,
one E6 in each E7. E6 is primitive in E7 (det 3), and E7³ is saturated in I, so
det sat_I(E6³) = 27 > 3. This is the analogue of part 6 §4 for E8 E6 E6.

### 3.4 Milgram for d = 5, 6, 7, and the new table

Signature rules (`literature`, Milgram's formula):
- ℤ/p with p ≡ 1 (mod 4) has signature 0 or 4;
- p ≡ 3 (mod 4) has ±2;
- ℤ/2 has ±1.

So det 5 needs r ≡ 0, 4, det 6 = ℤ/2 ⊕ ℤ/3 needs r odd, and det 7 needs r ≡ 2, 6 (mod 8).

| model | ranks not certified (part 5 → part 7) | determinants still to exclude |
|---|---|---|
| E8 E8 D4 A2 | none | — |
| E8 E7 D6 | 19, 20 → **20** | 20: d = 5 |
| E7 E7 E7 | 15–20 → **19, 20** | 19: 6; 20: 5 |
| E8 E6 E6 | 16–20 → **19, 20** | 19: 6; 20: 5, 8 |
| E6 D5 A4 A4 | 13–20 → **16–20** | 16: 5; 17: 6; 18: 7; 19: 6, 8; 20: 5, 8, 9 |

No sublattice that destabilises I was found, so the HN polygons of part 4 stand at all newly
certified ranks.

## 4. Next steps

1. Lean: `star` for rank-deficient rectangular v (r × r minors, partial row masses). This is
   task 4, not reached.
2. HN: the remaining d = 5…9.
   - d = 5, 7 have cyclic discriminant forms. They glue to the rank-(24 − r) lattices with the
     opposite form (for example A4 for d = 5, rank 4: ℤ/5, signature 4). The same two steps
     should apply.
   - d = 6, 8, 9 have several forms each.
3. Δ(27):
   - look for a ℤ2 or S3 extension (Δ(54)) from automorphisms of Γ that commute with g′;
   - compute the actual Yukawa coefficients (the OPE of twisted fields) for the 48 T1T1T4 and
     228 T1T2T3 candidates;
   - see which Δ(27)-breaking vacuum values give a hierarchy.
4. Expert questions for #191:
   - does the Q8/SL(2, 3) structure of the g³ ground states appear in the asymmetric-orbifold
     literature?
   - is the matrix form of the square theorem (part 6) known?

## Reproduction

```bash
PY=local/.venv/bin/python
nice -n 10 $PY math-tools/delta27_flavour.py      # §1 (~25 s)
nice -n 10 $PY math-tools/g3_phases.py            # §2 (~3 min)
nice -n 10 $PY math-tools/hn_det4.py --e7         # §3 (~1 min with --e7)
nice -n 10 $PY -m pytest tests/test_math_part7.py -q                     # fast part (~30 s)
STRINGS4D_SLOW=1 nice -n 10 $PY -m pytest tests/test_math_part7.py -q    # all (~5 min)
```
