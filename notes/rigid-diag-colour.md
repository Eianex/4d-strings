# Diagonal (non-regular) colour in the rigid Z6-II models: does it escape the two walls?

*opus-5.5-high (subagent), 2026-12-15. Follows `notes/rigid-nuc-escape.md`, `notes/rigid-family-number.md`,
`notes/rigid-three-families.md` and `notes/rigid-vi-three-families.md`. Test: `tests/test_rigid_diag_colour.py`
(5 tests, exact, about 2 minutes). Scratch scripts and logs: `agents/opus-5.5-high/rigid/diag/` (`scan.py`, `ymom.py`, `stab2.py`,
`links.py`, `yjoint.py`, `yall.py`, `cand.py`, `ycand.py`; library `dlib.py`; logs `*.log`, summary `census.log`).*

## Summary

- **The question.** Every vacuum built so far had colour SU(3)_C as a triplet of *one* gauge factor (a regular
  embedding), and every route to SU(3) × SU(2) × U(1)_Y stopped at wall A (Georgi–Glashow: SU(5) stays) or wall B
  (Pati–Salam-like: the ν^c-bar partner is missing). Here colour is a *diagonal* subgroup: SU(3) acting at once on
  two or more triplet blocks, in two factors (SU(7) × SU(6), SU(6) × SU(6)) or inside one factor (6 = 3 + 3, or the
  product 6 = (3, 2)). The family number is an index, so it can change. It does: diagonal colour gives every
  family number from 1 to 12.
- **Census** (`numerical`, exact integers for the index; float LP for the cone). Family-type embeddings with
  non-regular colour: 240 in class V, 2368 in class VI, 2732 in class VII. As subgroups (3 ↔ 3̄ identified) the
  ones that pass the Fayet–Iliopoulos (FI) cone test are 120, 512 and 584.
- **Class V is closed exactly.** No massless field of class V is charged under SU(7) and an SU(6) at the same time.
  So an H-invariant vev is invariant under each colour SU(3) separately, and the second SU(3) keeps massless
  coloured gauge bosons in every vacuum. This covers every colour representation, sextets included. Status:
  exact argument + `numerical` (exact).
- **Three exact filters cut classes VI and VII to 356 subgroups** (§3). These are subgroups whose generic
  H-invariant point keeps only SU(3) × SU(2) plus hidden singlets and whose hypercharge first moments are
  consistent. The filters:
  - Link fields: only (7, 6̄₁), (7, 6̄₂)/(7, 6₂) and (6₁, 6₂) can glue two colour factors.
  - Generic stabiliser: 242 (VI) and 170 (VII) subgroups keep extra coloured or weak gauge bosons in every vacuum.
  - First moments: 36 (VI) and 106 (VII) subgroups have no hypercharge at all, whatever the vevs. This includes
    **every product embedding 6 = (3, 2)**: it dies either here or at the stabiliser.
- **No survivor reaches the Standard Model in what we could check** (§4–§5). We looked at the 38 three-family
  survivors (24 in VI, 14 in VII).
  - *Conflict-free vacua* (single-weight-type vevs, no off-diagonal D-terms): a joint MILP asks for an FI support
    plus a Y that satisfies the exact first moments and is orthogonal to the support. It is infeasible at once for
    36 of the 38. For the last two (a mirror pair), all 33 vacua it proposed have no hypercharge by the complete
    exact search. The exact vacuum we examined keeps the X, Y bosons of an SU(5) inside SU(7): **wall A again**.
  - *Any H-invariant vevs*, non-abelian multi-component ones included, since the Cartan D-term on the commutant
    torus holds for all of them:
    - class VII: still infeasible for all 14;
    - class VI: **hypercharges giving exactly three families do appear**, in four subgroups (two mirror pairs).
  - *For every hypercharge found, an exact stabiliser bound excludes the Standard Model.* Any vacuum keeping
    SU(3) × SU(2) × U(1)_Y keeps either:
    - (3, 2) + (3̄, 2) gauge bosons: the X, Y bosons of an SU(5), wall A (colour diagonal in SU(7) × SU(6)₂, weak
      diagonal in SU(6)₁ × SU(6)₂, k₃ = 2, k₂ = 2, sin²θ_W = 6/13); or
    - extra colour-triplet gauge bosons, the leptoquarks of an SU(4)-type colour group, like wall B (colour diagonal
      in SU(7) × SU(6), weak inside SU(7), k₃ = 2, k₂ = 1, sin²θ_W = 3/13).
  - The other 14 class-VI subgroups are not settled. In 11 of them, 10 D-flat FI supports compatible with the first
    moments were tried and none has a hypercharge; in 1 the run hit its time cap; in 2 the MILP failed numerically.
  - Status: `numerical` (float MILP, Y coefficients bounded by 60). The explicit vacuum, the hypercharge and the
    stabiliser bound of the test are exact.
- **The obstruction in one sentence.** Gluing two colour blocks into one diagonal SU(3) takes vevs of link fields.
  The vevs that cancel the FI term and leave a family hypercharge unbroken always leave behind gauge bosons that
  carry colour:
  - two separate colour SU(3)s (class V, no link field);
  - X, Y bosons (wall A);
  - leptoquark triplets (wall B type).

  Otherwise there is no hypercharge at all: the first moments fail before any vev, which happens for every product
  embedding 6 = (3, 2), or the FI-compatible vacua have none. Status: exact for class V, for the product embeddings
  and for the bounds in the test; `numerical` for the rest of classes VI and VII.
- **Not done.** Survivors with 1, 2 or ≥ 4 families (318 subgroups) were only filtered, not searched for vacua.
  Fourteen class-VI three-family subgroups remain open (above). Weak SU(2)s with spin ≥ 3/2 blocks (√3
  coefficients) and colour sextets in classes VI and VII were left out of the exact steps.

## 1. Setting, from the basics

*Embeddings.* The rigid A₈³ models have gauge group G = SU(7) × SU(6)₁ × SU(6)₂ × SU(2)³ × U(1)³. An embedding of
H = SU(3)_C × SU(2)_L is a choice, for each factor, of how its fundamental splits under H. For example, 7 = 3̄ + 2 +
1 + 1 is Georgi–Glashow inside SU(7). Up to conjugation that is a tuple of H-representations of dimensions
7, 6, 6, 2, 2, 2 (the format of `test_rigid_family_number.py`). *Regular colour* means one 3 or 3̄ of one factor.
*Diagonal colour* means several triplet blocks, for example 7 = 3̄ + 4·1 together with 6₂ = 3̄ + 3·1. Colour then
rotates both blocks at once, and a field charged under both factors sees colour twice.

*Levels.* The level of an embedded group is its embedding index, i.e. the Dynkin index summed over the blocks. With
all factors at level 1:
- k₃ = number of triplet blocks (a 6 = sextet would count 5);
- k₂ = number of doublet blocks + 4 × number of spin-1 blocks.

For a hypercharge Y written as a Cartan element, k_Y = 2|Y|² in the root normalisation of the earlier notes, and
sin²θ_W = k₂ / (k₂ + k_Y) at the string scale. No vacuum here got as far as a hypercharge, so no sin²θ_W is quoted.

*The family number* (`notes/rigid-family-number.md` §1). Restrict the net chiral content N = P − conj(P) to H. The
number of families is the multiplicity n of (3, 2). It is fixed before any vev, and an embedding is *family-type*
when the whole coloured restriction is n copies of (Q, u^c, d^c).

## 2. Census and the FI cone

**Status: `numerical`** (exact family index; float LP for the cone; log `diag/scan.log`, summary `diag/census.log`).

The FI cone test asks whether −L lies in the cone of the weights neutral under the Cartan of H. Here L is the sum of
all charges, i.e. the anomalous U(1). It is a necessary condition for any D-flat vacuum keeping H.

| class | non-regular family-type | pass the cone | subgroups | |n| of the passing ones |
|---|---:|---:|---:|---|
| V | 240 | 240 | 120 | 2 only |
| VI | 2368 | 1024 | 512 | 1–8 |
| VII | 2732 | 1168 | 584 | 1–6 |

- *Class V.* N is not chiral under either SU(6). So colour copies in an SU(6) do not change n, which stays 2
  (asserted in the test). The class-V rows are the 10 family-type SU(7) embeddings, extended by a 3, 3̄, 6 or 6̄ in
  one or both SU(6).
- *Class VII.* Every diagonal colour that touches SU(7) fails the cone, except 16 embeddings (8 subgroups) with
  colour in all three factors. This extends the exact obstruction of `notes/rigid-three-families.md` §1.
- *Class VI.* The cone allows colour diagonal in SU(7) × SU(6)ᵢ and in SU(6)₁ × SU(6)₂, and two triplets inside one
  SU(6).
- Sextet colour (6 of SU(3) in an SU(6), level 5) is family-type only in class V.

## 3. Three exact filters

### 3.1 Link fields

**Status: exact argument + `numerical`, exact** (`test_class_v_has_no_field_linking_su7_and_su6_so_diagonal_colour_dies`,
`test_class_vi_link_fields_and_generic_stabilisers`).

*Argument.* Let colour be diagonal in two factors A and B, and let no massless field be charged under both. Every
field then feels colour through A alone or through B alone. A vev invariant under the diagonal SU(3) is then
invariant under SU(3)_A and under SU(3)_B separately. Both colour groups stay unbroken in every vacuum, which means
eight extra massless coloured gauge bosons.

Multi-factor irreps of the massless spectrum (`diag/links.py`):

| class | fields charged under two of SU(7), SU(6)₁, SU(6)₂ |
|---|---|
| V | (6₁, 6₂), (6̄₁, 6̄₂) only |
| VI | (7, 6̄₁), (7, 6̄₂), (6₁, 6₂) |
| VII | (7, 6̄₁), (7, 6₂), (6₁, 6̄₂) |

**So in class V colour can never be diagonal between SU(7) and an SU(6).** Colour inside the SU(6)s alone gives no
families there. The test checks one case exactly: the generic stabiliser has dimension 19 and contains two colour
octets.

### 3.2 The generic stabiliser

**Status: `numerical`, exact rational arithmetic** (`diag/stab2.py`, test for representative cases).

Any vacuum that keeps H has its vevs in the H-invariant subspace. So its unbroken algebra contains the stabiliser of
a generic H-invariant point. That stabiliser is computed exactly, graded by H-weight. The map X ↦ X·v is
H-equivariant, so its kernel splits by H-weight, and every root vector of G has a definite H-weight. This replaces
the torus-based count of the earlier notes, which needs the stabiliser's torus to sit in the Cartan of G; that
fails for most diagonal embeddings.

The H-invariant vectors are computed with colour raising operators that are sums of root operators over the blocks.
That is exact for 3, 3̄ and SU(2) spin ≤ 1. Embeddings with spin-3/2 or higher weak blocks, and colour sextets, were
skipped: 50 subgroups in VI, 136 in VII.

| class | exact subgroups | first moments fail (§3.3) | of the rest: stabiliser > H × hidden singlets | only H × hidden |
|---|---:|---:|---:|---:|
| V | 40 | 0 | 40 (both colour SU(3)s survive) | 0 |
| VI | 462 | 36 | 242 | 184 |
| VII | 448 | 106 | 170 | 172 |

Examples in the test (class VI):
- colour diagonal in SU(7) × SU(6)₂ with weak diagonal in SU(6)₁ × SU(6)₂ (three families, k₃ = 2, k₂ = 2):
  exactly SU(3) × SU(2), dimension 11;
- colour on two triplets of SU(7) and one of SU(6)₂: dimension 30, SU(3)³ stays;
- the product 6₂ = (3, 2): dimension 43.

### 3.3 The first moments of the hypercharge: a vev-independent no-go

**Status: `numerical`, exact** (`diag/ymom.py`; `test_product_embedding_has_no_hypercharge_in_any_vacuum`).

*Where Y lives.* A hypercharge must commute with H. For these block embeddings the commutant of H in G is a
product of unitary groups acting on the block multiplicities (Schur's lemma). Its maximal torus is t′, the Cartan
elements orthogonal to every root used by H. So Y can be conjugated into t′ without moving H (`literature`, standard;
`heuristic` as applied).

*The first moments.* The net content graded by (colour, T3, Y) does not depend on the vevs. For each SU(3) × SU(2)
weight τ, the sum of Y over the net states of type τ is linear in Y. It must equal n times its value on one family.
If this linear system has no solution, **no vacuum of the embedding has a hypercharge**, whatever the vevs.

- It fails for 36 subgroups of VI and 106 of VII.
- Among them: every product embedding 6 = (3, 2) that the cone allows (24 in VI, 18 in VII). The others die at
  the stabiliser.
- The test checks it for the three-family product embedding of class VI, colour 3̄ of SU(6)₁ and 6₂ = (3, 2).

After the three filters: **184 subgroups in class VI and 172 in class VII.** Their generic stabiliser is exactly
SU(3) × SU(2) × (hidden singlets) and their first moments are consistent.
- n distribution, VI: 1 (48), 2 (42), 3 (24), 4 (40), 5 (8), 6 (12), 7 (2), 8 (8).
- n distribution, VII: 1 (92), 2 (48), 3 (14), 4 (14), 6 (4).

## 4. The three-family survivors: hypercharges and the walls

### 4.1 Why the complete search over t′ was not run

`test_rigid_vi_u1._hypercharges`, run over the whole commutant (d = 15–17), did not finish in 7 minutes for a single
subgroup. That matches §4.3 of `notes/rigid-nuc-escape.md`. The hypercharge was therefore searched together with
the vacuum.

### 4.2 The joint MILP

**Status: `numerical`** (float MILP with HiGHS; exact DFS on every proposed support; `diag/yjoint.py`, log
`diag/yjoint_VI_n3.log`, `diag/yjoint_VII_n3.log`).

*The problem.* Find simultaneously:
- a set S of H-invariant effective fields (one vector per multiplet and t′-weight) with positive weights, no two
  with an off-diagonal D-term ("conflict-free"), and Σ w μ = −L on t′;
- a Y in the exact affine space of the first moments (coefficients bounded by 60) with ⟨Y, μ⟩ = 0 on S.

Every proposed S is then handed to the complete exact search on the torus orthogonal to S. If it fails, S and all
its supersets are cut.

- **Class VII, all 14 three-family survivors: infeasible at once.** No conflict-free D-flat FI vacuum of any of them
  is compatible even with the first moments of a hypercharge. Plain D-flat vacua exist: 400+ minimal supports were
  enumerated for one of them, and all are exactly D-flat with no Y.
- **Class VI, 22 of 24: infeasible at once.**
- **Class VI, the last two**, a mirror pair under SU(6)₁ ↔ SU(6)₂: colour diag(3̄ of SU(7), 3̄ of SU(6)₂ or
  SU(6)₁), weak a root of SU(7); n = −3, k₃ = 2, k₂ = 1. 17 and 16 supports of 10 vevs were proposed. All have
  exact positive weights, and **none has a hypercharge** by the complete exact search. The runs hit the 15-minute
  cap, so this pair is open; §5 explains what its vacua look like.

### 4.3 Without the conflict-free condition: hypercharges appear, and the stabiliser bound removes them

**Status: `numerical`** (float MILP; logs `diag/yall_VII_n3.log`, `diag/yall_VI_n3_first6.log`,
`diag/yall_VI_n3_rest.log`, `diag/ycand.log`). The bound of the test is exact.

*Why drop the conflict rule.* For any H-invariant vev, decompose it into t′-weight components v_a. The Cartan
D-term on t′ is Σ |v_a|² μ_a, because cross terms between different weights vanish for diagonal operators. So "−L in
the cone of the Y-neutral μ's" is necessary for **every** vacuum that keeps H × U(1)_Y, including non-abelian
multi-component vevs whose off-diagonal D-terms cancel. The MILP of §4.2 without the conflict constraint tests
exactly that. Each proposal is checked by the complete exact search, with up to 10 cuts per subgroup.

| class, three-family survivors | infeasible at once | Y found | 10 supports, none with Y | capped / MILP failure |
|---|---:|---:|---:|---:|
| VII (14) | **14** | 0 | 0 | 0 |
| VI (24) | 6 | **4** | 11 | 1 / 2 |

*The four class-VI subgroups with a hypercharge.* Each Y gives **exactly three SM families** (Q, u^c, d^c, L, e^c),
and some proposed support cancels the FI term with exact positive weights. Some pair in the support has an
off-diagonal D-term, so a true vacuum needs non-abelian multi-component vevs. We did not construct those. It does not
matter: the stabiliser bound below holds for every vacuum that keeps this Y.

*The stabiliser bound.* Let W be the span of the H-invariant vectors with ⟨Y, μ⟩ = 0, i.e. every vev allowed by
H × U(1)_Y. Compute the subalgebra that annihilates every vector of W (it fixes every point of W). Any H-weight it
contains survives in every vacuum. The stabiliser of a D-flat point is reductive, so the conjugate weight survives
too (`literature`: Kempf–Ness / Matsushima for zeros of the shifted moment map with a central FI term; `heuristic`
as applied).

1. **Colour diag(3̄ of SU(7), 3̄ of SU(6)₂), weak diag(root of SU(6)₁, root of SU(6)₂)**, and its mirror.
   - k₃ = 2, k₂ = 2, |Y|² = 7/6, k_Y = 7/3, so sin²θ_W = 2/(2 + 7/3) = **6/13 ≈ 0.46** at the string scale.
   - 72 H-invariant vectors are Y-neutral. A (3, 2) of generators annihilates all of them; the generic stabiliser
     has dimension 24.
   - So every vacuum with this Y keeps (3, 2) + (3̄, 2) gauge bosons, **the X, Y bosons of an SU(5)**: wall A.
   - Exact, `test_three_family_hypercharge_of_diagonal_colour_keeps_x_bosons_in_every_vacuum`. All three Y's found
     for this subgroup give the same bound.
2. **Colour diag(3̄ of SU(7), 3̄ of SU(6)₂ or SU(6)₁), weak a root of SU(7)**: the pair of §4.2 and §5.
   - k₃ = 2, k₂ = 1, |Y|² = 5/3, k_Y = 10/3, so sin²θ_W = 1/(1 + 10/3) = **3/13 ≈ 0.23**. That is close to the
     measured low-energy value, but it is the string-scale value.
   - The generic stabiliser of the 71 Y-neutral vectors (dimension 23) contains three colour triplets (H-weight
     (1, 0, 0)) and no antitriplet. So every vacuum keeps three pairs of 3 + 3̄ gauge bosons: **leptoquarks of an
     SU(4)-type extension of colour**. This is the wall-B shape: colour plus lepton indices.
   - `numerical` (one generic point, exact arithmetic, scratch `ycand.py` and `yall.py`); not in the test. Checked
     for the first three of the 18 Y's found in each of the two subgroups.

## 5. The GG-like pair: explicit vacua fall back to wall A

**Status: `numerical`, exact** (`test_three_family_diagonal_colour_vacuum_falls_back_to_the_georgi_glashow_wall`;
scratch `diag/cand.py`, log `diag/cand.log`).

*Embedding.* 7 = 1 + 1 + 2 + 3̄ and 6₂ = 1 + 1 + 1 + 3̄, with colour diagonal on the two 3̄ blocks and SU(2)_L the root
SU(2) of SU(7). Inside SU(7) this is the Georgi–Glashow pattern, but colour is shared with SU(6)₂, and the family
number is **three**. Its generic H-invariant point is stabilised by exactly SU(3) × SU(2).

*Vacuum.* Ten single-weight H-invariant vevs with |vev|² ∝ 144 : 108 : 120 : 12 : 48 : 48 : 144 : 96 : 96 : 120. They
are exactly D-flat: no off-diagonal D-term for any root and any pair, and Σ w q = −L.

*Unbroken group.* Dimension 66. Under H it contains:
- two colour octets: the SU(3) of SU(7) and the SU(3) of SU(6)₂ stay separate;
- one (3, 2) + (3̄, 2): **the X and Y bosons of an SU(5) inside SU(7)**.

So it is the Georgi–Glashow wall again. The other two supports checked have dimension 74 with the same X, Y
bosons. The complete exact search on the residual torus finds **no hypercharge**, even when the SM-singlet
conditions are dropped.

*Reading* (*idea to check*: the supports were not inspected field by field). The FI term seems to be cancelled
without gluing the two colour blocks. The (7, 6̄₂) link fields carry colour under both factors and have few
H-invariant components. The extra octet then keeps the colour of SU(6)₂ separate, and the SU(7) part behaves as in
the regular Georgi–Glashow case.

## 6. The precise obstruction for diagonal colour

1. **No link field** (class V, exact). Diagonal colour across SU(7) × SU(6) keeps two colour SU(3)s.
2. **The product 6 = (3, 2)** (classes VI and VII, exact). The hypercharge first moments are inconsistent, or the
   generic stabiliser keeps extra gauge bosons. No vacuum has a hypercharge.
3. **Generic stabiliser too large** (exact). 242 (VI) + 170 (VII) subgroups keep extra gauge bosons that carry
   colour or weak charge in every vacuum.
4. **Three families** (`numerical`).
   - Class VII: no vacuum of any kind, abelian or not, is compatible with a family hypercharge (14 of 14).
   - Class VI: where a hypercharge exists, the Y-neutral invariant vevs cannot break the X, Y bosons (wall A) or the
     colour-triplet leptoquarks (wall B type).
   - Explicit conflict-free vacua of the GG-like pair keep the SU(5) X, Y bosons and have no hypercharge (§5).

None of the suggested obstructions (a level mismatch, a fractional charge, no families) is the operative one.
Families are plentiful (n = 1–12), the levels are fine (k₃ = 2 or 3), and the hypercharges found are properly
normalised, with sin²θ_W = 6/13 or 3/13. **The wall is the same as before, in a new form:** the vevs allowed by
the hypercharge cannot glue the two colour blocks completely. Part of the larger colour group, SU(5)-type or
SU(4)-type, always survives.

## 7. Open

1. The 318 survivors with n ≠ 3 (§3.3) were only filtered. The joint MILP of §4.3 (any vevs) and the stabiliser
   bound should be run on them, especially n = 1 (48 in VI, 92 in VII). Per subgroup it takes seconds to 10 minutes.
2. The 14 unsettled class-VI three-family subgroups of §4.3 (11 with 10 failed supports each, 1 capped, 2 with an
   MILP failure). A complete enumeration of their first-moment-compatible FI supports would settle them.
3. The GG-like pair of §5: an exhaustive enumeration of its FI supports compatible with the first
   moments, or a certificate that every one keeps the X, Y bosons.
4. Weak SU(2) blocks with spin ≥ 3/2 (√3 coefficients) and colour sextets in classes VI and VII: 186 subgroups,
   not treated exactly.
5. F-flatness was not reached: no vacuum with a hypercharge exists to test.
6. The leptoquark bound of §4.3 (2) was checked at one generic point; the common-stabiliser form, as in the test, would
   make it exact.
7. The MILP statements bound the free coefficients of Y by 60. A larger bound or an exact disjunctive argument would
   upgrade them.

## Reproduce

```bash
source scripts/env.sh; export PYTHONPATH=$PWD/src:$PWD/tests:$PWD/agents/opus-5.5-high/rigid/diag
pytest -q tests/test_rigid_diag_colour.py                 # exact checks
D=agents/opus-5.5-high/rigid/diag                         # scratch; pickles in local/scratch/diag
python $D/scan.py V VI VII; python $D/ymom.py VI VII V    # census, cone, first moments
python $D/stab2.py VII; python $D/stab2.py VI; python $D/stab2.py V   # generic stabilisers
python $D/yjoint.py VII 3 0 99; python $D/yjoint.py VI 3 0 99         # joint MILP, three families
python $D/yall.py VII 0 99 3; python $D/yall.py VI 0 99 3             # the same without the conflict rule (+ bound)
python $D/cand.py; python $D/ycand.py                      # the GG-like vacuum; the hypercharges found
```
