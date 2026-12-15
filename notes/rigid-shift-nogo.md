# Towards a no-go for three Standard-Model families in the pure-shift rigid models

*opus-5.5-high (subagent), 2026-12-15. Follows `notes/rigid-vi-three-families.md`, `notes/rigid-vi-nonabelian.md`,
`notes/rigid-diag-colour.md` and `notes/d4-rigidity.md` §7.8. Test: `tests/test_rigid_shift_nogo.py` (5 tests,
about 2 minutes on a loaded machine, half of it building the class-VI spectrum). Scratch: the session scratchpad
(not committed); every number used below is either in the test or quoted with its scratch run.*

## Summary

- **The question.** In the rigid A₈³ Z6-II models with pure shifts (no Wilson lines), every route to exactly
  SU(3) × SU(2) × U(1)_Y found so far stops at wall A (an SU(5) stays), wall B (an SU(4)-type colour stays) or keeps
  extra gauge bosons. Four points were still open: the class-VI subgroups A5 and A6 (colour inside SU(7)); the claim
  that A6, B7 and S2–S4 are mirror images of A5, B6 and S1; 14 three-family subgroups with diagonal colour; and the
  leptoquark bound of the diagonal-colour note, checked at one generic point only.
- **The mirrors are exact** (§1). Two linear maps of the charge space, "swap the SU(6)₁ and SU(6)₂ root
  coordinates" and "swap SU(2)_b and SU(2)_c", are isometries that map the 436 massless states onto themselves,
  multiplets onto multiplets, and fix the FI vector. So A5 ↔ A6, B6 ↔ B7, S1 → S2, S3, S4 (and every other pair)
  share every D-term, family and stabiliser statement. Status: `numerical`, exact
  (`test_class_vi_mirror_symmetries_are_exact`).
- **A new exact criterion: "every charged generator must be glued"** (§2). Let X be a root generator of the
  string-scale group that carries SU(3) or SU(2) charge and is not itself a generator of SU(3)_C × SU(2)_L. If X moves
  none of the Y-neutral H-invariant fields, it annihilates every vev of every vacuum with this Y, so an extra charged
  gauge boson survives. So a Standard-Model Y must make, for every such X, at least one field of the set Γ_X (the
  fields X moves) Y-neutral. This is a list of "at least one of these fields is neutral" conditions. Combined with the
  exact family conditions and a Weyl chamber, it gives a finite exact search with no bound on the hypercharge level.
  Status: exact argument (`literature` for the reductivity of the stabiliser of a D-flat point, as in the earlier
  notes).
- **Diagonal colour: all 14 open subgroups are now excluded exactly** (§3). The search finds no hypercharge for
  #1, #5, #7, #12 and #22. Through the mirrors that covers #1, #3, #5, #6, #10, #11, #7, #8,
  #14, #15, #12, #13, #22 and #23. The searches for #7 and #22 are in the test
  (`test_open_diagonal_colour_subgroups_have_no_glued_hypercharge`); #1, #5 and #12 are scratch runs with the same
  code (#1 needs 22 199 nodes, 26 minutes). Status: `numerical`, exact; no bound on k_Y, abelian and non-abelian vevs
  alike.
- **The leptoquark bound is now pointwise** (§3.3). For all 18 hypercharges found in each subgroup of the
  leptoquark pair, a colour triplet of generators annihilates each Y-neutral H-invariant vector separately. So it
  survives at every point, not just at a generic one. The same holds for the three X-boson hypercharges of each subgroup
  of the other pair. Status: `numerical`, exact (one Y in `test_diagonal_colour_leptoquark_bound_is_pointwise`, all of
  them in scratch).
- **S1 is in a test** (§4), with exact rational invariants (a torus rescaling removes the √2 of the spin-1 block).
  Three exact two-field cores and a float MILP show that no S1 vacuum has a hypercharge with k_Y ≤ 100. S2–S4 follow
  by the exact mirrors. Status: `numerical` (`test_s1_no_hypercharge_compatible_with_the_fi_term`).
- **A5 (and A6) is still open, but the picture is sharper** (§5).
  - The suggested lemma, "three families force the glue fields to carry Y ≠ 0", is **false**. The two
    (6₁, 6₂) link fields that glue the SU(6)₁ block to SU(6)₂ are both Y-neutral for the known A5 hypercharge
    (exact, in the test).
  - What survives for that hypercharge is different. Four SU(6)₂ root generators, weak doublets with Y = ±1/2,
    annihilate each Y-neutral invariant vector one by one. So they survive at every point of every vacuum with this Y
    (exact, in the test). This is sharper than the generic-point statement of the earlier note.
  - The exact gluing search for A5 did not finish within the caps. The float MILP with the gluing conditions imposed
    from the start ran through 93 proposals, and none of them carries a three-family Y. Status: `conjecture` that A5
    has no Standard Model; `numerical` evidence only.
- **So, in plain words.** For three Standard-Model families in the pure-shift rigid models, the only class-VI cases
  still open after this note are A5/A6, and (beyond this note's scope) the non-abelian vacua of B1-type and D1/D2
  and the diagonal-colour hypercharges not yet found by the float MILP of the earlier note. Every case that could be closed dies the same
  way: whenever the hypercharge is right, some charged generator cannot be glued by the fields the hypercharge leaves
  neutral. The table in §6 lists every case.

## 1. The mirror symmetries, exactly

**Status: `numerical`, exact** (`test_class_vi_mirror_symmetries_are_exact`).

*Construction.* A charge q of class VI is a vector of the 22-dimensional invariant lattice, with the Gram matrix of
`tests/test_rigid_family_number.py`. Write q in the basis made of:
- the 19 simple roots, ordered along the Dynkin chains of SU(7), SU(6)₁, SU(6)₂, SU(2)_a, SU(2)_b, SU(2)_c;
- 3 vectors u₁, u₂, u₃ orthogonal to all roots (the U(1) directions).

σ₆ swaps the coordinates of the SU(6)₁ and SU(6)₂ chains index by index and fixes the u_m. σ_bc does the same for
SU(2)_b and SU(2)_c.

*Search.* All 96 diagram symmetries were tried (SU(6) and SU(2) permutations, flips of the SU(7) and SU(6) chains),
with a general rational isometry on the U(1) part, both preserving the state set and mapping it to its charge
conjugate. Only σ₆, σ_bc and σ₆σ_bc (with the identity on the U(1) part) work. No charge-conjugating symmetry
exists, as expected for a chiral spectrum.

*What the test checks.* For σ₆, σ_bc and σ₆σ_bc:
- the map is an isometry (all 22 × 22 inner products);
- it maps the 436 massless states onto themselves and every multiplet onto a multiplet;
- it fixes L, the sum of all charges, i.e. the anomalous U(1);
- it maps every root (f, i, j) to (perm f, i, j) and fixes the colour roots.

So it intertwines the whole G-module, and every SU(3) × SU(2) embedding is mapped root by root onto its mirror. The
24 class-VI three-family subgroups with colour in SU(7) fall into the orbits {A1, A2}, {A3, A4}, {A5, A6},
{B1, B2, B4, B5}, {B3, B8}, {B6, B7}, {S1, S2, S3, S4}, {C1, C4}, {C2, C3}, {D1, D2}.

*Caveat.* σ₆ does **not** preserve the twist-sector labels: 96 states move between sectors 1 and 3. It is a symmetry
of the charge spectrum (all the D-term, family-number, FI and stabiliser data), not necessarily of the string theory
or of its superpotential. Every no-go statement of these notes uses only that data, so the mirror transfers them.

## 2. The gluing criterion

**Status: exact argument; `literature` for reductivity (Kempf–Ness / Matsushima, as in the earlier notes).**

Let H = SU(3)_C × SU(2)_L and let Y lie in t′, the Cartan of the commutant of H (any hypercharge can be conjugated
there). A vacuum keeping H × U(1)_Y has all its vevs in W_Y, the span of the Y-neutral H-invariant effective fields.

*Lemma.* Let X be a root vector of G with nonzero H-weight that is not itself a generator of H. Here a single root is a
generator of H only for a colour or weak group made of one block. Let Γ_X be the set of effective fields whose
invariant vector X does not annihilate. If no field of Γ_X is Y-neutral, then X annihilates every vector of W_Y, so X
lies in the stabiliser of every vacuum with this Y. That stabiliser is reductive, so the conjugate generator is there
too, and the vacuum keeps an extra gauge boson charged under SU(3) × SU(2).

*Consequences.*
- A Standard-Model hypercharge must make some field of every Γ_X neutral. Each such condition is a disjunction of
  linear equations ⟨μ_g, Y⟩ = 0.
- The family conditions are disjunctions of linear equations too: each net group takes an SM value of its type, or
  cancels against a conjugate group.
- The search `_glued_search` branches on whichever disjunction has the fewest live options, exactly in rational
  arithmetic. It also prunes affine pieces that miss a closed Weyl chamber of the centraliser. This is allowed because
  every condition is invariant under the centraliser, and each pruning is certified by an exact Farkas vector.
- It returns every Y in the chamber that gives exactly three SM families and passes every gluing condition. It needs
  no bound on k_Y and no assumption on the vevs (abelian or not). The FI condition is not even used. An empty answer
  therefore excludes the Standard Model for that subgroup.

*Why a single root generator is enough.* Testing single roots is weaker than testing whole multiplets of
generators, but it is a valid necessary condition. In practice it is strong: it is what kills every case below.

## 3. Diagonal colour: the 14 open three-family subgroups

### 3.1 Mirror orbits

The 14 class-VI subgroups left open in `notes/rigid-diag-colour.md` §4.3 are indexed by their position in the
scratch survivor list (`yall_VI_n3_*`). The exact mirrors group them into five orbits:
- {#1, #3}: colour 3̄ of SU(7) + 3̄ + 3̄ of one SU(6); weak a doublet of the other SU(6);
- {#5, #6, #10, #11}: colour 3̄ of SU(7) + 3̄ of SU(6)₂; weak SU(7) + SU(6)₁ + SU(2)_c doublets;
- {#7, #8, #14, #15}: colour as #1; weak doublets in SU(7), the other SU(6) and SU(2)_b or SU(2)_c;
- {#12, #13}: colour 3̄ of SU(7) + 3̄ of SU(6)₁; weak doublets in SU(7), 2 × SU(6)₂, SU(2)_b, SU(2)_c;
- {#22, #23}: colour 3̄ + 3̄ of SU(7) + 3̄ of one SU(6) + 3 of the other (k₃ = 4); weak a doublet of the SU(6)
  that carries the 3.

### 3.2 Results of the exact search

**Status: `numerical`, exact** (scratch `duni.py`; #7 and #22 in the test).

| representative | dim t′ | effective fields | centraliser roots | nodes | three-family glued Y |
|---|---:|---:|---:|---:|---|
| #22 | 13 | 62 | 14 | 21 | **none** |
| #7 | 13 | 81 | 20 | 10 | **none** |
| #5 | 15 | 97 | — | 157 | **none** |
| #12 | 13 | 69 | 14 | 3145 | **none** |
| #1 | 15 | 150 | 32 | 22199 | **none** |

So all 14 are excluded, for any vevs and any hypercharge level (scratch logs `duni_*.log`; #7 and #22 also in the
test).

### 3.3 The X-boson and leptoquark bounds, pointwise

**Status: `numerical`, exact** (`test_diagonal_colour_leptoquark_bound_is_pointwise`; scratch `lq.py` for all Y).

`notes/rigid-diag-colour.md` §4.3 found hypercharges in four subgroups.
- For the X-boson pair (#0, #2), the (3, 2) bound was already pointwise for one Y. Now it is pointwise for all three
  Y of each subgroup: a (3, 2) of generators annihilates every one of the 72 Y-neutral vectors.
- For the leptoquark pair (#4, #9), the claim rested on one generic point. Now, for each of the 18 + 18 hypercharges,
  a colour triplet of generators (H-weight (1, 0, 0)) annihilates each of the 71 Y-neutral vectors one by one. So it
  fixes every point of their span. With reductivity, every vacuum with any of these Y keeps 3 + 3̄ leptoquark gauge
  bosons.

These are bounds for the hypercharges the float MILP found, not for all hypercharges of #0, #2, #4 and #9. The
gluing search of §2 would settle those four too; it was not run on them for lack of time.

## 4. S1 in a test

**Status: `numerical`** (float MILP; exact cores and exact invariants; `test_s1_no_hypercharge_compatible_with_the_fi_term`).

*Exact invariants.* The spin-1 block needs J₊ = √2 (E₁ + E₂). Conjugating H by the torus element that rescales the
middle index by √2 gives J₊ = ΣE over all blocks and J₋ = ΣF_doublet + 2 ΣF_triplet: rational. The torus element
preserves every weight space. So the t′-weights of the H-invariants, their number, the centraliser roots and every
stabiliser dimension agree with the √2 version.

*Numbers.*
- S1 has 65 effective fields on a 15-dimensional t′, and its centraliser has 44 roots (as in the float computation).
- The cut loop reproduces the scratch run: three cores of two fields each, (8, 23), (8, 17) and (13, 28). For each,
  the exact depth-first search finds no Y with three families. Their Weyl orbits have 24, 36 and 4 elements.
- With those cuts, the float MILP (k_Y ≤ 100, Y-neutral FI support, first moments, Weyl chamber) is infeasible.
- S2–S4 are S1's images under σ_bc, σ₆ and σ₆σ_bc.

## 5. A5 (and A6)

### 5.1 The glue fields are not the obstruction

**Status: `numerical`, exact** (`test_a5_glue_fields_can_be_neutral_but_su6_doublets_survive_pointwise`).

The SU(2) of the SU(6)₁ weak block (root (1, 0, 1)) moves exactly two effective fields. Both lie in the (6₁, 6₂) link
multiplet; they are the ε-contractions of the SU(6)₁ doublet with the two SU(6)₂ doublets. So a vacuum glues that block
to SU(2)_L only if one of them is Y-neutral. For the known A5 hypercharge (k_Y = 11/3), **both are Y-neutral**. Removing
the two from the full invariant span does leave an extra weak triplet (scratch: common annihilator of the other 170
fields, dimension 14). But a three-family Y can keep them, so this is not the mechanism.

### 5.2 What does survive: SU(6)₂ doublets, at every point

For the same Y, the four SU(6)₂ root generators
- (2, 0, 4) and (2, 2, 4), with Y = −1/2,
- (2, 0, 5) and (2, 2, 5), with Y = +1/2,

annihilate every one of the 63 Y-neutral invariant vectors individually. These are weak doublets connecting the two
SU(6)₂ weak blocks to the indices 4 and 5 of SU(6)₂. Their Γ_X sets (9 fields each) contain no Y-neutral field.

*A correction to the earlier note.* `test_rigid_vi_nonabelian` reported a 27-dimensional stabiliser with two extra
triplets at one generic point. The extra **triplets** are not common annihilators. With exact per-grade kernels at two
random points the weak-triplet count is again 3 (SU(2)_L plus two extra), so they are very likely generic, but that is a statement about generic
points, which a fixed numerical point bounds only from above. The **doublets** above are pointwise and therefore
rigorous. The conclusion of the earlier note (this Y is not the Standard Model) stands, now with an exact reason.

### 5.3 The complete A5 search: not finished

- *Gluing sets.* A5 has 68 charged root generators outside H. Their sets Γ_X have 2 to 20 fields: 2 for the SU(6)₁
  block SU(2), 5 for the SU(6)₂ block SU(2)s, 9 for the doublets.
- *Exact gluing search* (§2, with the Weyl chamber of the SU(4)² × SU(2)⁵ × U(1)⁶ centraliser: 34 roots, 11 simple):
  stopped after 6000 nodes (10 min). 71 % of the nodes were pruned by the chamber, and no solution had been found.
  Plain enumerations without the chamber or without the unified branching were slower. Its size is unknown.
- *Float MILP with every gluing condition imposed up front* (k_Y ≤ 100, Y-neutral FI support, chamber):
  - every proposal needs at least 13 neutral fields;
  - 93 proposals were checked (83 without and 10 with Weyl-orbit cuts), and the exact search on each found no
    three-family Y;
  - the loop did not converge: each 13-field cut removes little, and the deletion filter for smaller cores costs
    about 5 minutes per core.
- Status: A5/A6 **open**. Every hypercharge found so far is excluded, and a gluing-compatible one has not been found.

## 6. Status table: three SM families in the pure-shift rigid models

The labels mean the following.
- **excluded (exact)**: an exact argument for every vacuum, no bound on k_Y.
- **excluded (numerical)**: a float MILP with exact cores, k_Y ≤ 100 or a coefficient bound.
- **open**: not settled.

*Class VI, colour inside SU(7)* (24 subgroups, `notes/rigid-vi-three-families.md`):

| subgroups | weak SU(2)_L | status | where |
|---|---|---|---|
| A1, A2 | root of an SU(6) + SU(2)_b + SU(2)_c | excluded (exact): an SU(2) survives generically | vi-three §2 |
| A3, A4 | 2 + 2 + 2 in one SU(6) | excluded (exact): SU(6)-like group survives | vi-three §2 |
| **A5, A6** | root of SU(6)₁ + 2 + 2 in SU(6)₂ (and mirror) | **open**; every Y found excluded pointwise | §5 |
| B1, B2, B4, B5 | root of SU(7) + root of an SU(6) + SU(2)_b/c | abelian vacua sampled, no Y; non-abelian open | vi-three §4 |
| B3, B8 | root of SU(7) + 2 + 2 + 2 in an SU(6) + … | excluded (exact): extra triplets | vi-three §2 |
| B6, B7 | root SU(7) + root SU(6) + 2 + 2 + SU(2)_b + SU(2)_c | excluded (numerical); B7 now by exact mirror | vi-nonabelian §3, §1 |
| S1–S4 | spin-1 + doublet blocks | excluded (numerical), now in a test; S2–S4 by exact mirror | §4 |
| C1–C4 | spin-1 blocks | excluded: extra bosons at the generic point (float SVD) | vi-three §2 |
| D1, D2 | two roots of SU(7) + … | conflict-free vacua all fail; non-abelian open | vi-three §4 |

*Diagonal colour* (`notes/rigid-diag-colour.md`):

| case | status | where |
|---|---|---|
| class V, colour across SU(7) × SU(6) | excluded (exact): no link field | diag §3.1 |
| product embeddings 6 = (3, 2), VI and VII | excluded (exact): no hypercharge or extra bosons | diag §3.3 |
| class VII, 14 three-family survivors | excluded (numerical): joint MILP infeasible | diag §4.3 |
| class VI, 6 three-family survivors | excluded (numerical): joint MILP infeasible | diag §4.3 |
| class VI #0, #2 (X-boson pair) | every Y found excluded pointwise (exact); all Y: numerical | §3.3 |
| class VI #4, #9 (leptoquark pair) | every Y found excluded pointwise (exact); all Y: numerical | §3.3 |
| class VI #5, #6, #10, #11 | **excluded (exact)** | §3.2 (scratch) |
| class VI #7, #8, #14, #15 | **excluded (exact)** | §3.2 (test) |
| class VI #12, #13 | **excluded (exact)** | §3.2 (scratch) |
| class VI #22, #23 | **excluded (exact)** | §3.2 (test) |
| class VI #1, #3 | **excluded (exact)** | §3.2 (scratch) |
| survivors with n ≠ 3; spin ≥ 3/2; sextets | not treated | diag §7 |

*Regular embeddings of the other vacua* (`notes/d4-rigidity.md` §7.4–§7.8): every hypercharge found is Georgi–Glashow
(SU(5) stays) or Pati–Salam-like (SU(4)_C stays after the D-terms), by the complete exact search of §7.8; status
there.

## 7. Open

1. **A5/A6.** Finish the exact gluing search. Candidate speed-ups:
   - canonicalise affine pieces under the centraliser Weyl group, not only by the chamber;
   - use multiplets of generators instead of single roots for Γ_X, which gives smaller sets;
   - run on a less loaded machine. The search is self-contained (`_glued_search` in the test) and needs only
     `test_rigid_vi_three._Embedding("A5")`.
2. **Diagonal #1, #5, #12** are scratch-only: #5 and #12 (2–5 min) could join the test on a faster machine.
3. **#0, #2, #4, #9 for all hypercharges**: run the gluing search. Their Y's found so far are excluded pointwise.
4. **B1-type and D1/D2 with non-abelian vevs**: the gluing search applies unchanged, and it would make the abelian
   sampling of vi-three §4 unnecessary.
5. **The generic-point stabiliser claims** of earlier tests (random rational point) are upper bounds on the generic
   stabiliser. Where an exclusion relies on them, a common-annihilator (pointwise) check or the gluing criterion
   would make it rigorous.
6. The mirrors do not preserve twist sectors. Whether they extend to symmetries of the superpotential was not checked.

## Reproduce

```bash
source scripts/env.sh; export PYTHONPATH=$PWD/src:$PWD/tests
pytest -q tests/test_rigid_shift_nogo.py      # ~2 min on a loaded machine
```
