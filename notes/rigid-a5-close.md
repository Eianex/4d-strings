# Closing the open cases of the pure-shift three-family no-go (A5, B1, D1, the diagonal pairs, the generic-point claims)

*opus-5.5-high (subagent), 2026-12-15. Follows `notes/rigid-shift-nogo.md` (gluing criterion, exact mirrors, its §6
table) and `notes/rigid-vi-three-families.md`, `notes/rigid-vi-nonabelian.md`, `notes/rigid-diag-colour.md`.
Test: `tests/test_rigid_a5_close.py` (4 tests, exact; 4 minutes on this loaded machine, about 2.5 of them
building the shared class-VI model data). Scratch scripts: the session scratchpad (not committed); every number
that a conclusion rests on is either in the test or quoted with how it was obtained.*

## Summary

- **The question.** On the original rigid A₈³ lattice (class VI, pure central shift, no Wilson lines), is there a
  vacuum with exactly SU(3) × SU(2) × U(1)_Y and three Standard-Model families? The previous note closed most
  subgroups. It left open A5/A6, the non-abelian vacua of B1-type and D1/D2, the diagonal-colour pairs #0/#2 and
  #4/#9 for all hypercharges, and several exclusions that rested on the stabiliser at one random point.
- **What is now closed, exactly** (any vevs, abelian or not, no bound on k_Y):
  - B1, B2, B4, B5, B3, B8, D1, D2, S1–S4 (all in the test) and B6, B7 (scratch, same search): no hypercharge
    gives three families and glues every charged root generator (§2, §5).
  - A1, A2, A3, A4, C1, C2, C3, C4 (test): a weak doublet-block root generator annihilates **every** H-invariant
    vector, whatever Y is (§3). Every vacuum keeps that block's SU(2) apart from SU(2)_L: an extra weak triplet of
    gauge bosons. This replaces the random-point stabiliser argument by a pointwise one.
- **A bug in a shared helper, found and fixed here** (§1). `test_rigid_diag_colour._H` gives every weak lowering
  root coefficient 1. For a diagonal SU(2)_L that mixes doublet and spin-1 blocks this is not an sl(2) triple, and
  it finds too few invariant fields (S1: 63 instead of the correct 65). The test uses a corrected class `_Hsl2`.
  The earlier results that used `_H` with doublet blocks only, or with a single block, are unaffected.
- **The diagonal X-boson pair #0/#2: glued three-family hypercharges exist** (§4). The exact search finds
  hypercharges with k_Y = 10/3, so sin²θ_W = k₂/(k₂ + k_Y) = 2/(2 + 10/3) = **3/8**, the classic GUT value. No single
  charged root, and in fact no charged generator at all, annihilates all their Y-neutral invariant vectors. They
  die instead at the **FI term**: minus the FI vector is not in the cone of the 32 Y-neutral weights (exact
  Farkas certificate). So no D-flat vacuum, abelian or not, carries them. The complete search over #0 was not
  finished (§4.3).
- **#4/#9** (the leptoquark pair): no glued three-family hypercharge in the part of the search done (§4.3).
- **A5/A6 stays open** (§6). Every handle tried this session gives the same picture: the conditions are only
  satisfiable by Y's that keep the four SU(6)₂ doublet generators, but no complete proof was reached.
  - A Knuth estimate of the exact search tree gives 10⁶–10⁸ nodes, which is days of CPU on this machine.
  - The 8 SU(6)₂ doublet gluing sets reduce, modulo the Weyl group (order 18 432), to 53 affine pieces of
    dimension 9–13.
  - An exact SMT relaxation (each family group takes an SM value or cancels another group) is satisfiable with
    all gluing conditions, so the obstruction is not local.
- **In plain words.** Of the 24 class-VI three-family subgroups with colour in SU(7), 22 now have an exact,
  pointwise reason why the Standard Model does not appear; only A5/A6 remain. For diagonal colour, the pairs
  #0/#2 and #4/#9 are not finished. The new feature is
  the first glued three-family hypercharge with sin²θ_W = 3/8. It fails only at the FI (D-term) condition.

## 1. Spin-1 blocks need the sl(2) coefficients

**Status: `numerical`, exact** (`test_spin1_blocks_need_the_sl2_coefficients`).

Take SU(2)_L as the diagonal of blocks: doublet blocks with raising root E_d, and spin-1 blocks with raising roots
E₁, E₂ (3 consecutive indices). Write J₊ = Σ E (all coefficients 1) and J₋ = Σ c F.
- Then [J₊, J₋] = h = Σ c H, and [h, E_d] = 2c_d E_d.
- For a spin-1 block, [h, E₁] = (2c₁ − c₂) E₁ and [h, E₂] = (2c₂ − c₁) E₂.
- So h is a correct Cartan element ([h, E] = 2E) exactly when c = 1 on doublet roots and c = 2 on spin-1 roots.

`test_rigid_shift_nogo._Blocks` already has this. `test_rigid_diag_colour._H` uses c = 1 everywhere. That is
proportional to the correct choice when there is one block only, or only doublet blocks, but **not** when doublet
and spin-1 blocks are mixed. The invariants are then those of a larger algebra, which is too strong:
- S1 (doublet + spin-1 + two doublets): 63 effective fields with `_H`, 65 with the correct coefficients, as in the
  exact S1 test of the previous note;
- D1 with `_H` even shows a charged generator killing every invariant, which is false: with the right coefficients
  every gluing set is non-empty.

The test class `_Hsl2` fixes this and agrees with `_H` for doublet-only embeddings (B1: 153 fields both ways).

*Consequence for older results (idea to check).* `notes/rigid-diag-colour.md` uses `_H` for every diagonal
embedding. Any of its statements about a weak SU(2) that mixes doublet and spin-1 blocks should be rechecked with
the corrected coefficients. Results for doublet-only weak groups, like all those of §4 here, are unaffected.

## 2. B1-type, B3 and D1: no glued three-family hypercharge

**Status: `numerical`, exact** (`test_b1_b3_d1_have_no_glued_three_family_hypercharge`).

*Method.* This is the gluing search of `notes/rigid-shift-nogo.md` §2, unchanged in logic. Y runs over t′, the
Cartan of the commutant of H. The search finds every Y that satisfies both:
1. the net chiral content is exactly three SM families plus vector-like pairs;
2. for every root generator X of G that carries SU(3) × SU(2) charge and is not itself in H, some field moved by X
   is Y-neutral. Otherwise X annihilates every vev of every vacuum with this Y, and an extra charged gauge boson
   survives (reductive stabiliser, `literature`: Kempf–Ness / Matsushima, as in the earlier notes).

There is no bound on k_Y and no assumption on the vevs. The FI term is not used.

*Two improvements.*
- **The Weyl reduction is now checked, not assumed.** Y may be restricted to a closed Weyl chamber of the
  centraliser, but only if the whole search problem is invariant under that Weyl group. The test checks, in exact
  arithmetic:
  - the given simple roots form a simple system (integer, non-positive off-diagonal Cartan entries, and a
    positive-definite Gram matrix in the metric of t′);
  - each reflection permutes the effective fields (same multiplet, reflected weight);
  - each reflection maps every family group to a group of the same shape and multiplicity;
  - each reflection maps the collection of gluing sets onto itself.

  The same check was run in scratch for #0, #4 and D1, B3 (all pass).
- **Exact integer arithmetic with incremental normal forms.** An affine form v·c + a is stored as an integer
  vector over a common denominator. Each node updates the normal forms with one row operation instead of a full
  reduction. The search is the same; it is just about 5–10 times faster than with `Fraction`.

*Results.*

| subgroup | weak SU(2)_L | dim t′ | fields | charged roots (distinct Γ) | nodes | glued 3-family Y |
|---|---|---:|---:|---|---:|---|
| B1 | root SU(7) + root SU(6)₂ + SU(2)_c | 17 | 153 | 54 (21) | ≈ 600–1700 (depends on order) | **none** |
| B3 | root SU(7) + 2 + 2 + 2 in SU(6)₂ + SU(2)_b + SU(2)_c | 14 | 90 | 56 (16) | 13 | **none** |
| D1 | two roots SU(7) + two roots SU(6)₁ + doublet and spin-1 in SU(6)₂ + SU(2)_a | 12 | 42 | 86 (29) | 8 | **none** |

By the exact mirrors (`test_class_vi_mirror_symmetries_are_exact`): B2, B4, B5 follow from B1, B8 from B3, and D2
from D1.

*Why this matters for B1.* The previous notes could only sample abelian D-flat vacua of B1 (526 of them, none with
a hypercharge), and they found one exact vacuum with a Pati–Salam-like SU(4) × SU(2) × SU(2). The new statement
covers every vacuum, non-abelian ones included. **Whatever the vevs, a B1 vacuum with three SM families keeps an
extra charged gauge boson.**

## 3. A1–A4, C1–C4: a block SU(2) that never glues

**Status: `numerical`, exact, pointwise** (`test_a1_a3_c1_c2_keep_a_block_su2_at_every_point`).

The previous exclusions of these subgroups were "the stabiliser of a generic H-invariant point is too large",
computed at one random rational point (exact for A1, A3; float SVD for C1–C4). One point gives only an upper bound on
the generic stabiliser, so this was not rigorous.

The pointwise version is stronger and simple. In each subgroup the raising root of one weak doublet block
annihilates every H-invariant effective field:

| subgroup | weak SU(2)_L | dead block root(s) |
|---|---|---|
| A1 | root of SU(6)₂ + SU(2)_b + SU(2)_c | (2, 0, 1) |
| A3 | 2 + 2 + 2 in SU(6)₂ | (2, 0, 1), (2, 0, 3), (2, 0, 5) |
| C1 | spin-1 in SU(7) + doublet in SU(6)₁ + two spin-1 in SU(6)₂ + SU(2)_b + SU(2)_c | (1, 0, 1) |
| C2 | spin-1 in SU(7) + spin-1 in SU(6)₁ + doublet and spin-1 in SU(6)₂ + SU(2)_b + SU(2)_c | (2, 0, 1) |

Each root has H-weight 2T₃ = 2, colour singlet: it is a weak-triplet generator. Every vev of a vacuum keeping H is
H-invariant, so this generator fixes every vev, for every Y and every vacuum. With reductivity, the vacuum keeps
the SU(2) of that block on top of the diagonal SU(2)_L: **an extra W-like triplet.** The mirrors give A2, A4, C3,
C4. (C1 and C2 use the corrected sl(2) of §1; with it, their gluing set for that root is still empty.)

## 4. The diagonal-colour pairs #0/#2 and #4/#9 for all hypercharges

### 4.1 Which subgroups

**Status: `numerical`, exact** (scratch).

#0 is `test_rigid_diag_colour._E3`: colour diag(3̄ of SU(7), 3̄ of SU(6)₂), weak diag(doublet of SU(6)₁, doublet
of SU(6)₂); k₃ = 2, k₂ = 2. #4 is `_EGG`: colour diag(3̄ of SU(7), 3̄ of SU(6)₂), weak a root of SU(7); k₃ = 2,
k₂ = 1. #2 and #9 are their SU(6)₁ ↔ SU(6)₂ mirrors:
- each of the 3 recorded hypercharges of #2 gives exactly three families for the mirrored #0, and none of them does
  for #0 itself;
- for #9, 6 of the 18 recorded hypercharges of #4 map literally onto hypercharges of #9 under the mirror, and
  every Y of #9 commutes with the mirrored #4.

### 4.2 #0: glued three-family hypercharges with sin²θ_W = 3/8, killed by the FI term

**Status: `numerical`, exact** (scratch search; scratch exact Farkas certificates).

The exact gluing search on #0 (t′ of dimension 16, 155 effective fields, 78 charged roots, 24 distinct Γ) finds
**two** hypercharges (so far, see §4.3) that pass every condition:

    Y₁ = 1/4 1/4 1/2 1/2 −1 0 0 2/3 0 0 1/2 0 0 1/6 0 −5/2 3/4 20 −35/2 −1/2 25/2 1/4
    Y₂ = 1/4 1/4 1/4 0 −3/4 0 0 2/3 0 0 1/2 0 0 1/6 0 −2 1/2 17 −15 −1/2 35/4 1/4

For both:
- Y commutes with H, and ⟨Y, L⟩ = 0;
- the net chiral content is exactly three SM families;
- k_Y = 2|Y|² = 10/3. With k₂ = 2 this gives sin²θ_W = 2/(2 + 10/3) = 3/8 at the string scale, the SU(5) value;
- they are **glued pointwise**. The common annihilator of all 32 Y-neutral H-invariant vectors is SU(3) × SU(2)
  plus 7 neutral generators (dimension 18), with no charged generator. At one random point of their span the
  stabiliser has dimension 24, with two extra colour-triplet weights. That is an upper bound on the generic
  stabiliser and is not used.
- **The FI term cannot be cancelled.** A D-flat vacuum needs Σ‖φ_μ‖² μ = −L on t′, summed over Y-neutral weights.
  So −L must lie in the cone of the 32 Y-neutral weights. It does not. Exact Farkas vectors y with y·μ ≥ 0 on all
  32 weights and y·L > 0, in the t′ basis of `test_rigid_diag_colour._H("VI", _E3)`:

      y₁ = 0 −1/46 −1/1104 −7/368 0 0 −1/828 −1/1104 1/96 −25/6624 0 59/1104 0 1/2208 13/2208 0
      y₂ = 0 13/288 11/144 −17/288 0 0 0 0 −1/96 1/288 0 1/18 0 0 −5/288 0

  This uses the standard perturbative D-term with the anomalous FI term (`literature`, as in all earlier notes). It
  holds for any vevs, abelian or not.

*Reading.* As far as these notes go, this is the first hypercharge in the rigid models that gives three families, glues every charged
generator and has the GUT value of the weak angle. It fails only because the fields it leaves neutral all push the
D-term the same way as the FI term. So it is excluded only by the FI condition.

### 4.3 What remains for #0 and #4

At the time of writing, the exact searches on #0 and #4 (scratch, resumable work queue) had not finished. #0 had
done about 90 000 nodes (138 subtrees closed, 17 queued) and found only Y₁, Y₂. #4 had done about 300 000 nodes
(86 subtrees closed, 18 queued) and found nothing. Both runs are
exact and their subtrees close one by one. Status: `conjecture` that #0/#2 and #4/#9 have no SM vacuum (every Y
found so far is excluded exactly). A finished run would make it exact; the remaining work is CPU only.

## 5. S1–S4 and B6/B7 with the exact search

**Status: `numerical`, exact** (S1 in the test; B6 scratch with the same search and the same Weyl check).

Both were excluded before only by a float MILP with k_Y ≤ 100 that also used the FI condition. The exact gluing
search with the corrected sl(2) settles them for every k_Y, without the FI condition:

| subgroup | weak SU(2)_L | dim t′ | fields | charged roots (distinct Γ) | nodes | glued 3-family Y |
|---|---|---:|---:|---|---:|---|
| S1 | doublet + spin-1 in SU(6)₂ + SU(2)_a + SU(2)_c | 15 | 65 | 56 (15) | 46 | **none** |
| B6 | root SU(7) + root SU(6)₁ + 2 + 2 in SU(6)₂ + SU(2)_b + SU(2)_c | 14 | 88 | 80 (34) | ≈ 4 300 | **none** |

The S1 centraliser simple roots found here are exactly those of `test_rigid_shift_nogo._SIMPLE_S1`. Mirrors: S2–S4
from S1, B7 from B6.

## 6. A5/A6: still open

**Status: `conjecture`** that A5 has no SM vacuum.

What was tried:
1. **Exact gluing search, faster.** The same search as for B1, 5–10 times faster. A Knuth estimate (random probes
   of the search tree with chamber pruning) gives a tree of 10⁶ to 10⁸ nodes, mean about 2 × 10⁷. At about 40
   nodes per second that is days.
2. **Isomorph-free enumeration with the full Weyl group.** The centraliser Weyl group (SU(4)² × SU(2)⁵, order
   18 432) acts faithfully on the 172 effective fields. It maps the 29 distinct gluing sets and the 400 family
   groups to themselves (exact). The plan was to branch on gluing first, modulo the Weyl group, then run the family
   search on each leaf. A Knuth estimate shows about 5 × 10¹⁰ gluing paths before symmetry, so this is hopeless
   too. Restricted to the 8 SU(6)₂ doublet gluing sets, the enumeration gives 53 Weyl-inequivalent affine pieces of
   dimension 9–13. Each still needs a full family search.
3. **Exact SMT (z3, rational linear arithmetic).**
   - The *local* relaxation is satisfiable with every gluing condition in about 7 minutes. Here each family group
     either takes an SM value or equals the charge of an opposite-sign group of the same shape, plus the first
     moments and the chamber.
   - Its solution fails the exact counting.
   - Adding the exact counting constraints lazily (CEGAR) did not converge in 30 minutes.
   So the A5 obstruction, if it exists, is not local: it needs the exact multiplicities.
4. **The FI cone as an extra prune** (exact Farkas): no measurable reduction of the estimated tree.

What is known (exact):
- the known A5 hypercharge (k_Y = 11/3) keeps four SU(6)₂ doublet generators at every point (previous note);
- these four doublet gluing sets consist of the fields with index 4 (or 5) of SU(6)₂ occupied:
  - the 6 of SU(6)₂;
  - the (6₁, 6₂) link fields with an SU(6)₁ index in the centraliser SU(4);
  - four components of the 20 of SU(6)₂ × 2_a.

  For the known Y all nine fields of each set carry |Y| = 1/2.

Next step (`idea to check`): split the search on the 53 doublet pieces and run the family search on each piece
on a faster machine. Alternatively, prove that on every three-family Y the nine fields of Γ(2, 0, 4) carry the same
charge. The data point in that direction.

## 7. Final table: three SM families on the original rigid A₈³ lattice (class VI, pure shifts)

Labels:
- **exact**: an exact argument for every vacuum and every k_Y (in a test or quoted with its scratch run);
- **exact (FI)**: exact, using in addition the perturbative D-term condition with the FI term;
- **numerical**: float MILP with a k_Y bound;
- **open**: not settled.

*Class VI, colour inside SU(7)* (24 subgroups):

| subgroups | status | reason | where |
|---|---|---|---|
| A1, A2 | **exact** | block SU(2) of SU(6) never glues (pointwise) | §3, test |
| A3, A4 | **exact** | three block SU(2)s never glue (pointwise) | §3, test |
| **A5, A6** | **open** | every Y found keeps 4 SU(6)₂ doublets; complete search not finished | §6 |
| B1, B2, B4, B5 | **exact** | no glued three-family Y | §2, test |
| B3, B8 | **exact** | no glued three-family Y | §2, test |
| B6, B7 | **exact** | no glued three-family Y | §5 (scratch) |
| S1–S4 | **exact** | no glued three-family Y (corrected sl(2)) | §5, test |
| C1–C4 | **exact** | block SU(2) never glues (pointwise; corrected sl(2)) | §3, test |
| D1, D2 | **exact** | no glued three-family Y (corrected sl(2)) | §2, test |

*Diagonal colour, class VI* (from `notes/rigid-diag-colour.md` and `notes/rigid-shift-nogo.md`):

| case | status | where |
|---|---|---|
| #0, #2 (X-boson pair) | glued Y with sin²θ_W = 3/8 exist, excluded by the FI term (exact); search unfinished | §4 |
| #4, #9 (leptoquark pair) | no glued Y in the part searched; search unfinished | §4 |
| #1, #3, #5–#8, #10–#15, #22, #23 | exact (previous note) | shift-nogo §3 |
| 6 other three-family survivors of class VI; 14 of class VII | numerical (joint MILP) | diag §4.3 |

## Reproduce

```bash
source scripts/env.sh; export PYTHONPATH=$PWD/src:$PWD/tests
pytest -q tests/test_rigid_a5_close.py      # ~2-4 min
```
