# Three-family vacua of the rigid A₈³ class VI with colour inside SU(7): what exists and what blocks the Standard Model

*opus-5.5-high, 2026-12-15. Follows `notes/rigid-three-families.md` (§1 and open item 3) and
`notes/rigid-family-number.md`. Test: `tests/test_rigid_vi_three.py` (4 tests, about 2 minutes). Scratch
scripts and logs: `agents/opus-5.5-high/rigid/vi_three/` (summary in `results.log` there).*

Class VI is the central shift a = (2,4,2,2,4,0,0,0,0,0,3,1,2,3,4,5,0,0,1,4,0,0), with 436 massless
left-handed twisted fields. G = SU(7) × SU(6)₁ × SU(6)₂ × SU(2)_a × SU(2)_b × SU(2)_c × U(1)³, and one U(1)
is anomalous (FI vector L = sum of all charges).

## Summary

- **The 48 embeddings are 24 subgroups.** Class VI has 520 family-type embeddings with n = 3. 256 of them pass
  the FI cone test, and 48 of those have colour only in SU(7). Colour 3 and 3̄ give the same subgroup, so
  the 48 are 24 subgroups H = SU(3)_C × SU(2)_L. In 14 of them SU(2)_L is a diagonal of doublet blocks only.
  In the other 10 it contains a spin-1 block. Status: `numerical` (float LP, as in the class-VII scan).
- **The cone test is passed with genuine H-invariant vevs, not only with Cartan-neutral weights.** For every
  doublet-only subgroup, −L is in the cone of the t′-weights of the H-invariant vectors. Here t′ is the
  Cartan of the commutant of H. Status: `numerical` (float LP); exact for B1, whose exact vacuum is below.
- **Which subgroups can reach exactly SU(3) × SU(2) at all** (§2). Any vacuum keeping H has its vevs in the
  H-invariant subspace, so its unbroken group contains the stabiliser of a generic H-invariant point.
  - That stabiliser is exactly SU(3) × SU(2) (dimension 11) for 10 of the 24 subgroups: A5, A6, B1, B2,
    B4–B7, D1 and D2. With a hidden centraliser it is exactly SU(3) × SU(2) for 4 more (S1–S4).
  - It is strictly larger, with SM-charged extra gauge bosons in every vacuum, for the other 10: A1–A4,
    B3, B8 and C1–C4.
  - Status: `numerical`, exact rational arithmetic, for the doublet-only subgroups; `numerical`, float SVD,
    for the spin-1 ones.
- **D-flatness without off-diagonal D-terms** (§3) is possible for B1, B2, B4, B5 (B1-type) and D1, D2. It is
  impossible for A5, A6, B6, B7 and S1–S4: their FI term can only be cancelled by non-abelian
  multi-component vevs, which we did not construct. Status: `numerical` (float MILP; exact for the explicit
  vacua).
- **No hypercharge** (§4).
  - Not one of the 526 distinct sampled D-flat vacua of the B1-type subgroups admits a hypercharge giving
    three SM families. Each vacuum was searched exhaustively.
  - All 16 conflict-free vacua of D1 and D2 fail too. These 16 are all such vacua, by a MILP enumeration
    with no-good cuts. Each fails already at the linear first-moment equations.
  - Status: `numerical`. Exact for each vacuum; complete for D1 and D2; sampled for the B1 type.
- **An explicit exact D-flat three-family vacuum** of B1 (§5) leaves **SU(4) × SU(2) × SU(2)**, a
  Pati–Salam-shaped group.
  - Colour sits in SU(4), and SU(2)_L is the *diagonal* of the two SU(2).
  - Its net chiral content is exactly **3 × (Q + u^c + d^c + L + e^c + ν^c)**, graded by a single U(1),
    X ∝ B − L.
  - So u^c and d^c have equal charge, and there is no hypercharge. Two cubic F-term sources pass astra's block
    rule.
  - Status: `numerical`, exact.
- **The obstruction in one sentence.** In every vacuum we could build with colour in SU(7), the generator that
  should separate u^c from d^c (T3_R of a right-handed SU(2)) is not available. It is either broken by the
  FI vevs or glued into the diagonal SU(2)_L that makes the family number 3. No explicit SM vacuum with
  colour in SU(7) was found in class VI. Status: `numerical` for the sampled and enumerated vacua;
  `conjecture` for class VI as a whole, because the non-abelian multi-component vacua are open.

## 1. The 24 subgroups

**Status: `numerical`** (`test_class_vi_three_family_embeddings_with_colour_in_su7`).

Re-derivation of the scan of `notes/rigid-three-families.md` §1 for class VI. A float LP (HiGHS) tests
whether −L lies in the cone of the weights neutral under the Cartan of SU(3) × SU(2). Results:

| colour in | n = 3 family-type | pass the cone test |
|---|---:|---:|
| SU(7) only | 116 | **48** |
| SU(6)₁ only or SU(6)₂ only | 96 each | 50 each |
| diagonal of SU(7) and an SU(6) | 64 each | 32 each |
| diagonal of SU(6)₁ and SU(6)₂ | 64 | 28 |
| diagonal of all three | 20 | 16 |
| **total** | **520** | **256** |

The test checks that each of the 48 has its 3 ↔ 3̄ partner (the same subgroup), leaving 24 subgroups.
Colour is always the SU(3) on indices 0–2 of SU(7) (7 = 3 + 1 + 1 + 1 + 1, up to the Weyl group).
SU(2)_L is a diagonal of blocks, written (factor, first index):
- (0, i) is a block of SU(7);
- (1, i) and (2, i) are blocks of SU(6)₁ and SU(6)₂;
- (3, 0), (4, 0), (5, 0) are SU(2)_a, SU(2)_b, SU(2)_c.

Mirror pairs under SU(6)₁ ↔ SU(6)₂ or SU(2)_b ↔ SU(2)_c are listed together.

| type | weak SU(2)_L blocks | k₂ | generic stabiliser | conflict-free FI support |
|---|---|---:|---|---|
| A1, A2 | root of SU(6)₂ (or SU(6)₁) + SU(2)_b + SU(2)_c | 3 | 14: SU(3) × SU(2) × SU(2) | yes |
| A3, A4 | 2 + 2 + 2 in SU(6)₂ (or SU(6)₁): family SU(3) | 3 | 43: SU(3) × SU(6)-like | yes |
| A5, A6 | root of SU(6)₁ + 2 + 2 in SU(6)₂ (and mirror) | 3 | **11 = SU(3) × SU(2)** | **no** |
| B1, B2, B4, B5 | root of SU(7) + root of an SU(6) + SU(2)_b or _c | 3 | **11** | **yes (10 vevs)** |
| B3, B8 | root of SU(7) + 2 + 2 + 2 in an SU(6) + SU(2)_b + SU(2)_c | 6 | 34 (extra 18: six more SU(2)_L triplets) | yes |
| B6, B7 | root of SU(7) + root of one SU(6) + 2 + 2 in the other + SU(2)_b + SU(2)_c | 6 | **11** | **no** |
| S1–S4 | doublet + triplet in an SU(6) + SU(2)_a + SU(2)_b or _c | 7 | 21 = H + 10 hidden | no |
| C1, C4 | triplet in SU(7) + doublet in one SU(6) + two triplets in the other + SU(2)_b + SU(2)_c | 15 | 22 (extra 11) | no |
| C2, C3 | triplet in SU(7) + triplet in one SU(6) + doublet and triplet in the other + SU(2)_b + SU(2)_c | 15 | 18 (extra 6) | no |
| D1, D2 | two roots of SU(7) + 2 + 2 in one SU(6) + 2 + 3 in the other + SU(2)_a | 10 | **11** | **yes (9 vevs)** |

k₂ is the level of SU(2)_L: 1 per doublet block and 4 per triplet block. "Extra" counts gauge bosons that
carry SM charge but are not in SU(3) × SU(2) × U(1).

## 2. Method: H-invariant effective fields and the generic stabiliser

**Status: method as in `notes/rigid-three-families.md` §2. Numbers: `numerical` (exact for doublet blocks;
float for spin-1 blocks, since √2 appears).**

*Effective fields.*
- Let t′ be the Cartan of the commutant of H: the elements of the 22-dimensional Cartan that pair to zero with
  the colour roots and with every weak block root. It has dimension 17 for most subgroups.
- In each multiplet, the H-invariant vectors split into t′-weight spaces. For an H-invariant v of weight μ, the
  Cartan D-term is |v|²μ exactly.
- So the FI problem becomes an LP on "effective fields" (multiplet, μ, v). There are 88 to 183 of them,
  depending on the subgroup. No t′-weight space carries more than one invariant for the doublet-only
  subgroups.

*Off-diagonal D-terms.*
- Two effective fields a, b of the same multiplet **conflict** if ⟨v_a|E_r|v_b⟩ ≠ 0 for some root r. This is
  computed exactly; only roots whose t′-projection is μ_a − μ_b can contribute.
- A conflict-free support with positive weights is D-flat. Every such vacuum below is re-checked exactly
  against all 108 roots and all pairs.
- This is sharper than the rule of the class-VII note, which excluded every pair whose μ's differ by a
  projected root.

*The generic stabiliser bounds the unbroken group.*
- The unbroken algebra of any vacuum that keeps H contains the stabiliser of a generic point of the
  H-invariant subspace. This holds because stabiliser dimension is upper semicontinuous and the generic
  one is minimal.
- `test_generic_invariant_point_bounds_the_unbroken_group` computes it exactly for A1, A3, A5, B1 and B6. It
  uses all effective fields with independent rational coefficients.
  - A1 keeps SU(3) × SU(2) × SU(2) (dimension 14): an SU(2) factor stays separate in every vacuum, so its
    gauge bosons carry weak charge. The reason: no massless field is charged under two of the three SU(2)s
    that make up SU(2)_L, so an H-invariant vev is invariant under each SU(2) separately.
  - A3 keeps an SU(6)-like group (dimension 43), like the class-VII family-SU(3) embedding.
  - A5, B1 and B6 reach exactly SU(3) × SU(2): their character is the adjoint of SU(3) × SU(2) and nothing
    else.

## 3. D-flatness without non-abelian vevs

**Status: `numerical`** (float MILP, `test_conflict_free_fi_supports` for A5 and B6; scratch `milp.py` and
`spin1.py` for the rest).

The question is whether there are effective fields with weights w ≥ 0, no two of them in conflict, such that
Σ w μ = −L on t′.
- **No** for A5, A6, B6, B7 and S1–S4. The plain LP is feasible, but every solution uses conflicting pairs. So
  a vacuum there needs vevs whose D-terms cancel between components of one multiplet under the non-abelian
  commutant. These are the non-abelian multi-component vevs, which were not constructed here. The LP
  feasibility of the cone does not imply that they exist: for a non-abelian commutant the moment-map image is
  smaller than the weight cone.
- **Yes** for B1, B2, B4 and B5 (smallest supports have 10 vevs), and for D1 and D2 (9 vevs).
- **Yes** for A1–A4, B3 and B8 too, but those are excluded by §2.

## 4. No hypercharge in the conflict-free vacua

**Status: `numerical`.** Exact for each vacuum (rational t′-weights and `survey.hypercharge_search`);
exhaustive for D1 and D2; sampled for the B1 type.

For a vacuum with support S, a hypercharge must:
- lie in t′ and kill every vev weight μ_S;
- make the net chiral content, graded by (colour weights, 2T3, Y), exactly three SM families plus vector-like
  pairs.

The search of the survey decides this exactly for each support. It is a depth-first search on the net weights
of the unbroken commutant torus.

- **B1 type.** The root-difference-free LP sampler was run with the exact conflict rule, and every vertex
  support was pruned to an inclusion-minimal FI support. That gave 178, 110, 113 and 125 distinct D-flat
  vacua for B1, B2, B4 and B5. **None admits a hypercharge.** 68 of them already fail the linear first-moment
  equations; the others fail in the depth-first search.
- A joint MILP was also tried. It takes Y as a variable together with the support, imposes the first-moment
  equations (and, in a second version, the exact "SM value or cancelling partner" pairing for the coloured and
  doublet shapes), and cuts each failing support together with all its supersets. About 30 of its proposals
  were tested and none admits a hypercharge. The full pairing version hit the 600 s time limit, so the B1 type
  is **not** settled exhaustively.
- **D1 and D2.** These have only 42 effective fields. A MILP with no-good cuts enumerates every inclusion-minimal
  conflict-free FI support: **8 for D1 and 8 for D2, all with 9 vevs, and every one fails the first-moment
  equations.** A superset of a support with no Y has no Y either, so **no conflict-free D-flat vacuum of D1 or
  D2 has a hypercharge.** The MILP part is float, so the status is `numerical`.

The hypercharge solutions found for the B1 commutant torus *before* any vev all need about 34 specific
effective fields to be Y-neutral. Those 34 do not admit a conflict-free FI support (scratch `yfirst.py`). This
is the same tension seen from the other side.

## 5. An explicit B1 vacuum: three Pati–Salam-like families graded only by B − L

**Status: `numerical`, exact** (`test_a_d_flat_b1_vacuum_keeps_su4_x_su2_x_su2_and_has_no_hypercharge`).

*Embedding.* Colour on indices 0–2 of SU(7). SU(2)_L is the diagonal of three blocks:
- the root SU(2) on indices 3, 4 of SU(7);
- the root SU(2) on indices 0, 1 of SU(6)₂;
- SU(2)_c.

So k₂ = 3. Inside SU(7) this looks like a Georgi–Glashow SU(5) on indices 0–4, with SU(2)_L shared with
SU(6)₂ and SU(2)_c.

*Vacuum.*
- 16 H-invariant vevs from all four sectors. One of them is a two-component vector; the others are single
  weights.
- |vev|² ∝ 116 : 116 : 96 : 96 : 104 : 40 : 128 : 64 : 48 : 48 : 96 : 48 : 48 : 48 : 48 : 48. This is unique
  on the support, since the 16 t′-weights are independent.
- The test checks exactly that ⟨v_a|E_r|v_b⟩ = 0 for all roots and all pairs, and that
  Σ_f w_f Σ_q |c_q|² q / |v_f|² = −L.

*Unbroken group.* **SU(4) × SU(2) × SU(2)**: dimension 21, rank 5, root systems of 12, 2 and 2 roots.
- SU(4) sits on indices {0, 1, 2, 6} of SU(7) and contains colour.
- The two SU(2) are built on the SU(7) block {3, 4} and the SU(6)₂ block {0, 1}. SU(2)_c does not survive
  as a separate factor. SU(2)_L is the diagonal of the two SU(2).
- Under H the adjoint decomposes as 8 + 3 + 3̄ + 1 + 3 + 3.

*Net chiral content.*
- The only element of the unbroken Cartan that commutes with SU(3)_C × SU(2)_L is X, the B − L generator of
  SU(4).
- Under (colour, T3, X) the net content is exactly three copies of Q, u^c, d^c, L, e^c and ν^c, with X in the
  ratios of B − L: X(Q) : X(u^c) = X(d^c) : X(L) : X(e^c) = X(ν^c) = 1/3 : −1/3 : −1 : 1.
- Because X(u^c) = X(d^c), no multiple of X can be the hypercharge, which needs −2/3 and +1/3. The missing
  generator is T3_R. In this vacuum the second SU(2), which would be SU(2)_R in a Pati–Salam reading, is glued
  into the diagonal SU(2)_L.
- Taking one of the two SU(2) alone as SU(2)_L is a different embedding, and its family number is not 3.
- So **sin²θ_W is not defined** for this vacuum. The level of SU(2)_L is k₂ = 3. With a Pati–Salam
  hypercharge it would be 3/(3 + k_Y).

*F-flatness.* It fails. The twisted fields S = −(q₄ + q₅) (twist 2) and S′ = −(q₄ + q₇) (twist 1) are massless
and couple as S φ₄ φ₅ and S′ φ₄ φ₇ (vev positions in the test's `_VACUUM`). Both satisfy:
- twist sum 0 mod 6;
- H-momentum (1, 1, 1);
- astra's `factor_allowed` (R033).

The full charge test (scratch `ps.py`, with the block rule) finds these two as the lowest sources. At degree
4 a candidate is excluded by the block rule.

*Reading.* This is the closest class-VI analogue of the class-VII result:
- class VII gave a three-family SU(6) × SU(6) × Sp(6) vacuum with a valid hypercharge;
- class VI gives a three-family vacuum with colour in SU(7) and a smaller, Pati–Salam-shaped group, but with
  no hypercharge.

## 6. The obstruction, precisely

For three SM families with colour in SU(7) in class VI, everything we could check closes off one of the
routes:
1. **10 of the 24 subgroups** keep SM-charged extra gauge bosons in every vacuum (§2), exactly or
   numerically.
2. **A5, A6, B6, B7 and S1–S4** cannot cancel the FI term without non-abelian multi-component vevs (§3,
   MILP).
3. **D1 and D2**: every conflict-free D-flat vacuum (16 in all) has no hypercharge (§4).
4. **B1, B2, B4, B5**: no hypercharge in 526 sampled conflict-free D-flat vacua (§4). Their best vacuum
   is the B − L-graded Pati–Salam-shaped one of §5, which also fails F-flatness at cubic order.

The precise failing condition is the hypercharge: the unbroken torus of a D-flat vacuum never contains a Y
that separates u^c from d^c. Where we could test F-flatness, it fails too, through cubic S·φ·φ sources that
pass the block rule.

## 7. Open

1. **Non-abelian multi-component vacua** for A5, A6, B6, B7 and S1–S4. Their generic stabiliser is exactly
   SU(3) × SU(2) (with a hidden factor for S1–S4), so they are the remaining candidates. The D-flat problem
   reduces to the commutant of H acting on the H-invariant subspace. Its semistable points could be found from
   holomorphic invariants (GIO) of the commutant. `conjecture`: open.
2. An exhaustive version of §4 for the B1 type, for instance a complete enumeration of the hypercharge pieces
   (the depth-first search over the 17-dimensional t′ did not finish in 20 minutes) or a stronger MILP.
3. Whether the §5 vacuum can be read as a Pati–Salam stage with a *different* weak SU(2). Its family number
   under that embedding is not 3, so this would be a different model.
4. The coefficients of the cubic sources S φ φ (twisted Yukawa couplings). If they vanished, §5 would be
   F-flat at cubic order.
5. The 208 class-VI three-family embeddings with colour in an SU(6) or a diagonal (they pass the cone test)
   were not followed up here.

## Reproduce

```bash
source scripts/env.sh; export PYTHONPATH=$PWD/src:$PWD/tests
pytest -q tests/test_rigid_vi_three.py                       # ~2 min
D=agents/opus-5.5-high/rigid/vi_three; export PYTHONPATH=$PYTHONPATH:$D:agents/opus-5.5-high/rigid
python $D/scan6.py local/scratch/vithree/scan6.pkl           # the 520 / 256 / 48 scan
python $D/generic.py; python $D/milp.py; python $D/spin1.py   # §2, §3
python $D/minsup.py B1 2 300                                 # §4, B1 type (also B2, B4, B5)
python $D/dall.py D1 400; python $D/dall.py D2 400           # §4, all conflict-free D1/D2 vacua
python $D/run.py B1 1 40; python $D/ps.py local/scratch/vithree/res_B1_1.pkl 0   # §5
```
