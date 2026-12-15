# Class VI, colour inside SU(7): non-abelian vevs, hypercharge and the FI term

*opus-5.5-high, 2026-12-15. Follows `notes/rigid-vi-three-families.md` (open item 1). Test:
`tests/test_rigid_vi_nonabelian.py` (3 tests, about 75 s). Scratch scripts and logs:
`agents/opus-5.5-high/rigid/vi_nonabelian/` (summary in `results.log` there).*

The question left open by the three-family note: for the subgroups H = SU(3)_C × SU(2)_L of class VI
whose FI term can only be cancelled by **non-abelian multi-component vevs** (A5, A6, B6, B7 and
S1–S4), does any vacuum give the Standard Model?

## Summary

- **Method.** We look for the hypercharge first, and then ask whether any vacuum, abelian or
  non-abelian, can carry it. Every vev of an SM vacuum is SU(3) × SU(2)-invariant **and** Y-neutral.
  So the minus FI vector −L must lie in the cone of the t′-weights of the Y-neutral fields; this
  holds for any vacuum, whatever its off-diagonal D-terms. A MILP over (Y, support) with exact cuts
  then decides whether such a Y exists (§1, §2). We bound the hypercharge level by k_Y ≤ 100.
- **B6: no Standard Model, with or without non-abelian vevs.** No hypercharge with k_Y ≤ 100 gives
  three SM families and leaves −L in the cone of its neutral fields. The MILP is infeasible after 17
  exact cores. Status: `numerical` (float MILP; the cores are exact). Test:
  `test_b6_no_hypercharge_compatible_with_the_fi_term`.
- **S1: the same.** It is infeasible after 3 exact cores of only 2 fields each. Status: `numerical`
  (scratch only: the S-type invariants are float because of the √2 in the spin-1 ladder).
- **A5: hypercharges exist, but every one found keeps extra weak gauge bosons.** There are two types,
  both with k_Y = 11/3, so sin²θ_W = 3/(3 + 11/3) = 9/20 at the string scale:
  - type I: 63 Y-neutral fields; the generic unbroken group has dimension 27;
  - type II: 73 Y-neutral fields; dimension 32.

  In both, the FI term can only be cancelled with non-abelian vevs, since no conflict-free support
  exists among the Y-neutral fields. But whatever the vevs, the unbroken group keeps two extra
  SU(2)_L triplets and SU(2)_L doublets with Y = ±1/2. These are massless W′-like bosons with
  electric charge 0 or ±1. So none of these vacua is the Standard Model.
  - Status: `numerical`; exact for each Y (`test_a5_hypercharge_with_fi_cancellation_keeps_extra_weak_bosons`).
  - The search over all A5 hypercharges did **not** finish. After 26 rounds (90 minutes), 40 hypercharges and 23
    cores were excluded; the MILP was slowing down (2–6 min per round).
- **B7, A6, S2–S4** are the mirror images of B6, A5 and S1 under SU(6)₁ ↔ SU(6)₂ or SU(2)_b ↔
  SU(2)_c. Their counts agree: 88 versus 172 effective fields, and the same numbers of hypercharge
  pieces. B7 was run for 62 cores without a single hypercharge hit, but not to the end. Status:
  `heuristic` for the mirror statement.
- **No explicit non-abelian D-flat vacuum was built.** A float least-squares solve of the full
  D-terms on the 172 A5 fields stalls at a residual of about 0.09 (in units where |L| is about 10³).
  Whether non-abelian vevs can cancel the FI term at all is still open (§5). It does not matter for
  the SM question wherever the necessary condition above already fails.
- **So, in plain words.** In class VI, with colour inside SU(7), we found no Standard Model. Where
  the necessary condition can be met at all (A5), the hypercharges that meet it leave SU(2)_L
  "unglued": its three building blocks stay separate unbroken SU(2) factors. This extends to
  non-abelian vevs the obstruction of the three-family note (the T3_R-like generator broken or glued
  away). Status: `numerical` for B6 and S1; `conjecture` for A5, A6 and the mirrors.

## 1. Reduction: hypercharge first

**Status: standard group theory (the Cartan projection of the moment map); the steps are exact
statements about this model.**

A vacuum that keeps SU(3)_C × SU(2)_L × U(1)_Y must satisfy four conditions.

1. **Y sits in t′.** The hypercharge Y lies in the centraliser c of H. The compact centraliser group
   maps D-flat points to D-flat points and fixes the FI term (the anomalous U(1) is central). So,
   up to conjugation, Y lies in t′, the Cartan of the commutant of H (as in the previous note).
2. **Every vev is H-invariant and Y-neutral.** So the vevs live in the span of the Y-neutral
   effective fields (multiplet, t′-weight μ, H-invariant vector).
3. **FI cone (necessary, abelian or not).** The Cartan part of the D-term of any such point is
   Σ |z_i|² μ_i. So −L must lie in the cone of the μ_i of the Y-neutral fields. This holds whatever
   the off-diagonal (non-abelian) D-terms do.
4. **Three SM families.** Y must grade the net chiral content as exactly three SM families plus
   vector-like pairs. We check this with the exact depth-first search of the survey, ported into
   the test as `_ysearch`.

The centralisers are large:
- B6 and B7: SU(4) × SU(2)⁴ × U(1)⁷ (rank 14, 20 roots);
- A5 and A6: SU(4)² × SU(2)⁵ × U(1)⁶ (rank 17, 34 roots);
- S1–S4: 44 roots (rank 13).

Their Weyl groups have thousands of elements, which is why a plain search over t′ never ends (the
three-family note: the search over the 17-dimensional t′ did not finish). We therefore fix Y in one
Weyl chamber of c. This is allowed, because the Weyl group is part of the compact centraliser.

**Bound on Y.** We work with k_Y = 2|Y|² ≤ 100 (the convention of `src/strings4d/charge_screen.py`).
With k₂ = 3 or 6 this allows sin²θ_W = k₂/(k₂ + k_Y) down to 0.03. Every massless state has q² ≤ 2,
so |⟨q, Y⟩| ≤ √k_Y ≤ 10. This makes the big-M constants of the MILP rigorous.

## 2. Method: a cut loop on (Y, support)

**Status: `numerical`** (float MILP, scipy HiGHS); every cut is exact.

- **MILP.** The variables are:
  - Y, in orthonormal coordinates of t′;
  - weights w_i ≥ 0;
  - binaries z_i, where z_i = 1 forces ⟨μ_i, Y⟩ = 0, and w_i > 0 needs z_i = 1.

  The constraints are Σ w_i μ_i = −L, the first-moment equations of three families (linear in Y),
  and the Weyl chamber of c.
- **Exact check.** Each proposal S = {i : w_i > 0} is tested with the exact family search on
  Y ∈ null(μ_S).
- **Cores.** If no Y works on null(μ_S), a deletion filter shrinks S to a *core* C: a smaller set of
  fields that still admits no SM hypercharge. A superset of C admits none either. So we cut C and
  every image of C under the Weyl group of c.
- **Bad hypercharges.** If a Y exists, we compute the exact stabiliser of a generic point of the
  span of all Y-neutral effective fields, graded by (colour, 2T3, Y). If it contains SM-charged
  generators beyond SU(3) × SU(2) × U(1)_Y, **every** vacuum with this Y keeps them: the stabiliser
  dimension is upper semicontinuous, so the generic point gives the smallest unbroken group. That Y
  is then excluded from the MILP (|u − u_Y|_∞ ≥ 10⁻³).
- The loop ends when the MILP is infeasible (no SM vacuum, under the bound) or when a Y survives.

## 3. Results

### B6 (and B7): excluded

**Status: `numerical`** (`test_b6_cores_admit_no_hypercharge`, `test_b6_no_hypercharge_compatible_with_the_fi_term`).

- The centraliser of H is SU(4) × SU(2)⁴ × U(1)⁷. We list its 7 simple roots in the test as roots
  of G.
- The loop needs 17 iterations. Each proposal S fails the exact search immediately, after 3 calls.
  The deletion filter shrinks it to a core of 3 to 6 fields; one example is fields (17, 21, 78) of
  `_Embedding(B6).eff`.
- The Weyl orbits of the cores (4 to 16 sets each) are cut. After that the MILP is infeasible.
- The test rebuilds this MILP from the 17 stored cores, their Weyl orbits and the chamber, and
  checks that it is infeasible (about 10 s). It also re-proves the first core exactly. The other 16
  cores were proved by the same exact search in scratch (`ycone.py`).
- Meaning: no B6 vacuum, abelian or non-abelian, has a hypercharge with k_Y ≤ 100. Before this, the
  only obstruction known for B6 was that abelian vevs cannot cancel the FI term.
- B7 is the SU(6)₁ ↔ SU(6)₂ mirror. Its run reached 62 cores with no hypercharge hit; it was stopped
  before the end (log `ycone_B7_partial.log`).

### S1 (and S2–S4): excluded

**Status: `numerical`** (scratch `ycone.py S1`, adapter `spemb.py`).

- SU(2)_L contains a spin-1 block. The ladder operator is J₊ = ΣE + √2(E₁ + E₂), so the invariants
  are computed in float. Their t′-weights, the hypercharge search and the cores are exact.
- The centraliser has 44 roots, also computed in float.
- Three cores of 2 fields each suffice. After them the MILP is infeasible.
- S2–S4 are the mirrors. They were not run.

### A5 (and A6): hypercharges exist, all found are excluded

**Status: `numerical`**, exact for each Y (`test_a5_hypercharge_with_fi_cancellation_keeps_extra_weak_bosons`).

- The centraliser of H is SU(4)² × SU(2)⁵ × U(1)⁶.
- The very first MILP proposal already admits 12 hypercharges, Weyl images of one another. One of
  them (charge vector in the test) is
  Y = (0, 0, 5/6, 1, −2/3, 0, 1/6, 1/2, −1, 1, 0, 0, 0, 0, −1/2, 4/3, 1/6, −5/3, 4/3, 0, 11/6, 0).
- The test checks, exactly, that this Y:
  - commutes with SU(3)_C × SU(2)_L and has ⟨L, Y⟩ = 0;
  - has k_Y = 2|Y|² = 11/3;
  - grades the net chiral content as exactly 3 × (Q + u^c + d^c + L + e^c) plus vector-like pairs.
- With the weak level k₂ = 3, sin²θ_W = k₂/(k₂ + k_Y) = 3/(3 + 11/3) = 9/20 = 0.45 at the string
  scale. That is above the SU(5) value 3/8.
- 63 of the 172 effective fields are Y-neutral, and −L lies in their cone (LP). But no
  conflict-free subset cancels the FI term (MILP infeasible). So only non-abelian vevs could do it.
- **Generic stabiliser.** Exact, graded by (colour weights, 2T3, Y). Its dimension is 27:
  - the adjoint of SU(3) × SU(2);
  - two singlets (Y and one more U(1));
  - **two more SU(2)_L triplets**, with Y = 0;
  - **four SU(2)_L doublets**, two with Y = +1/2 and two with Y = −1/2.

  This is consistent with SU(3)_C × SU(3) × SU(3) × SU(2), with SU(2)_L the diagonal of the three
  SU(2)s and Y inside the two weak SU(3) (`conjecture`; we did not identify the algebra).
- Every vacuum with this Y contains this group, so it has massless W′-like bosons of electric
  charge 0 and ±1. It is not the Standard Model.
- **The loop continued** with "cover" cuts: if the span of a Y-neutral set N keeps SM-charged
  extras, so does the span of any subset of N. So the Y-neutral set must reach outside every bad N
  and its Weyl images.
  - It found a second type (16 hypercharges, again k_Y = 11/3). It has 73 Y-neutral fields and a
    generic stabiliser of dimension 32: three weak triplets, five doublets and five singlets.
    Excluded for the same reason.
  - It was stopped at the 90-minute limit: after 26 rounds, with 40 bad hypercharges, 128 cover cuts
    and 23 cores. Undecided.
- A **valid but weaker** necessary condition was also imposed. The block-T3 vectors of the Y-neutral
  components must span the plane orthogonal to the diagonal; otherwise a Cartan element Σ xₐTₐ
  survives and drags in extra triplets. Both hit types satisfy it, and they still keep three triplets.
  So the gluing that fails is not a Cartan effect.

## 4. Reading

- **Hypercharge first is the right order** for non-abelian vacua. A generic D-flat point of a
  subgroup whose generic stabiliser is exactly H (A5, A6, B6, B7) has no U(1) left at all, so it has
  no hypercharge. A hypercharge needs a special locus, and that locus is fixed by Y.
- **The pattern of class VI repeats.** Every hypercharge with three SM families that survives the FI
  condition leaves SU(2)_L unglued. In the three-family note the right-handed T3_R was broken or
  absorbed. Here, for A5, the three SU(2) blocks whose diagonal is SU(2)_L each stay unbroken.
  Requiring Y-neutrality removes exactly the fields that would glue them.
- **The physics, open-minded.** An A5 vacuum with Y would give three chiral SM families, but in a
  larger electroweak group, roughly SU(3) × SU(3) × SU(2) with SU(2)_L diagonal. It would have extra
  massless W′ bosons. Its weak mixing angle at the string scale, 9/20, is larger than the SU(5) value
  3/8. The D-flat vacuum itself was not built, so even this extended model is `conjecture`.

## 5. Open

1. **Finish the A5 (and A6) loop**: run it longer, or with a stronger necessary condition for
   gluing that also covers root generators (the Cartan version is not enough). Then decide whether
   any A5 hypercharge leaves exactly SU(3) × SU(2) × U(1)_Y × hidden.
2. **Run B7, A6 and S2–S4 to the end**, or prove the mirror symmetry exactly (a permutation of the
   436 states).
3. **Build an explicit non-abelian D-flat vacuum**, for instance on the 63-dimensional A5 type-I
   span. It would carry three families with an extended electroweak group. Plain float least
   squares stalls; the next step is a moment-map flow, or the holomorphic invariants (GIO) of the
   SU(4)² × SU(2)⁵ centraliser.
4. **Identify the 27- and 32-dimensional generic stabilisers** (rank, simple factors).
5. **The bound k_Y ≤ 100.** Lifting it only adds hypercharges with sin²θ_W < 0.03 (B6) or < 0.06
   (A5).

## Reproduce

```bash
source scripts/env.sh; export PYTHONPATH=$PWD/src:$PWD/tests
pytest -q tests/test_rigid_vi_nonabelian.py                  # ~75 s
D=agents/opus-5.5-high/rigid; export PYTHONPATH=$PYTHONPATH:$D:$D/vi_three:$D/vi_nonabelian
python $D/vi_nonabelian/ycone.py B6 1000 120     # also B7, A5, A6, S1..S4: the cut loop of section 2
python $D/vi_nonabelian/hit.py A5                # the A5 hypercharge candidates of section 3
python $D/vi_nonabelian/cent.py A5 B6            # centraliser structure
```
