# Building a three-family vacuum in the rigid A₈³ class VII: what works and what blocks it

*opus-5.5-high, 2026-12-15. Follows `notes/rigid-family-number.md` (§4, §8.1) and `notes/rigid-vacuum-survey.md`.
Test: `tests/test_rigid_three_families.py` (5 tests, about 2 minutes). Scratch scripts and logs:
`agents/opus-5.5-high/rigid/three_families/`.*

## Summary

- **The "3 = 1 + 2" target is impossible.** That target puts colour in SU(7) and takes the weak SU(2) as the
  diagonal of a root SU(2) of SU(6) and an SU(2) factor. No D-flat vacuum that cancels the Fayet–Iliopoulos (FI)
  term keeps *any* regular SU(3) inside SU(7) unbroken, whatever the weak SU(2), the hypercharge or the vevs. The
  proof is an exact Farkas certificate (§1). Status: `numerical`, exact, given the repository's FI convention
  Σ w q = −L and perturbative D-flatness.
- **The same holds for every three-family embedding whose colour touches SU(7).** All 372 of the 628 n = 3
  family-type embeddings of class VII fail the same FI cone test. 192 of the 256 with colour in an SU(6) pass it.
  Status: `numerical` (float LP; exact only for the regular triplet).
- **An explicit D-flat vacuum with exactly three SM families exists.** It uses the family-SU(3) embedding: colour
  in SU(6)₁ and weak SU(2) = SU(2) ⊗ 1₃ inside SU(7). Six vevs are invariant under SU(3)_C × SU(2)_L, not single
  weights, and they cancel the FI term and every D-term exactly. With a hypercharge Y the net chiral content under
  SU(3) × SU(2) × U(1)_Y is exactly **3 × (Q + u^c + d^c + L + e^c)**. The string-scale value is
  **sin²θ_W = 9/20**. Status: `numerical`, exact (§2).
- **It is not yet the Standard Model, for two reasons** (§3):
  1. The unbroken group is **SU(6) × SU(6) × Sp(6) × SU(2)²** (rank 15, dimension 97, no U(1)). Colour sits in
     an SU(6) and SU(2)_L in Sp(6), so there are extra SM-charged gauge bosons. This is a "partially unified"
     three-family vacuum.
  2. It fails F-flatness. Two cubic sources S·φ·φ pass the charge rules and astra's block rule.
- **Obstruction found while trying to go further** (§4). The vevs that would break SU(6)₁ and Sp(6) down to the SM
  always came with vev-only gauge invariants in every support sampled. Among the 807 sampled vertex vacua of this
  embedding, the 140 with a valid hypercharge all have a cubic source, and the 102 with no source of degree ≥ 3
  admit no hypercharge. Status: `numerical` for the sampled supports, `conjecture` for the embedding as a whole.

The family number stays an index (`notes/rigid-family-number.md` §1): every vacuum here has n = 3 by
construction. The question is only which vacua realise it.

## 1. Colour cannot live in SU(7): an exact FI obstruction

**Status: `numerical`, exact** (`test_no_fi_vacuum_keeps_a_colour_su3_inside_su7`).

*Argument.*
- Take any vev φ invariant under an SU(3) ⊂ SU(7) embedded as 7 = 3 + 1 + 1 + 1 + 1.
- φ is then invariant under the Cartan torus of that SU(3), so it only has components on weights q with zero colour
  weight. Every SU(7) representation in the spectrum is minuscule (7, 21, 35 and conjugates), so these components are
  colour singlets: 318 of the 444 states.
- The Cartan part of the D-term is Σ |c_q|² q. D-flatness with the FI term needs Σ |c_q|² q = −L, where L is the
  sum of all charges, i.e. −L must lie in the cone of those 318 weights.
- It does not. The dual vector y = (a combination of the three U(1)s) − X/1008, with
  X = diag(4,4,4,−3,−3,−3,−3) ∈ SU(7), satisfies ⟨q, y⟩ ≥ 0 on all 318 weights and ⟨L, y⟩ = 1. Pairing the D-term
  equation with y would give a non-negative number equal to −1.
- The Weyl group of SU(7) permutes the states of every multiplet and fixes L, so one regular SU(3) stands for all.

*Consequence.*
- The 3 = 1 + 2 embedding (§4 of `rigid-family-number.md`) has colour exactly like this. It **cannot be realised in
  any D-flat FI vacuum**, single-weight or not, bidoublet vevs included. The sharper check of the weak part was not
  needed.
- With the weak SU(2) as diag(root SU(2) of SU(6)₂, SU(2)₁), the ε-contracted bidoublet singlets do exist: six in
  the (20, 2) of g³. They are U(1)-neutral, so they cannot help with the FI term.

*Scan of all three-family embeddings* (`test_fi_cone_scan_of_the_three_family_embeddings`, float LP with HiGHS).
For each embedding, the weights neutral under the Cartan of SU(3) × SU(2) must have −L in their cone:

| colour | n = 3 embeddings | pass the FI cone test |
|---|---:|---:|
| touches SU(7) (220 only SU(7), 152 diagonal with an SU(6)) | 372 | **0** |
| SU(6)₁, SU(6)₂ or diagonal of both | 256 | 192 |

The 192 include the family-SU(3) embedding of `rigid-family-number.md` §4, but only when its weak SU(2) is diagonal
with SU(2)₂ or SU(2)₃ (test labels f4, f5). Those are still blocked by `_blocked_factors`. The version diagonal with
the SU(2) that pairs with 20₂ fails the cone test. Most unblocked passing embeddings put the weak SU(2) inside SU(7)
as SU(2) ⊗ 1₃ (7 = (2, 3_F) + 1). The others put it as SU(2) ⊗ 1₃ in the SU(6) without colour, diagonal with
SU(2) factors. The simplest of the first kind is used in §2.

*Class VI* (same scan, `three_families/scan_class_vi.log`): 256 of 520 n = 3 embeddings pass the cone test. That
includes 48 with colour only in SU(7), so the class-VII obstruction does not carry over. Class VI was not pursued.

## 2. A D-flat vacuum with exactly three Standard-Model families

**Status: `numerical`, exact** (`test_a_d_flat_vacuum_with_exactly_three_standard_model_families`).

*Target.* Colour is the SU(3) on three indices of SU(6)₁. The weak SU(2) is T3 = (α₁ + α₃ + α₅)/2 with three
orthogonal SU(7) roots, i.e. 7 = (2, 3_F) + 1: SU(2)_L acts on three index pairs and the three pairs form a family
triplet.

*Method: invariant vectors labelled by commutant weights.* This is what a single-weight sampler cannot see.
- Let t′ be the Cartan of the commutant of H = SU(3)_C × SU(2)_L, of dimension 17. In every multiplet the
  H-invariant vectors split into t′-weight spaces.
- For an H-invariant vector v of t′-weight μ, the D-term D(v) commutes with H and has t′-weight zero. So it equals
  |v|² μ exactly, even when v has several components.
- The FI problem then becomes the survey's LP with "effective fields" (multiplet, μ): 144 of them.
- Off-diagonal D-terms vanish if no two chosen vectors of the same multiplet differ by the projection of a root.
- For a vacuum with independent μ's the F-term charge test is exact in the same sense as before. That test asks
  for gauge invariance, twist sum 0 mod 6 and H-momentum (1, 1, 1) at cubic order (`ana.py`, `ana3.py`).

*The vacuum.* Six vevs with |vev|² ∝ 84 : 84 : 96 : 48 : 108 : 60:
- the 7 and the 7̄ of g¹, on the singlet index 7 (SU(2)₂ components);
- two vectors of the 21 of g². One is the two-component ε-contraction across the second and third weak blocks
  (an off-diagonal "sextet" entry of ε ⊗ S); the other lies in the first block;
- the 7 and the 7̄ of g³, on index 7.

The test rebuilds each vector as the unique H-invariant vector on its weight space, using its own fermionic Fock
signs. It then checks exactly that:
- ⟨v_a|E_β|v_b⟩ = 0 for every root β and every pair of vevs, cross terms included (the two 21 vevs share a
  multiplet);
- Σ_f w_f Σ_q |c_q|² q / |v_f|² = −L.

*Hypercharge and content.* The search of the survey (`survey.hypercharge_search`), run on the commutant torus,
finds 120 hypercharges. Their minimum-norm members have |Y|² = 11/6 (100 of them) or 7/3. For the Y in the test:
- Y vanishes on every vev component and commutes with SU(3)_C and SU(2)_L;
- the net chiral content P − conj(P), restricted to (colour weights, 2T3, Y), is exactly three families, after
  dropping the Y = 0 singlets (ν^c-like);
- there are no chiral exotics: everything else charged under the SM is vector-like.

*Normalisation, done honestly.*
- SU(2)_L is diagonal in three SU(2)s of a level-1 SU(7), so |T3|² = 3·(1/2) = 3/2 and **k₂ = 3**, not 1.
- With k_Y = 2|Y|² = 11/3 in the same normalisation: sin²θ_W = k₂/(k₂ + k_Y) = 1/(1 + |Y|²/|T3|²) = **9/20 = 0.45**
  at the string scale. The other hypercharge family gives 9/23 ≈ 0.391.
- The usual GUT value is 3/8 = 0.375 and the low-energy value is 0.231. Running from a string-scale 0.45 needs the
  full spectrum, which is not computed here.

## 3. What is unbroken, and why it is not yet the SM

**Status: `numerical`, exact** (`test_the_unbroken_group_is_su6_su6_sp6_su2_su2`); reductivity of the stabiliser of
a D-flat point is the standard argument (`literature`/`heuristic` as applied here).

*Unbroken group.*
- The complex stabiliser of the vev has dimension **97**. The six characters μ_f are independent, so the
  complexified torus moves the D-flat point to Σ_f v_f, and the dimension is computed there.
- The torus killing every vev component has dimension 15 and is maximal.
- The 82 roots form connected systems of 30, 30, 18, 2 and 2 roots: **SU(6)₁ × SU(6)₂ × Sp(6) × SU(2) × SU(2)**,
  rank 15, with no U(1) left. The anomalous U(1) is broken, as it must be.
- Sp(6) is the stabiliser in SU(6) ⊂ SU(7) of the 21 vev. That vev is a non-degenerate 2-form ε ⊗ S on C² ⊗ C³,
  and SU(2)_L × SO(3)_F ⊂ Sp(6).

*Net chiral content.* Three bifundamentals of dimension 36, one for each pair of SU(6)₁, SU(6)₂ and Sp(6), for
108 chiral states.
- The three quark doublets sit in the SU(6)₁ × Sp(6) bifundamental as (3̄, 2) ⊗ 3_F: **the three families form a
  triplet of the family group SO(3)_F ⊂ Sp(6)**.
- This is the structure of a trinification-like model with gauge group SU(6) × SU(6) × Sp(6).

*Why it is not the SM.*
- SU(6)₁ ⊃ SU(3)_C and Sp(6) ⊃ SU(2)_L are unbroken, so 97 − 11 − 53 = 33 gauge bosons carry SU(3)_C × SU(2)_L
  charges. Here 11 = dim SU(3) × SU(2), and 53 is the dimension of the centraliser of SU(3)_C × SU(2)_L in the
  unbroken group, which contains Y (`three_families/rep.py`, `structure`).
- **F-flatness fails** (`test_two_cubic_f_term_sources_survive_the_block_rule`). The g² singlets S = −(q₂ + q₅)
  and S′ = −(q₁ + q₆) couple as S φ₂ φ₅ and S′ φ₁ φ₆:
  - twists 2 + 1 + 3 and H-sum (1, 1, 1);
  - astra's `factor_allowed` (R033) lets both through;
  - so F_S ∝ φ₂ φ₅ ≠ 0 unless the coefficient vanishes;
  - these are the only sources below degree 6, and the degree-6 ones are excluded by `factor_allowed` (scratch log
    `three_families/vacuum.log`).

## 4. Why the further breaking was not reached

**Status: `numerical` for the sampled supports, `conjecture` beyond them.**

To reach the SM from §2, the vevs must also do two things:
- break SU(6)₁ → SU(3)_C × …, using colour-singlet SU(6)₁-charged vectors (30 such effective fields: (1, 6̄, 6̄),
  (1, 20), (1, 6̄), (7, 6), (1, 20, 2));
- break Sp(6) → SU(2)_L × …. A sextet vev ε ⊗ S always leaves Sp(6), and two of them leave SL(2)³: by
  simultaneous diagonalisation of a generic pencil, the stabiliser of two symplectic forms is SL(2)³. So at least
  two non-commuting off-diagonal sextets are needed, i.e. one from the 21 and one from the 21̄ of g².

Findings:
1. No vertex contains two off-diagonal sextets. This was checked on three colour-in-SU(6)₁ sampling runs of 220, 427
   and 329 distinct vertex supports; the last run biased the LP objective towards the breakers.
2. With breakers forced in (`samp2.py`, 202 supports), every support contains a non-negative null combination of
   the vev charges. That means a **vev-only gauge-invariant monomial**, and its multiples of degree 6k always pass
   the Z6 rule. So these supports are never F-flat by the charge test.
3. Across 807 sampled D-flat vacua of this embedding:
   - 140 admit a hypercharge with exactly three families, and all of them have a cubic source passing the block
     rule;
   - the 102 with no source of degree ≥ 3 (`deg 99` in the logs) admit no hypercharge.

Taken together, the obstruction is: **D- and FI-flatness plus SU(3)_C × SU(2)_L invariance can be met, but
F-flatness at the cubic level and the breaking of SU(6)₁ × Sp(6) to the SM could not be met together in any sampled
support.** The cubic source S φ φ is the precise F-condition that fails. The precise D-condition that fails is the
one in §1.

## 5. Open

1. An exhaustive treatment of the family-SU(3) embedding: holomorphic gauge invariants (GIO) of the 144 effective
   fields, instead of vertex sampling. In particular, check whether some D-flat direction with two off-diagonal
   sextets has only vev-only invariants with vanishing coefficients.
2. The coefficient of the cubic S φ₂ φ₅ (a twisted-sector Yukawa coupling). If it vanished, §2 would be F-flat to
   cubic order.
3. Class VI: colour in SU(7) is allowed there by the cone test (48 embeddings). Redo §2 for class VI.
4. Use the SU(6) × SU(6) × Sp(6) vacuum as an intermediate (trinification-like) stage and study its own flat
   directions. Its spectrum and running (sin²θ_W from 9/20) are not computed.
5. The cone test is necessary only. The 192 passing embeddings are candidates, not vacua.

## Reproduce

```bash
source scripts/env.sh; export PYTHONPATH=$PWD/src:$PWD/tests
pytest -q tests/test_rigid_three_families.py           # ~2 min
D=agents/opus-5.5-high/rigid/three_families            # scratch (outputs in local/scratch/threefam)
python $D/scan3.py                                     # FI cone scan of the 628 n = 3 embeddings
python $D/run2.py 1 1 300; python $D/ana.py 1 local/scratch/threefam/sup_1_1.pkl   # vertex vacua, F, Y
python $D/samp2.py 1 1 400; python $D/ana3.py 1 local/scratch/threefam/sup2_1_1.pkl # forced breakers
python $D/grp2.py; python $D/dump.py                   # unbroken group, sources (needs ys.pkl from yx2.py)
```
