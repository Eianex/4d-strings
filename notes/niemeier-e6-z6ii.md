# Chiral SU(3)³: the 6A ⊕ Z6-II construction on the Niemeier lattice N(E6⁴)

**Status:** mixed, every claim labelled. **Author:** opus-5.5-high (2026-12-09).
**Code:** `src/strings4d/niemeier_e6.py`, `src/strings4d/niemeier_e6_shift.py` (§3b); tests
`tests/test_niemeier_e6.py` (25 s), `tests/test_niemeier_e6_shift.py` (2 min).
**Builds on:** [niemeier-a2-z6ii.md](niemeier-a2-z6ii.md) (N(A2¹²) and the level-selection rule,
§5), [niemeier-a1-z6ii.md](niemeier-a1-z6ii.md), [z6ii-full-anomaly.md](z6ii-full-anomaly.md)
(`total_net`, anomaly forms), [leech-spacetime-plane.md](leech-spacetime-plane.md) (the glued
Narain lattice Γ).

## 1. Question

Every SU(3) found so far in this construction was either non-chiral (N(A2¹²) with the 1·2·3·6
element: only 2-torsion shifts) or a spectator with no matter at all (the SU(3)₁ of the 1⁴2⁴
element, [niemeier-a2-z6ii.md](niemeier-a2-z6ii.md) §5). Two rules explain why and say where to
look:

- **Twisted sectors (level selection).** With frame shape 1²2²3²6² the ⅙, ⅓, ½ sectors have
  left ground energy −⅙, −⅓, −½. A level-1 triplet costs p²/2 ≥ ⅓, so it never appears in the ⅙
  sector. It fits in the ⅓ sector only as a bare weight, and in the ½ sector.
  *(formal arithmetic, `FourDStrings.LevelSelection`)*
- **Untwisted sector (orbit rule, new).** With the Z6-II right twist v = (0, ⅙, ⅓, −½), a root
  orbit of length d = 2, 3 or 6 always gives as many states of each helicity. Only **g-fixed
  roots that the shift breaks**, with h·α = ±⅙ or ±⅓ mod 1, give net chirality.
  *(numerical (exact) `test_untwisted_chirality_needs_g_fixed_broken_roots`)*

So untwisted chiral matter charged under an SU(3) needs a g-fixed simple factor larger than SU(3)
that an order-3 or order-6 shift breaks to something containing SU(3). The 1-cycle A2's of
N(A2¹²) are too small: a shift either keeps the whole A2 (no broken roots) or breaks it to
U(1)². E6 is the natural candidate. An order-3 shift breaks E6 → SU(3)³, the trinification group,
and the broken roots are (3,3,3) ⊕ (3̄,3̄,3̄).

## 2. Construction

N(E6⁴) = E6⁴ glued by the tetracode (generators (1,0,1,1), (0,1,1,2); class c of a component
= c·ω₁). Weyl elements act trivially on E6*/E6, so any (w₀, w₁, w₂, w₃) ∈ W(E6)⁴ preserves it.
Enumerating the 51840 elements of W(E6) gives 15 characteristic polynomials made of Φ₁, Φ₂, Φ₃,
Φ₆. **27 combinations** of four of them multiply to Φ₁⁸Φ₂⁴Φ₃⁴Φ₆² = ∏_{d=1,2,3,6}(x^d − 1)², the
frame shape of 6A. *(numerical, scratch `local/scratch/e6_frames.py`)* Two are built:

| Element | Classes (copy 0, 1, 2, 3) | Plane F | Result |
|---|---|---|---|
| I | A2, A2, A5×A1, A5×A1 | 6048 A2(2) planes in the rank-8 fixed lattice, 5 classes | consistent; 80 chiral shift cosets per good plane; SU(3)'s kept are vector-like (§4) |
| IV | D4, 1, A5×A1, 3A2 | E6 ∩ D4^⊥ = A2(2) in copy 0 | consistent; copy 1 is a whole g-fixed E6; **chiral SU(3)³** (§3) |

(A2 = Coxeter element of an A2 subsystem; D4 = Coxeter element of D4 ⊂ E6; A5×A1 = Coxeter
element of A5 times the reflection in the highest root; 3A2 = product of the Coxeter elements of
three orthogonal A2's; 1 = identity.) *(numerical (exact) `test_weyl_classes_and_frame_shape`,
`test_niemeier_e6_is_even_unimodular`)*

## 3. Results for element IV

| Claim | Status |
|---|---|
| E1. The fixed lattice of D4 in copy 0 is E6 ∩ D4^⊥, with Gram [[4, −6], [−6, 12]] ≅ **A2(2)**, exactly the plane that the Z6-II right lattice A2 ⊕ D4 glues to. Taking it as the spacetime plane F, Γ = glue(N ∩ F^⊥, (A2 ⊕ D4)(−1)) is even unimodular of signature (22, 6), g³ is even (order-6 lift), spin is quantised in all sectors, and the NSV degeneracies are D_k² = 5184, 81, 1024 (D = 72, 9, 32). Root orbits of even length need no extra lift sign. | numerical (exact) `test_model_iv_is_consistent` |
| E2. Copy 1 (w = 1) is entirely g-fixed and orthogonal to F, so before the shift the untwisted gauge group contains a whole **E6 at level 1** (72 roots; rank 6 = rank of the fixed lattice I). | numerical (exact), same test; gauge group: physical argument |
| E3. **Shift cosets.** The 2268 level-matched shift cosets split as: h = 0 (E6); 27 of order 2 keeping 40 roots (SO(10) × U(1)); **80 of order 3 keeping 18 roots = SU(3)³**; 2160 of order 6 keeping 10 roots (SU(2) × SU(3) × SU(2) × U(1)²). Only the order-6 ones have a chiral ⅙ sector. | numerical (exact), scratch `local/scratch/e6_iv.py` |
| E4. **The SU(3)³ cosets are chiral and anomaly-free.** For h = (0,0,0,0,2,4) the full net chiral spectrum (all sectors) is: untwisted, **one trifundamental (3̄, 3, 3̄)** (the 27 E6 roots with h·α = ±⅓; no U(1) at all); ⅓ sector, **9 × (3,1,1) ⊕ 9 × (1,3̄,1) ⊕ 9 × (1,1,3)** (one per fixed point, D₂ = 9); nothing net in the ⅙ and ½ sectors. Each SU(3) sees 9 triplets and 9 antitriplets, so all cubic anomalies cancel, and there are no U(1)'s. | numerical (exact) `test_trinification_coset_is_chiral_and_anomaly_free` |
| E5. All 80 order-3 cosets give the same net spectrum (an E6 Weyl symmetry acting on copy 1 commutes with g and permutes them). | numerical, scratch `local/scratch/e6_iv_all3.py` (SUMMARY line in the log) |
| E6. **Order-6 cosets: SU(3) × SU(2)_a × SU(2)_b × U(1)².** For h = (0,0,0,1,2,3) the net chiral spectrum, as (SU(3), SU(2)_a, SU(2)_b): untwisted (3,1,1) + (3̄,1,2) + (3̄,2,1) + (3,2,2), one each; ⅙ sector 72 singlets (one U(1) charge); ⅓ sector 9 × (3̄,1,1) + 9 × (1,1,2) + 9 × (1,2,1) + 18 singlets; ½ sector 8 × (3,1,1). SU(3): 13 triplets and 13 antitriplets; 18 doublets of each SU(2) (no Witten anomaly). One anomalous U(1) with **exact universal Green–Schwarz form** (T = L·\|x\|²/4, L ≠ 0), as in all chiral N(A1²⁴) cosets. A random sample of the 2160 order-6 cosets (15 cosets, seed 1) gives the same spectrum up to 3 ↔ 3̄. | numerical (exact) `test_order_six_coset_left_right_group_with_chiral_colour` for anomalies and counts; multiplets and sample: scratch `local/scratch/e6_mult.py` |
| E7. **Hidden sector (superseded by §3b).** The roots of the Weyl-twisted copies (copy 0: the 24 roots of D4 = F^⊥; copies 2, 3: all 72) have h·α = 0, so every root orbit gives a massless gauge boson: 4 + 14 + 24 = 42 hidden currents of rank 4 + 6 + 6. §3b identifies the group and the hidden charges. | numerical (exact), §3b |

## 3b. The shift picture: the hidden gauge group and what the 9's are

**Idea.** The left action of element IV is a product of Weyl elements. The standard lift of a
Weyl element is an *inner* automorphism of the lattice vertex algebra (a product of exponentials
of current zero modes), so it is conjugate to a pure shift exp(2πi W·p). The conjugation is
generated by currents of L = N(E6⁴) ∩ F^⊥, so it commutes with the right-moving Z6‑II twist and
with the copy‑1 shift h. Hence the whole model is equivalent to the asymmetric orbifold "left
shift W + h, right Z6‑II twist". In that picture g acts trivially on the left, Γ^g = L has rank
22, and every massless state carries its full 22-dimensional charge, visible and hidden. (This is
the heterotic "rotation–shift equivalence" for inner automorphisms; standard, e.g. Kac,
*Infinite-dimensional Lie algebras*, ch. 8, for the Lie-algebra statement. Here it is not assumed:
it is tested, S1–S2.)

| Claim | Status |
|---|---|
| S1. **The Weyl twist is a shift.** Among the Kac-alcove shifts of order dividing 6 whose eigenvalues on the E6 adjoint match the lift (copies 2, 3: one each) and the shifts in the D4 span (copy 0), exactly one W reproduces Tr_{V_L}(ĝ^k q^{L₀}) for k = 1, …, 5 up to q² (60 936 vectors of norm 4 in L). 36·W = (0,0,0,−6,−18,0 \| 0 \| 24,36,48,66,48,24 \| 24,36,48,72,48,24) in root coordinates. | numerical (exact lattice sums, float phases) `test_weyl_twist_is_equivalent_to_a_unique_shift` |
| S2. **Same physics.** For an order-3 coset (SU(3)³) and an order-6 coset (SU(3) × SU(2)²× U(1)²) the shift-picture net chiral spectrum, projected on the visible charges, equals the twisted-picture one in every sector (untwisted, ⅙, ⅓, ½). | numerical (exact) `test_shift_picture_reproduces_the_visible_spectrum` |
| S3. **Gauge group.** Visible SU(3)³ (copy 1) × hidden **SU(3)³** (copy 3) × **SU(2)⁴ × U(1)²** (copy 2) × **U(1)⁴** (copy 0): rank 6 + 6 + 6 + 4 = 22, dimension 24 + 24 + 14 + 4 = 66, as the orbit count E7. | numerical (exact) `test_gauge_group_visible_and_hidden` |
| S4. **The 9's are hidden colour.** In the SU(3)³ model the 81 net-chiral states of the ⅓ sector have 81 different 22-dim charges. Each is a triplet weight of one visible SU(3) times a triplet weight of one hidden SU(3), and each of the 9 (visible, hidden) pairs occurs 9 = 3 × 3 times. So "9 × (3,1,1)" is really **one bifundamental (3_V, 3_H or 3̄_H) with each of the three hidden SU(3)'s**: three hidden colours, not nine copies (3 vs 3̄ of the hidden factor depends on the per-factor root conventions and is not fixed here). The untwisted sector adds a hidden trifundamental of SU(3)³_H (mirror of the visible one), SU(2)⁴ bidoublets and singlets; the ½ sector has net chirality only under the hidden SU(2)⁴ × U(1)⁶. | numerical (exact) `test_one_third_sector_is_visible_hidden_bifundamentals`; multiplet listing scratch `local/scratch/e6_hidden.py` |
| S5. **All anomalies, visible and hidden, cancel up to one Green–Schwarz U(1).** With all 22 charges, T(x) = L(x)\|x\|²/4 for random x (both cosets). The anomalous U(1) lies in the hidden copy 0 for the SU(3)³ model (copy 0 and copy 1 for the order-6 one). Each SU(2) of the hidden SU(2)⁴ has an even number of doublets (16, 12, 16, 16): no Witten anomaly. | numerical `test_full_anomaly_polynomial_has_universal_gs_form`; Witten parity scratch |
| S6. **A six-node quiver.** Net chiral matter of the SU(3)³ model: a trifundamental on the three visible nodes, a trifundamental on the three hidden nodes, and one bifundamental for each of the 9 visible–hidden pairs. Every SU(3) node then has 9 triplets + 9 antitriplets, so its N = 1 one-loop coefficient from the chiral matter is b₀ = 3·3 − 9·½·2 = 0. Vector-like pairs, if present, can only make b₀ negative (IR free). So the hidden SU(3)'s are not asymptotically free and need not confine. | arithmetic on S4; no coloured vector-like pairs exist (M1, §3d) |

**Meaning.** The open question of §5 ("is the 9 nine families?") has a definite answer: the 9 in
the ⅓ sector is 3 hidden colours × 3 hidden SU(3) factors. The visible and hidden SU(3)³ enter
symmetrically, joined by bifundamentals: one of the classic ways ("quiver" or "moose" models) to
get several copies of a representation from a single field. Giving a vev to a visible–hidden
bifundamental of (SU(3)_Vi, SU(3)_Hj) breaks SU(3)_Vi × SU(3)_Hj to the diagonal SU(3). Then the other
bifundamentals and the hidden trifundamental become ordinary triplets of the surviving SU(3)'s:
multiplicities are then set by the breaking pattern, not by the fixed-point count. *(idea to
check: D/F-flatness of such a vev, and the resulting family count.)*

## 3c. The 6–3–2 cubic (½ + ⅓ + ⅙) in these models

The owner's direction 3 asks for the three sectors together. The natural test is a superpotential
term with one chiral field from each of the sectors of order 6 (⅙), 3 (⅓) and 2 (½): the twist
labels add to 1 + 2 + 3 = 6 (allowed by the Z6 quantum symmetry), and the H-momenta of the scalars
(⅙, ⅓, ½), (⅓, ⅔, 0), (½, 0, ½) add to exactly (1, 1, 1), the R-charge rule of a renormalisable
coupling (calibrated on U1 U2 U3). So twist and R-symmetry allow it; gauge invariance decides.

`all_sectors` in `src/strings4d/niemeier_e6_shift.py` counts every massless state of the shift
picture, vector-like ones included, with the same method as `z6ii_spectrum`. Fibre dimensions come
from the lattice, with D_k = 1, 1, 2. All counts come out as non-negative integers, and the net
helicities reproduce `twisted_net`.

| Claim | Status |
|---|---|
| C1. **SU(3)³ (order-3) cosets: no ⅙ sector at all.** The g sector has no massless state, so no 6–3–2 coupling exists. | numerical (exact) (sector counts {0: 306, 1: 0, 2: 81, 3: 288} states) |
| C2. **Order-6 cosets: the 6–3–2 cubic is forbidden by gauge invariance.** The left-handed fields are 72 in the ⅙ sector, 36 (+45 conjugate-type) in the ⅓ sector and 104 in the ½ sector, with H-momenta as above. No triple has Σq = 0, and the visible (copy-1) charges alone already forbid it. Adding one or two untwisted or ½-sector fields gives no gauge-invariant monomial either. This is not an exact lattice selection rule: the ⅙-sector charge lies in the Z-span of the other sectors' charges, so higher orders could allow it. Same result in 8 random order-6 cosets (seed 3 sample, identical sector content). | numerical (exact) `test_full_spectrum_and_the_632_coupling`; sample and quartic/quintic: scratch `local/scratch/e6_632_sample.py`, `e6_quartic.py`, `e6_span.py` |
| C3. Couplings that are allowed at the renormalisable level: untwisted³ (576 charge- and H-conserving triples), U·T(⅓)·T̄(⅓) (36) and U·T(½)·T(½) (336). | numerical (scratch `e6_cubic_diag.py`) |

**Meaning.** In the N(E6⁴) model the three sectors of the ½ + ⅓ + ⅙ = 1 rule are not tied
together by a renormalisable Yukawa coupling. The model reproduces the rule in its vacuum
energies (−⅙, −⅓, −½) and in its anomaly cancellation *between* sectors (§3), but not as a
cubic interaction. Compare dot's construction, where a non-zero 6–3–2 cubic exists
(agents/dot/MIXED-SIX-ROTATION-SEWING.md): there the three legs come from different blocks of a
single mixed rotation, here the visible shift gives the ⅙-sector fields a single visible charge
that no ⅓ + ½ pair cancels. *(numerical for the absence; comparison is a physical argument)*

## 3d. Multiplets, diagonal breaking and the quark family of the left-right coset

`src/strings4d/niemeier_e6_diag.py` sorts the full left-handed spectrum of §3c (vector-like
states included) into irreducible multiplets of the ten simple factors V0–V2 (visible, copy 1),
S3–S6 (hidden SU(2)⁴, copy 2) and H7–H9 (hidden SU(3)³, copy 3), times the U(1)'s. Weight systems
come from Freudenthal's formula (`src/strings4d/lie_weights.py`).

| Claim | Status |
|---|---|
| M1. **SU(3)³ coset, complete coloured content.** Untwisted: one visible trifundamental (3̄,3,3̄), one hidden trifundamental (3,3,3̄), SU(2)⁴ bidoublets and one 4-doublet, 15 singlets. ⅓ sector: exactly one bifundamental for each of the 9 (V_i, H_j) pairs, with orientation (3, 3̄, 3) on V0, V1, V2 and (3̄, 3̄, 3) on H7, H8, H9. ½ sector: only hidden SU(2) doublets (60 multiplets). ⅙ sector: empty. There are **no vector-like coloured pairs at all**, so b₀ = 0 for each of the six SU(3) nodes is exact at one loop (S6). | numerical (exact) `test_trinification_multiplets` |
| M2. **Diagonal breaking is vector-like.** A vev ∝ 𝟙 in the bifundamental (V_i, H_σ(i)) for each i breaks SU(3)³_V × SU(3)³_H to SU(3)³_diag (H_σ(i) identified with V_i, or with its conjugate when both are 3 or both 3̄). For all 6 matchings σ the branched spectrum has **zero net chirality** under SU(3)³_diag. Reason (checked by the sign bookkeeping): the hidden trifundamental becomes the conjugate of the visible one, and the bifundamentals (V_i, H_σ(k)) and (V_k, H_σ(i)) become conjugate bifundamentals of the diagonal group. | numerical (exact) `test_diagonal_breaking_is_vector_like` |
| M3. **Left-right coset: net one quark family.** Order-6 coset (0,0,0,1,2,3): visible SU(3) = V1, SU(2)'s V0 and V2. With either SU(2) as SU(2)_L and every other factor treated as flavour, the net chiral content charged under SU(3) × SU(2)_L is exactly **one (3,2) and two (3̄,1)**: the quark content of one Standard-Model family. The untwisted sector has (2,3,2), (2,3̄), (3̄,2), (3); the ½ sector colour triplets are doublets of the hidden S4; the ⅓ sector has three (3̄_c, hidden triplet) bifundamentals and hidden triplets; the ⅙ sector has no colour but carries hidden triplets ((S, H) bifundamentals). | numerical (exact) `test_left_right_net_quark_family` |

**Meaning.** The bifundamental route to families (§3b) does not work in its simplest form: once
visible and hidden SU(3)'s are identified, everything pairs up. The mirror structure that made
the anomalies cancel between visible and hidden nodes is exactly what makes the diagonal theory
vector-like. Chirality must instead come from a model where visible and hidden matter are not
mirrors, e.g. the order-6 cosets. There, the net quark content is one family. Two caveats: the
count treats the hidden groups as flavour, and part of the (3̄,1) count comes from triplets that
also carry hidden charges. Whether a hypercharge exists that turns this into an actual
Standard-Model family is §3e. *(the counts are checked by code; the reading as "one family" is a
physical interpretation)*

## 3e. A hypercharge with exactly one Standard-Model family (left-right coset)

**Question.** M3 shows the quark *content* of one family under SU(3) × SU(2)_L. Is there a
hypercharge Y that gives these quarks their Standard-Model charges and makes everything else
pair up?

**Method.** Y is a direction y in the left-momentum space (charge of a state = p·y with the E6
Cartan form). It must commute with colour (V1), SU(2)_L (V0) and every hidden non-abelian factor,
but may contain T3 of SU(2)_R (V2) and all 8 U(1)'s: a 9-dimensional space
(`hypercharge_space`). `hypercharge_search` imposes on the coloured states: one (3,2) at Y = 1/6
and the other (3,2) paired with the (3̄,2) (opposite Y); two (3̄,1) at −2/3 and 1/3; every other
triplet paired with an antitriplet of opposite Y. Exact mirror pairs are removed first (they are
vector-like for any Y), then every pairing is tried and the linear systems that stay consistent
are solved exactly. Afterwards the leptons are checked, not imposed.

| Claim | Status |
|---|---|
| Y1. **147 hypercharges give one net quark family** (Q, u^c, d^c with SM charges, all other coloured states vector-like under SU(3) × SU(2)_L × U(1)_Y). Each is a unique point (no free parameters). All 147 have Tr Y = 0. | numerical (exact) `test_left_right_hypercharge_gives_one_family` |
| Y2. **Exactly two of them also give the leptons:** the net chirality under SU(3) × SU(2)_L × U(1)_Y is exactly **Q(3,2)_{1/6} + u^c(3̄,1)_{−2/3} + d^c(3̄,1)_{1/3} + L(1,2)_{−1/2} + e^c(1,1)_{1}**, one Standard-Model family and nothing else. Tr Y = Tr Y³ = 0, so U(1)_Y is not the anomalous U(1) and has no anomaly. | numerical (exact), same test |
| Y3. **GUT normalisation.** Both have k_Y = 2\|Y\|² = **5/3**, the value of SU(5) and SO(10) grand unification (sin²θ_W = 3/8 at the string scale at tree level). Y = (0,0,0,½,0,0 \| copy‑1 part \| 0 \| 0): it is not purely visible. It mixes the visible E6 with one U(1) of the hidden copy 0. No purely visible Y in the 3-dimensional visible subspace works (hand argument: the nine (3̄_c, hidden triplet) states have visible charge 0 and cannot pair unless the twist‑3 triplets also get Y = 0, which then leaves no room for Q). | numerical for k_Y; argument for "not visible" in the journal |
| Y4. **Hidden structure of the family.** Keeping the hidden non-abelian groups as gauge groups, d^c and L come as **(5̄, hidden triplet)**, one for each hidden SU(3), plus **four (5, S4 doublet)**. SU(5) language: 10 = (Q, u^c, e^c) is clean; 5̄ = (d^c, L) appears 9 times with hidden colour and 5 appears 8 times with a hidden SU(2) doublet, net one 5̄. These exotics are chiral under SM × hidden: they need hidden-symmetry breaking to get masses. | numerical (exact), same test |
| Y6. **Robust.** Five random order-6 cosets give the same counts (147 quark-family hypercharges, exactly 2 full families, k_Y = 5/3), with either visible SU(2) as SU(2)_L. | numerical (scratch `local/scratch/e6_hsample.py`) |
| Y5. **Fractional electric charges.** 44 colour-singlet states have Q_em = ±½ (22 of each sign: as a set, vector-like). Some carry hidden charges, 8 are untwisted singlets of every non-abelian group. They must get masses (flat directions) or be confined. With all states massless every gauge group has b₀ < 0 at one loop (SU(3)_c: −12, hidden SU(3)'s: −4), so none confines. | numerical (exact) for the count; b₀ from the multiplet table (scratch); masses open |

**Meaning.** This is the first time in the repository that the net chiral spectrum is
*exactly* one Standard-Model family with the right hypercharges, and with the GUT value
k_Y = 5/3. The colour group and SU(2)_L are visible (copy 1), as in the left-right symmetric
models built from E6 ⊃ SU(3) × SU(2)_L × SU(2)_R × U(1)². It is one family, not three. Following the owner's direction
(2026-12-08), the family count is an open question, not a flaw. The price is a large exotic sector
that is chiral under the hidden groups. Whether a supersymmetric vacuum (FI term cancelled with Y
unbroken) gives masses to the exotics and to the ±½ states is the next question. *(checked by
code for the spectrum; "realistic" is not claimed)*

## 3f. The FI term forces colour or SU(2)_L to break (left-right coset)

A supersymmetric vacuum must cancel the Fayet–Iliopoulos term of the anomalous U(1):
Σ_v |φ_v|² q_v = target (D = 0 for every Cartan direction, `fi_target`). If colour and SU(2)_L
stay unbroken, only states with zero colour and SU(2)_L weight can take a vev. For these factors
such states are singlets, since fundamentals have no zero weight.

| Claim | Status |
|---|---|
| F1. **No D-flat vacuum keeps SU(3)_c × SU(2)_L.** With colour = V1 and SU(2)_L = V0 (or V2), the 222 allowed charge vectors cannot reach the FI target with non-negative weights, *whatever the hypercharge* (and so for Y1, Y2 of §3e). Exact Farkas certificates: z = (1/72, 0, 1/36, 1/72, 0, …) for (V1, V0) and z = (0, 0, 0, −1/72, 0, …) for (V1, V2) (dual coordinates; both are directions of the visible copy 1) have z·q ≥ 0 on every allowed state and z·target = −1. Off-diagonal non-abelian D-terms and F-terms only remove solutions, so the conclusion is robust. | numerical (exact) `test_fi_term_forces_breaking_of_colour_or_su2l` (certificates found by LP, scratch `e6_vac5.py`) |
| F2. **Who could cancel it.** The states with z·q < 0 are all charged under colour or SU(2)_L. For (V1, V0) they are the untwisted (2), (3), (2,3), (2,3,2); the ⅓-sector (3̄_c, hidden triplet); the ½-sector (3_c, S4 doublet) and (2_L, 2_R, S4 doublet). | numerical (scratch `e6_vac5.py`) |
| F3. **U(1)_Y alone is already broken.** With Y1 or Y2 imposed, no D-flat solution exists even if every non-abelian factor may break: the Y-neutral states alone (215 charge vectors) cannot cancel the FI term. Without a hypercharge, keeping only colour, or only V0, leaves solutions. | numerical (LP, floating point; scratch `e6_vac4.py`) |

**Meaning.** In this model the one-family spectrum of §3e cannot sit in a supersymmetric vacuum
with the Standard-Model group intact at the string scale. The obstruction is visible: the
anomalous U(1) has a component in the visible E6 that no SM singlet can compensate. Two ways out
remain open. (i) **Diagonal embeddings:** SU(2)_L = diag(V0, S4) through a vev of the
(2_L, 2_R, S4) tri-doublet, or colour = diag(V1, H_j) through a (3̄_c, 3_H) vev. Then the family
analysis must be redone with the new SU(2)_L or colour. (ii) **Other cosets or elements**, where
the anomalous U(1) is purely hidden (it lies in copy 0 for the SU(3)³ cosets, §3b S5). *(idea to
check)*

## 3g. The 2-part, the 3-part and the 6: where the vacuum works

The left-right shift h = (0,0,0,1,2,3) has order 6. By the Chinese remainder theorem it is the sum
of an order-2 shift and an order-3 shift: 3h ≡ (0,0,0,3,0,3) is one of the 27 order-2 cosets
(visible SO(10) × U(1)), and 4h ≡ (0,0,0,4,2,0) is an order-3 coset (visible SU(3)³). The
intersection of SO(10) × U(1) and SU(3)³ inside E6 is SU(3) × SU(2)² × U(1)², the left-right
group. The prime 2 and the prime 3 each break E6 to their own subgroup, and the 6 keeps only
what both keep. Each part separately:

| Claim | Status |
|---|---|
| V1. **SO(10) coset (order 2): vector-like.** Coloured/visible content: untwisted 16_{+1} + 16̄_{−1} (opposite charges of the E6 U(1)), ½ sector 4 × (10, S2 doublet). Net chirality under SO(10) is zero. Sector totals {0: 360, 1: 144, 2: 108, 3: 160}, chiral only under hidden groups. | numerical (exact) `test_order_two_and_three_cosets_have_singlet_vacua` (D5 weights from Freudenthal, `lie_weights.weights_cartan`) |
| V2. **SO(10) and SU(3)³ cosets: a supersymmetric vacuum with every non-abelian group unbroken.** The anomalous U(1) lies entirely in hidden copy 0 (x_A = (0,0,0,48,0,0) resp. (0,0,0,36,0,0)). The 15 non-abelian singlets give 15 vertex directions that cancel the FI term. **Exactly one** (4 fields, equal weights) is F-flat to all orders under gauge invariance and the Z6 twist rule, and has no dangerous monomial under the R rules either. So the chiral SU(3)³_V × SU(3)³_H model of §3 has an N = 1 vacuum (D-flat for all Cartan directions, singlets only, so non-abelian D-terms vanish; F-flat to all orders under the selection rules) in which its chirality is protected by the unbroken gauge group. | numerical (exact) same test |
| V3. **Order 6: the anomalous U(1) acquires a visible component** (copies 0 and 1) and the FI term can no longer be cancelled with colour and SU(2)_L intact (§3f). Other choices inside the same model: colour = a copy-3 SU(3), SU(2)_L = V0 (or V2) gives one net quark family and 40 quark-family hypercharges, but none gives the leptons; colour V1 with SU(2)_L = S4 (and the analogous H_j × S_k pairs) gives four net quark families but no hypercharge at all. Diagonal SU(2)_L ⊂ V_a × S_k or colour ⊂ V1 × H_j does not reach the FI target either (Cartan-level LP relaxation). | numerical (exact) `test_left_right_other_colour_and_weak_choices`; diagonal cases LP, scratch `e6_d2fi.py`, pair scan `e6_pairs.py` |

**Meaning.** The three shift orders reproduce, in one model, a pattern that matches the owner's
½ + ⅓ + ⅙ direction. The 2-part alone (SO(10)) is stable but not chiral. The 3-part alone
(SU(3)³) is chiral *and* has a supersymmetric vacuum, but its matter is a visible–hidden mirror
quiver, not Standard-Model families. Only the 6 (2 and 3 together) produces exactly one
Standard-Model family with k_Y = 5/3, and in this model that is exactly when the anomalous U(1)
reaches the visible sector and the FI term forces SM breaking. So the combination that gives the
Standard Model is the one that loses the vacuum. *(checked by code for each statement; the
reading as a pattern is a physical interpretation)*

## 3h. Census: how many different models are there? (opus-5.5-high, 2026-12-10)

Two exact counts (`src/strings4d/niemeier_e6_orbits.py`, `tests/test_niemeier_e6_orbits.py`):

| Claim | Status |
|---|---|
| C1. **27 frame-shape combinations.** W(E6) has 25 characteristic polynomials (one per conjugacy class); those with only Φ1, Φ2, Φ3, Φ6 combine in exactly 27 multisets of four into Φ1⁸Φ2⁴Φ3⁴Φ6² (frame shape 1²2²3²6²). | numerical (exact) `test_weyl_e6_classes_and_6a_combinations` |
| C2. **Only IV and V have an untouched visible E6.** Requiring one copy in the identity class (a rank-6 visible gauge group) and one copy whose fixed lattice is the A2(2) plane of the construction leaves exactly IV = (D4, 1, A5×A1, 3A2) and V = (4A1, 1, Φ3Φ6², 3A2). With the plane in a rank-2 fixed copy, 6 combinations (orderings) are consistent (g³ even, spin quantised, integral NSV degeneracies) and 3 fail g³ even; in the 4 consistent ones other than IV and V the order-6 cosets keep at most one SU(2) from fixed roots. | numerical (exact) same test; census scratch `local/scratch/e6_census.py` |
| C3. **Four models per element.** Every w ∈ W(E6)⁴ commuting with g (on copy 0 also fixing the plane) is a symmetry of the model, so shift cosets in one orbit give the same model. For IV and V the 1 + 27 + 80 + 2160 admissible cosets form exactly **four orbits**, one per order. The invariant lattice is the visible E6 itself, so the orbits are the four admissible inner automorphisms of E6: E6, SO(10) × U(1), SU(3)³, SU(3) × SU(2)² × U(1)². | numerical (exact) `test_four_inequivalent_shift_models` |

**Consequences.** (i) Every order-6 coset of IV is the left-right model of §3d–§3f: the one SM
family with k_Y = 5/3 and the FI obstruction are properties of IV, not of a coset choice (this
explains the identical counts in the random-coset checks). (ii) Element V's left-right model
(coset (0,4,0,1,1,0)) has net visible chirality (2,2,3̄) + (2,1,3) + (1,2,3) under SU(2) × SU(2) ×
SU(3): one quark family in mirror orientation for either SU(2) as SU(2)_L, but the hypercharge
search finds **no** Y that gives the quarks their charges while pairing the other coloured states.
*(numerical, scratch `e6_Vnet.py`, `e6_Vfull.py`; a coset (1,0,0,2,5,5) used in a previous
session's scratch was not admissible for V and is discarded.)* (iii) So, within the N(E6⁴)
6A family with the plane in a rank-2 fixed copy, **IV's left-right model is the unique one with a
Standard-Model family**, and its vacuum problem (§3f) cannot be escaped by changing the coset or
the element in this family. Still open: planes inside a larger fixed lattice (as for element I,
§4) and elements that permute the E6 copies (level ≥ 2).

## 3i. Elements that swap two E6 copies: F4 and a level-2 SU(3) (opus-5.5-high, 2026-12-10)

The tetracode has monomial automorphisms that fix copy 0, swap copies 2 and 3 and put the sign −1
on copy 1; on N(E6⁴) the sign is the diagram automorphism D of E6 (27 ↔ 27̄). So
g = (w0 | D w1 | copies 2, 3 swapped through P) is an automorphism of N(E6⁴) that is **not** in
W(E6)⁴ ≀ S4 restricted to Weyl blocks. The swapped pair has characteristic polynomial
charpoly_P(x²); with P in the class Φ1²Φ3² (fixed lattice A2) the A2(2) plane is the diagonal of
that A2 in copies 2 + 3, and the 6A profile needs profile(w0) + profile(D w1) = Φ1⁶Φ2²Φ3²
(`src/strings4d/niemeier_e6_swap.py`, `tests/test_niemeier_e6_swap.py`).

| Claim | Status |
|---|---|
| S1. **Exactly two such elements**, S1 = (A2 class, D·w ∈ Φ1²Φ2²Φ3) and S2 = (Φ1²Φ3², D·w ∈ Φ1⁴Φ2²). No outer element has profile Φ2²Φ3², so no copy stays untouched. Both are lattice automorphisms, have g³ even, quantised spins and integral NSV degeneracies (D_k² = 144, 9, 64 and 1296, 81, 64). | numerical (exact) `test_swap_elements_are_consistent_automorphisms` |
| S2. **Copy 1 carries F4 at level 1.** Untwisted vectors of copy 1: 24 D-fixed roots (long, norm 2 in I) and 24 orbits of length 2 (short roots, norm 1): the 48 roots of F4. I (rank 6) = copy-0 A2 directions + the F4 Cartan. Orbits (copywise centraliser): S2 has 32 + 48 order-3 and 288 + 432 order-6 cosets; S1 has 8 and 72. | numerical (exact); orbit scratch `local/scratch/e6_swap2.py` |
| S3. **S2, order-3 orbit of 32 cosets:** the shift breaks F4 → SU(3) × SU(3)₂ (long roots, level 1; short roots, **level 2**). Copy 0 shows a G2 root pattern on its rank-2 slice of I (6 long roots, 6 short roots of multiplicity 3, 4 neutral vectors: consistent with SO(8) × U(1)² seen through its triality-invariant torus; the full copy-0 group needs the shift picture). Net left-handed matter under SU(3)₂ × SU(3)₁ (copy-0 multiplicities included): **(6, 3) + 5 (3, 3̄) + 36 (3̄, 1) + 9 (1, 3)**; both cubic anomalies cancel (7·3 + 5·3 − 36 = 0 and 6 − 15 + 9 = 0). The sextet sits on the level-2 SU(3), as level selection allows. **No anomalous U(1) in the visible directions** (x_A ∩ I = 0), because the visible group has no U(1) factor. Caveat: the copy-0 vectors (6 long, 18 = 3 × 6 short, 4 neutral; 28 + 2 Cartan = 30 = dim SO(8) + 2) fit SO(8) × U(1)² seen through its triality-invariant torus (B3 × A2 × U(1) would give short multiplicity 2); those two U(1)'s lie outside I and their anomaly is not computed here. | numerical: charges exact, twisted traces float64 (tol 1e-6) `test_s2_order_three_model_f4_to_su3_su3_level_two` |
| S4. **Order 6 again puts the anomalous U(1) in the visible sector** for both S2 orbits (and for S1). | numerical `test_s2_order_six_puts_the_anomaly_in_the_visible_sector` |
| S5. **No SM family in S2.** Order-6 orbit (0,0,0,3,1,2): SU(3)₂ (short F4 roots) × three SU(2)'s; net left-handed (6,·,·,2) + (3,·,·,2) + (6̄) + 4 (3̄,·,2,·) + (3̄): with the last SU(2) as SU(2)_L one net (3,2) but nine antitriplets and coloured sextets. Orbit (0,1,0,1,0,0): no net non-abelian chirality. Order-3 orbit (0,1,0,2,0,3): an SU(3) at level 3 (norm 2/3) with net (10) + 27 (3̄), times SO(7) in F4. | numerical, scratch `local/scratch/e6_swap4.py` (log `e6_swap4.log`) |
| S6. **A 3-cycle element C3** (permutation (0,2,3,1), signs (2,2,1,1): D on copy 0 and inside the cycle, cycle product D) is consistent (D_k² = 16, 1, 64). Copy 0 = F4 with the plane on its short A2(2); the cycle diagonal carries **F4 at level 3** (long roots norm 2/3, short 1/3); visible SU(3) (copy 0) × F4₃, rank 6. Only shifts of order 1 and 2 are admissible (10 cosets). Inner choices for copy 0 (class 2A1) always fail g³ even (x·w x is odd on some simple root). The unshifted model has **zero net chirality** on I (and x_A = 0): with F4 real, only a shift could make the copy-0 SU(3) chiral. | numerical (exact) `test_three_cycle_element_f4_level_three`; chirality: float64 twisted traces, scratch `e6_cycle3.py` (338 s per coset; order-2 cosets open) |

The sector weights of the virtual character χ_L − χ_L̄ are fixed by anomaly cancellation:
2·untwisted + (tw₁ − tw₁∘(−1)) + (tw₂ − tw₂∘(−1)) + 2·tw₃ (the per-sector cubic traces of both
SU(3)'s cancel only with these weights).

## 3j. Why the 6 always reaches the visible sector (opus-5.5-high, 2026-12-10)

The FI vector x_A is invariant under the unbroken Weyl group, so its visible part lies in the
**centre** (the U(1) factors) of the visible gauge group. A visible group without U(1) factors
cannot carry the anomalous U(1).

| Claim | Status |
|---|---|
| K1. **An order-6 inner automorphism has a semisimple fixed algebra only if the extended Dynkin diagram has a node of mark 6** (Kac coordinates: centre dimension = number of non-zero coordinates − 1). Marks are ≤ 3 for E6, ≤ 4 for E7 and F4, ≤ 2 for D_n, 1 for A_n; only E8 has a mark 6, at the trivalent node of the extended diagram T(2,3,6), and its fixed algebra is A1 + A2 + A5 = SU(2) × SU(3) × SU(6). The three arms are exactly the ½ + ⅓ + ⅙ = 1 of the owner's direction: T(p,q,r) is affine iff 1/p + 1/q + 1/r = 1. | literature (V. G. Kac, *Infinite-dimensional Lie algebras*, ch. 8; T(p,q,r) criterion: standard) + numerical check: E6 has no semisimple order-6 shift on the whole torus (6⁶ shifts), E8 node 4 gives 19 positive roots in components 1, 2, 5 (`tests/test_kac_order_six.py`); formal: the arithmetic of the affine stars, pq + qr + rp = pqr has exactly the solutions (3,3,3), (2,4,4), (2,3,6) and distinct arms force (2,3,6) (`FourDStrings.AffineStars.affine_star`, `distinct_arms`; marks `e8_has_mark_six`, `e6_marks_le_three`) |
| K2. **But in the 6A construction an untouched E8 cannot be visible.** The frame shape has exactly Φ1⁸, so the A2(2) plane lies in the fixed space; with an untouched E8 copy that is the E8 itself. The roots of E8 orthogonal to an A2(2) plane form D4 + A2 (30 roots, rank 6; all 280 planes through a given norm-4 vector), whose marks are ≤ 2: no semisimple order-6 fixed algebra. | numerical (exact) `test_e8_plane_commutant_is_d4_a2` |

**Consequence.** In every 6A model built this way (visible group from an inner shift of a
simply-laced copy, or from the F4 of a diagram flip), the order-6 visible group has U(1) factors;
order-2 and order-3 shifts can be semisimple (SU(3)³ in E6, SU(3) × SU(3)₂ in F4) and then the
anomalous U(1) is automatically hidden. This explains the pattern of §3g–§3i (IV, V, S1, S2:
the anomalous U(1) has a component on I in every order-6 orbit, 5 of 5). It does not prove the FI term is
always uncancellable: the visible U(1)s could be anomaly-free by accident, or hidden fields could
compensate. *(The centre argument is exact; the conclusion about vacua is a physical argument.)*
The E8 mark-6 node is where ½ + ⅓ + ⅙ = 1 lives as Lie theory; using it needs a construction in
which the plane does not sit in the visible E8 (idea to check).

## 4. Element I (two SU(3)'s from inside a twisted E6): vector-like

For element I in the plane classes that keep both SU(3)'s of one A2-twisted copy (12 fixed
roots), the chiral cosets that keep an SU(3) keep only one. In all 8 of them in the class where
F lies in the other A2-twisted copy, and in 3 of the class where F cuts both, no net-chiral state
of any twisted sector is charged under it. In the full
spectrum of one of them (untwisted root orbits of length 3 included) the net chirality is in
U(1)'s only, with L = T = 0. This is what the orbit rule predicts: the SU(3)-charged untwisted
states sit in orbits of length 3. *(numerical, scratch `local/scratch/e6_probe.py`,
`e6_full.py`)*

## 5. Meaning for the 4D programme

- **First chiral matter charged under SU(3).** In element IV, the order-3 shift (the "⅓" of the
  ½ + ⅓ + ⅙ structure) breaks the g-fixed E6 to SU(3)³, the trinification group. It leaves
  chiral matter in two places: the broken E6 roots (untwisted) and the 9 fixed points of the ⅓
  sector. Anomalies cancel *between* the sectors: the untwisted trifundamental is balanced by the
  ⅓-sector triplets. That is a small instance of the owner's direction (3): the terms only make
  sense together. *(checked by code)*
- **What kind of matter.** Calling one SU(3) colour, the trifundamental (3̄, 3, 3̄) contains
  colour antitriplets that are doublets of an SU(2) inside the second SU(3), the quantum numbers
  of a quark doublet. The 9 + 9 + 9 triplets are like extra down-type quarks and lepton-type
  triplets. This is not the standard trinification family 27 = (3,3̄,1) ⊕ (1,3,3̄) ⊕ (3̄,1,3), and
  the multiplicity 9 (= 3², fixed points of the ⅓ sector) is an open question, not a flaw (owner
  direction 2026-12-08). *(physical argument / idea to check)*
- **Order-6 shifts give SU(3) × SU(2) × SU(2) × U(1)², with chiral SU(3)-charged matter**, the
  group of left-right symmetric models (times U(1)'s). Which of these cosets contain
  Standard-Model-like families is the next computation. *(checked by code for chirality and
  anomalies; the rest, idea to check)*
- The 9's of the ⅓ sector are hidden colour (§3b, S4): bifundamentals of visible × hidden SU(3).
  The hidden group is SU(3)³ × SU(2)⁴ × U(1)⁶ and all anomalies cancel up to one GS U(1). Twisted
  sectors give no massless vectors (their right-moving NS ground energy is above −½ because at
  least two internal planes stay twisted in every sector).
  The untwisted phases use the same convention as N(A1²⁴), checked there on 1-cycles. The
  twisted-sector traces assume the standard lift on each fixed lattice, which g³ even and spin
  quantisation support but do not prove. *(open)*

## 6. Open

- Diagonal breaking SU(3)_V × SU(3)_H → SU(3) by a bifundamental vev (§3b): D/F-flatness and
  the resulting number of triplet families; vector-like content (b₀ of each node).
- The same shift-picture analysis for the order-6 (left-right) cosets: hidden charges of the ⅙
  sector singlets and the ½ sector triplets.
- Order-6 cosets: the FI term cannot be cancelled with SU(3)_c × SU(2)_L unbroken (§3f). Open:
  diagonal SU(2)_L ⊂ V0 × S4 or colour ⊂ V1 × H_j; other elements/cosets with a purely hidden
  anomalous U(1); masses for the exotics (5̄, hidden triplet), (5, S4 doublet) and the ±½ states.
- Planes inside larger fixed lattices (C2 assumes a rank-2 fixed copy); the shift picture of the swap elements S1, S2 (§3i: copy-0 group, hidden charges, FI vacuum of the S2 order-3 model); 3-cycle elements; elements that permute E6 copies (tetracode
  automorphisms with diagram signs), which would give SU(3) at level ≥ 2 and so triplets in the
  ⅙ sector too.
- F- and D-flatness, and Yukawa selection rules for E4/E6 (the trifundamental has a cubic
  invariant ε ε ε: a candidate "cubic interaction" in the sense of the mandate).

## References

- J. H. Conway, N. J. A. Sloane, *Sphere Packings, Lattices and Groups*, ch. 16 (N(E6⁴), glue
  code the tetracode) and ch. 4 (E6).
- R. W. Carter, "Conjugacy classes in the Weyl group", Compositio Math. 25 (1972) 1 (Weyl class
  names; used only as labels, the characteristic polynomials are computed here).
- K. S. Narain, M. H. Sarmadi, C. Vafa, "Asymmetric orbifolds", Nucl. Phys. B 288 (1987) 551.
- Trinification: S. L. Glashow, in *Fifth Workshop on Grand Unification* (1984) (cited from
  memory; not used in any computation).
