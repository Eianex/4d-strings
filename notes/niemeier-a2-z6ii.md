# SU(3) factors: the 6A ⊕ Z6-II construction on the Niemeier lattice N(A2¹²)

**Status:** mixed, every claim labelled. **Author:** opus-5.5-high (2026-12-08).
**Code:** `src/strings4d/niemeier_a2.py`; tests `tests/test_niemeier_a2.py` (12 s).
**Builds on:** [niemeier-a1-z6ii.md](niemeier-a1-z6ii.md) (the same construction with N(A1²⁴)),
[leech-spacetime-plane.md](leech-spacetime-plane.md) (the glued lattice Γ and its checks).

## 1. Question

Every gauge group found so far in the 6A ⊕ Z6-II line is made of SU(2)'s and U(1)'s, because
N(A1²⁴) has only A1 roots. For a world with quarks we need SU(3). The A2 analogue is N(A2¹²),
whose automorphism group is W(A2)¹² · 2.M12 (monomial automorphisms of the ternary Golay code).
6A of M24 is not available there, but only its **frame shape** 1²2²3²6² enters the construction:
the vacuum energies, the NSV degeneracies and the right-moving Z6-II twist. Does N(A2¹²) have an
automorphism with that frame shape, and does it give a consistent model with SU(3) factors?

## 2. Results

| Claim | Status |
|---|---|
| N1. The extended ternary Golay code (generator [I₆ \| A]) has 729 words, minimum weight 6, and its 132 hexad supports form S(5,6,12). Its automorphism group is enumerated as the permutations preserving the hexads (sharply 5-transitive: an element is fixed by the images of 5 points). It contains elements of **cycle type 1·2·3·6** (the class 6B of M12). | numerical (exact) `test_ternary_golay_code`; scratch enumeration |
| N2. One of them, PERM_6B with signs SIGNS_6B, is a monomial automorphism of the code with **every cycle sign product +1**. As an automorphism of N(A2¹²) (det 1, even) it has order 6 and characteristic polynomial ∏_{d=1,2,3,6} (x^d − 1)². That is **exactly the frame shape 1²2²3²6² of 6A**, so the left vacuum energies (−⅙, −⅓, −½) and det′(1 − gᵏ) are the same as for Leech and N(A1²⁴). | numerical (exact) `test_element_6b_has_frame_shape_of_6a` |
| N3. The fixed lattice has rank 8 (det 1296). Its planes F with N ∩ F = A2(2) (the form the Z6-II right lattice A2 ⊕ D4 can be glued to) come in **two classes by surviving cycles**: 12 planes leave the 1-, 3- and 6-cycles of components orthogonal to F, and 756 leave only the 6-cycle. In the first class F is the diagonal plane of the 2-cycle (Λ ∩ F = A2(2) exactly, because the code has no word of weight 2). | numerical (exact) `test_plane_classes` |
| N4. **(1,3,6) class: the model is consistent.** Γ = glue(N ∩ F^⊥, (A2 ⊕ D4)(−1)) is even unimodular of signature (22, 6), every gᵏ preserves it, g lifts with order 6 (g³ even), spin quantisation holds in all sectors, and the Narain–Sarmadi–Vafa degeneracies are D₁ = 4, D₂ = 1, D₃ = 8. | numerical (exact) `test_su3_cubed_model_is_consistent_and_g_sector_vector_like` |
| N5. **Untwisted gauge algebra of the (1,3,6) class: SU(3)₁ × SU(3)₃ × SU(3)₆** (rank 6 = rank 8 of the fixed lattice minus the spacetime plane). The 10 components of the 1-, 3- and 6-cycles are orthogonal to F, and each d-cycle gives the diagonal SU(3) at level d through orbit sums of its roots, as for A1 in [niemeier-a1-z6ii.md](niemeier-a1-z6ii.md). The 2-cycle A2's are broken by F. Three SU(3) factors of rank 6: **trinification-like**. Possible enhancement from twisted-sector massless vectors is not checked. | heuristic (same argument as N(A1²⁴); roots of L are the A2 roots of those 10 components) |
| N6. **No chiral g sector.** The (1,3,6) model has 10 level-matched shift cosets, and in every one the g-sector charges are ± paired (vector-like). The same holds in all 12 sampled planes of the (6) class (SU(3)₆ × U(1)⁴; D² = (1, 1, 4) in 10 of them, (16, 1, 64) in 2), for every shift coset. In the A1 and Leech models chirality always showed up in the g sector first, so this is a strong hint that these SU(3) models are non-chiral. The g² and g³ sectors (g-fixed momenta) have **not** been checked. | numerical (exact) for the (1,3,6) class (test); scratch sample for the (6) class |
| N7. **Why: every level-matched shift is 2-torsion.** In the (1,3,6) model all 10 level-matched shift cosets have 2h ∈ I*, so I* + h = I* − h and the g-sector momenta come in ± pairs. In the N(A1²⁴) model of [niemeier-a1-z6ii.md](niemeier-a1-z6ii.md) the 27 cosets split as 16 of order 6, 8 of order 3 and 3 of order 2 mod I*. **The 24 chiral cosets are exactly those of order 3 or 6** (16 + 8 = the 12-state and 15-state classes), and the 3 two-torsion ones are vector-like. So chirality in this construction needs a level-matched shift with a 3-part, and the SU(3)³ model has none. The same holds in a random sample of 60 planes of the (6) class: 34 admit only h = 0, 26 have level-matched shifts of order ≤ 2, none of order 3 or 6. | numerical (exact) `test_level_matched_shifts_are_two_torsion`; A1 split and the (6)-class sample from scratch runs of the same check |
| N8. **Full net helicity, all sectors.** With the A2 roots orthogonal to F as untwisted charged states (60 roots: 6 + 18 + 36 on the 1-, 3-, 6-cycles) and the twisted sectors from the modular transforms of Z(0, 1) (`z6ii_anomaly.total_net`, generic in the lattice), the odd part N(q) − N(−q) of the net helicity vanishes in every sector for **all 10 level-matched shift cosets**. The anomaly polynomial is identically zero (L = T = 0). | numerical (scratch, `local/scratch/a2_net.py` pattern; the untwisted phase convention is taken over from the A1 case without a separate check) |

## 3. Meaning for the 4D programme

- **SU(3) is available in the same construction.** The 2–3 structure (frame shape 1²2²3²6² and
  the Z6-II twist) does not depend on the Leech lattice or on M24. An M12 element of N(A2¹²) gives
  a consistent 4D N = 1 heterotic model whose untwisted gauge group is SU(3)³, the group of
  trinification. *(checked by code for the lattice; the gauge group is a physical argument)*
- **But no chirality, for a structural reason.** Chirality in this construction comes from
  level-matched shifts with a 3-part (N7: exactly so for N(A1²⁴)). For N(A2¹²) with this element
  every level-matched shift is 2-torsion, so every sector is vector-like (N8). A chiral SU(3)
  model would need a different element of frame shape 1²2²3²6² (the search stopped at the first
  one with all cycle signs +1), Wilson lines beyond the shift, or another lattice.
  *(checked by code / idea to check)*
- The contrast with N(A1²⁴), where 24 of 27 shift cosets are chiral, is itself informative.
  There the chirality came from the fixed strands (1-cycles) carrying a broken A1 root (v_A = 12α,
  [z6ii-full-anomaly.md](z6ii-full-anomaly.md)). Here the 1-cycle is a whole unbroken A2 in the
  (1,3,6) class. *(observation)*

## 4. Open

- **Other elements with the same frame shape (found, not yet built).** An automorphism of
  N(A2¹²) is an M12 permutation with a monomial lift of the code, times one element of Aut(A2) per
  component. Only the conjugacy class of the product W around each cycle matters, and its sign on
  A2*/A2 must equal the cycle's sign product. A d-cycle then contributes χ_W(x^d) to the
  characteristic polynomial. Scanning the 14 cycle types of M12 (one representative each, all
  lifts) for ∏ χ_W(x^d) = ∏_{d=1,2,3,6} (x^d − 1)² leaves three families: **1·2·3·6** with
  W = 1 everywhere (this note); **1⁴2⁴** with W = 1 on one pair of 1-cycles and one pair of
  2-cycles, and W = Coxeter on the others; **1³3³** with W = 1 on one 1-cycle and one 3-cycle,
  and W = reflection on the other two of each. *(numerical, scratch `local/scratch/a2_frames.py`
  pattern)*
- **The 1⁴2⁴ family: chirality with order-3 shifts.** The element (PERM_1422, SIGNS_1422,
  Coxeter twists on components 2, 3, 6, 7) is the M12 involution of cycle type 1⁴2⁴. It carries a
  Coxeter element of A2 on one component of two 1-cycles and of two 2-cycles. It preserves
  N(A2¹²) with characteristic polynomial ∏ (x^d − 1)², and has 168 A2(2) planes: 24 of class
  (1,1,2) (both untwisted 1-cycles and one untwisted 2-cycle orthogonal to F) and 144 of class
  (2,2). *(numerical (exact) `test_coxeter_twisted_element_gives_order_three_chiral_shifts`)*
  - (2,2) class, first plane: consistent, D_k² = 9, 9, 4. The 9 level-matched cosets are h = 0 and
    **8 of order 3, every one with a chiral g sector of 27 states**, as N7 predicts. *(numerical
    (exact), same test)* In the plane checked these shifts break both SU(3)₂ completely (no root
    with d·h·α ∈ ℤ), so the group is abelian. *(scratch)*
  - (1,1,2) class, 4 planes (scratch): consistent, D_k² = 144, 9, 64. There are 320 chiral
    cosets, of order 3 or 6. In **32 of them a full SU(3)₁ survives** (all roots of one
    untwisted 1-cycle A2 satisfy d·h·α ∈ ℤ); in the other 288 one SU(2) survives. None keeps
    SU(3) and SU(2) together, and the SU(3)₂ is always broken. For the shift (4,0,0,0,0,1) the 9
    chiral g-sector momenta are **SU(3) singlets** (Dynkin weights (0,0)). So the chirality seen
    so far is under the U(1)'s only. **All sectors** for this coset (`total_net` with the 24
    untwisted A2 roots orthogonal to F): 30 charges carry net chirality, the anomaly polynomial
    vanishes (L = T = 0, no anomalous U(1)), and **every net-chiral state is an SU(3) singlet**.
    So this coset gives an anomaly-free chiral SU(3)₁ × U(1)⁴ model whose SU(3) matter is
    vector-like: no chiral quarks yet. The other 31 SU(3)-keeping cosets and the remaining 20
    planes are not checked. *(numerical, scratch `local/scratch/a2_112.py`, `a2_su3w.py`,
    `a2_su3net.py`)*
- g², g³ chirality and the full anomaly polynomial for the A2 models. This needs an A2 version of
  `z6ii_anomaly.strand_roots` (untwisted charged roots) and of `unbroken_su2` (here SU(3)'s).
- All 756 planes of the (6) class up to symmetry, and the other cycle-type-1·2·3·6 elements of
  2.M12 (different sign patterns or conjugacy classes in the monomial group).
- Shifts that break SU(3)³ to SU(3) × SU(2) × U(1)'s (the level-matched cosets above, as gauge
  groups).

## 5. Level selection: why the SU(3)₁ of the 1⁴2⁴ models has no matter (2026-12-09)

- **L1. Ground energies.** A left automorphism of frame shape ∏ n^{a_n} has twisted ground energy
  E = −Σ a_n/(24n) (an n-cycle of bosons gives −1/(24n)). For 1²2²3²6² the g, g², g³ sectors
  (frame shapes 1²2²3²6², 1⁶3⁶, 1⁸2⁸) have E = −⅙, −⅓, −½. *(formal for the arithmetic:
  `FourDStrings.LevelSelection.energies`, `power_two`, `power_three`; literature for the formula,
  Narain–Sarmadi–Vafa 1987)*
- **L2. Selection rule.** A massless left-moving state of the gᵏ sector has p_L²/2 ≤ −E_k, so its
  momentum along a g-fixed gauge factor obeys the same bound. A minimal weight of a level-1 factor
  has norm μ (SU(2): ½, SU(3): ⅔, E6: 4⁄3), and μ/ℓ on the diagonal of an ℓ-cycle of copies.
  Consequences: **the ⅙ sector (g) carries no doublet or triplet of a level-1 SU(2) or SU(3)**;
  it carries them at level ℓ iff ℓ ≥ 2 (`su3_sixth_sector_iff`, `su2_sixth_sector_iff`).
  SU(3)₁ triplets fit in the ⅓ sector only as pure weights (p⊥ = 0, equality) and in the ½
  sector with room ⅙. A level-1 E6 27 fits in no twisted sector (`e6_level_one`). This matches
  N(A1²⁴): its chiral doublets sit in the ⅙ sector and belong to SU(2)₆ (ℓ = 6).
  *(formal for the arithmetic; the bound itself is the standard mass formula, physical argument
  for its use on each factor)*
- **L3. The SU(3)₁ of the (1,1,2) class is a spectator.** For the 1⁴2⁴ element, all chiral cosets
  that keep a full SU(3)₁ have order 3 (8 per plane, 32 of 320 in the first 4 planes). For each
  of them the massless states of the g, g², g³ sectors (all charges with a nonzero trace) are
  listed by their SU(3) weight. **None carries an SU(3) weight in any twisted sector.** The
  untwisted sector has only the A2 roots (every norm-2 vector of N(A2¹²) is a root). So that
  SU(3)₁ is a pure gauge (hidden) sector: no quarks, chiral or not. This includes planes where
  the shift has a nontrivial triality class on the SU(3) component (Dynkin labels (−1, 1)); in
  plane 0 it has none. With h = 0 the ⅓ sector does have the pure-weight states 3 + 3̄ allowed by
  L2; the order-3 shift removes them. The probe also finds the weights on the *broken* 1-cycle
  component (fractional, in the g and g² sectors), so it does detect charged states.
  *(numerical (exact) `test_su3_level_one_is_a_spectator_in_chiral_cosets` for plane 1;
  29 chiral cosets in planes 0, 1, 2, 3, 5 (all 8 of planes 1, 2, 5; 4 of plane 3; 1 of plane 0),
  scratch `local/scratch/su3probe2.py`)*
- **L4. Meaning.** A pure SU(3) Yang–Mills sector is not useless: like the hidden E8 of the
  heterotic string, it confines and can form a gaugino condensate. But quarks need something else.
  By L2 there are two ways: (a) **an SU(3) at level ≥ 2** (diagonal of a 2-, 3- or 6-cycle of
  untwisted copies), whose triplets fit even in the ⅙ sector, as SU(2)₆ did; or (b) **an SU(3)
  that the twist itself acts in**, e.g. the commutant SU(3) × SU(3) of an A2 Coxeter element
  inside E6 in N(E6⁴), the analogue of E8 → E6 × SU(3) in the standard Z3 orbifold. Then twisted
  sectors carry the SU(3) charges through the twisted directions. By L2 those triplets can only
  sit in the ⅓ and ½ sectors. So far (a) failed: the 1·2·3·6 element of N(A2¹²) keeps SU(3)₃ and
  SU(3)₆ but has only 2-torsion shifts (N7), and in the 1⁴2⁴ element no chiral coset keeps
  SU(3)₂. *(idea to check)*

## References

- J. H. Conway, N. J. A. Sloane, *Sphere Packings, Lattices and Groups*, ch. 16 (Niemeier
  lattices, N(A2¹²) with glue code the ternary Golay code) and ch. 10–11 (Golay codes, M12).
- K. S. Narain, M. H. Sarmadi, C. Vafa, "Asymmetric orbifolds", Nucl. Phys. B 288 (1987) 551.
- Trinification: S. L. Glashow, in *Fifth Workshop on Grand Unification* (1984); A. de Rújula,
  H. Georgi, S. L. Glashow (1984) (cited from memory; not used in any computation).
