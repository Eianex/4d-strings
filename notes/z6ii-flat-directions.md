# Flat directions for the anomalous U(1) of the chiral Niemeier 6A ⊕ Z6‑II models

**Status:** mixed, every claim labelled. **Author:** opus-5.5-high (2026-12-08).
**Headline (§3b):** with the plane-2 Z3 R-symmetry, 39 chiral-preserving directions of the
12-state class are F-flat to all orders under the selection rules; D3–D4 below are superseded.
**Code:** `src/strings4d/z6ii_flat.py`; tests `tests/test_z6ii_flat.py` (scans need
`STRINGS4D_SLOW=1`). **Builds on:** [z6ii-multiplets.md](z6ii-multiplets.md) (full spectrum, R5–R6).

## 1. Question

The anomalous U(1)_A induces a Fayet–Iliopoulos term ξ ∝ Tr Q_A at one loop. Supersymmetry
survives only if some fields take vevs with D = 0 **and** F = ∂W/∂φ = 0. [z6ii-multiplets.md](z6ii-multiplets.md)
R5 found D-flat directions made of SU(2)-singlets in every chiral class, and R6 found that in the
12-state class some of them leave a **chiral** SU(2)₆ × U(1). Here: are those directions also
F-flat, as far as the selection rules we can trust decide?

## 2. Method

| Ingredient | Status |
|---|---|
| F1. A vev direction V: SU(2)-singlet left-handed chiral fields φ_v with \|φ_v\|² = w_v > 0 and Σ w_v q_v ∝ −sign(Tr Q_A) G x_A (all other U(1) D-terms vanish, the FI term is absorbed). **Vertex** directions have linearly independent q_v; all of them are enumerated (supports up to 6) and certified exactly. | numerical (exact) |
| F2. F_ψ ≠ 0 at the vacuum only through monomials ψ·Π φ_v^{n_v} with one field ψ without vev. Such a term needs (i) gauge invariance under U(1)⁶ (U(1)_A included; W respects it perturbatively) and the SU(2)'s, (ii) invariance under the **Z6 quantum symmetry** (sector gᵗ → e^{2πit/6}, i.e. Σ t ≡ 0 mod 6), (iii) degree ≥ 3 (massless fields have no mass terms). Monomials of vev fields alone cannot be gauge invariant (independent charges). | (i), (iii) standard; (ii) standard for abelian orbifolds (quantum symmetry dual to the orbifold group, e.g. Vafa 1989; the point-group selection rule of Dixon–Friedan–Martinec–Shenker / Hamidi–Vafa 1987) |
| F3. **Reading.** No dangerous monomial ⇒ F-flat to all orders in the superpotential for these rules; further selection rules (H-momentum, rules on the D_k-dim fibre of twisted ground states) only remove couplings. A dangerous monomial ⇒ "not protected": the coupling is allowed by (i)–(iii) but its coefficient is unknown. | logic |
| F4. Twist labels: helicity +½ states of g⁻ᵏ have t = −k; helicity −½ states of g⁻ᵏ (k = 1, 2) are CPT images of left-handed states of gᵏ, t = +k, charge −q. A charge type can come from several sectors (e.g. the (−⅔, ⅔) singlets from ⅙ and from ⅓); every choice is tried. | bookkeeping |

## 3. Results

| Claim | Status |
|---|---|
| D1. **15-state classes (15-1-6 and 15-1-3-6): exactly one vertex direction, φ³χ, and it is F-flat to all orders** under F2 for two sector choices (15-1-6: φ from the ⅙ sector with χ untwisted, or φ from the ⅓ sector with χ from g³). It breaks both U(1)'s; **SU(2)₃ × SU(2)₁ × SU(2)₃′ × SU(2)₆ survives**, a non-chiral gauge theory (only pseudo-real representations). | numerical (exact) `test_15_state_coset_has_an_all_orders_flat_direction` (15-1-6); scratch run for 15-1-3-6 |
| D2. **12-state class: 417 vertex directions. 14 are F-flat under F2, and none of those keeps a chiral U(1)**: 12 break every U(1) and 2 keep one U(1) under which the spectrum is vector-like. | numerical (exact) `test_12_state_coset_flat_versus_chiral` |
| D3. **The 40 vertex directions that keep a chiral SU(2)₆ × U(1)ⁿ are not protected by F2.** Choosing the sectors of the vev fields as well as possible, the lowest dangerous monomial has degree 4 (24 directions), 5 (1), 6 (14) or 3 (1). In the 6 degree-6 cases with three vev fields the dangerous ψ is the untwisted singlet of charge (0,0,0,0,1,0) (Q_A = +2, a root of the broken fixed strand), e.g. W ⊃ ψ φ₁² φ₂² φ₃; in the 8 degree-6 cases with four vev fields it is a singlet of the ½ (g³) sector, e.g. W ⊃ ψ φ₁ φ₂ φ₃² φ₄. (A first draft said "always the untwisted root"; the slow test caught it.) | numerical (exact) same test |
| D4. **Physical reading.** With vevs ⟨φ⟩ ~ ε M_s fixed by the FI term (ε² ~ Tr Q_A g²/(192π²) ~ 10⁻² for g² ~ ½), a degree-6 term gives F_ψ ~ ε⁵ M_s², i.e. supersymmetry breaking (if the coefficient is non-zero) at √F ~ ε^{5/2} M_s ~ 10⁻²·⁵ M_s. Such "flat to order n" directions are routinely used in the literature, but they are not exact vacua. So the chiral SU(2)₆ × U(1) of [z6ii-multiplets.md](z6ii-multiplets.md) R6 is **D-flat, and F-flat only up to degree 5** in the best case, unless a further selection rule kills the degree-6 coupling. | heuristic (order-of-magnitude; coefficient unknown) |

## 3b. The R-symmetry (H-momentum) rule — added 2026-12-08 (session 6)

**Summary.** The right-moving lattice has a discrete rotation symmetry of plane 2 alone (a Z3).
On the untwisted and ½ sectors it acts by a phase fixed by the H-momentum, and it forbids every
dangerous monomial of the chiral directions. **39 of the 40 chiral directions are F-flat to all
orders** under gauge + Z6 + R rules, with every vev field taken from the untwisted and ½ sectors.

| Claim | Status |
|---|---|
| R1. Right-only automorphisms of N = A2 ⊕ D4 that commute with θ and act trivially on N*/N (so they extend by the identity on the left to symmetries of Γ that commute with g): exactly **Z3 × Z6 = ⟨θ\|A2⟩ × ⟨θ\|D4⟩**. Rotation angles on the three complex planes: ρ_b = θ\|A2 → (0, ⅓, 0); ρ_a = θ\|D4 → (⅙, 0, −½). Unlike the factorisable symmetric Z6-II (G2 × SU(3) × SO(4), with separate Z6 × Z3 × Z2), planes 1 and 3 are locked together inside D4. | numerical (exact) `test_right_symmetries_are_z3_times_z6` |
| R2. **Fibre test.** On a massless state (p_R = 0, no right oscillators) a right rotation acts by exp(2πi r_B·φ) times its action on the D_k-dimensional twisted ground-state fibre. That action is a scalar if π_k((R − 1)Γ) ⊂ (1 − g^k)Γ (π_k = projection on the g^k-moving space). The fibre is an irreducible module of the lattice Heisenberg group, and R then commutes with it (Schur). Result: **ρ_b is a scalar on the untwisted and g³ fibres, not on g, g²; ρ_a² (angles (⅓, 0, −1)) is a scalar on g, g², not on g³.** No non-trivial element of Z3 × Z6 (times powers of g) is a scalar on all three. | numerical (exact) `test_fibre_scalar_pattern`; Schur step standard (heuristic in its details: lift signs of an odd-order automorphism chosen trivial on its fixed lattice) |
| R3. Scalars drop out: fusion of twist fields gives λ_k = λᵏ (and for g³ alone, λ_3² = 1 from the two-point function with λ_3³ = 1), and Σ t ≡ 0 mod 6. **Rules** for a monomial with bosonic H-momenta r_B (scalar partner: r_B = r_F,int + (½, ½, ½)), calibrated on U1U2U3 (Σ r_B = (1, 1, 1)): **rule B** (all fields in sectors t ∈ {0, 3}): Σ r_B[2] ≡ 1 mod 3; **rule A** (no field in t = 3): Σ (r_B[1]/3 − r_B[3]) ≡ ⅓ mod 1. The charges reproduce the standard Z6-II values: θ: (⅙, ⅓, ½), θ²: (⅓, ⅔, 0), θ³: (½, 0, ½), θ⁴: (⅔, ⅓, 0), and the standard couplings θθ²θ³, θ⁴θθ, θ³θ³U₂ are allowed, θ³θ³U₁ is not. | symbolic (calibration test `test_r_rule_on_standard_couplings`); rule derivation heuristic |
| R4. **12-state class: 39 of the 40 chiral-preserving vertex directions are F-flat to all orders under gauge + Z6 + R rules** (the remaining one has a dangerous cubic). In every protected direction the vev fields can be taken from the untwisted and ½ (g³) sectors, where rule B is exact. The mechanism: such fields have plane-2 R-charge 0 unless they are U₂-type (untwisted, r_B = e₂), and in the gauge + Z6 allowed monomials the number of U₂-type fields is never ≡ 1 mod 3, so Σ r_B[2] ≢ 1 mod 3. Of the 363 non-chiral, non-flat directions only 1 more becomes flat, so the rule is selective. | numerical (exact) `test_12_state_chiral_directions_are_r_protected` |
| R5. **Why rule B is exact where it is used.** (a) Every protected direction uses vev fields from sectors 0 and 3, and the Z6 rule then forces ψ into sectors 0 or 3 as well. So only rule B is ever used, never rule A. (b) A sphere correlator whose insertions all have twists in ⟨g³⟩ ≅ Z2 is a correlator of the parent lattice theory with g³ twist fields (genus 0: no sum over other boundary conditions), projected on g-invariant states. (c) Use σ = ρ_b (−1)^F, an honest Z3 (ρ_b³ = (−1)^F on spinors); it acts like ρ_b on bosons. It commutes with g³, and a Z2 × Z3 pair has no mixed anomaly (H³ type-II term ∝ gcd(2, 3) = 1), so σ lifts to the g³-twisted sector compatibly with the OPE. (d) σ commutes with the g-projection on the g³ sector: it is a scalar on the fibre (R2) and acts diagonally on r, trivially on the left. Hence σ constrains every superpotential coupling among sector-0/3 fields, and W is not renormalised perturbatively. | physical argument (standard ingredients; (d) uses R2) |
| R6. **Reading.** **The chiral SU(2)₆ × U(1) vacua of the 12-state class (39 directions) are D-flat and F-flat to all orders in perturbation theory**, so supersymmetry survives the FI breaking. Not covered: non-perturbative effects other than SU(2)₆ condensation (excluded by R8: SU(2)₆ is IR free), The sphere correlators of the exact lattice CFT already include all worldsheet effects. Spacetime SU(2)₆ instantons could violate σ if σ has a discrete anomaly with SU(2)₆ (not checked); such terms are suppressed by e^{−8π²/g²}. A further selection rule could only remove couplings. | numerical (exact counts) + physical argument (R5) |
| R7. **What lives in the protected vacua.** 29 of the 39 keep exactly **SU(2)₆ × U(1)_B** (U(1)_B along the fourth basis vector of I = Γ^g), with the chiral content of [z6ii-multiplets.md](z6ii-multiplets.md) R6. This includes the direction used there, so R6's vacuum is itself protected. The other 10 keep SU(2)₆ × U(1)². With the normalisation Y = −(3/2) Q_B the net chiral matter is **24 × (2, −½) + 21 × (1, +1) + 3 × (3, +1) + 3 × (1, −2)**: lepton-like doublets and charged singlets, plus exotic triplets and doubly charged singlets. Every SU(2)² U(1), U(1)³ and gravitational anomaly cancels (−6 + 6, −6 + 21 + 9 − 24, −24 + 21 + 9 − 6). With Q = T₃ + Y every state has **integer electric charge** (doublet 0, −1; triplet 2, 1, 0; singlets 1, −2). | numerical (exact) `test_12_state_chiral_directions_are_r_protected`; the anomaly sums, Witten parity, integer charges and b = −24 (R8) are formal: `FourDStrings.LeptonicSpectrum`; the hypercharge normalisation is a choice, the charge ratios are not |
| R8. **No strong SU(2)₆ dynamics.** Before the vevs, the left-handed chiral multiplets (gauginos excluded) contain 36 doublets and 6 triplets of SU(2)₆ (weight multiset ±2: 6, ±1: 36, 0: 98). The one-loop N = 1 coefficient is b = 3·2 − (36·½ + 6·2) = −24 < 0, so SU(2)₆ is infrared free. It has no gaugino condensate and generates no non-perturbative superpotential, and vevs can only give some of these fields masses, which leaves b ≤ 0 as long as the 24 chiral doublets stay. So the main non-perturbative loophole of R6 is absent. | numerical (counts, `left_handed_with_r` + `decompose`); IR freedom ⇒ no condensate is standard (heuristic in this setting) |
| R9. **Light spectrum of the protected SU(2)₆ × U(1) vacua.** Mass terms W ⊃ A B Π φ_v^{n_v} (Σ n ≥ 1) allowed by gauge, Z6 and rule B (rule A not used, so the count is conservative), with generic coefficients, and one multiplet per vev field removed (eaten by the 4 broken U(1)'s). The same for all 29: **24 (2, −½) + 24 (1, 1) + 3 (1, −1) + 3 (3, 1) + 3 (3, 0) + 3 (1, −2) + (1, 3) + (1, −3) + 47 (1, 0)** (plus untwisted moduli neutral under U(1)⁶). **All 12 vector-like doublets (2, ±⅓ Q_B) get masses**, so the light doublets are exactly the 24 chiral ones. What stays vector-like and light: 3 pairs (1, ±1), one pair (1, ±3), and 3 neutral triplets (adjoint chirals). Allowed couplings with zero coefficients could only add light states. | numerical (generic-rank, fixed seed) `test_12_state_chiral_directions_are_r_protected`, `light_spectrum` |
| R10. **The light fields interact at renormalisable order.** In the R6 vacuum (direction of R7 with vev fields from sectors 0, 3, 0, 0), the lowest monomials allowed by gauge × Z6 (rule B does not apply: the doublets and charged singlets come from the ⅙ and ⅓ sectors) include **cubic** couplings of the types L L e^c = (2, −½)(2, −½)(1, 1) (of the 126 type combinations, 6 are cubic, 6 quartic, 6 quintic, 1 at degree 7, the rest forbidden), T L L = (3, 1)(2, −½)(2, −½) and e^c e^c X = (1, 1)(1, 1)(1, −2) (one cubic each). Rule A (not proven exact) could remove some of them. | numerical (scratch, `local/scratch/yuk.py` pattern with `su2_multiplets` + the rules of this note) |
| R11. **Robustness across the 12-state class.** The class has 16 shift cosets (chiral g sector, one unbroken SU(2)₆). R12 shows they are all isomorphic. As an independent check, for the coset a = (0,0,1,1,3,2), not related to (0,0,0,0,1,0) by h → −h, the whole pipeline gives the same numbers: 417 vertex directions, 14 gauge × Z6 flat, 40 chiral, **39 R-protected**, 29 with SU(2)₆ × U(1), the same net chiral spectrum and the same light spectrum (up to the sign of the U(1)). | numerical (scratch run of the same functions, `local/scratch/other12b.py` pattern) |
| R12. **The factor 6 explained: two orbits.** The automorphisms of N(A1²⁴) that commute with 6A and fix the spacetime plane F pointwise: the 24 permutations of the M24 centraliser of 6A (the permutations commuting with 6A that preserve the Golay code are exactly 24 = \|C_M24(6A)\|), times sign changes constant on the 8 cycles, of which **768 fix F**. They act trivially on disc(L) ≅ disc(K), so they extend by the identity on A2 ⊕ D4 to symmetries of Γ commuting with g. Together with −1 (h → −h) they act **transitively on the 16 cosets of the 12-state class and on the 8 cosets of the 15-state class** (24 = 16 + 8). So every coset of a class is the same model, and all results of this note hold for the whole 12-state class. This also answers the open question in [z6ii-full-anomaly.md](z6ii-full-anomaly.md) A6. | numerical (exact) `test_chiral_cosets_form_two_orbits` |

## 4. Meaning for the 4D programme

- **Exactly supersymmetric vacua exist after the FI breaking** (D1, D2), but in those vacua the
  surviving gauge group is non-chiral: four or one SU(2) with no U(1). *(numerical, under the
  F2 selection rules, which are necessary conditions, so the F-flatness is robust)*
- ~~The chiral option exists only at the price of a small supersymmetry breaking~~ (D3, D4):
  **superseded by §3b.** The plane-2 Z3 R-symmetry forbids the degree-6 couplings, and 39 chiral
  directions are F-flat to all orders under gauge + Z6 + R rules. *(numerical under the stated
  rules; heuristic for the exactness of the R-symmetry)* That is now the
  decisive question for a chiral 4D vacuum in this construction. *(numerical + heuristic)*
- For the mandate: in the three-field directions the field that spoils the chiral direction is the
  root of the broken fixed strand, the same object that carries the anomaly (v_A = 12α). The ½ sector (g³) supplies all
  the vev fields of the 12-state directions. *(numerical observation)*

## 5. Open

- ~~H-momentum rule~~ (done in §3b for the sectors where the rotations are fibre scalars). Still open:
  ρ-twined twisted traces Tr_{g^k}(ρ g^y) for the non-scalar sectors, the massless spectrum along the
  flat direction. Old text: **H-momentum (R-charge) rule** for the dangerous monomials: needs the right-only rotations that
  are automorphisms of the glued Narain lattice Γ (trivial on the glue with the left side), and
  the action of those rotations on the D_k-dim twisted fibres. Calibration available: the
  untwisted coupling ε_{abc} U₁U₂U₃ of the three SU(2)₆ adjoints must be allowed (bosonic
  H-momenta (1,0,0) + (0,1,0) + (0,0,1)).
- Non-vertex directions (positive combinations of vertices) and directions with doublet vevs,
  which can keep a combination of U(1)_B and the SU(2) Cartans.

## References

- C. Vafa, "Quantum symmetries of string vacua", Mod. Phys. Lett. A 4 (1989) 1615.
- S. Hamidi, C. Vafa, "Interactions on orbifolds", Nucl. Phys. B 279 (1987) 465; L. Dixon,
  D. Friedan, E. Martinec, S. Shenker, "The conformal field theory of orbifolds", Nucl. Phys. B 282
  (1987) 13.
- M. Dine, N. Seiberg, E. Witten, Nucl. Phys. B 289 (1987) 589.
- T. Kobayashi, S. L. Parameswaran, S. Ramos-Sánchez, I. Zavala, "Revisiting coupling selection
  rules in heterotic orbifold models", JHEP 05 (2012) 008, arXiv:1107.2137 (cited from memory).
