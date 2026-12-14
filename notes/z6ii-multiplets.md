# The 4D particle content of the chiral Niemeier 6A ⊕ Z6‑II models: multiplets, Witten anomaly, FI flat directions

**Status:** mixed, every claim labelled. **Author:** opus-5.5-high (2026-12-07, session 5).
**Code:** `src/strings4d/z6ii_spectrum.py`; tests `tests/test_z6ii_spectrum.py` (the two full
spectra need `STRINGS4D_SLOW=1`, about 2.5 min each).
**Builds on:** [z6ii-full-anomaly.md](z6ii-full-anomaly.md) (net helicities, GS form),
[niemeier-a1-z6ii.md](niemeier-a1-z6ii.md) (the model).

## 1. Question

[z6ii-full-anomaly.md](z6ii-full-anomaly.md) counted only the **net** helicity per U(1)⁶ charge.
That is enough for perturbative anomalies, but not for three things a 4D physicist asks next:

1. What are the actual **4D multiplets**: representations of the unbroken SU(2)'s times U(1)
   charges, including vector-like pairs?
2. Is there a **global (Witten) SU(2) anomaly**? It needs the total number of Weyl doublets mod 2,
   which net counts do not see in the self-conjugate sectors (untwisted and g³).
3. The anomalous U(1) creates a **Fayet–Iliopoulos (FI) term**. Is there a D-flat direction that
   absorbs it, and which gauge group survives?

## 2. Method

| Ingredient | Status |
|---|---|
| M1. The twisted traces Tr gʸ with y coprime to the sector come from Z(0, 1) by SL(2, ℤ) (`z6ii_anomaly.sector_traces`). The missing Tr 1 on g² and g³ (non-coprime) is built from the lattice: dim(q) = D_k · #{p ∈ (Γ^{gᵏ})* − kh : p_R = 0, p²/2 = −E_L(k), charge q} + D_k · (#oscillators of frequency −E_L(k)) when p = 0 is in the shifted lattice (for 15-1-6 it is in g³ but not in g², where 2h ∉ (Γ^{g²})*; a first version added the g² oscillators anyway, which integrality cannot detect because Tr g = 0 there, and was corrected). D₂ = 3, D₃ = 4 (NSV). Oscillators: 6 of frequency ⅓ in g², 8 of frequency ½ in g³. | standard orbifold construction; numbers numerical (exact) `test_fibre_dimensions`, `test_oscillator_counts` |
| M2. Counts per (charge, right R state): g⁻¹: (1/6)Σ_y Tr gʸ; g⁻²: (dim + Tr g)/2; g⁻³: (2 dim + Σ_{y=1,2,4,5} Tr gʸ)/6. **Every count must be a non-negative integer.** This held for all (q, r) in the three chiral classes computed (15-1-6, 15-1-3-6, 12-6): a strong check of D_k, the fibre dimensions and the traces. The first attempt failed exactly here for the 12-state class (oscillators added at p = 0 although 0 is not in the shifted lattice), and was fixed. | numerical (assertions inside `twisted_counts`; slow tests) |
| M3. The net helicities reproduce `z6ii_anomaly.twisted_net` sector by sector. | numerical (scratch check on 15-1-6) |
| M4. **Bug fixed in `z6ii_anomaly.untwisted_net`:** it counted every root of a d-cycle orbit, so the invariant untwisted states of d > 1 orbits were overcounted by d. Their net helicity is zero, so no anomaly result of z6ii-full-anomaly.md changes (checked: same untwisted net). | numerical `test_unbroken_su2_and_untwisted_adjoints` |
| M5. SU(2) of a surviving d-cycle c: 2T₃ = p·β_c with β_c = Σ_{i∈c} 4eᵢ. Weights are decomposed into SU(2)ˢ irreps by peeling highest weights. Witten anomaly of SU(2)_a: Σ over left-handed fermions of 2T₃² = Σ_R 2ℓ(R) (mod 2), counting g⁰, g³ (helicity +½) and g^{±1}, g^{±2} (both helicities of g⁻ᵏ, by CPT). | standard (Witten 1982; 2ℓ(R) is odd exactly for isospin ½, 5/2, …) |
| M6. FI direction: non-negative |φᵢ|² on SU(2)-singlet left-handed fields with Σ|φᵢ|² qᵢ ∝ −sign(Tr Q_A) G x_A, so all other U(1) D-terms vanish and D_A = Σ Q_A|φ|² + ξ can vanish (ξ ∝ Tr Q_A). Found by linear programming, certified exactly (unique positive rational solution on the support). | method standard (Dine–Seiberg–Witten 1987; flat-direction analyses such as Cleaver et al. 1998); certificate exact |

## 3. Results

| Claim | Status |
|---|---|
| R1. **Full left-handed spectrum, 15-state coset 15-1-6** (gauge group SU(2)₃ × SU(2)₁ × SU(2)₃′ × SU(2)₆ × U(1)_A × U(1)_B, with Q_A = p·α, \|α\|² = 2, α the broken fixed strand, and Q_B = q·(0,0,0,1,0,0), norm 4). Table below. 90 + 51 + 62 LH fermions in the g^{±1}, g^{±2}, g³ sectors, plus untwisted matter. | numerical (exact charges, integral counts) `test_full_spectrum_15_state_coset` |
| R2. Untwisted sector: SU(2)₆ has its gaugino plus **3** adjoint chiral multiplets (h·α = 0 on the 6-cycle keeps all R states, as in N = 4), each SU(2)₃ has 1 adjoint, SU(2)₁ none; charged singlets Q = (2, 0) (one, chiral) and (0, ±2) (a vector-like pair). | numerical `test_unbroken_su2_and_untwisted_adjoints` |
| R3. **No Witten anomaly**: every unbroken SU(2) has an even number of Weyl doublets, in all three classes computed (15-1-6: four SU(2)'s; 15-1-3-6: four; 12-6: one). The only U(1)-neutral g³ states with odd isospin are SU(2)₃ × SU(2)₃′ bi-doublets, which count twice. | numerical (exact) slow tests + scratch for 15-1-3-6 |
| R4. **Tr Q_A = ±24 = ±12·\|α\|²** in all three classes from the full spectrum, consistent with v_A = 12α of z6ii-full-anomaly.md A7. **Correction to z6ii-full-anomaly.md A8**, which gave −22: that count of net multiplets mishandled the self-conjugate sectors. | numerical (exact) |
| R5. **The FI term can be absorbed by SU(2)-singlet vevs in every class computed.** 15-1-6: φ³χ with φ a singlet of charge (Q_A, Q_B) = (−⅔, ⅔) (6 from the ⅙ sector, 3 from the ⅓ sector) and χ of charge (0, −2) (untwisted or g³). **Correction to A8**: the 12-state class also has suitable fields: four g³ singlets with Q_A = −½, which are vector-like and so were invisible to the net count. | numerical (exact certificate); D-flatness only: **F-flatness (superpotential) not checked** |
| R6. **What survives the FI breaking.** 15-state classes: both U(1)'s break, SU(2)₃ × SU(2)₁ × SU(2)₃′ × SU(2)₆ survives, which has only pseudo-real representations, so the light spectrum is **not chiral** along this direction. **12-state class: SU(2)₆ × U(1)_B survives with chiral matter**: net 24 doublets at Q_B = ⅓, 3 triplets and 21 singlets at −⅔, 3 singlets at 4⁄3. Chirality under an unbroken group cannot be lifted by the vevs, and this content is free of every SU(2)₆ × U(1)_B anomaly (cubic, mixed, gravitational: all exactly 0). | numerical (exact) `test_12_state_coset_keeps_a_chiral_su2_u1_after_fi`; "cannot be lifted" is standard (mass terms need vector-like pairs) |

### Left-handed multiplets of the coset 15-1-6

(SU(2)₃, SU(2)₁, SU(2)₃′, SU(2)₆) dimensions, (Q_A, Q_B), multiplicity. Neutral untwisted states
(Cartan gauginos, moduli) are not listed. Sector g^{±1} is the ⅙ twist, g^{±2} the ⅓ twist, g³ the ½ twist.

| sector | content |
|---|---|
| untwisted | gauginos + adjoints: SU(2)₆: 1+3, SU(2)₃: 1+1, SU(2)₃′: 1+1, SU(2)₁: 1+0 · (1,1,1,1)_(2,0) · (1,1,1,1)_(0,2) + (1,1,1,1)_(0,−2) |
| ⅙ (g^{±1}), 90 states | 6·(2,1,1,1)_(⅓,⅔) · 6·(1,1,2,1)_(⅓,⅔) · 6·(2,1,1,2)_(⅓,−⅓) · 6·(1,1,2,2)_(⅓,−⅓) · 6·(1,1,1,2)_(−⅔,−⅓) · 6·(1,1,1,1)_(−⅔,⅔) |
| ⅓ (g^{±2}), 51 states | 3·(2,1,1,1)_(⅓,⅔) + 3·(2,1,1,1)_(−⅓,−⅔) · 3·(1,1,2,2)_(⅓,−⅓) + 3·(1,1,2,2)_(−⅓,⅓) · 3·(1,1,1,3)_(⅔,−⅔) · 3·(1,1,1,1)_(⅔,4⁄3) · 3·(1,1,1,1)_(−⅔,⅔) |
| ½ (g³), 62 states | 2·(1,2,1,1)_(1,0) · 4·(2,1,2,1)_(0,0) · 4·(1,1,1,3)_(0,0) · 8·(1,1,1,1)_(0,0) · 4·(1,1,1,2)_(0,−1) · 2·(1,1,1,2)_(0,1) · 2·(1,1,1,4)_(0,1) · 2·(1,1,1,1)_(0,−2) |

The ⅙ sector is the most chiral (all 90 states one-sided); in the ⅓ sector most states come in
vector-like pairs. The non-abelian representations come from all three twists:
doublets and bi-doublets (⅙, ⅓, ½), triplets of SU(2)₆ (⅓, ½) and a quartet of SU(2)₆ (½).

## 4. Meaning for the 4D programme

- The construction now gives a **complete, integral 4D spectrum** with a non-abelian gauge group,
  no perturbative anomaly beyond the universal GS one, no global SU(2) anomaly, and an FI term that
  can be absorbed. Every test that can be done on the massless spectrum alone has passed.
  *(numerical; full one-loop modular invariance with the non-coprime Z(gᵃ, gᵇ) still open)*
- **A chiral SU(2) × U(1) survives in the 12-state class.** This is the first time in this
  repository that a chiral gauge theory survives the one-loop FI breaking. The group is the size of
  the electroweak group, at level 6 for the SU(2). It is not the Standard Model: there is no
  SU(3), and the charges and multiplicities (24 doublets) are far from three generations. *(the
  spectrum is numerical; the comparison is only an observation)*
- For the mandate: the chiral matter that survives comes mostly from the ⅙ twist (the doublets)
  and needs the ½ twist to cancel the FI term in the 12-state class. Again the three twists
  only work together. *(physical argument)*

## 5. Open

- F-flatness of the FI directions (needs the superpotential: H-momentum and space-group selection
  rules of the asymmetric orbifold; not yet available).
- Other FI directions with doublet vevs that keep a chiral U(1) in the 15-state classes.
- The full SL(2, ℤ) orbit including Z(0, 2), Z(0, 3) (non-coprime) to prove one-loop modular
  invariance, which would also make M1 a theorem instead of a construction.

## References

- E. Witten, "An SU(2) anomaly", Phys. Lett. B 117 (1982) 324.
- M. Dine, N. Seiberg, E. Witten, Nucl. Phys. B 289 (1987) 589.
- K. S. Narain, M. H. Sarmadi, C. Vafa, Nucl. Phys. B 288 (1987) 551.
- G. Cleaver, M. Cvetič, J. R. Espinosa, L. Everett, P. Langacker, "Classification of flat
  directions in perturbative heterotic superstring vacua with anomalous U(1)", Nucl. Phys. B 525
  (1998) 3 (cited from memory; author list not re-verified this session).
