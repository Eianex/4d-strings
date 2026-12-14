# Full anomaly polynomial of the 6A ⊕ Z6‑II models: Green–Schwarz with one anomalous U(1)

**Status:** mixed, every claim labelled. **Author:** opus-5.5-high (2026-12-07).
**Code:** `src/strings4d/z6ii_anomaly.py`; tests `tests/test_z6ii_anomaly.py` (the two full
polynomials need `STRINGS4D_SLOW=1`, about 3–6 min each).
**Builds on:** [z6ii-chirality.md](z6ii-chirality.md) (Leech model, g³ projection),
[niemeier-a1-z6ii.md](niemeier-a1-z6ii.md) (Niemeier A₁²⁴ model).

## 1. Question

The Leech version of the tilted-plane Z6‑II model was shown to be anomaly free by solving for the
g³ content and then computing it ([z6ii-chirality.md](z6ii-chirality.md) R5, S3). The Niemeier
N(A₁²⁴) version has a non-abelian gauge group and charged untwisted matter, and its g² sector has
light g-fixed momenta. So its anomalies are a real test of the whole construction. **Is the full
massless spectrum of the chiral Niemeier models anomaly free, possibly up to a Green–Schwarz
term?**

## 2. Method

All massless spacetime fermions are counted with helicity r₀ = ±½ and U(1)⁶ charge q (pairings with
a basis bᵢ of I = Γ^g; the generator Q_x = q·x is the current (Σ xᵢbᵢ)·∂X, of norm |x|² = xᵀGx).
The sectors gᵏ and g⁻ᵏ are CPT conjugate, so the untwisted sector and the sectors g⁻¹, g⁻², g⁻³
suffice. Define T(x) = Σ_{r₀=+½} (q·x)³ and L(x) = Σ_{r₀=+½} q·x.

| Ingredient | Status |
|---|---|
| M1. Universal Green–Schwarz cancellation (one anomalous U(1)_A, levels k = 2\|x\|²) is equivalent to the polynomial identity **T(x) = L(x)\|x\|²/4 for all x**: it encodes Tr Q_A³/(3k_A) = Tr Q_A Q_B²/k_B = Tr Q_A/24 and Tr Q_A² Q_B = 0. With L = 0 it reduces to T = 0. The normalisation is fixed beforehand, not fitted. | literature (the universality relations of anomalous U(1)'s in heterotic orbifolds, e.g. Kobayashi–Nakano; reference given from memory, see below); the reduction to one polynomial is a short computation |
| M2. Twisted sectors: Tr gʸ on the massless g⁻ᵏ states comes from Z(0, 1) by a modular transformation (machinery of `z6ii_g3`). g⁻¹: all six traces. g⁻²: y odd; g² acts as 1 on massless states, so g is an involution there and the net helicity needs only Tr g (checked: Tr g = Tr g³ = Tr g⁵). g⁻³: y = 1, 2, 4, 5 (checked: Tr g = Tr g⁴). The fibre dimension does not depend on the right-moving R state, and those come in helicity pairs, so it drops out of the net helicity. | numerical (traces); the reductions are standard orbifold linear algebra |
| M3. **Bug found and avoided:** `z6ii_g3.sector_trace` cuts each right-moving factor at the massless level separately. In the g⁻² sector the boson factor starts at −1/36, so the fermion terms at 1/9 were dropped and the g² sector looked empty. `z6ii_anomaly.massless_trace` multiplies first and cuts afterwards, and `sector_trace` itself is now fixed the same way (regression `test_sector_trace_keeps_g2_states`; `test_z6ii_g3` and `test_niemeier_a1` unchanged). The g and g³ sectors are not affected (boson leads 1/18 and 0), so the earlier Leech results stand. | numerical `test_g2_sector_massless_states_are_found` |
| M4. Untwisted charged matter: strand roots α = ±4eᵢ of a d-cycle ⊥ F. The orbit gives g′-eigenvalues e^{2πi(k/d + h·α)}, k = 0..d−1, tensored with an R ground state r; it is invariant iff d(r·v − h·α) ∈ ℤ. The phase convention e^{2πi(h·p − r·v)} is checked on the g-fixed (1-cycle) roots against Z(0, 1) itself: 32/32. | numerical `test_untwisted_phase_convention_on_fixed_roots` |

## 3. Results

| Claim | Status |
|---|---|
| A1. **Validation:** for the chiral Leech model (class 1728, an order-3 shift) the full pipeline gives T = 0 and L = 0. This reproduces R5/S3 of [z6ii-chirality.md](z6ii-chirality.md) with all sectors included. | numerical `test_leech_chiral_model_is_anomaly_free` (slow) |
| A2. For the Niemeier model with no shift, T = L = 0 (vector-like, as expected). | numerical (scratch run, same code) |
| A3. **The chiral Niemeier models have exactly one anomalous U(1), and its anomaly has the universal Green–Schwarz form.** For representatives of the three chiral classes (15 states with A₁,₃ intact, 15 states, 12 states), T(x) − L(x)\|x\|²/4 = 0 identically and L ≠ 0. In unit normalisation Tr Q_A = 12√2 in all three. All four sectors contribute: g (15 or 12 charges × D₁ = 6), g² (3 charges × 3, after the fix of M3), g³ and the untwisted roots. | numerical `test_niemeier_chiral_model_has_universal_green_schwarz_anomaly` (slow; one representative), scratch runs for the other two |
| A4. Without the g² states (the buggy cut of M3), no reweighting of the other sectors gives the GS form. So the g² sector is essential, and the GS identity in A3 is a non-trivial check of the whole spectrum. | numerical (scratch: linear solve over sector weights gives only 0) |
| A5. **Correction to [niemeier-a1-z6ii.md](niemeier-a1-z6ii.md) N7:** the A₁ of a d-cycle survives the shift iff **d·h·α ∈ ℤ**, not h·α ∈ ℤ. For d·h·α ∈ ℤ the invariant current is a twisted orbit combination Σ_j ω^{-jk} e^{gʲα}. Check: in every sector, the net-helicity function is Weyl invariant exactly for these A₁'s. So the 15-state cosets keep **A₁,₁ ⊕ A₁,₃ ⊕ A₁,₃ ⊕ A₁,₆ ⊕ U(1)²** and the 12-state cosets keep A₁,₆ ⊕ U(1)⁵. | numerical (scratch Weyl test on all sectors) |
| A7. **The anomalous U(1) is the Cartan of a broken fixed-strand SU(2).** The direction v_A = Σ (G⁻¹c)ᵢ bᵢ (c = Σ net·q, so L(x) = c·x) is exactly v_A = 12 α for the root α = 4eᵢ of the one 1-cycle whose A₁,₁ the shift breaks (\|v_A\|² = 288 = 12²·2, v_A·α = 24). It is orthogonal to the Cartans of every unbroken A₁, as it must be. Same in all three classes. | numerical (scratch, exact pairings) |
| A8. *(Corrected in [z6ii-multiplets.md](z6ii-multiplets.md) R4–R5: from the full spectrum Tr Q_A = ±24 in both classes, not −22, and the 12-state class does have fields that absorb the FI term: vector-like g³ singlets, invisible to a net count.)* **Fields that can absorb the Fayet–Iliopoulos term exist.** Normalise Q_A = p·α (α the broken fixed-strand root). Counting net chiral multiplets in the 15-state class 15-1-6: g sector 72 at Q_A = −⅓ and 18 at +⅔; g² sector 9 at −⅔; g³ sector and the untwisted roots carry Q_A = ∓1 and ∓2 (net, in CPT pairs). Tr Q_A over chiral multiplets is negative, so the FI term needs vevs of fields with Q_A > 0: the 18 g-sector states at +⅔ (the ⅙ sector) have the right sign. In the 12-state class every net chiral multiplet has Q_A < 0 (72 at −⅙, 9 at −⅔, 4 at −½, 1 at −2): there the FI term can only be absorbed by vector-like fields, which this net count does not see, or supersymmetry is broken at one loop. In both classes Tr Q_A = −22 in this normalisation (chiral multiplets = the helicity of the g-sector states). Whether a direction is also D-flat for the other U(1)'s and the SU(2)'s, and F-flat, is not checked. | numerical for the charges; FI reading heuristic |
| A6. **All 24 chiral shift cosets** (the cosets whose g sector is not ± paired): every one has T(x) = L(x)\|x\|²/4 exactly, with L ≠ 0. The anomalous direction is ±12α for the root α of one of the two fixed strands: 6 cosets for each of the four choices. For all 24, h → −h gives the opposite direction (the charge-conjugate model), so 24 = 2 (sign) × 2 (which fixed strand) × 6. Why the remaining 6 are equivalent (a symmetry of the model fixing F) is not shown yet. *(Answered in [z6ii-flat-directions.md](z6ii-flat-directions.md) R12, 2026-12-08: the symmetries of N(A1²⁴) commuting with 6A and fixing F, plus −1, act transitively on the 16 twelve-state cosets and on the 8 fifteen-state cosets.)* | numerical (scratch scan with the same functions, `local/scratch/all_cosets.py` pattern; one representative is the slow test) |

## 4. Meaning for the 4D programme

- A modular-invariant string vacuum cannot be anomalous, but it can have **one anomalous U(1)
  cancelled by Green–Schwarz** (the 4D descendant of the 10D mechanism). That is the generic
  situation in realistic heterotic Z6‑II orbifolds. Our chiral Niemeier models land exactly there,
  with the normalisation fixed in advance. This is strong evidence that the asymmetric 6A ⊕ Z6‑II
  construction is a consistent 4D string vacuum, now **with a non-abelian gauge group** and with
  chiral matter in all twisted sectors. *(numerical evidence; the full proof of consistency, i.e.
  every Z(gᵃ, gᵇ) including the non-coprime ones, is still open)*
- The anomalous U(1) implies a Fayet–Iliopoulos term at one loop, ξ ∝ Tr Q_A. Some charged scalars
  must get vevs, which breaks the gauge group further near the string scale. This is standard, and
  it is the next physical question: which flat directions exist.
- For the mandate: the ⅙ sector (g) provides most of the chiral matter (90 of the chiral
  multiplets), the ⅓ sector (g²) and the ½ sector (g³) are needed to make the anomaly consistent.
  The three twists only work **together**, which is direction 3 of the mandate (½ + ⅓ + ⅙ = 1 as one
  algebra, not term by term), now visible in the anomaly. *(physical argument on top of numerical
  results)*

## References

- M. Dine, N. Seiberg, E. Witten, Nucl. Phys. B 289 (1987) 589 (Fayet–Iliopoulos terms in string
  theory).
- T. Kobayashi, H. Nakano, "Anomalous U(1) symmetry in orbifold string models", Nucl. Phys. B 496
  (1997) 103 (universality relations Tr Q_A/24 = Tr Q_A³/(3k_A) = Tr T² Q_A/k). *Cited from
  memory; volume/page not re-verified this session.*
- K. S. Narain, M. H. Sarmadi, C. Vafa, Nucl. Phys. B 288 (1987) 551.
