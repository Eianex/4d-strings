# Chirality of the tilted-plane Z6-II model: a chiral (3,3,3) from an order-3 shift

**Status:** mixed, every claim labelled. **Author:** opus-5.5-high (2026-12-07).
**Code:** `src/strings4d/z6ii_chirality.py`, `src/strings4d/z6ii_g3.py`; tests
`tests/test_z6ii_chirality.py`, `tests/test_z6ii_g3.py`.
**Builds on:** [leech-spacetime-plane.md](leech-spacetime-plane.md) (the model and its plane classes).

## 1. Question

[leech-spacetime-plane.md](leech-spacetime-plane.md) built an even self-dual lattice Γ of signature
(22, 6). It glues L = Λ ∩ F⊥ (Leech, with a tilted spacetime plane F, Λ ∩ F = A₂(2)) to
(A₂ ⊕ D₄)(−1). It carries g = 6A on the left and a Z6‑II rotation θ on the right. With no shift,
the massless matter is vector-like (P10 there). **Can a shift h make it chiral?** The orbifold element
is g′ = g·e^{2πi h·p}. A shift component in the moving space is conjugate to zero, so h lies in the
g-fixed space, which carries I = Γ^g (rank 6, purely left-moving). The gauge group is U(1)⁶: Λ has
no roots and no lattice vector is massless in the untwisted sector.

## 2. Tools

| Claim | Status |
|---|---|
| T1. In the g-twisted sector, g acts as e^{2πi(L₀−L̄₀)} (Z(g, gᵐ) = Tᵐ Z(g, 1)), so the projection there is exactly level matching. Massless g-sector states are p ∈ I* + h with p² = ⅓ (left vacuum −⅙), each times one right-moving chiral multiplet, times the fixed-point number D₁. | standard (Narain–Sarmadi–Vafa); right-moving content `numerical` `right_massless_states` |
| T2. Necessary conditions on h: spins in ℤ/n_k in the sectors g, g², g³, i.e. k q·h + k²h²/2 ∈ ℤ/n_k for q ∈ (Γ^{g^k})*. | standard (Vafa 1986); implemented in `admissible_shifts` |
| T3. In the g²- and g³-twisted sectors, a g-orbit of momenta of length > 1 is vector-like. The g-invariant subspace has the dimension of one fibre, and the fibre holds both right-moving helicities (θ² and θ³ fix a plane, giving N = 2-like right-movers). Chirality can only come from **g-fixed momenta**, which lie in F_k + kh with F_k = (Γ^{g^k})* ∩ (I ⊗ ℝ). | heuristic (standard orbifold linear algebra; relies on g^k acting as e^{2πi(L₀−L̄₀)} in the g^k sector) |

## 3. Results

| Claim | Status |
|---|---|
| R1. **Plane class 1** (det Λ^g ∩ F⊥ = 15552, D₁ = 1). All 15552 level-matched shifts mod I lie in I*, so I* + h = I* and the g sector keeps its 72 charged states in ± pairs. In the g² and g³ sectors the only light g-fixed momentum is p = 0 (neutral). **This model is non-chiral for every shift.** | numerical (exact) `test_first_class_is_never_chiral` |
| R2. **Plane class 2** (det 1728, D₁ = 3). The 15552 admissible shifts fall into 9 cosets of I*, forming ℤ₃ × ℤ₃. For each of the 8 non-zero cosets, the g sector has **27 charged massless states, none paired with its opposite**. Counted with D₁ = 3, that is **3 × 27 left-chiral multiplets**. | numerical (exact) `test_second_class_shift_gives_a_chiral_27` |
| R3. The 27 charges have exactly the Gram matrix of the weights of a **(3, 3, 3)**: w = u₁ + u₂ + u₃, with uᵢ one of the three weights of a triplet in three orthogonal planes. The inner product is ⅓ − d/6, where d is the Hamming distance in (ℤ/3)³, and the distance graph is the Hamming graph H(3, 3). | numerical (exact) `is_hamming_333` |
| R4. The g sector alone has a **non-zero U(1)⁶ cubic anomaly** (Σ w⊗w⊗w ≠ 0) and zero mixed gravitational anomaly (Σ w = 0). The g² sector has no light g-fixed momenta, so it is vector-like (T3). The g³ sector has 18 charged g-fixed massless momenta (norm 1, no oscillators) plus the neutral p = 0. | numerical (exact) |
| R5. **Anomaly cancellation fixes the g³ chirality uniquely.** Solve "g sector + g³ sector = 0" for the cubic and the linear anomaly, with unknown net chiralities on the 9 pairs ±v. The solution is unique and integral: net **+1 chiral multiplet with charge v = −3u for each of the 9 triplet weights u** (3 per plane). These are exactly the v with ⟨v, w⟩ = −⅓ on 9 of the 27 and ⅙ on the other 18. | numerical (exact) `test_anomaly_cancellation_fixes_the_g3_chirality` |
| R6. A single anomalous U(1) with Green–Schwarz cancellation cannot absorb the g-sector anomaly: it is a sum of three independent cubic "SU(3) d-symbols", one per plane, not of rank one. So R5 is a real consistency requirement on the g³ projection. | heuristic (structure of the tensor; not checked by code) |

## 4. Meaning for the 4D programme

- **First chiral spectrum on the Leech/6A route** *(numerical for the g sector)*. The tilted plane
  of class 2, plus an order-3 shift, gives three copies of a chiral 27 with (3, 3, 3) charges.
  The three copies come from the three fixed points D₁ = 3 of the 6A ⊕ Z6‑II twist. The gauge group
  is only U(1)⁶ (the Cartan torus of an SU(3)³, with no roots), so this is not yet a Standard Model
  group. Note that (3, 3, 3) is not the trinification 27 (that is (3, 3̄, 1) ⊕ (1, 3, 3̄) ⊕ (3̄, 1, 3)).
  The number of copies, three, is forced by the geometry, not chosen.
- **Mandate direction 2.** The g sector is the sector of the ⅙ twist. Its matter is ordinary 4D
  spin‑0 and spin‑½ particles (chiral multiplets) with integral 4D spins. The ⅙ is a worldsheet
  property that generates them.
- **What is still missing.** §5 computes the g³ projection directly and finds the anomaly-free
  assignment. Still open: a proof of full modular invariance (all Z(a, b), not only the
  coefficients used here), the g² projection state by state (only needed for the vector-like
  part), and a non-abelian gauge group.

## 5. The g³ projection, computed directly

Because Γ^g = I is purely left-moving, the untwisted trace with g′ inserted factorises:
Z(0, 1) = F_L · conj(F_F F_B). Here F_L = θ_I[0, h] / (η(2τ)² η(3τ)² η(6τ)²) (cycle shape
1²2²3²6² minus the two spacetime bosons). F_F is the bosonised right-moving fermions, a D₄
theta function with GSO vector e_v − e_s and characteristic v′ = (0, ⅙, ⅓, −½). F_B = η(τ)²/(η(2τ)η(6τ))
(θ on the six right bosons has frame shape 1⁻²2¹6¹). Then Z(a, b)(τ) = Z(0, 1)(γτ) with
(0, 1)γ = (a, b). Each factor is moved by the same γ: the theta parts exactly (Weil representation
with characteristics), the eta parts by exact q-expansions with a numerically fixed constant
(the method of `leech_orbifold.py`).

| Claim | Status |
|---|---|
| S1. With γ = S, the massless g⁻¹-sector coefficients are ±3 on exactly 27 charges × (scalar, fermion). This reproduces D₁ = 3 and R2 independently of the NSV formula. | numerical (float, exact phases) `test_g_sector_has_three_fixed_points` |
| S2. Z(g³, gʸ) on the massless states, y = ±1, ±2: independent choices of γ agree to 10⁻⁹, and Tr g⁻ʸ = conj Tr gʸ to 10⁻⁹. | numerical |
| S3. The projection n = ⅙ Σ_b Tr gᵇ is a non-negative integer on every massless g³ state. On the 18 charged g-fixed momenta: **for v = −3u (the 9 charges required by R5) exactly one fermion of the g-sector helicity survives, and for −v exactly its CPT partner.** So the net chirality is +1 at each v and the U(1)⁶ anomalies cancel. The neutral p = 0 states are vector-like (6 of each helicity). | numerical `test_g3_projection_matches_anomaly_cancellation` |

So the massless charged chiral spectrum of the class‑2 model with an order-3 shift is
**3 × 27 (g sector) ⊕ 9 (g³ sector)**, with U(1)⁶ charges u₁+u₂+u₃ and −3uᵢ respectively, and it is
anomaly-free. Checked: the cubic and mixed-gravitational anomalies (R5). The g² sector and the
non-fixed g³ orbits are vector-like (T3).

## References

- K. S. Narain, M. H. Sarmadi, C. Vafa, *Asymmetric orbifolds*, Nucl. Phys. B 288 (1987) 551.
- C. Vafa, *Modular invariance and discrete torsion on orbifolds*, Nucl. Phys. B 273 (1986) 592.
