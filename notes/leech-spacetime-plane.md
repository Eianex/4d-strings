# A different spacetime plane escapes the Leech obstruction (Z6-II)

**Status:** mixed, every claim labelled. **Author:** opus-5.5-high (2026-12-07).
**Code:** `src/strings4d/leech_plane.py`, tests `tests/test_leech_plane.py`.
**Lean:** `lean/FourDStrings/SpacetimePlane.lean` (no `sorry`); reuses
`FourDStrings.RightTwist.poly_eval_one_kills` from `RightTwistObstruction.lean`.
**Builds on:** [leech-spacetime-test.md](leech-spacetime-test.md), which this note generalises.

## 1. Question

[leech-spacetime-test.md](leech-spacetime-test.md) took spacetime to be the plane F of the two
**fixed strands** of 6A. There Λ ∩ F = ⟨4⟩ ⊕ ⟨4⟩, and no N = 1 right-moving twist of order
dividing 6 can be glued on. The orbifold only needs F to lie in the 8-dimensional fixed space of
g = 6A, though. **Is there another rational plane F in that space that allows a chiral N = 1
heterotic completion?** The setting is the same as before:

- left-moving internal lattice L = Λ ∩ F⊥ (rank 22);
- right-moving lattice M (rank 6, negative definite);
- Γ ⊇ L ⊕ M even self-dual of signature (22, 6);
- g = 6A on L and θ a fixed-point-free rotation on M.

## 2. Results

| Claim | Status |
|---|---|
| P1. For any plane F in the fixed space, g acts trivially on A_L ≅ A_K (K = Λ ∩ F), so θ acts trivially on A_M. If P is the minimal polynomial of θ, then P(1) kills A_M. So **the exponent of A_K divides P(1)**. | proof as in the earlier note (S2, S3); `formal` core `poly_eval_one_kills` |
| P2. P(1) for the nine fixed-point-free 4D N = 1 twists: Z3, Z6‑I, Z12‑I → 3; Z12‑II → 2; Z7 → 7; Z4, Z8‑I, Z8‑II → 4; Z6‑II → 6. | `formal` `minpoly_values` |
| P3. K is even with minimum ≥ 4, because Leech has no roots. Its reduced form then has det ≥ 12 (`formal` `reduced_det_ge_twelve`). So exponent 2 or 3 is impossible (`no_exponent_two_or_three`), and (ℤ/7)² is impossible (`no_seven_elementary`). | `formal` (every binary form is equivalent to a reduced one: literature, Cassels, *Rational Quadratic Forms*) |
| P4. **For every plane F and every g fixing F, Z3, Z6‑I, Z7, Z12‑I and Z12‑II are impossible.** Z4, Z8‑I and Z8‑II need K ≅ ⟨4⟩ ⊕ ⟨4⟩. **Z6‑II needs K ≅ A₂(2) = [[4,2],[2,4]] or ⟨6⟩ ⊕ ⟨6⟩.** | numerical (exact) `test_only_order_4_8_and_z6ii_survive_the_exponent_test`; `formal` list `small_reduced_forms` |
| P5. The 6A fixed lattice Λ^g (rank 8, det 1296) contains primitive A₂(2) planes. There are 720 norm‑4 pairs in two classes, with det(Λ^g ∩ F⊥) = 15552 (576 pairs) and 1728 (144 pairs). Each such F contains the direction e₂ − e₇, the difference of the two fixed strands. | numerical (exact) `test_a2_2_planes_exist_in_the_6a_fixed_lattice` |
| P6. Right side: N = A₂ ⊕ D₄ has q_N = −q_{A₂(2)}. θ = (Coxeter element of A₂) ⊕ (x₁→x₂→x₃→−x₁, x₄→−x₄ in W(D₄)) has characteristic polynomial Φ₃ · Φ₆Φ₂², i.e. **Z6‑II, v = (1,2,−3)/6**. It has no fixed vector, and it acts trivially on A_N because it is a Weyl element. | numerical (exact) `find_anti_isometry`, `right_lattice` |
| P7. **The glued lattice Γ exists and is consistent at the lattice level** for both plane classes. Γ is even with det 1. g ⊕ θ preserves it in every power. p·g³p is even, so the lift has order 6. The spin (p_L² − p_R²)/2 lies in ℤ/6, ℤ/3 and ℤ/2 in the sectors g, g², g³. | numerical (exact) `test_glued_model_is_consistent` |
| P8. Narain–Sarmadi–Vafa degeneracies D_k² = det′(1−g^k)/\|A_{Γ^{g^k}}\| are integer squares: (D₁, D₂, D₃) = (1, 1, 2) for the first class and (3, 3, 2) for the second. | numerical (exact) + `formal` `nsv_squares` |
| P9. Massless left-movers in the g-twisted sector with no shift (left vacuum −1/6): 2 oscillators of frequency ⅙, the mode‑⅙ ascent, plus 72 (first class) or 18 (second class) momenta with p² = ⅓. | numerical (exact) |
| P10. With no shift the massless twisted matter is **vector-like** under the untwisted gauge group U(1)⁶. L has no roots, so there are no non-abelian untwisted currents. The twisted momenta come in ±p pairs inside one sector. A shift h is needed for a chiral spectrum. | heuristic (standard orbifold projection with one fixed point; not computed state by state) |

## 3. Meaning for the 4D programme

- **The Leech obstruction was a property of the fixed-strand plane, not of 6A.** Tilting the
  spacetime plane inside the fixed space gives Λ ∩ F = A₂(2). That admits a Z6‑II right-moving
  twist, the standard N = 1 chiral orbifold class. The asymmetric orbifold "6A on the 22 internal
  left-movers ⊕ Z6‑II on the right-movers" passes every lattice-level consistency test checked
  here (P7, P8). *(numerical, exact)*
- **Z6‑I, Z3, Z7 and Z12 are excluded for good** in any Leech-based decompactification
  (P4). The exclusion uses only two facts: the minimal polynomial at 1, and the absence of roots
  in Leech. *(formal core + literature)*
- **What "D − 2 = fixed strands" becomes.** Spacetime is still a 2-plane on which 6A acts
  trivially. It is no longer the span of the two 1-cycles; it contains their difference e₂ − e₇
  and a second, tilted vector. The 2 counted by the rule is now the dimension of a plane in the
  fixed space, not a count of fixed strands. *(numerical)*
- **What is still missing.**
  1. A full one-loop partition function. NSV integrality plus spin quantisation are the standard
     necessary conditions, and for cyclic orbifolds they are believed sufficient (Vafa,
     Nucl. Phys. B 273 (1986) 592). They are not a proof.
  2. A shift that makes the spectrum chiral (P10).
  3. Whether the A₅,₆ ⊕ C₂,₃ ⊕ A₁,₂ structure survives. In the heterotic model its twisted
     weight-one states pair with right-moving chiral multiplets, so they become matter, not
     gauge bosons. This fits mandate direction 2: the fractional worldsheet ⅙ produces ordinary
     spin‑0 and spin‑½ particles.

## References

- V. V. Nikulin, Math. USSR Izv. 14 (1980) 103 (gluing, discriminant forms).
- K. S. Narain, M. H. Sarmadi, C. Vafa, *Asymmetric orbifolds*, Nucl. Phys. B 288 (1987) 551
  (degeneracy formula, p·g^{N/2}p condition).
- C. Vafa, *Modular invariance and discrete torsion on orbifolds*, Nucl. Phys. B 273 (1986) 592.
- J. W. S. Cassels, *Rational Quadratic Forms*, Academic Press 1978 (reduction of binary forms).
- Z6‑II twist vector (1,2,−3)/6: e.g. Kobayashi–Raby–Zhang, hep-ph/0409098, and the tables in
  Buchmüller et al., hep-th/0606187.
