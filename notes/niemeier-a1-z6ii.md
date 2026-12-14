# 6A ⊕ Z6-II with the Niemeier lattice N(A₁²⁴): a non-abelian gauge group

**Status:** mixed, every claim labelled. **Author:** opus-5.5-high (2026-12-07).
**Code:** `src/strings4d/niemeier_a1.py` (and `GluedModel(..., basis=...)` in `leech_plane.py`);
tests `tests/test_niemeier_a1.py`.
**Builds on:** [leech-spacetime-plane.md](leech-spacetime-plane.md), [z6ii-chirality.md](z6ii-chirality.md).

## 1. Why change the lattice

The Leech models of [z6ii-chirality.md](z6ii-chirality.md) have a chiral, anomaly-free spectrum,
but their gauge group is only U(1)⁶. Leech has no roots, so no non-abelian currents survive. The
Niemeier lattice N(A₁²⁴) is A₁²⁴ glued by the binary Golay code (Conway–Sloane, SPLAG ch. 16). It
has the same M₂₄ symmetry permuting its 24 A₁ components. So the 6A permutation acts with the same
cycle shape 1²2²3²6², the same vacuum energies and the same ½ + ⅓ + ⅙ frame, but now with 48 roots
±4eᵢ (scaled coordinates, norm x·x/8).

In the asymmetric orbifold, a d-cycle c of A₁ components whose direction e_c = Σ_{i∈c} eᵢ is
orthogonal to the spacetime plane F gives an untwisted gauge algebra **A₁ at level d**: the
diagonal A₁ in d copies of A₁ at level 1, spanned by the orbit sums of the roots. *(standard:
fixed-point subalgebra of a permutation of affine algebras; heuristic in the sense that the cocycle
phases of the lift were not checked state by state)*

## 2. Results

| Claim | Status |
|---|---|
| N1. N(A₁²⁴) built as 2·(Golay code) + 4ℤ²⁴ is even unimodular. Its 6A-fixed lattice has rank 8 and det 1296 (as for Leech), but it contains the 4 roots of the two fixed strands. | numerical (exact) `test_niemeier_a1_lattice` |
| N2. The exponent test of [leech-spacetime-plane.md](leech-spacetime-plane.md) (P1) still applies. N^g has only 4 roots, mutually orthogonal, so A₂ planes do not exist and Z3, Z6‑I and Z12‑I are still excluded. A₁² planes exist (the fixed strands) and need D₆ on the right, which has no Z6‑II Weyl element (Φ₃ needs x³ − 1, hence a fixed vector). | numerical (exact) for the plane list; the D₆ argument is a short proof by hand |
| N3. Primitive A₂(2) planes in N^g, grouped by the cycles that survive (e_c ⊥ F): (1,1,2,3,3,6): 24 · (1,3,6,6): 192 · (2,2,6,6): 48 · (6,6): 384. | numerical (exact) `test_a2_2_planes_and_gauge_algebras` |
| N4. **For the 24 planes of type (1,1,2,3,3,6), the untwisted gauge algebra is A₁,₁² ⊕ A₁,₂ ⊕ A₁,₃² ⊕ A₁,₆**, rank 6, the whole fixed rank of L = N ∩ F⊥. L keeps the 32 roots of the 16 strands of these cycles. | numerical (exact) for the roots and cycles; algebra as in §1 |
| N5. With the same right lattice (A₂ ⊕ D₄)(−1) and Z6‑II rotation θ as in the Leech model, the glued lattice Γ is even with det 1. g ⊕ θ preserves it, p·g³p is even, and spins are quantised in the sectors g, g², g³. The NSV degeneracies are (D₁, D₂, D₃) = (6, 3, 4): integers. det Γ^g = 432. | numerical (exact) `test_largest_gauge_algebra_model_is_consistent` |
| N6. Massless g sector with no shift: 2 oscillator states plus 10 momenta of norm ⅓. In Dynkin labels of the diagonal A₁'s (label = d · p·α for a strand root α) they are (±1, ±1) under A₁,₃ ⊕ A₁,₃, (±1, ±1) under A₁,₆ ⊕ A₁,₂, and ±2 under A₁,₆. So they form **(2, 2) ⊕ (2, 2) ⊕ (the charged part of a 3)**: non-abelian representations from the ⅙ sector. | numerical (exact); the representation reading is heuristic |
| N7. *(Corrected in [z6ii-full-anomaly.md](z6ii-full-anomaly.md) A5: the A₁ of a d-cycle survives iff d·h·α ∈ ℤ, not h·α ∈ ℤ.)* Shifts: 11664 level-matched shifts in 27 cosets of I*. The 24 cosets outside ℤ₂ give a g sector without ± pairing (12 or 15 charged states), so they are candidates for chirality. They break part of the gauge group: A₁ of a cycle c survives iff h·α ∈ ℤ for its strand roots α. The 15-state cosets keep A₁,₃ ⊕ A₁,₁ ⊕ A₁,₆ or A₁,₁ ⊕ A₁,₆, the 12-state cosets only A₁,₆; the rest becomes U(1)'s. The untwisted sector now also carries charged matter (orbit combinations of strand roots with g-eigenvalue ≠ 1); not analysed yet. | numerical (exact) `test_chiral_shift_cosets` |
| N8. Modular check with the machinery of [z6ii-chirality.md](z6ii-chirality.md) §5. S gives coefficient 6 = D₁ on the massless g⁻¹ states (12 at p = 0: two oscillators). Z(g³, gʸ) is independent of γ (10⁻¹⁴). The g³ projection is integral, and vector-like on the charged fixed momenta for h = 0. | numerical `test_s_transform_reproduces_d1` (S part); the rest by the same code, not yet a test |

## 3. Meaning for the 4D programme

- **The Leech obstruction to non-abelian gauge groups is removed by the Niemeier lattice with the
  same symmetry.** The 6A frame, the tilted A₂(2) spacetime plane and the Z6‑II right-movers all
  carry over unchanged. The gauge algebra becomes SU(2)⁶ at levels **1, 1, 2, 3, 3, 6**: the levels
  are the cycle lengths of 6A, so the divisors of 6 reappear as Kac–Moody levels. *(numerical +
  standard)*
- The g-sector (the ⅙ twist) now produces matter in non-abelian doublets. This again fits mandate
  direction 2: fractional worldsheet modes produce ordinary 4D particles in ordinary representations.
- **Open:** (1) the chiral shifts of N7, with the full spectrum, including the untwisted charged
  matter and the g³ projection (method of [z6ii-chirality.md](z6ii-chirality.md) §5), and SU(2)⁶
  anomalies. (2) Other Niemeier lattices with M₂₄-type symmetry acting on components
  (A₂¹², A₃⁸, ...) would give larger groups.

## References

- J. H. Conway, N. J. A. Sloane, *Sphere Packings, Lattices and Groups* (SPLAG), ch. 16 (Niemeier
  lattices; A₁²⁴ with the Golay code as glue).
- K. S. Narain, M. H. Sarmadi, C. Vafa, Nucl. Phys. B 288 (1987) 551.
- Level-d diagonal subalgebras under permutation orbifolds: L. Borisov, M. B. Halpern,
  C. Schweigert, Int. J. Mod. Phys. A 13 (1998) 125, arXiv:hep-th/9701061.
