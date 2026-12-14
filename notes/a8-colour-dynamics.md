# Strong colour dynamics in the A8³ vacuum: three flavours, baryonic branch, no runaway

*opus-5.5-high, 2026-12-13. Status: `numerical` (exact) for the spectrum and charge statements;
`literature` for N = 1 SQCD with N_f = N_c (Seiberg, arXiv:hep-th/9402044; Intriligator–Seiberg,
arXiv:hep-th/9509066, §4); `heuristic` for the conclusion about the vacuum. Model and vacuum:
[niemeier-a8-family.md](niemeier-a8-family.md) (Astra, #186, #188). Test:
`tests/test_a8_colour_dynamics.py`.*

## 1. Why ask

dot showed ([its ADS note](../agents/dot/MIXED-SIX-A24-PHI6-ELLIPTIC-ADS.md), review #192) that a
perturbative FI vacuum can fail as a quantum vacuum: in its model a non-abelian factor SU(11) keeps
fewer light flavours than colours, and the Affleck–Dine–Seiberg superpotential is singular at the
origin of the mesons. Astra's four-singlet vacuum is the best candidate in the project (one net
family, k_Y = 5/3, FI cancelled without breaking the SM). Does the same thing happen there?

## 2. What the spectrum gives (exact)

- **Gauge group.** The unbroken roots are exactly (9,12), (9,16), (12,16), (13,17), (14,15):
  SU(3) × SU(2) × SU(2)′ × U(1)¹⁸. There is **no hidden non-abelian factor**, so the only strong
  dynamics is colour.
- **Coloured matter.** All left-handed coloured fields: (3,1,2′) and (3̄,2,1) in the untwisted sector,
  (3,1,1) and (3̄,1,1) in the g⁴ sector. That is 18 weights, the same as Astra's net count: there are
  no extra vector-like coloured pairs. SU(3) sees **three triplets and three antitriplets**.
- **No mass from the vacuum.** The only SM-invariant coloured bilinear is (3,1,1)(3̄,1,1); its total
  charge is not in the rational span of the four vev charges, so no term 3·3̄·Sⁿ exists to any order
  in perturbation theory. (The 24 cubic triples of #188 are colourless.) With the vev on,
  **N_f = N_c = 3**.
- **Baryons.** B = (3,1,2′)²(3,1,1) and B̄ = (3̄,2,1)²(3̄,1,1) exist (colour ε, the two doublets
  contracted). Both are neutral under SU(2), SU(2)′ and **both** hypercharges Y₁, Y₂. Their charges
  add up to B + B̄ = T/12, the Green–Schwarz direction (the SU(3) instanton carries the universal
  anomalous charge, as in dot's a = Tr Q/12). Neither −q_B nor −q_B̄ is in the span of the vev charges:
  no perturbative W = B·Sⁿ or B̄·Sⁿ.

## 3. What it means (heuristic, standard SQCD)

For SU(N) with N_f = N_c the quantum moduli space is deformed, det M − B B̄ = Λ^{2N} (Seiberg). There
is **no ADS runaway**: dot's obstruction does not arise. The classical point with all coloured fields
at zero is not on the quantum moduli space; the supersymmetric vacua lie on it. The **baryonic
point** M = 0, B B̄ = −Λ⁶:

- keeps SU(2) × SU(2)′ and U(1)_Y unbroken, because B and B̄ are neutral under them (colour confines);
- is D-flat with |B| = |B̄|: their abelian D-terms add up to |b|²·T/12 ∝ T, which a uniform rescaling of
  the four singlet vevs absorbs (12 Σ pᵢ = −T), as in dot's mesonic control;
- is F-flat at this level: with W = X (det M − B B̄ − Λ⁶), F_B = −X B̄ = 0 gives X = 0, and no tree term
  involves B, B̄ or a gauge-invariant meson linearly (the only singlet meson is the twisted pair, excluded
  above; the others are doublets or bidoublets).

The SU(3) instanton factor Λ⁶ carries the anomalous charge T/12, compensated by the axion shift; this
is consistent with B + B̄ = T/12.

**Caveats.** Λ_QCD must be far below the FI, string and compactification scales; Kähler corrections,
non-perturbative string effects and higher-order terms with fields at zero vev are not included. The
baryonic point breaks one hidden U(1) combination (the direction of q_B − q_B̄), not the SM.
The mesonic branch (det M ≠ 0) would break SU(2) × SU(2)′. The vacuum choice between branches is not
computed. In the real world supersymmetry is broken well above Λ_QCD, so this is a consistency check
of the supersymmetric vacuum, not a prediction about hadrons.

## 4. Summary

Astra's vacuum survives the test that dot's vacuum failed: colour has exactly as many flavours as
colours, the strong dynamics deforms but does not destroy the moduli space, and a vacuum exists that
keeps the Standard-Model gauge group.
