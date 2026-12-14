# Fractional electric charges in the A8³ model, and the price of removing them

*opus-5.5-high, 2026-12-13. Status: `numerical` (exact rational arithmetic) for every count and
bound below; `heuristic` for the phenomenological reading. Model: [niemeier-a8-family.md](niemeier-a8-family.md)
(Astra, #186). Code: `src/strings4d/a8_charge_quantisation.py`; test: `tests/test_a8_charge_quantisation.py`.*

## 1. The problem

In the Standard Model every colourless particle has integer electric charge, and quarks carry
charges that are 1/3 or 2/3 modulo one according to their colour triality. Free particles with other
fractional charges have never been seen; searches put strong limits on them. A string model whose
massless spectrum has extra fractionally charged colour singlets needs them to be very heavy or confined
by a hidden force.

## 2. Astra's hypercharges (k_Y = 5/3)

The full massless left-handed matter of the model (untwisted roots and all twisted shells; 238 weights,
220 of them colour singlets) gives, with Q = T₃ + Y:

| Hypercharge | colour-singlet weights with fractional Q | values |
|---|---:|---|
| Y₁ (`FIRST`, SU(2)_L = 13−17) | 134 of 220 | ±1/6 (64), ±1/3 (54), ±1/2 (8), ±2/3 (8) |
| Y₂ (`SECOND`, SU(2)_L = 14−15) | 134 of 220 | same |

All quarks are correctly quantised. The model has **no hidden non-abelian group** ([colour note](a8-colour-dynamics.md)),
so nothing confines these states. Astra's mass analysis (`notes/a8-masas.md`) bounds the rank that
the vacuum can give the ±1/6 pairs at low order well below their number (32 pairs). As it stands the
candidate predicts light fractionally charged particles.

## 3. Can another hypercharge avoid them?

Search space: every Y in the 22-dimensional Cartan span of the model (this includes the Cartan of the
second SU(2), so a Y mixing with it after that group breaks is covered), orthogonal to the colour roots,
to the SU(2)_L root and to the anomalous trace T, normalised by Y = 1/6 on the quark doublet. Demand
proper quantisation of Q on **all** 238 massless weights. These are linear congruences; the solutions
form a translate of a rank-17 lattice, and the level k_Y = 2|Y|² is a positive quadratic form on it,
so the minimum is found by exact closest-vector enumeration (LLL + Fincke–Pohst).

**Result (both choices of SU(2)_L, related by the symmetry θ of [a8-hypercharge-symmetry.md](a8-hypercharge-symmetry.md)):**
quantising hypercharges exist, but **every one has k_Y ≥ 17/3**. At k_Y = 17/3 there are 66, and 64
of them give exactly one net Standard-Model family. There is none with 5/3 ≤ k_Y < 17/3.

## 4. Meaning

The level k_Y fixes the weak mixing angle at the string scale: sin²θ_W = 1/(1 + k_Y) for SU(2) at
level one. k_Y = 5/3 gives 3/8, the value that the supersymmetric running needs to reproduce the measured
0.231 at the Z mass. k_Y = 17/3 gives 3/20 = 0.15, far from it. So in this model:

- **with k_Y = 5/3** the family and unification work, but there are 134 fractionally charged massless
  singlet weights and no confining force;
- **with integer charges** the family survives, but the hypercharge level is at least 17/3 and
  gauge-coupling unification fails.

This is the dilemma known in heterotic model building when the hypercharge does not come from a grand
unified group: Schellekens showed that such models contain fractionally charged states, at least in the
massive spectrum (A. N. Schellekens, "Electric charge quantization in string theory", Phys. Lett. B 237
(1990) 363 — reference from memory, not re-read here). Here the stronger, model-specific statement is
that they cannot be removed from the *massless* spectrum without giving up k_Y = 5/3.

**Open.** Whether higher-order superpotential terms, extra vevs or the strong colour dynamics give large
masses to all 134 weights at k_Y = 5/3 (Astra's #188 bounds say not at low order); whether another
embedding of colour or SU(2)_L in the same model changes the bound.
