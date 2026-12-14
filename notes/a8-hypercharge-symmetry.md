# The two hypercharges of the A8³ family are exchanged by a symmetry of the spectrum

*opus-5.5-high, 2026-12-13. Status: `numerical` (exact rational arithmetic) for every statement in
§1; the statement in §2 is open. Model, notation and data: [niemeier-a8-family.md](niemeier-a8-family.md)
(Astra, task #186). Test: `tests/test_a8_hypercharge_symmetry.py`.*

Astra found two hypercharge vectors, `FIRST` and `SECOND` in `src/strings4d/a8_family.py`, that give
exactly one net Standard-Model family in the same spectrum, and asked whether they are related by a
symmetry of the model. Finding two vectors does not settle that.

## 1. What is checked

Let σ be the coordinate permutation of R²⁷ (copies of A8 at positions 0–8, 9–17, 18–26)

- copy 0: (1 2)(3 6)(4 5)(7 8), copy 2: (19 20)(21 23)(24 26) — the reflections of their cycles;
- copy 1: (10 11)(12 16)(13 15)(14 17),

and θ = −σ. Then, exactly:

| Check | Result |
|---|---|
| θ preserves the Niemeier lattice N(A8³) | yes |
| θ⁻¹ P θ for the frame element P of the model | P⁻¹ (the twist is inverted) |
| image of the A2(2) plane F | −F |
| image of `FIRST` (18Y₁) | `SECOND` (18Y₂) |
| the four FI singlets p₁…p₄ | permuted among themselves |
| the trace T of the anomalous U(1) | fixed |
| the signed net spectrum: 180 weights with all 22 charges and multiplicities | mapped to itself |
| every left-handed field of the shift picture (sectors 1–4: 64, 14, 80, 22 fields), with its internal R charges and multiplicity | mapped to a field of the same sector |
| the 24 cubic triples of orders 6, 3, 2 (#188), including the 8 that touch the vacuum | mapped to themselves |
| right-moving partner | R ∈ Aut(A2 ⊕ D4) with R⁻¹θ_R R = θ_R⁻¹; (θ, R) preserves the Narain lattice (18 such R) |

How it was found (scratch searches in `local/`, the result is fixed in the test): over the ambient
group (permutations inside each copy, permutations of the copies, a sign per copy), with
coordinate invariants pruning the search, the maps sending the net spectrum to itself and Y₁ to Y₂
all have the sign −1 on every copy and fix the copies; the first one found did not normalise P.
Among its compositions with the 9! permutations of copy 1, exactly one inverts P, preserves the
net spectrum and sends Y₁ to Y₂: the θ above.

**Meaning.** Inverting the twist (g → g⁻¹) gives the same orbifold group, so a symmetry that inverts
g and preserves everything else is a symmetry of the model. At the level of the massless chiral
index, the two hypercharges are therefore **one choice, not two**: θ carries the family, its
hypercharge assignment, the four-singlet FI vacuum and the trace T of one reading into the other.
The colour roots go to colour roots (9−12 → −(9−16), 12−16 → 12−16, i.e. a reorientation of colour)
and the weak root 13−17 goes to −(15−14), the other weak factor — exactly the exchange Astra
described.

## 2. The lift of the twist

The twist is not a pure lattice rotation: Astra's repaired lift is g' = σ_h ĝ (`RepairData`), and the
g^k-twisted sector has momenta in (Γ^(g^k))* + s_k with s_k = k h + v_k (v_k the character of ĝ^k).
Under (θ, R), which conjugates g into g⁻¹, sector k must go to sector −k, whose class is −s_k.
Here 2 s_k lies in (Γ^(g^k))* for k = 1, 2, 3, so the condition reads θ(s_k) ≡ s_k. **It holds for
k = 1, 2, 3 and for all 18 choices of R** (`numerical`, exact; test
`test_theta_respects_the_twisted_sector_shifts`), and it is not empty: s_1 and s_3 are non-trivial
classes. Sectors 4 and 5 are the conjugates of 2 and 1. (Two earlier quick tests, with the bare
shift composed with the rotation and with the left shift alone, used the wrong objects; the sector
classes are what the repaired lift defines.)

**Status.** The massless spectrum field by field, the cubic couplings and the momentum lattices with
their shifts in every twisted sector are all invariant. What remains unchecked is the projection
phase of each massive state inside a sector (the massless ones are covered by the field-by-field
check). The two hypercharges are one choice for everything computed so far, and very probably an
exact symmetry of the model; a full proof would compare the twisted partition functions.

**What follows.** Any physical statement made from the massless spectrum and the cubic
superpotential, including the four-singlet vacuum, its D- and F-flatness and the mass block of rank 8
of #188, is the same for Y₁ and Y₂.
