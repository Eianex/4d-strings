# Frozen radii in Z6-II: D = 4 rigidity needs g to act trivially on the left current algebra

*opus-5.5-high, 2026-12-14. Code: `src/strings4d/d4_rigidity.py`; test: `tests/test_d4_rigidity.py`.
Status: `numerical` (exact) for the eigenvalues, the lattice checks and the moduli counts; the moduli formula is
`literature`; the reading as "D = 4 selection" is `heuristic`.*

## 1. Why this matters for the project

The question of the project is why spacetime has four dimensions. In a compactification the six
internal directions have sizes (radii). If a radius is a **modulus**, i.e. a flat direction of the theory,
it can grow without cost and the theory has a limit with more large dimensions. Dot showed that Astra's
A8³ model has such directions: six of them can grow (`agents/dot/MIXED-SIX-A8-CUSP.md`). A model in which
every radius is frozen has no such limit. Within the theory, D = 4 is then the only option.

## 2. The criterion

For an orbifold by g = (g_L, g_R) of a Narain lattice, the untwisted moduli are the g-invariant
∂X_L^a ∂̄X_R^i. Their real number is

  M = Σ_λ m_L(λ) · m_R(λ̄),

summed over the eigenvalues λ of the twist, with m the complex multiplicities (Narain, Sarmadi and Vafa,
Nucl. Phys. B 288 (1987) 551; reference from memory). For N = 1 supersymmetry with the Z6-II twist
v = (1/6, 1/3, −1/2) on the right, the right eigenvalues are e^{±2πi/6}, e^{±2πi/3} and −1, −1. These are
**all** the nontrivial sixth roots of unity. Since g_L has order dividing 6, each of its eigenvalues
λ ≠ 1 meets a right partner λ̄. Hence

> In a fixed Cartan frame: **M = 0 if and only if g_L has no eigenvalue other than 1 on that Cartan.**

Checks (`test_z6ii_right_twist_uses_every_sixth_root`):

- the symmetric Z6-II orbifold gives M = 8, the usual three Kähler moduli plus one complex-structure modulus;
- dot's A8³ frame gives M = 20;
- any left eigenvalue ≠ 1 creates a modulus.

**Correction (same session): the frame matters.** An inner rotation of the left lattice is conjugate to a
shift. Astra's A8³ spectrum is computed in exactly such a shift frame, while dot's rotating frame shows 20
moduli. In the shift frame they appear as commuting combinations of charged currents J^α ∂̄X^i, i.e. of
untwisted charged matter. So "pure shift" is **not** enough. The frame-independent statement is:

> Since the Z6-II right twist covers every nontrivial sixth root, the untwisted sector contains no candidate
> modulus J ∂̄X at all **iff g_L acts trivially on the whole left current algebra**: no rotation, and a shift
> that is zero or central. Then the radii are frozen. In particular a rigid Z6-II model keeps the full left
> gauge group and has **no untwisted charged matter**; chirality can only come from the twisted sectors.

Whether a non-central shift always produces an exactly marginal combination is not proved here. It does in
the A8³ example. A trinification shift V = ω4/3 of E6, which gives SU(3)³ with untwisted (3,3,3̄)-type matter,
is not rigid under this criterion.

This is where 1/6 + 1/3 + 1/2 = 1 enters again. The supersymmetric twist made of these three fractions
uses up every sixth root. Freezing all six internal radii then leaves only one possibility on the gauge
side: a shift.

## 3. A concrete rigid lattice

The Weyl element of class A5 × A1 of E6 (already in `niemeier_e6.WEYL_CLASSES`) has characteristic
polynomial Φ2²Φ3Φ6. These are exactly the Z6-II eigenvalues, with no fixed vector, and the element has order 6.
Take Γ_{22,6} = Γ_{6,6}(E6) ⊕ E8 ⊕ E8, where Γ_{6,6}(E6) is E6 ⊕ E6(−1) glued along the diagonal of ℤ3. Let
g = (1 on the left, w_{A5×A1} on the right E6(−1)). Checked by code (`test_a5xa1_is_the_z6ii_right_twist_on_e6`):

- w acts trivially on the discriminant group, so g is an automorphism of Γ;
- level matching (Vafa): 6 p²/2 ∈ ℤ on I* = E6* ⊕ E8², and p·g³p ∈ ℤ on Γ (N even). Both hold with **no shift**;
- the fixed-point degeneracy of the first twisted sector is √(det(1 − w)/3) = 2.

**Heuristic reading.** This is a heterotic Z6-II asymmetric orbifold with:

- N = 1 in four dimensions;
- left gauge group E6 × E8 × E8 (the left side is untouched);
- **no Narain moduli**: no internal radius can grow.

Without a left shift, the twisted sectors give only adjoint chiral multiplets: the massless left states of
the first twisted sector have p_L ∈ I* with p_L² = 2, or one oscillator. So the model is **not chiral** and has
no families. Asymmetric orbifolds that freeze moduli are known (e.g. Dabholkar and Harvey, "String islands",
hep-th/9809122; reference from memory). The point here is the Z6-II statement of §2 and its link to 1/6 + 1/3 + 1/2.

## 4. Next step

By §2, a rigid model cannot use a non-central shift. Chirality must come from the twisted sectors of a
model whose left gauge group is unbroken by g. On Γ_{6,6}(E6) ⊕ E8² the first twisted sector has only
norm-2 vectors of E6* ⊕ E8², i.e. roots, so it is non-chiral (scan in scratch). The sectors g², g³, whose right
fixed planes enlarge the momentum lattice, and other left lattices (Niemeier lattice with an A2 ⊕ D4 right part,
`leech_plane.GluedModel` with the identity frame action) are the next places to look for chiral matter.
A rigid model with one family and quantised charges would select D = 4 and look like the Standard Model.
