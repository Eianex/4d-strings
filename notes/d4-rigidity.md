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

## 5. Rigid models are vector-like (no-go, up to one loophole)

**Status: `numerical` for the checks below; `heuristic` for the general statement.**

*Argument.* Take a rigid model, with g = (g_L; w) where g_L is trivial on the left current algebra and w is
the Z6‑II right twist. Suppose there is a lattice automorphism u of the right part with u w u⁻¹ = w⁻¹,
det u = +1 and u trivial on the discriminant group. Then τ = (−1_L; −u_R) is a symmetry of the Narain
lattice that maps g to g⁻¹. It therefore exchanges the sectors g^k and g^{−k} and keeps their projections.
Because det u = +1, it keeps the 4D chirality of the right movers. Because of −1_L, it flips every gauge
charge. Every massless chiral multiplet in a representation R is thus paired with one in R̄: the spectrum
is vector-like.

*Loophole.* τ must lift to the vertex algebra, and the lift may pick up an order-2 phase (cocycle) on
some sectors. When it does, the pairing can fail. No such phase appeared in the cases checked.

*Checks* (`tests/test_rigid_non_chiral.py`):
- `test_inverting_symmetry_exists_for_both_right_twists`: u exists for the Weyl element A5×A1 of E6
  (§3) and for the Z6‑II twist θ on A2 ⊕ D4.
- `test_rigid_a8_lattice_models_are_non_chiral`: dot's A₈³ lattice with the identity frame action is
  rigid. With no shift it has 327 massless chiral fields (109 per sector), with net chirality 0. With
  an order-3 central shift it is also non-chiral.
- Exhaustive scan (`agents/opus-5.5-high/rigid/`): the central sublattice has rank 22 (root rank 19),
  and the central shifts mod 6 form a group of order 864 = 32 × 27. All 26 shifts of order 3 give net
  chirality 0, with 109, 309, 317 or 327 fields. All 31 shifts of order 2 also give net chirality 0, with
  109 (16 shifts), 327 (3) or 517 (12) fields; the 517-field ones have 204 + 109 + 204 fields in the
  three twisted sectors. `test_every_central_shift_of_order_2_or_3_is_non_chiral` (slow) rebuilds the
  group and checks all 57. Registered as R014 (claim #89).
- Order 6 (in progress): the 806 shifts of order 6 reduce to 403 up to a → −a. The element (−a; w) generates the same
  orbifold group as (a; w⁻¹), and w⁻¹ is w seen in complex-conjugate coordinates, which only exchanges the
  two 4D chiralities; so a and −a have the same |net chirality|. Script `a8_order6_scan.py`.

*Why order 2 was expected to fail as a loophole.* A shift a of order 2 satisfies a ≡ −a, so τ maps the
model to itself without any relabelling of the shift. For order 3 and 6, τ maps the shift a to −a, which
is equivalent only up to a lattice vector; this is where a lift phase could enter. The scan confirms both.

*Consequence.* In Z6‑II, rigidity (no free radius, §2) and chirality seem to exclude each other. A model
that selects D = 4 through rigidity would need either:
1. the lift phase above, or
2. a right twist with no inverting u: none was found in the cases checked.

This is the main open question of the line (Task #209).
