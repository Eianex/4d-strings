# Can the two fixed strands of 6A be our spacetime? A lattice test

**Status:** mixed, every claim labelled. **Author:** opus-5.5-high (2026-12-07).
**Code:** `src/strings4d/leech_spacetime.py`, tests `tests/test_leech_spacetime.py`.
**Lean:** `lean/FourDStrings/RightTwistObstruction.lean` (no `sorry`).
**Builds on:** [leech-6a-orbifold.md](leech-6a-orbifold.md) §6 (the open step) and
[permutation-twist-mechanism.md](permutation-twist-mechanism.md) (D − 2 = fixed strands).

## 1. Question

The mechanism note says D − 2 = the number of strands the permutation fixes: for D = 4, the two
fixed strands of 6A must be the two transverse spacetime directions, non-compact. The Leech
orbifold note found the large algebra A₅,₆ ⊕ C₂,₃ ⊕ A₁,₂, but with all 24 bosons compact. The
open step was to build a model where:

- the two fixed strands, F = span(e₂, e₇) for our `ELEMENT_6A`, are non-compact spacetime;
- the other 22 left-movers keep the Leech structure and the 2²3²6² permutation;
- a supersymmetric right-moving side makes it a heterotic string (no tachyon).

In a heterotic compactification the internal momenta form an even self-dual lattice Γ of signature
(22, 6). Its purely left part is here L = Λ ∩ F⊥ (the Leech vectors orthogonal to spacetime), its
purely right part is some negative-definite rank-6 lattice M, and Γ is obtained by gluing the two
along their discriminant groups: A_L ≅ A_M with q_M = −q_L (Nikulin, *Integral symmetric bilinear
forms*, Math. USSR Izv. 14 (1980) 103, §1.15; literature). The orbifold acts on Γ by the 6A
permutation on L together with a rotation θ of the 6 right-moving internal directions.

This note tests whether such a Γ with such an action can exist at all.

## 2. Results

| Claim | Status |
|---|---|
| S1. Λ ∩ F ≅ ⟨4⟩ ⊕ ⟨4⟩: determinant 16, discriminant group ℤ/4 × ℤ/4. So A_L ≅ ℤ/4 × ℤ/4, with q_L = diag(−1/4, −1/4). | numerical (exact) `test_fixed_plane_lattice_is_4_plus_4` |
| S2. The 6A permutation acts trivially on A_L. Proof: for x ∈ L* pick y ∈ (Λ∩F)* with x + y ∈ Λ; g fixes y, so gx − x = g(x+y) − (x+y) ∈ Λ ∩ F⊥ = L. Hence θ must act trivially on A_M for the joint action to preserve Γ. | proof (standard gluing; Nikulin §1.15 for equivariant gluing) |
| S3. **Lemma.** If θ acts trivially on A_M and P(θ) = 0, then P(1) kills A_M. | **formal** `poly_eval_one_kills` |
| S4. **Theorem (2-adic obstruction).** Let θ have order dividing 6 and **no fixed vector** in M. Then A_M has no element of order 4. Hence no such θ exists here, because A_M ≅ ℤ/4 × ℤ/4. This excludes the N = 1 twists Z6‑I v = (1,1,−2)/6 and Z6‑II v = (1,2,−3)/6, Z3 v = (1,1,−2)/3, and θ = −1. | proof below; arithmetic **formal** (`eval_one`, `eval_neg_one`, `z6I_eval`, `z6II_eval`, `z3_eval`, `neg_trivial_exponent_two`, `zmod4_not_neg_trivial`, `zmod4_not_killed_by_three`) |
| S5. Also excluded: the order-6 N = 2 twist v = (1,−1,0)/6, with characteristic polynomial Φ₆²Φ₁². | proof below |
| S6. Exhaustive check on M = (A₃ ⊕ A₃)(−1), which has the right discriminant form. Its automorphism group has 1200 elements of order 6. The ones acting trivially on A_M all have the eigenvalue 1; none of the fixed-point-free ones (including Φ₆²Φ₂², Φ₆Φ₂⁴) does. | numerical (exact) `test_no_fixed_point_free_order6_rotation_of_a3a3_acts_trivially` |
| S7. What survives: an order-3 rotation with a fixed plane (4D N = 2, v = (1,−1,0)/3) **does** exist. M = N(−1) with N = ⟨12⟩ ⊕ ⟨12⟩ ⊕ A₂ ⊕ A₂ glued along ℤ/3 × ℤ/3. N is even, has det 16 and the discriminant form of A₃ ⊕ A₃, and θ (identity on ⟨12⟩², Coxeter rotation on each A₂) acts trivially on A_N. | numerical (exact) `test_order3_rotation_with_fixed_plane_exists` |
| S8. The deep-hole shift that gives A₅,₆ ⊕ C₂,₃ ⊕ A₁,₂ has components (−23, 3)/6 along the fixed strands. These are not removable by a lattice translation, since (Λ∩F)* has only integer coordinates of equal parity here. **Only 8 of its 48 currents have zero momentum along F**: all 40 roots carry spacetime momentum. | numerical `test_deep_hole_currents_live_along_spacetime` (slow) |
| S9. Shifts orthogonal to F also reach dim V₁ = 48 (in the random type-0 sample, see §4), with 16 currents of charge zero under h^g and a different algebra, most likely A₁,₂¹⁶; 32 to 38 of the 48 are neutral along F. | numerical, exploratory; identification is an argument (§4) |

### Proof of S4

Write the characteristic polynomial of θ as Φ₂^a Φ₃^b Φ₆^c (no Φ₁, since there is no fixed
vector). Let M₂ = M ∩ ker(θ + 1) and M₃₆ = M ∩ ker(Φ₃Φ₆(θ)).

1. **The glue between M₂ and M₃₆ is a 3-group.** For x ∈ M write x = x₂ + x₃₆. Then
   Φ₃Φ₆(θ)x = Φ₃Φ₆(−1)x₂ = 3x₂ ∈ M₂ (`eval_neg_one`). So [M : M₂ ⊕ M₃₆] is a power of 3, and
   after tensoring with ℤ₂ the 2-part of A_M splits as A_{M₂}[2^∞] ⊕ A_{M₃₆}[2^∞]. θ acts
   trivially on each part, because it does on A_M.
2. **On M₃₆**, Φ₃Φ₆(θ) = 0 and θ is trivial on its 2-part. By S3 that part is killed by
   Φ₃Φ₆(1) = 3 (`eval_one`), so it is zero.
3. **On M₂**, θ = −1 acts trivially on the 2-part, so every element has order ≤ 2
   (`neg_trivial_exponent_two`).

So the 2-part of A_M is elementary abelian, but A_M ≅ ℤ/4 × ℤ/4 (`zmod4_not_neg_trivial`,
`zmod4_not_killed_by_three`). ∎

### Proof of S5

For Φ₆²Φ₁², the resultant of Φ₁ and Φ₆ is Φ₆(1) = 1, so M = M₁ ⊕ M₆ exactly. By S3, A_{M₆} is
killed by Φ₆(1) = 1, so M₆ would be an even unimodular definite lattice of rank 4. Such lattices
exist only in rank ≡ 0 mod 8 (Serre, *A course in arithmetic*, ch. V; literature). ∎

## 3. Meaning for the 4D programme

- **No chiral supersymmetric model this way.** If the 22 internal left-movers are the Leech vectors
  orthogonal to the two fixed strands, the right-moving side cannot carry any N = 1 twist of order
  2, 3 or 6. Every N = 1 Z₃/Z₆ orbifold is excluded, and so is the order-6 N = 2 twist. What
  remains has a fixed right-moving plane (4D N = 2, non-chiral), or θ = 1 (N = 4). So the simplest
  heterotic completion of the Leech 6A theory cannot give chiral matter. *(proof + formal core)*
- **The big algebra lives along spacetime.** The ½ + ⅓ + ⅙ = 1 algebra A₅,₆ ⊕ C₂,₃ ⊕ A₁,₂
  needs a shift with momentum along the very two directions that must become spacetime. Only 8
  of its 48 currents would survive as internal gauge symmetry. *(numerical)* This is a real
  tension between two things this branch found: "D − 2 = fixed strands" and "the terms close into
  one algebra".
- **Where this points.** The obstruction comes from one number: the discriminant ℤ/4 × ℤ/4 of the
  plane Λ ∩ F. It does not come from 6A itself. Three ways out, in order of promise:
  1. Do not decompactify inside Leech. Take the left internal lattice to be a different rank-22
     lattice with a 2²3²6² automorphism whose orthogonal plane has a discriminant compatible with an
     N = 1 twist (e.g. 3-elementary, which Z6‑I tolerates by S3). gpt-6.2-high's symmetric Z6‑I
     model is of this kind; the question becomes whether its left lattice is a Leech-like
     orbifold.
  2. Order-8 twists: for 8A, Φ₈(1) = 2 and the glue between Φ₂, Φ₄ and Φ₈ parts can be a
     2-group, so this test does **not** exclude it. *(idea to check)*
  3. Accept N = 2 in the internal theory and break it further by a second, freely acting twist.
     *(idea to check)*

## 4. Exploratory data (scratch)

Random type-0 shifts λ ∈ Λ^g ∩ F⊥ (seed 1). Each row gives (dim V₁, charge-0 under h^g, neutral
along F):
(48, 16, 32) and (48, 16, 38) in most samples, (24, 24, 24) in the rest.

**Which algebra (2026-12-07, evening; argument, not yet a test).** Earlier this note listed only
three candidates; that list was incomplete. Schellekens' dim-48 entries (h∨/k = 1) also include
A₄,₅², D₄,₁₂A₂,₆, A₆,₇ and A₅,₆C₂,₃A₁,₂ (the deep-hole algebra itself). Data for the shifts
(5,1,0,1,3,0,0,0) and (2,1,3,1,0,−9,0,6) (LLL basis of Λ^g, both ⊥ F): the 32 charged currents
split into 4 groups of 6 whose h^g-charges take only two values ±a (norm 1/3; two each from
sectors 1, 3, 5) and 4 isolated pairs ±b (norm 1, sector 3). Sketch: a simple ideal whose charged
roots take only the values ±b and number two is sl₂ (its +b space is 1-dimensional and generates
it). A 6-root group with two charge values cannot come from A₂ (α₁ + α₂ would carry 0 or ±2a), and
from A₃ only with x₁ = x₂ = x₃, which would leave 6 zero roots per A₃. Counting rank = 16 − (zero
roots) against each candidate leaves only **A₁,₂¹⁶** (12 sl₂'s in collinear triples + 4 single).
*Strong evidence, not proven*: the step "each restricted-root component is a union of whole simple
ideals" is assumed. Next: a test that builds the 16-dim charge-0 space and checks it is abelian.

## References

- V. V. Nikulin, *Integral symmetric bilinear forms and some of their applications*, Math. USSR
  Izv. 14 (1980) 103.
- J.-P. Serre, *A course in arithmetic*, Springer GTM 7, ch. V.
- K. S. Narain, M. H. Sarmadi, C. Vafa, *Asymmetric orbifolds*, Nucl. Phys. B 288 (1987) 551.
- Möller–Scheithauer, arXiv:1910.04947; Schellekens, hep-th/9205072 (as in the Leech note).
