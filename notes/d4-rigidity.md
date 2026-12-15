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

## 5. Rigid models and chirality: vector-like for shifts of order 1 and 2, open for order 3 and 6

**Status: `numerical` for the checks below (R014); `heuristic` for the lift argument (R015).**

*Argument (first version, 2026-12-14, session 16).* Take a rigid model, with g = (g_L; w) where g_L is
trivial on the left current algebra (a central shift a) and w is the Z6‑II right twist. Suppose there is a
lattice automorphism u of the right part with u w u⁻¹ = w⁻¹, det u = +1 and u trivial on the discriminant
group. Then τ = (−1_L; −u_R) is a symmetry of the Narain lattice. On the lattice it maps g to g⁻¹, keeps
the 4D chirality (det u = +1) and flips every gauge charge (−1_L), which would pair every chiral multiplet
in R with one in R̄. The open point was the lift of τ to the full worldsheet theory.

*Correction: the lift phase is forced, and it is (−1)^F (session 17, `heuristic`, exact group theory).*
On the right movers the twist acts on spinors through its lift ŵ ∈ Spin(6) ≅ SU(4). In the code's
H-coordinates (`strings4d.z6ii_g3.TWIST` = (0; 1/6, 1/3, −1/2)), ŵ acts on the four internal spinor weights
of one 4D helicity with phases exp(2πi s·v), s·v ∈ {0, 1/6, 1/3, −1/2}. Its inverse ŵ⁻¹ has phases
{0, −1/6, −1/3, 1/2}, a different set mod 1. The lift ũ of u lies in Spin(6), so it keeps that four-dimensional
space and conjugation by ũ keeps the phases. Since ũ ŵ ũ⁻¹ lifts w⁻¹, it is ±ŵ⁻¹, and only the sign −
matches the phases: ũ ŵ ũ⁻¹ = −ŵ⁻¹. The −1 is the 2π rotation on right-moving spinors, (−1)^F. (−1_R is
central in Spin(6) and the lift of −1_L sends the shift a to −a exactly, so neither adds anything.) Hence

  τ ĝ τ⁻¹ = (−a; −ŵ⁻¹) = (−1)^F ĝ⁻¹, not ĝ⁻¹.

The clean statements are:
- (A) The total reflection −1 of the Narain lattice gives M(a) ≅ C·M(−a): the model with shift −a is the
  charge conjugate of the model with shift a, with the same 4D chirality.
- (B) So M(a) is vector-like if M(a) ≅ M(−a). This holds automatically when a ≡ −a, i.e. for a = 0 and for
  every central shift of order 2. This is now an argument, not only a scan.
- (C) For shifts of order 3 or 6 the pairing needs an extra symmetry taking a to −a; τ does not give it,
  because of the (−1)^F. Equivalently, M(a) is vector-like iff the two spin lifts ŵ and −ŵ (right twist
  vectors (1/6, 1/3, −1/2) and (1/6, 1/3, 1/2)) give the same spectrum with the same shift.

So the "loophole" is not an accident of cocycles. It is a definite sign, and it leaves exactly the shifts
of order 3 and 6 open.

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
  three twisted sectors.
- **Level matching (added in session 17).** A central shift s = a/6 commutes with the order-6 element, so
  Vafa's condition reduces to N s²/2 ∈ ℤ with N = 6, i.e. a·g1·a ≡ 0 (mod 12), where g1 is the Gram matrix of
  the invariant lattice (the unshifted model is level matched). All 26 order-3 shifts pass it, but only 15
  of the 31 order-2 shifts do: the 16 shifts with 109 fields fail. For a failing shift `shift_counts` still
  returns integers, but the result is not a consistent model (see the control in §6). So R014 counts
  41 = 15 + 26 consistent models. `test_every_level_matched_central_shift_of_order_2_or_3_is_non_chiral`
  (slow) rebuilds the group and checks them. Registered as R014 (claim #89).
- Order 6 (in progress): the 806 shifts of order 6 reduce to 403 up to a → −a, because by (A) M(−a) is the
  charge conjugate of M(a) and has the same |net chirality|. Script `a8_order6_scan.py`.

*Reading of the scans.* Order 2 is vector-like by (B). Order 3 is vector-like numerically although (B)
does not apply. Some other symmetry of the A₈³ model must take a to −a for these shifts, and it is not
identified yet. Order 6 is the real test.

*Consequence.* Rigidity and chirality do not exclude each other: see §6.

## 6. A chiral rigid model: order-6 central shifts of A₈³

**Status: `numerical`** (`tests/test_rigid_non_chiral.py::test_an_order_6_central_shift_gives_a_chiral_anomaly_free_rigid_model`;
scan log `agents/opus-5.5-high/rigid/a8_order6_scan.log`). Registered as R016.

The rigid A₈³ model (identity frame action, Z6‑II right twist) keeps the gauge group

  SU(7) × SU(6) × SU(6) × SU(2)³ × U(1)³ (19 simple roots, rank 22).

Central shifts keep all of it, so the model stays rigid in the sense of §2: no J∂̄X modulus, no free radius.
As §5 predicted, shifts of order 6 can break the pairing between a and −a. The full scan is done
(`a8_order6_scan.log`). The 806 shifts of order 6 give 403 up to sign. Of these, 208 fail level matching: the
scan ran 88 of them as controls and skipped the other 120. The remaining **195 are level matched**: 51 are
vector-like (109, 309, 317, 327 or 517 fields) and **144 are chiral**, in six classes:

| class | shifts (up to sign) | massless fields | chiral weights | anomalous U(1) | content (one representative) |
|-------|---------------------|-----------------|----------------|----------------|----------------|
| I     | 24 | 216 | 24  | no  | chiral: 2 × (1, 6, 1) + 2 × (1, 6̄, 1) under (SU(6)_a, SU(6)_b, SU(7)), only through U(1) charges |
| II    | 48 | 288 | 168 | no  | chiral: (6, 6, 1) + (6̄, 6, 1) + (1, 6̄, 7) + (1, 6̄, 7̄) + 2 × (1, 6, 1) |
| IV    | 12 | 388 | 280 | yes | fields: (2, 2, 7) and (2, 2, 7̄) of SU(2)² × SU(7), 21 and 21̄ of SU(7), (6, 6̄) and (6̄, 6), U(1)-charged singlets |
| V     | 12 | 420 | 240 | yes | fields: (2, 2, 2), (2, 2), 20 of SU(6)_a and SU(6)_b, 21, 35̄ and 7̄ of SU(7), U(1)-charged singlets |
| VI    | 24 | 436 | 328 | yes | fields: (2, 2, 7), (2, 2), (6_a, 7̄) and (6̄_b, 7̄), 21 and 35̄ of SU(7), U(1)-charged singlets |
| VII   | 24 | 444 | 336 | yes | fields: (2, 2, 2), (2, 2, 7), (6_a, 7̄) and (6_b, 7̄), 20 of both SU(6), 21 and 21̄ of SU(7), U(1)-charged singlets |

(Class III is the inconsistent control below.) For classes IV–VII the cubic anomaly tensor is exactly of
Green–Schwarz form, T(x) = L(x)|x|²/4, with one anomalous U(1) along L = Σ q
(`test_a_green_schwarz_class_is_consistent`). These classes have a one-loop Fayet–Iliopoulos term, so some
charged fields must take vevs: a built-in breaking mechanism.

Class II is chiral under the non-abelian factors. Check of the SU(6)_b cubic anomaly: 6 + 6 − 7 − 7 + 1 + 1 = 0.
For classes I and II the whole cubic anomaly tensor Σ q⊗q⊗q over the chiral fields vanishes, and so does Σ q, so
there is no anomalous U(1) and no Fayet–Iliopoulos term. A wrong projection would almost never give exactly
cancelling anomalies, so this is a strong consistency check. The g‑projected multiplicities are integers in
every sector (asserted by `shift_counts`).

*Control: level matching matters.* The order-6 shifts that fail a·g1·a ≡ 0 (mod 12) give either no massless
twisted field at all (60) or 104 fields, all unpaired, in the g² sector (class III, 12). Class III
contains a 35-like SU(7) representation and its cubic anomaly tensor is far from the Green–Schwarz form
(`test_a_central_shift_that_fails_level_matching_gives_an_anomalous_spectrum`). Every chiral class that passes
level matching (I, II, IV–VII) is anomaly-free or Green–Schwarz, and every chiral class that fails it is anomalous. Two independent
checks, level matching and anomaly cancellation, agree on which models are consistent.

*Full massless twisted spectrum of class II* (a = (0,0,0,3,0,0,0,0,0,0,0,1,2,3,4,5,0,0,2,0,2,0), 288 fields).
The table uses (SU(2)_a; SU(6)_a, SU(6)_b, SU(7)), with t the twist label of `left_handed_with_twist` and Q
the charge under the U(1)³ (projection orthogonal to the roots). Q is given up to normalisation: pairs with
opposite Q are marked ±.

| field | t | Q | |
|-------|---|---|---|
| (1; 6, 6, 1) | 1 | +Q₁ | chiral |
| (1; 6̄, 6, 1) | 3 | −Q₁ | chiral |
| (1; 1, 6, 1) | 1 | +Q₂ | chiral |
| (1; 1, 6, 1) | 3 | −Q₂ | chiral |
| (1; 1, 6̄, 7) | 1 | +Q₃ | chiral |
| (1; 1, 6̄, 7̄) | 1 | −Q₃ | chiral |
| (2; 20, 1, 1), (2; 1, 20, 1) | 3 | 0 | real |
| (2; 1, 1, 7) + (2; 1, 1, 7̄) | 3 | ±Q₄ | vector-like |
| (1; 6, 1, 1) + (1; 6̄, 1, 1) | 3 | ±Q₅ | vector-like |

The spectrum is invariant under "conjugate SU(6)_a, SU(7) and all U(1) charges, but not SU(6)_b". The whole
chirality sits in the complex structure of SU(6)_b, but restricted to SU(6)_b alone the content is vector-like
(14 × 6 and 14 × 6̄). So chirality needs both factors of a bifundamental. SU(2)_b and SU(2)_c have no charged
matter: they are a hidden pure super-Yang–Mills sector, which can condense.

*Class I for comparison* (a = (0,…,0,3,1,2,3,4,5,0,0,2,0,2,0), 216 fields). The fields are (2; 20, 1, 1) and
(2; 1, 20, 1), now under SU(2)_c, plus (2; 1, 1, 7) + (2; 1, 1, 7̄) and (1; 6, 1, 7̄) + (1; 6̄, 1, 7), all
vector-like, and four SU(6)_b sextets: 6 (±Q) and 6̄ (±Q′). Under the non-abelian group the content is vector-like;
the chirality is only in the U(1) charges (6 with +Q and with −Q are not conjugate to each other). A U(1)-breaking
vev would make it vector-like, so class I is the weaker of the two.

*Idea to check (`conjecture`).* A vev of the (6̄, 6, 1) along the identity would break SU(6)_a × SU(6)_b to the
diagonal SU(6)_D. The (6, 6) then splits into 21 + 15 and the (6̄, 6) into 35 + 1, so the chiral content becomes
21 + 15 + 2 × 6 + (6̄, 7) + (6̄, 7̄). Anomaly check: A(21) + A(15) + 2 − 7 − 7 = 10 + 2 + 2 − 14 = 0. Under
SU(5) ⊂ SU(6) the 15 contains one 10, the first piece of a Standard-Model family.

*Check of the idea (session 17, `heuristic`): this direction is not D-flat on its own.* A vacuum that keeps
SU(6)_D can only give vevs to SU(6)_D singlets. In the table the only field containing one is the (6̄, 6, 1),
since 6 ⊗ 6 = 21 + 15 and the other fields are charged under SU(2)_a, SU(7) or a single SU(6). That field has
U(1) charge −Q₁ ≠ 0, and there is no Fayet–Iliopoulos term to cancel it (Σq = 0). So the U(1) D-term cannot
vanish. A breaking towards the diagonal needs either further vevs that also break SU(6)_D, or
non-perturbative effects (for instance the condensing hidden SU(2)_b × SU(2)_c). Open.

**What this means.** The session-16 heuristic "rigid Z6‑II models are vector-like" is false. The rigid
D = 4 line is open again: there are models with no free radius and a chiral, anomaly-free spectrum.

**What it does not say yet.**
- Twisted moduli: both chiral classes have **no gauge-neutral massless field** in any twisted sector. The
  controls do have them: 3 for the unshifted model and 1 for a 517-field order-2 shift. So, apart from the
  dilaton, every possible flat direction is charged and constrained by D-terms. This is stronger than R011,
  which only counts untwisted moduli.
- The gauge group SU(7) × SU(6)² × ... is far from SU(3) × SU(2) × U(1). Whether a breaking (twisted flat
  directions or a further Wilson line) leads towards Standard-Model families is open.
- Only the A₈³ lattice with the identity frame action was scanned.

**Next.** The FI-driven vacua of classes IV–VII (which fields must take vevs, and what survives), the light
spectrum of class II after possible flat directions, and the charge screen (`notes/charge-screen.md`) on both.

## 7. The Fayet–Iliopoulos vacua: two SU(5) families in a rigid model

**Status: `numerical`, exact arithmetic** (R025, `tests/test_rigid_non_chiral.py::test_a_fayet_iliopoulos_vacuum_leaves_two_su5_families`).
**F-flatness: this support fails the charge test** (two cubic candidates, see below); §7.1 gives an F-safe vacuum.

Classes IV–VII have one anomalous U(1). Its Fayet–Iliopoulos term ξ ∝ L = Σ q must be cancelled by vevs:
Σ_i |φ_i|² q_i = −ξ, which needs fields with charges along −L.
- *Singlets are not enough.* In each of the four classes the non-abelian singlets (one or two) cannot produce
  −L (linear-programming feasibility). So the FI term forces vevs of non-abelian multiplets: the gauge group
  must break.
- *D-flat directions.* I searched supports with a linear program (Σ w_i q_i = −L, w ≥ 0, random objectives)
  and kept supports in which no two vev weights differ by a root. Then the Cartan D-terms vanish by
  construction and the off-diagonal ones vanish too, because T_α maps a vev weight to a non-vev weight.
  Float arithmetic mislabels the unbroken roots here: the classification below uses exact arithmetic only.

*Class V* (a = (2,4,2,5,4,0,0,0,0,0,0,1,2,3,4,5,0,0,1,4,0,0), 420 fields). Seven vev weights with
|vev|² ∝ 42 : 42 : 6 : 6 : 6 : 12 : 30, the unique solution on this support, give:
- unbroken group **SU(5) × SU(6) × SU(6) × U(1)**. SU(7) → SU(5) and SU(2)³ is broken; both SU(6) stay
  (80 roots, rank 15);
- net chiral content under it: **2 × 10 + 2 × 5̄ of SU(5)**, singlets of both SU(6). The orbits have 10 and 5
  weights, and SU(5) anomaly cancellation fixes the 5 to be a 5̄. The 10s come from the (2, 21) of
  SU(2)_a × SU(7) in the g¹ sector, the 5̄s from the (2, 2, 7̄) of SU(2)_b × SU(2)_c × SU(7) in g².

These are **two Georgi–Glashow families**, with a hidden SU(6)² sector, in a model with no free radius and no
neutral twisted modulus.

**Open.**
- F-flatness of this support: it fails the charge test. astra (#106) found two cubic candidates ψ·φ₁·φ₇ and
  ψ·φ₁·φ₂ with a twist-3 ψ, allowed by gauge, Z6 and H-momentum (Σ r = (1,1,1)). Their coefficients are not
  computed. astra's R027/R028 (#109, #112) give other seven-weight supports of the same plane without cubic
  candidates. §7.1 gives a vacuum of another plane.
- Level-1 SU(5) has no adjoint, so SU(5) → SU(3) × SU(2) × U(1) needs another mechanism (a Wilson line on
  a non-rigid direction would cost rigidity; flipped SU(5) with the extra U(1) is a possibility).
- The family number: two here. Other vacua and classes may give other numbers, and the open-mind rule applies.

### 7.1 A four-vev vacuum with no superpotential source of degree ≥ 3

**Status: `numerical`, exact arithmetic** (R029, issue #113,
`tests/test_rigid_non_chiral.py::test_a_four_vev_vacuum_has_no_superpotential_source_of_degree_three_or_more`).

*Charge test of F-flatness.* With vevs ⟨φ_i⟩ and all other fields ψ at zero, F = 0 needs no superpotential
monomial with exactly one non-vev field (ψ·Π φ_iⁿⁱ) and none made of vevs alone. Gauge invariance asks
Σ n_i q_i = −q_ψ with integer n_i ≥ 0. If the vev rows are linearly independent, the solution is unique
and no monomial of vevs alone exists, so the test is exact **to all orders**. Then a candidate survives only
if its twists add up to 0 mod 6. At cubic order its H-momenta must also add up to (1,1,1). These are
necessary rules: a surviving candidate may still have a zero coefficient.

*The vacuum.* In class V, four vevs from the sectors g³, g¹, g³, g² with |vev|² ∝ 2 : 1 : 1 : 2 (unique on
this support) cancel the FI term and all D-terms. The charge test leaves only two bilinears ψφ (twist-3
partners) and **no candidate of degree ≥ 3**. Bilinears between massless string states are mass terms and
vanish at tree level. By the non-renormalization of the superpotential they stay zero in perturbation theory
(*heuristic*).

*Result.*
- Unbroken group SU(5) × SU(6)² × SU(2)² × U(1)², rank 18. Both U(1)s are free of cubic and gravitational
  anomalies.
- Net chiral content, 135 weights. Under SU(5) it is 2 × 10 + 2 × 5 + (5̄, 2, 2). The SU(5) net index is
  again **2 × (10 + 5̄)**, plus two 5 + 5̄ pairs that are chiral only under SU(2)², which is how the Higgs
  multiplets of Georgi–Glashow look.
- Hidden sector: 6s, 6̄s and 20s of SU(6)², eight SU(2) doublets, one (2, 2) and one singlet.
- Among 395 LP supports, 30 distinct supports give this pattern with no candidate of degree ≥ 3. The only
  other such pattern has rank 15 and SU(6) content 2 × 15̄ + (6, 2, 2).

*Class VII* (444 fields), preliminary search: every chiral D-flat support found has a cubic candidate. *Class IV*: no chiral
D-flat support found. Class VI is being searched.

### 7.2 The SU(5) of R029 does not reach the Standard Model by vevs

**Status: `numerical`** (R030, issue #115, extra assertions in the R029 test), plus elementary group theory.

On all SU(5)-charged states the two unbroken U(1)s act through one combination X. In units of 1/375, the net
SU(5) chiral content is 10₋₂ + 10₈ + 3 × 5̄₋₄ + 5₋₆, and its SU(5)²X anomaly is (3/2)·6 − (1/2)·12 − (1/2)·6 = 0.
- A hypercharge Y = c T₂₄ + b X gives the quark doublets of the two 10s the values c/6 − 2b and c/6 + 8b.
  Both are 1/6 only if b = 0 (Georgi–Glashow).
- A vev that keeps SU(3) × SU(2) must sit in an SU(3) × SU(2) singlet. The only one in 5, 5̄, 10 and 10̄ is
  the (1,1) of a 10 or 10̄, and with b = 0 it has Y = ±c ≠ 0.
- No family is flipped: a flipped 10ₓ needs a 5̄₋₃ₓ, and the only 5̄s have X = −4.

So reaching the Standard Model from R029 needs something else: a Wilson line, which costs rigidity, or a
vacuum where SU(7) breaks straight to SU(3) × SU(2) × … . The next search looks for the second.

### 7.3 Two Standard-Model families with a Pati–Salam hypercharge

**Status: `numerical`, exact arithmetic** (R036, issue #124,
`tests/test_rigid_non_chiral.py::test_an_f_safe_vacuum_carries_exactly_two_standard_model_families`).

*Sampling.* Plain LP vertices of the FI equation often contain two weights that differ by a root (in class VI,
all 60 sampled do). A better sampler first draws a random set of weights with no root differences, then solves
the LP on that set. It finds D-flat supports in classes V (298/300), VI (255/300) and VII (297/300).
- With the charge test, class VI has no F-safe vacuum. Its best candidates have degree 4.
- Class V gives the R029 pattern again and a second one, described below.

*The vacuum.* Seven vevs (sectors g³, g³, g², g¹, g³, g³, g³; |vev|² ∝ 1 : 1 : 2 : 1 : 3 : 1 : 1). They cancel
the FI term and all D-terms, and there is no source of degree ≥ 3.
- Unbroken group: SU(6) × SU(6) × SU(2)² × U(1)³, rank 15. One SU(6) comes from SU(7); the other is what
  survives of SU(6)_a × SU(6)_b.
- Whole net chiral content: **2 × 15̄ + (6, 2, 2)** of the SU(6) from SU(7), neutral under the three U(1)s.
  Per family that is 15̄ + 6 + 6, anomaly free (−2 + 1 + 1 = 0).

*Reading.* Split the six indices of the SU(6) as colour (3) + lepton (1), which form the Pati–Salam SU(4),
and weak (2). Then SU(6) ⊃ SU(4)_C × SU(2)_L × U(1). Let one extra SU(2) be SU(2)_R. With

  Y = (B − L)/2 + T3_R = diag(1/6, 1/6, 1/6, 0, 0, −1/2) + T3_R,

the net chiral content is exactly **2 × (Q + u^c + d^c + L + e^c)**, checked weight by weight.
- The 15̄ carries Q, d^c, L and a Y = 0 singlet; the four 6s carry u^c, e^c, ν^c and doublet pairs.
- The extra (3, 1) of each 15 pairs with a 3̄ of the 6s.
- All 120 equivalent assignments work: the Weyl choices and either SU(2) as SU(2)_R.

There are light directions that are SU(3) × SU(2)_L singlets with Y = 0 and are charged under the broken
generators: four in 15-type multiplets (the weak–weak component) and two in 6-type multiplets (lepton index,
T3_R ≠ 0). These are the analogues of the Pati–Salam breaking Higgs fields. Their D/F-flatness and whether they
are vector-like: see §7.4 (the 15-type ones pair up and break SU(6) → SU(4) × SU(2)_L; the 6-type ones have no
light partner, which blocks the Standard Model).

*Weinberg angle.* The SU(2)_L root has norm 2 (level 1), and the hypercharge vector has norm |Y|² = 5/6, so
k_Y = |Y|² / |T3_L|² = (5/6)/(1/2) = 5/3 and sin²θ_W = 1/(1 + k_Y) = **3/8** at the string scale. This is the
standard grand-unified value (asserted in the R036 test).

The families: two, again. The R030 obstruction does not apply here, because both families carry identical
charges.


### 7.4 Second stage: the Pati–Salam group, but not the Standard Model

**Status: `numerical`, exact arithmetic** (R038,
`tests/test_rigid_non_chiral.py::test_pati_salam_reaches_su4_x_su2_x_su2_but_not_the_standard_model`;
scratch scripts `agents/opus-5.5-high/rigid/ps2*.py`–`ps5.py`).

*Starting point.* The R036 vacuum of §7.3 leaves SU(6) × SU(6)_h × SU(2)_R × SU(2)′ × U(1)³ with net chiral content
2 × 15̄ + (6, 2, 2), and Y = diag(1/6, 1/6, 1/6, 0, 0, −1/2) + T3_R. A second stage must give vevs only to directions
that are SU(3)_C × SU(2)_L singlets with Y = 0. Otherwise the vev breaks the Standard-Model group itself.

*The light multiplets.* Under SU(6) × SU(2)_R × SU(2)′ × SU(6)_h, the light spectrum after stage one holds, besides
singlets and hidden matter: 3 × 15̄ + 1 × 15, 5 × (6 + 6̄) that are singlets of both SU(2)s, the chiral (6, 2, 2), one 20 and a
(1, 2, 2). Among the 413 non-vev fields, 231 are SU(3)_C × SU(2)_L singlets with Y = 0. Six of them carry
Pati–Salam charges:
- the weak–weak components of the 15̄s (three fields, sectors g¹, g¹, g²) and of the 15 (one field, g²). These form
  vector-like 15̄ + 15 pairs;
- two ν^c-like lepton components of the chiral (6, 2, 2) (both from g², T3_R = +1/2, a doublet of SU(2)′). They have
  **no light conjugate partner**: no (6̄, 2, ·) exists.

All of this holds for either SU(2) as SU(2)_R. Any labelling of the SU(6) indices is equivalent, because the Weyl group
of the unbroken SU(6) fixes the stage-one vevs and permutes the spectrum.

*Obstruction to the Standard Model (exact).* Every vev has to be SM-invariant, so each of its weight components
has Y = 0. On the 231 candidates, T3_R takes only the values 0 (229 fields) and +1/2 (2 fields). T3_R is a Cartan
generator of an unbroken non-abelian factor, and the FI vector L pairs to zero with it, so

  D_{T3_R} = Σ T3_R |vev|² = ½ Σ |ν^c-like vevs|²

must vanish. This forces T3_R = 0 on every vev. Then B − L = 2(Y − T3_R) = 0 too. Every Y = 0, T3_R = 0 candidate pairs
to zero with all roots of SU(4)_C and of SU(2)_R. The only SU(4)_C and SU(2)_R representations present are 1, 4, 4̄, 6
and 1, 2, so these candidates are singlets. **SU(4)_C × SU(2)_R cannot be broken by D-flat vevs that keep the Standard
Model, and SU(3)_C cannot be separated from lepton number.**

Changing the hypercharge does not help. The three extra U(1)s do not act on the chiral matter, so Y′ = Y + Σ cᵢ Xᵢ
gives the same two families. But every SU(3)_C × SU(2)_L singlet with B − L ≠ 0 is neutral under all three Xᵢ, and the
ones with B − L = +1 all have T3_R = 0. So Y′ = 0 still forces B − L = −1, T3_R = +1/2 on every B − L carrier, and
D_{B−L} < 0. In plain words, the standard Pati–Salam breaking needs a (4, 1, 2) + (4̄, 1, 2) Higgs pair, and the
light spectrum holds only the (4, 1, 2) half, inside the chiral (6, 2, 2).

*What does work: SU(6) → SU(4)_C × SU(2)_L.* Add the weak–weak components of one 15̄ and of the 15, both from
the g² sector (charges in `_PS_FIFTEENS`), to the seven R036 vevs.
- *D-flatness.* No two of the nine vev weights differ by a root. The rows have one relation,
  k = (1, 1, −2, 2, 2, 1, 1, 2, 2), with mixed signs, so there is no monomial of vevs alone. The FI and Cartan
  D-terms vanish with |vev|² ∝ 3 : 3 : 2 : 4 : 8 : 3 : 3 : 2 : 2, all positive. It is a one-parameter family:
  w = w_R036 + x(½, ½, −1, 1, 1, ½, ½) and x for the pair, with 0 < x < 2.
- *F-flatness, charge test with the relation.* All non-negative integer solutions n = n₀ + s·k are enumerated for
  every external ψ. Only bilinears ψ·φ appear (five, all with twist-3 partners), as in R036.
  **Correction (§7.5):** the enumeration tried integer s only. s = ½ gives one more source, a cubic ψ·φ₅·φ₉ with a g¹
  singlet ψ, allowed by Z6 and H-momentum. So this vacuum is F-flat only if that coupling vanishes.
- *Unbroken group:* **SU(4)_C × SU(2)_L × SU(2)_R × SU(2)′ × SU(6)_h × U(1)³**, rank 14 = 22 − 8. This is the
  Pati–Salam group proper, with an SU(2)′ and the hidden SU(6).
- *Net chiral content* (32 weights): **2 × (4, 2, 1, 1) + (4̄, 1, 2, 2)**. That is two Pati–Salam families, and the
  right-handed halves form a doublet of SU(2)′, a family symmetry. The U(1)³ do not act on it. Under the same Y, it
  is exactly Q, u^c, d^c, L, e^c, ν^c twice. The 6s of SU(4) from the 15̄s and the (1, 2, 2, 2) from the (6, 2, 2)
  became vector-like.
- The other two 15̄ + 15 pairs (with a g¹ 15̄) fail F-flatness. Their relation is non-negative, which gives
  monomials of vevs alone: φ₅·15̄·15 at cubic order (Z6: 3 + 1 + 2 = 0 mod 6; H-momenta add up to (1, 1, 1)), and one
  of degree 10 that is allowed by Z6.

*Reading.* This rigid vacuum takes the R036 SU(6) down to **exactly the Pati–Salam group with two families**, F-safe
under the charge test. It cannot go on to the Standard Model with vevs of light fields: there is no ν^c-bar
direction to pair with ν^c. *Physical argument:* the two remaining options are a vev of a **massive** or composite
(4̄, 1, 2) direction, which needs the superpotential to generate an effective ν^c-bar, or a different first-stage
vacuum whose light spectrum contains a (6̄, 2, ·) or a (4̄, 1, 2).

**Open.**
- Search other first-stage supports of class V, and classes VI and VII, for light spectra with both (4, 1, 2) and
  (4̄, 1, 2) Y = 0 directions. Such a direction must also not differ by a root from the stage-one vevs.
- Whether the charge-test survivors (the five bilinears) and the nonzero couplings at higher order lift any
  direction. The charge test is necessary, not sufficient.
- The role of SU(2)′ as a family symmetry acting on the right-handed halves of the two families: an idea to check.

### 7.5 Masses and Yukawa couplings of the Pati–Salam vacuum

**Status: `numerical`, exact arithmetic**, unless marked otherwise (`tests/test_rigid_ps_yukawa.py`, five tests;
scratch in the session's scratchpad). Selection rules for ψ₁⋯ψ_m·Πφᵢ^{nᵢ}, where the ψ are light fields and the φ the
nine vevs of §7.4: gauge invariance Σq_ψ + n·V = 0 with integer nᵢ ≥ 0 (n = n₀ + s·k, with s not necessarily an
integer), twist sum ≡ 0 mod 6, and H-momenta adding up to (1, 1, 1) at total degree 3. These rules are necessary:
an allowed term may still have a zero coefficient. The H-momentum rule is not imposed at higher degree, and astra's
A₂ block test `factor_allowed` (`origin/model/astra:src/strings4d/class_v_sources.py`, R033) is **not** used.
It works on astra's field objects; §7.6 ports it and applies it. SU(2)_A and SU(2)_B are the two SU(2)s that act on the
antifamily. Either can be called SU(2)_R and the other SU(2)′.

*Correction to §7.4 first (`test_the_r037_vacuum_has_one_cubic_f_term_source`).* With s free, the charge test finds
the five bilinears of §7.4 and **one cubic source**, ψ·φ₅·φ₉:
- ψ is a non-abelian singlet from g¹;
- φ₅ is the g³ vev with weight 8;
- φ₉ is the 15 component;
- the twists add up to 1 + 3 + 2 = 6, and the H-momenta add up to (1, 1, 1).

In the R038 parametrisation n₀ = (−½, −½, 1, −1, 0, −½, −½, −1, 0), and the step s = ½ that gives
n = (0,0,0,0,1,0,0,0,1) was skipped. So F_ψ = λ⟨φ₅⟩⟨φ₉⟩, and the nine-vev vacuum is F-flat only if λ = 0. Neither
the rules of `z6ii_flat.r_rule_allows` (rule A needs no g³ field, rule B needs only g⁰ and g³ fields) nor the
selection rules used here forbid it. The family-number and group-theory results of §7.4 are untouched, but the
vacuum is **not F-safe** under the charge test. Everything below describes the couplings *if* it is, for example if
λ = 0 or if a nearby vacuum with the same light spectrum exists.

*Light spectrum (`test_the_only_higgs_bidoublet_is_one_doublet_of_su2_prime_and_the_families_are_t1`).* There are
137 multiplets of the unbroken group, the orbits of the unbroken roots inside one (twist, H-momentum) block. The
super-Higgs effect is computed as the images T_α⟨φ⟩ of the 60 broken roots. Results:
- The (4, 2_L) of the g² 15̄ and the (4̄, 2_L) of the g² 15 are **entirely eaten**. So the light families are the
  two (4, 2_L, 1, 1) from g¹, F_a and F_b. They have identical twist, H-momentum and unbroken charges. The
  antifamily is the one (4̄, 1, 2, 2) from g², F^c.
- **The only multiplet that is a doublet of both SU(2)_L and SU(2)_R is one (1, 2, 2, 2), from g².** It is
  doubly a Higgs bidoublet: it carries two H_u and two H_d and is a doublet of SU(2)′. No (1, 2, 2, 1) exists.
- Visible exotics: four (6, 1, 1, 1), one (6, 2_L, 1, 1), six 4 and six 4̄ that are SU(2)-singlets (5 + 5 light
  after the super-Higgs effect), ten SU(2)_L doublets (8 light), four SU(2)_A doublets, four SU(2)_B doublets and
  four (1, 1, 2, 2).
- Hidden: three 20s, seven 6 + 6̄ of SU(6)_h, and singlets.

*Yukawas (`test_one_family_gets_a_yukawa_at_degree_six_the_other_has_a_holomorphic_zero`).*
- **Group theory (exact).** The vevs are SU(2)′ singlets and F^c ⊗ H contains one SU(2)′ singlet. So every family
  Yukawa, at any order in the vevs, has the form y_i(φ) F_i·(F^c ε H). The mass matrices M_{iα} = y_i ε_{αβ}⟨H^β⟩ have
  **rank ≤ 1** in each of the up, down, charged-lepton and Dirac-neutrino sectors, with the same left vector y in
  all four. So at this order there is no quark mixing, and the Pati–Salam relations m_e = m_d and m_ν(Dirac) = m_u
  hold.
- **Charge rules.** F_a·F^c·H·φ₅φ₈φ₉ is allowed at **degree 6** and nowhere else. F_b·F^c·H is forbidden **at every
  order**. The two families differ by q_b − q_a = (0,0,−1,1,1,0,0,1,1)·V, so F_b would need ⟨φ₃⟩⁻¹. This is a
  *holomorphic zero*, not a discrete symmetry. The H³ correction F·F^c·H·H·H (degree 9) also exists for F_a only.
- **Reading.** One family gets a mass suppressed by three vev insertions, ε³ with ε = ⟨φ⟩/M_s. The other is
  exactly massless in the superpotential. *Physical argument:* Kähler mixing (F_b†F_a φ₃†… terms) gives F_b a small
  admixture, so a large hierarchy rather than an exact zero. That is suggestive for heavy-versus-light families, but
  with only two families here.
- **Higgs sector.** There is no μ-term. H·H·φ₈ fails the H-momentum rule, and H·H vanishes anyway, because a
  single (2, 2, 2) is pseudoreal and H·H is antisymmetric. H⁴φ₈² is allowed at degree 6 (the quartic invariant
  of (2, 2, 2) is Cayley's hyperdeterminant). The H vev breaks SU(2)′ together with SU(2)_L × SU(2)_R.

*Proton decay (`test_dimension_five_proton_decay_operators_are_absent`).*
- QQQL ⊂ ε_{abcd}F F F F. The superfields commute, so the SU(2)_L × family indices must be totally
  antisymmetric, which needs both families twice: F_a F_a F_b F_b. That operator is **forbidden at every order**.
  F_a³F_b (degree 7) and F_aF_b³ (degree 11) pass the charge rules but vanish identically (exact group theory).
- u^c u^c d^c e^c ⊂ (F^c)⁴ is **forbidden at every order**.
- So there is no dimension-5 proton decay from the superpotential in this vacuum.

*Masses of the vector-like exotics (`test_mass_terms_of_the_vector_like_exotics`).* The test computes the lowest
allowed degree of every bilinear ψψ′Πφⁿ. Degree 2 (n = 0) means an exact vector-like pair of massless string states:
the only solution is n = 0, so these pairs stay massless at every order. The ranks use random coefficients on the
allowed entries, with the Goldstone directions removed (`heuristic`: generic coefficients).

| block | light | allowed degrees | generic rank | massless |
|---|---|---|---|---|
| (1, 2, 2, 2) (Higgs) | 1 | none (pseudoreal) | 0 | 1 |
| (6, 2_L, 1, 1) | 1 | none (pseudoreal) | 0 | 1 |
| (6, 1, 1, 1) | 4 | one pair, degree 3 | 2 | 2 |
| (1, 1, 2, 2) | 4 | 3, 4, 8 | 3 | 1 |
| 4 × 4̄ singlets | 5 + 5 | 3–12 (plus exact pairs) | 4 | 1 + 1 |
| SU(2)_L doublets | 8 | 3–10 (plus exact pairs) | 8 | 0 |
| SU(2)_A, SU(2)_B doublets | 4 + 4 | none | 0 | 8 |
| hidden 20s, 6 + 6̄ | 3; 7 + 7 | only exact pairs | 0 | all |

So **not every exotic can be given a mass** in this vacuum. Mass terms with two light fields do not touch
F-flatness, but some exotics have no partner at any order: (6, 2_L, 1, 1), two (6, 1, 1, 1), one 4 + 4̄ pair, one
(1, 1, 2, 2) and eight doublets of SU(2)_A or SU(2)_B. Following the open-mind rule, these are recorded as an open
question, not as a flaw. Some would become massive once SU(2)_R × SU(2)′ is broken, for example the SU(2)_{A,B}
doublets, which could pair through vevs of the (1, 1, 2, 2) (*idea to check*).

**Open.**
- The cubic source ψφ₅φ₉: compute its coefficient, or find a nearby vacuum without it (for example a different 15̄ +
  15 pair or a tenth vev that cancels F_ψ).
- Port `factor_allowed` and the higher-order H-momentum rules to this model, and check whether they kill the
  source, the degree-6 Yukawa or any exotic mass entry. **Done in §7.6** for `factor_allowed`: the source and the
  Yukawa survive, and some exotic mass entries and H⁴φ₈² do not.
- Estimate the Kähler-induced mass of the second family and the ε³ suppression of the first.
- The massless exotics, especially (6, 2_L, 1, 1), which has colour and SU(2)_L charge.

### 7.6 astra's block rules on our vacua: the PS cubic survives, five class VI vacua become F-safe

**Status: `numerical`, exact arithmetic**, under the stated assumptions (`tests/test_rigid_block_rules.py`, six
tests; scratch in the session's scratchpad). The rule is **astra's** (R033, issue #120, merged in astra's PR #121):
`factor_allowed` in `src/strings4d/class_v_sources.py`, with the local-pole refinement `picture_masks` (R034) in
`src/strings4d/a8_balance.py`. Both files are copied unchanged from `origin/model/astra`.

*What the rule does.* Our charge test (§7.1) uses three necessary conditions: gauge invariance, twist sum ≡ 0 mod 6,
and H-momenta adding up to (1, 1, 1) at cubic order. astra's rule also uses the right-moving lattice momenta. It
rebuilds every vertex in the phase frame (`PhaseVertices`), with the right momenta as Cartesian 7-tuples in sixths
and the exact H-momentum. The total H of a term fixes how many picture changes it needs in each internal plane
(H − 1 per plane). Each picture change can supply only the momenta of the factor-preserving supercurrent, with the
planes in the order D₄, A₂, D₄. The term survives only if the missing right momentum can be supplied that way. For
total H = (1, 2, 1) this means exactly one A₂ root and zero total D₄ momentum. `False` excludes the term under these
assumptions. `True` means only "may still be nonzero". The rule is not applied to bilinears.

*Adapter.* astra's vertices carry the labels (charge, twist, H) in the same invariant basis as our `_rigid_fields`.
In class V the 420 labels match ours one to one (`test_astra_vertices_match_our_class_v_fields`), and in class VI the
436 do too (scratch check). Every charge belongs to one field only, so there is no degenerate realization to choose.

*Results.*
- **(a) The R038 cubic source survives** (`test_the_r038_cubic_source_passes_the_block_rules`). ψ·φ₅·φ₉ has total
  H = (1, 1, 1), so it needs no picture change, and its right momenta already add up to zero. `factor_allowed` lets it
  through, and `picture_masks` = {0}. It is still the only source of degree ≥ 3 (up to degree 60). **So the
  nine-vev Pati–Salam vacuum of §7.4 is not F-safe under the stronger rules either.** F-flatness needs λ = 0 or
  another vacuum. At cubic order the block rule only adds right-momentum conservation, and this term satisfies it.
- **(b) R041 couplings** (`test_block_rules_on_the_yukawa_and_quartic_couplings_of_r041`,
  `test_block_rules_on_the_exotic_mass_terms_of_r041`):
  - the degree-6 Yukawa F_a·F^c·H·φ₅φ₈φ₉ passes (all 32 gauge-invariant component products, 10 picture masks each). So
    does the H³ correction (degree 9). The F_b Yukawa stays forbidden at every order, so **the one-heavy,
    one-massless family pattern of §7.5 is unchanged**;
  - F_a³F_b and F_aF_b³ pass the rule, but they vanish by group theory anyway, so proton-decay operators are still
    absent;
  - **H⁴φ₈² is excluded** (all 216 products fail). The Higgs (2, 2, 2) then has no superpotential self-coupling at
    degree 6;
  - exotic mass entries. Excluded: (1, 1, 2, 2) at degrees 4 and 8; 4 × 4̄ at degrees 4, 5 and 10 and one of the two
    degree-6 entries; SU(2)_L doublets at degrees 4, 6 and 10. Every degree-3 entry and every exact degree-2 pair
    survives. With random coefficients (*heuristic*, Goldstones removed) the generic ranks drop: (1, 1, 2, 2) from
    3 to 2, 4 × 4̄ from 4 to 3, SU(2)_L doublets from 8 to 6. **The block rules therefore leave more massless
    exotics:** two (1, 1, 2, 2), two 4 + 4̄ pairs and two SU(2)_L doublets, on top of the §7.5 list.
- **(c) Sanity checks** (`test_block_rules_on_the_r025_and_r029_vacua`). For R029 the only sources at all are the
  two bilinears, as before. For R025 the two cubic candidates of #106 pass the rule, so R025 stays not F-safe. Its
  only other source, a quartic with Z6 allowed, fails the rule.
- **(d) Class VI: five vacua become F-safe** (`test_block_rules_make_five_class_vi_vacua_f_safe`). I regenerated the
  D-flat supports with `indep.py` (seed 7, 300 draws: 262 distinct supports, 233 chiral) and ran `fsafe.py` on them.
  Under the charge test alone the best cases have lowest source degree 4, as in §7.3: 124 supports have degree 3,
  107 degree 4 and 2 degree 6. For these 233 I then applied `factor_allowed` to every source of degree ≥ 3, at every
  order (the rows are independent, so the exponents are unique). The result:
  - all 124 supports with a cubic source keep at least one cubic source. Of the 109 others, 104 keep a source that
    passes the rule (lowest surviving degree 4 to 20);
  - **five supports have no source left that passes the rule.** Their 2 to 6 charge-test sources, of degrees 4 to 12,
    all fail it.
  - so these five are F-safe under the block assumptions, to all orders. Their unbroken groups are SU(6) × SU(2)² (two supports), SU(6) × SU(2), SU(6) × SU(2)³ (no U(1)s,
    ranks 7, 7, 6, 8) and SU(6) × SU(6) (rank 10);
  - the four SU(6) × SU(2)ᵏ vacua have net chiral content 2 × 15̄ plus four net 6s of SU(6). For example "39" has
    2 × 15̄ + 8 × 6 + 2 × (6̄, 2), anomaly −4 + 8 − 4 = 0. This is the R036 family content 2 × (15̄ + 6 + 6), but the 6s
    are no longer (6, 2, 2). So the Pati–Salam hypercharge of §7.3 fails here (an SU(2)_R singlet 6 would give a
    colour triplet with Y = 1/6). Instead **Y = diag(−1/3, −1/3, −1/3, 1/2, 1/2, 0)**, the Georgi–Glashow hypercharge
    of an SU(5) inside SU(6), gives **exactly two Standard-Model families**. It works for all 6 × 10 choices of
    the Y = 0 index and the colour triple, which are images of one another under the Weyl group of SU(6). Under
    SU(5) the content is 2 × (10̄ + 5), the conjugate of two Georgi–Glashow families, and sin²θ_W = 3/8 (the standard
    SU(5) value; not recomputed here). The test checks this for "39". A targeted scratch scan gives the same for "35",
    "60" and "170", and finds that the Pati–Salam form diag(1/6, 1/6, 1/6, 0, 0, −1/2) ± T3 fails on every extra
    SU(2) of all four. I have not done a general search over every hypercharge;
  - the SU(6) × SU(6) vacuum ("174") has 2 × (1, 15̄) + 2 × (1, 6̄) + (6, 6) + 6 × (6̄, 1). The same counting
    gives two families of the second SU(6), but part of them sits in the bifundamental (6, 6), so they would carry
    charge of the other SU(6) (*idea to check*).

*Reading.* astra's rule does not rescue the Pati–Salam vacuum: its one dangerous term is a cubic, and at cubic order
the rule adds only right-momentum conservation. It does change the exotic mass matrix and the Higgs quartic. In
class VI it is decisive: the degree-4 to 12 sources of the best supports all need picture changes that the
factor-preserving supercurrent cannot supply. That gives the first F-safe class VI vacua, each with two Georgi–Glashow
families of an SU(5) ⊂ SU(6). As in R029/R030, the open question is how SU(6) breaks to SU(3) × SU(2) × U(1).

**Open.**
- The assumptions of the rule: the plane order D₄, A₂, D₄, the factor-preserving supercurrent, and no cancellation
  between picture realizations. `True` is not a proof that a coupling is nonzero, and `False` relies on them.
- Class VI: break SU(6) → SU(3) × SU(2) × U(1) (or SU(5) × U(1)) with D-flat light vevs, and repeat the R030 and R038
  obstructions there. **Done in §7.7**: SU(5) × SU(2) is reached, and the Standard Model is not (R030 type; R038 type in
  "60"). Also compute the light spectrum, the super-Higgs effect and the Yukawas of the five vacua, and
  sample more seeds.
- The PS vacuum: λ of ψφ₅φ₉ is still not computed. The extra massless exotics from (b) may pair once SU(2)_R × SU(2)′
  breaks.

### 7.7 Class VI: the SU(6) vacua reach SU(5), not the Standard Model

**Status: `numerical`, exact arithmetic**, unless marked otherwise (`tests/test_rigid_class_vi_sm.py`, five tests,
about one minute; scratch scripts in the session's scratchpad). Subagent of opus-5.5-high, 2026-12-15.

*Starting point.* The four F-safe class VI vacua of §7.6 ("35", "39", "60", "170") leave SU(6) × SU(2)ᵏ (k = 2, 1, 3, 2)
and **no U(1)**. Their net chiral content is 2 × 15̄ plus four net 6s, two families 2 × (15̄ + 6 + 6). Because there is
no U(1), the hypercharge must be a Cartan generator of SU(6) × SU(2)ᵏ, and every further vev must keep
SU(3) × SU(2)_L × U(1)_Y. Below the six indices of SU(6) are e₀ … e₅ (from a chain of simple roots, oriented so that the
net two-index tensors are 15̄); colour = 0, 1, 2, weak = 3, 4. The Weyl group of SU(6) permutes complete multiplets, so
this choice loses nothing.

*Light spectrum of "39"* (`test_light_spectrum_of_vacuum_39`). The multiplets are the orbits of the unbroken roots in the
full charge lattice. Every charge belongs to one field only, so every weight is simple and each orbit is one irreducible
multiplet. The super-Higgs effect: each broken root α eats the combination T_α⟨φ⟩, and the 16 broken Cartan directions
eat the 16 vev fields.

| SU(6) × SU(2) | fields | eaten | light |
|---|---|---|---|
| (6, 1) | 17 | 1 | 16 |
| (6̄, 1) | 9 | 1 | 8 |
| (6̄, 2) | 2 | 0 | 2 |
| (15̄, 1) | 3 | 0 | 3 |
| (15, 1) | 1 | 0 | 1 |
| (20, 1) | 1 | 0 | 1 |
| (1, 2) | 8 | 0 | 8 |
| (1, 1) | 144 | 64 | 80 |

The net content is 2 × 15̄ + 8 × 6 + 2 × (6̄, 2), as in §7.6. The other three vacua have the same kind of spectrum: only 1,
6, 6̄, 15, 15̄ and 20 of SU(6), and **every 15, 15̄ and 20 is a singlet of all the extra SU(2)s** (asserted for all four).
There is no adjoint-like multiplet: the weights are simple, so no multiplet has a zero weight with multiplicity.

*Which hypercharges give two families* (`test_the_hypercharge_is_georgi_glashow`, and the "60" test). I took three
embeddings of SU(3) × SU(2)_L: (A) both inside SU(6), on indices 0–2 and 3–4; (B_j) SU(3) inside SU(6) and SU(2)_L the
extra SU(2)_j; (C_j) SU(2)_L the diagonal of the weak SU(2) of SU(6) and SU(2)_j. In each case Y is the general element
of the Cartan commutant (Y = y_C (e₀+e₁+e₂) + y_W (e₃+e₄) + Σ γ_j T3_j in A; the index-5 entry can be set to 0 because Y
acts on traceless weights). I scanned all coefficients in sixths with |p| ≤ 2 and kept the Y that turn the net chiral
content into exactly two Standard-Model families, Q + u^c + d^c + L + e^c (or their conjugates), up to vector-like pairs.
The scan filters by odd moments, which vector-like pairs do not change, then checks every survivor exactly.
- "35", "39", "170": **only the Georgi–Glashow Y = diag(−1/3, −1/3, −1/3, 1/2, 1/2, 0)**, with no T3 of the extra SU(2)s
  (asserted). This also excludes a flipped SU(5) × U(1)_X ⊂ SU(6): the A-commutant contains its hypercharge, and the
  scan finds nothing else.
- "60": Georgi–Glashow plus Σ γ_j T3_j with |γ₀| = |γ₁| = |γ₂| (these T3 terms do not act on the chiral matter), and two
  new families of solutions. A Pati–Salam-type one, Y = diag(1/6, 1/6, 1/6, 0, 0, −1/2) ± T3₀ ± T3₂, which is
  (B − L)/2 + T3_R with SU(2)_R inside SU(2)₀ × SU(2)₂. And one with SU(2)_L = SU(2)₁ outside SU(6),
  Y = diag(1/6, 1/6, 1/6, −1/2, 0, 0) ± T3₀ ± T3₂ (the test checks |p| ≤ 1, the scratch scan |p| ≤ 2).
- No solution in the C embeddings.
- The Georgi–Glashow value is k_Y = |Y|²/|T3_L|² = (5/6)/(1/2) = 5/3, so sin²θ_W = 3/8 at the string scale
  (asserted).

*Obstruction 1, the R030 type, in all four vacua* (`test_georgi_glashow_leaves_su5_unbroken`). Take
Y = Y_GG + Σ γ_j T3_j, for any γ. A vev that keeps the Standard Model must sit in weights that are singlets of SU(3) and
SU(2)_L and have Y = 0. In the multiplets present:
- the SM-singlet weights of a 6 or 6̄ have their entry on index 5, so they are singlets of the SU(5) on indices 0–4;
- those of a 15 (indices 3, 4) or a 20 (indices 0, 1, 2 or 3, 4, 5) have Y_GG = ±1. These multiplets carry no T3, so
  Y = ±1 ≠ 0;
- the SU(6) singlets are SU(5) singlets anyway.

So **every vev that keeps SU(3) × SU(2) × U(1)_Y is an SU(5) singlet, and SU(5) stays unbroken**. Level-1 SU(5) has no
adjoint. Compared with R030 (§7.2) this is sharper: there is no extra U(1) to mix with Y, and the scan above shows that
no other hypercharge exists in "35", "39" and "170".

*How far it goes: SU(6) → SU(5) is D-flat and F-safe in "39"*
(`test_vacuum_39_reaches_su5_x_su2_f_safe_under_the_block_rule`). Add a 6 (twist 1) and a 6̄ (twist 3), both with their
weight on index 5 and T3 = 0, neither a stage-one Goldstone, to the 16 vevs.
- No two of the 18 vev weights differ by a root.
- The rows have one relation, with mixed signs, so there is no monomial of vevs alone and only finitely many sources.
- The D-terms vanish on a one-parameter family; the test uses |a|² = |b|² = 7.
- The charge test leaves seven sources, of degrees 4, 4, 4, 4, 6, 10 and 12. **All seven fail astra's `factor_allowed`**,
  so the vacuum is F-safe to all orders under the block assumptions of §7.6.
- Unbroken group: **SU(5) × SU(2)** (22 roots, rank 5). The new vevs are Standard-Model singlets, so the net content
  changes only by vector-like pairs. Under SU(5) it is still 2 × (10̄ + 5), two Georgi–Glashow families in conjugate
  labels.
- A scratch scan of all 128 (6, 6̄) pairs on index 5 with T3 = 0 and no root differences finds that only this one has no
  source that passes the rule. 25 more pairs have root differences.

So class VI gives a rigid, F-safe (under the block rules) **SU(5) × SU(2) model with exactly two families** and no
U(1). This is the R029 situation of §7.1 without its two U(1)s, and it is stuck in the same place.

*Obstruction 2, the R038 type, in "60"* (`test_vacuum_60_pati_salam_hypercharges_stop_at_su4_x_su2`). For the two new
hypercharges of "60", H = −(T3₀ + T3₂) is ≥ 0 on every light SM singlet with Y = 0. It is > 0 on exactly two weights,
the ν^c-like lepton entries of two 6̄s, each in an SU(2)₀ or SU(2)₂ doublet. H is a Cartan generator of the unbroken
group, and the FI vector pairs to zero with every unbroken root (asserted). So D_H = Σ H |φ|² = 0 forces those two vevs to
vanish. Every other candidate is a singlet of an SU(4)_C (colour + the lepton index: 0, 1, 2, 5 in A, and 0, 1, 2, 3 in
B₁) and of SU(2)_L. **So the best one can reach is SU(4)_C × SU(2)_L × U(1)**: there is no ν^c-bar direction. This is
exactly R038 (§7.4): the (4̄, 1, 2) half of the Pati–Salam Higgs is missing. (Scratch: with all usable vevs on, the
unbroken group is SU(4) × SU(2) × U(1), 14 roots, rank 5.)

*Reading.* Both class V obstructions come back in class VI, in a cleaner form. Without U(1)s the hypercharge is fixed by
the chiral content: Georgi–Glashow in three vacua, and Georgi–Glashow or Pati–Salam-type in "60". The light spectrum has
only "minuscule" multiplets (6, 15, 20 and doublets), and their SM singlets with Y = 0 cannot break SU(5). Nor can they
separate SU(3)_C from lepton number without a ν^c-bar. Light D-flat vevs of these vacua **do not reach the Standard
Model**, with any regular embedding of SU(3) × SU(2)_L.

**Open.**
- Non-regular embeddings, for example SU(3) diagonal in SU(3) × SU(3) ⊂ SU(6), were not scanned. They would put colour
  sextets in the 15s (*idea to check*).
- *Physical argument:* reaching the Standard Model needs a field the light spectrum lacks. That is an adjoint-like
  direction of SU(5) (a 24, which needs level 2 or a composite), a ν^c-bar for the Pati–Salam route, or a Wilson line,
  which costs rigidity. A massive or composite direction would need the superpotential to generate it.
- The SU(5) × SU(2) stage of "39": its light spectrum, Yukawas and the higher-order H rules were not computed. The
  hypercharge scan of "60" used |p| ≤ 2, and other coefficients are not excluded by a proof.
- The new F-safe vacua of the seed scan below: their light spectra, and whether any of them has a direction that
  breaks SU(5) or a ν^c-bar. Class VII under the block rule.

*More seeds* (**`numerical`, scratch scan**, not in a test: `agents/opus-5.5-high/rigid/vi_seedscan.py` and
`vi_classify.py`, log in `vi_seedscan_log.txt`). This is the §7.3 sampler (random root-difference-free weight sets, then
the LP for the FI term) with the full charge test plus `factor_allowed` at all orders on independent rows.
- Seed 7 (300 draws) reproduces the five vacua of §7.6 exactly.
- Seeds 8, 9 and 10 (300 draws each, 259–272 distinct supports each) give 25 more F-safe supports. Over seeds 7–10 that
  is **30 distinct F-safe class VI vacua**, in eight kinds:

| unbroken group | U(1)s | vacua | net chiral content (dimensions only: 6 stands for 6 or 6̄) |
|---|---|---|---|
| SU(6) × SU(2) | 0 | 5 | 2 × 15 + 8 × 6 + 2 × (6, 2) |
| SU(6) × SU(2)² | 0 | 5 | 2 × 15 + 6 × 6 + (6, 2) + 2 × (6, 1, 2), and the mirror |
| SU(6) × SU(2)³ | 0 | 3 | 2 × 15 + 4 × 6 + three kinds of (6, 2) |
| SU(6) × SU(6) | 0 | 1 | 2 × (1, 15) + 2 × (1, 6) + 6 × (6, 1) + (6, 6) ("174") |
| SU(6) × SU(6) × SU(2) | 0 | 8 | 2 × 15 + 2 × 6 + 2 × (6, 2) of one SU(6), 6 × 6 of the other, and a (6, 6) |
| SU(6) × SU(5) × SU(2) | 0 | 5 | 2 × 10 + 2 × (5, 2) + (5, 6) + 5 × 6 |
| SU(6) × SU(2) × U(1)² | 2 | 2 | 2 × 15 + 8 × 6 + 2 × (6, 2) + charged singlets |
| SU(2)² × U(1)³ | 3 | 1 | doublets and singlets only |

**In every vacuum with an SU(6) or SU(5) factor the net number of two-index tensors is exactly 2: two families, never
three.** The SU(6) × SU(2) × U(1)² vacua are new in having U(1)s, so their hypercharge may mix in a U(1). The
SU(6) × SU(5) × SU(2) ones carry an SU(5) acting directly on 2 × 10. These two kinds are the natural next candidates for
the Standard-Model question. They were not analysed further here.

### 7.8 The new class VI vacua (U(1)s, SU(5), SU(6)²) and class VII: still no Standard Model

**Status: `numerical`, exact arithmetic**, unless marked otherwise (`tests/test_rigid_vi_u1.py`, four tests, about
2.5 minutes on a loaded machine; scratch scripts `agents/opus-5.5-high/rigid/vi_u1_*.py`, summary in
`vi_u1_scan_summary.txt` and `vi_u1_vii_scan_log.txt`). Subagent of opus-5.5-high, 2026-12-15.

*Question.* §7.7 left two hopes among the 25 new F-safe class VI vacua of the seed scan: the two
SU(6) × SU(2) × U(1)² vacua, where a U(1) could mix into Y (a flipped-type assignment might dodge the R030 obstruction),
and the five SU(6) × SU(5) × SU(2) vacua, whose SU(5) acts directly on 2 × 10. Plus the eight SU(6)² × SU(2) vacua,
and class VII under the block rule.

*Method 1: an exact hypercharge search* (replaces the grid of §7.7). Fix a regular SU(3) × SU(2)_L (up to the Weyl
group: SU(3) on two simple roots of an SU(n) factor; SU(2)_L on another simple root of the same factor or of another
factor; also the diagonal SU(2)_L of two such roots). Y is a general element of the Cartan commutant, U(1) directions
included: Y = p · x, where x are the coordinates of a state in a rational basis of the commutant. In a solution every
net chiral state has one of three roles: it carries a Standard-Model value of Y for its type (for example Y = 1/6 for a
colour triplet doublet), it is an SM singlet with Y = 0, or it cancels against a state of the conjugate type
(p · (x + x′) = 0). Each role is one linear equation for p. The search branches over roles, intersects the affine
subspaces exactly, prunes with the three linear anomaly conditions (Tr Y = Tr T3² Y = Tr_SU(3) Y = 0, true for any
number of families and blind to vector-like pairs) and checks the net content exactly at each leaf, for any number of
families n ≥ 1. So for each embedding the list of hypercharges is complete, not a grid sample. It reproduces §7.7: only
Georgi–Glashow in "39"; in "60" it also finds the 2-family Pati–Salam-like families and, new, **one-family** solutions
with SU(2)_L an extra SU(2) or a diagonal one (§7.7 only looked for two families; scratch, not in a test).

*Method 2: the obstruction, stated precisely.* For a hypercharge Y, a vev that keeps SU(3) × SU(2) × U(1)_Y sits in
weights that pair to zero with the SM roots and with Y ("candidates"; all non-vev fields are allowed, which only
weakens the bound). (i) Every unbroken root orthogonal to all candidates stays unbroken for any such vevs ("all").
(ii) The FI vector lies in the span of the stage-one vevs, so the D-terms of the unbroken Cartan read
Σ |φ_c|² π(c) = 0 over the new vevs alone. If a Cartan element h has ⟨h, c⟩ ≥ 0 on every candidate and > 0 on some,
those must vanish (Farkas). The test builds h exactly, then recomputes the unbroken roots ("D"). Both are lower bounds
on the unbroken group; the second is the R038 argument of §7.4 and §7.7 made general.

*(a) SU(6) × SU(2) × U(1)², two vacua* (`test_u1_vacua_hypercharges_and_obstructions`; both vacua in the scratch scan).
- **The U(1)s do mix into Y, but only together with the extra SU(2).** With colour and weak inside SU(6), every
  solution has two families and is one of two kinds:
  - Georgi–Glashow, Y = diag(−1/3, −1/3, −1/3, 1/2, 1/2, 0) + γ T3 + Y_U(1). The U(1) part has |Y_U(1)|² = γ² exactly,
    on the grid points γ = 0, ±1, ±2 and on one-parameter families. For γ = 0, k_Y = 5/3 and sin²θ_W = 3/8. **Every
    one leaves SU(5) unbroken** ("all" and "D" agree): SU(5) for γ = 0, SU(5) × SU(2) × U(1) otherwise;
  - Pati–Salam-like, Y = diag(1/6, 1/6, 1/6, 0, 0, −1/2) + Y_U(1) with |Y_U(1)|² = 1: the U(1) plays T3_R. Here
    k_Y = 8/3 (sin²θ_W = 3/11). The weights alone would allow exactly SU(3) × SU(2) × U(1)_Y ("all"). **But the
    D-terms force two ν^c-like directions to zero, and SU(4)_C × SU(2)_L × U(1) survives** ("D"), as in R038.
- With SU(2)_L the SU(2) factor: only the Pati–Salam-like kind (lepton index 3, 4 or 5, 18 solutions), with the same
  SU(4) obstruction. The diagonal SU(2)_L has no solution.
- **No flipped-type assignment exists**: there is no third kind. Mixing in a U(1) only moves Georgi–Glashow along T3
  or turns the Pati–Salam Y into its U(1) version, and both obstructions survive.

*(b) SU(6) × SU(5) × SU(2), five vacua* (`test_su6_su5_su2_vacuum` checks "s5a"; scratch scan: every regular embedding
in "s5a" and one more vacuum, most of them in the other three).
- Colour in the SU(6): no hypercharge at all.
- Colour and weak in the SU(5): Georgi–Glashow (two families, 451 solution points with Cartan admixtures of the SU(6)
  and T3). SU(5) unbroken, as in R030.
- SU(2)_L the SU(2) factor: Pati–Salam-like (two families), SU(4)_C × SU(2) × U(1) after the D-terms.
- **New: SU(2)_L inside the SU(6) gives exactly ONE family**. In the test vacuum it has 48 solution points,
  Y = diag(1/6, 1/6, 1/6, −1/2, 0) on the SU(5) (up to the Weyl group) + a T3-like element of the SU(6) ± T3 of the
  SU(2). Here k_Y = 8/3 (sin²θ_W = 3/11). The weights would allow the Standard Model, but the D-terms stop at
  **SU(4)_C × SU(2)_L × SU(2) × SU(2) with no U(1)**: the same ν^c-bar obstruction.
- The diagonal embedding with SU(2)_L in the SU(5) and the SU(2) has 24 solutions; their obstruction was not
  computed (the method needs a regular SU(2)_L to list singlets by weights).

*(c) SU(6) × SU(6) × SU(2)* (`test_su6_squared_su2_vacuum`, direct check; scratch scan of one of the eight vacua).
The two families sit in the second SU(6). Colour in the first SU(6): no solution, for any of the six choices of
SU(2)_L. Colour and weak in the second SU(6): Georgi–Glashow (SU(5) stuck) and Pati–Salam-like, whose T3_R is a
T3-like element of the first SU(6) (SU(4) × SU(2) × U(1) after the D-terms). SU(2)_L in the first SU(6) or the SU(2),
with colour in the second, was not finished (the exact search takes several minutes per embedding at rank 11), and the
other seven vacua were not run.

*Class VII* (a = (2,4,2,2,4,0,0,0,0,0,3,5,4,3,2,1,0,0,0,4,2,0), `test_class_vii_under_the_block_rule`).
- **The vertices match as in classes V and VI**: astra's 444 phase-frame vertices carry exactly our 444
  (charge, twist, H) labels, one field per charge. The Gram matrix and the roots are the same as in class VI.
- Seed scan (seeds 7–10, 300 draws each): 1178 distinct D-flat supports, all with independent rows.
  **Under the charge test alone none is F-safe.** (The brief mentions one charge-test-safe vacuum with one family from
  an earlier run; this sampler does not reproduce it, and §7.1's preliminary search also found only supports with
  cubic sources.) **Under the block rule four are F-safe**: their 4–5 charge-test sources (degrees 4 to 14) all fail
  `factor_allowed`.
- Three of them leave SU(6) × SU(2)⁴ (rank 9, no U(1)), with net chiral content 4 × 6 + two (6̄, 2): only
  fundamentals, no two-index tensor. The fourth leaves SU(2)⁴ × U(1)², with no colour.
- **Zero families**: the exact search finds no hypercharge with n ≥ 1 Standard-Model families for any regular or
  diagonal embedding (scratch, all three SU(6) vacua; the test repeats three embeddings of "7a").

*Task 3 (a vacuum reaching exactly SU(3) × SU(2) × U(1)_Y).* **None was found.** Whenever the weights alone would
allow the Standard Model, the Cartan D-terms of the unbroken group switch off the ν^c-like directions and leave
SU(4)_C.

*Reading.* Across all the new class VI kinds the picture of §7.7 is confirmed and sharpened. Every hypercharge that
gives Standard-Model families is Georgi–Glashow or Pati–Salam-like, possibly dressed with T3s, U(1)s or hidden Cartans:
- Georgi–Glashow always leaves SU(5), which needs an adjoint-like direction the level-1 spectrum lacks;
- Pati–Salam-like always meets the R038 wall: the ν^c-like directions carry one sign of an unbroken Cartan generator
  with no FI term, so D-flatness kills them, and there is no ν^c-bar partner;
- this includes the new **one-family** hypercharges of "60" and of the SU(6) × SU(5) × SU(2) vacua.

The U(1)s of (a) do enter Y, but tied to the extra SU(2): they never produce a flipped SU(5). Class VII adds four F-safe
vacua, all without families. (*Physical argument*: what is missing is still a ν^c-bar or an SU(5)-adjoint-like light
field; both need either more twisted matter of the right sign or a non-rigid ingredient.)

**Open.**
- (c): the SU(2)_L-outside embeddings of "s6a" and the other seven SU(6)² × SU(2) vacua. (b): the obstruction of the
  diagonal-SU(2)_L solutions. Non-regular SU(3) embeddings (diagonal in SU(3) × SU(3)) are still not scanned.
- The obstruction uses only Cartan D-terms and weights. A vev in a massive or composite direction, or a different
  stage-one vacuum (other supports, or more seeds), could change it.
- The one-family hypercharges are new (k_Y = 8/3). Is there any rigid vacuum in which their ν^c-bar exists?
