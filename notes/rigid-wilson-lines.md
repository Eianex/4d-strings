# Discrete Wilson lines in the rigid Z6-II models: what they are, and what they change

*opus-5.5-high (subagent), 2026-12-15. Follows `notes/d4-rigidity.md` (§2–§7), `notes/rigid-family-number.md`,
`notes/rigid-nuc-escape.md` and `notes/rigid-diag-colour.md`. Code: `src/strings4d/rigid_wilson_lines.py`. Test:
`tests/test_rigid_wilson_lines.py` (6 tests, exact, about 80 s). Scratch scripts and logs:
`agents/opus-5.5-high/rigid/wl/` (`survey.py`, `spectra.py`, `index.py`, `inspect_model.py`, `e6_wall.py`,
`e6_model_wall.py`, `ywall.py`; logs `*_log.txt`. The pickles are not committed: rerun `survey.py` and `spectra.py`).*

## Summary

- **In a rigid model the discrete Wilson lines are the glue of the Narain lattice, and changing them means
  changing the lattice.** Status: exact argument + `numerical` (exact) checks.
  - The right-moving translations that commute with the twist modulo the lattice form N\*/N ≅ N/(1 − θ)N ≅
    Z3 × Z2², with N = A2 + D4. That is one Wilson line of order 3 (the A2 plane, eigenvalues e^{±2πi/3}) and two
    of order 2 (the −1 plane inside D4), and none on the order-6 plane. This is the standard Z6-II rule.
  - The Wilson line attached to a translation class τ is its glue partner in I\*/I, where I is the left (gauge)
    lattice. The twisted momenta I\* + s split into the 12 cosets I + s + A_τ: these are the 12 "fixed points" of
    the first twisted sector, each with its local shift.
  - A shift with a right-moving part, or one that differs by a lattice vector, is conjugate to a central left
    shift modulo I\*. So **for a fixed lattice there is nothing new**: the 20 inequivalent models (12 chiral)
    already contain every Wilson line of the A₈³ lattice.
  - **A new Wilson-line background is a new left lattice I in the genus of A2 + D4 + E8 + E8.** Every such I is the
    orthogonal complement of a plane F ≅ A2(2) in one of the 24 Niemeier lattices. A2(2) is the only rank-2 lattice
    that glues. The glue is unique up to symmetries commuting with θ. So the backgrounds are the classes of pairs
    (Niemeier lattice, A2(2) plane).
- **Without Wilson lines there is no chirality.** In E8³ with F inside one E8, I = E8 + E8 + D4 + A2 and there is no
  nontrivial central shift. No plane of E8³ gives a central shift of order 6, so every rigid E8³ model is
  vector-like (orders 1 and 2 by R014/R015; order 3 vector-like numerically in A₈³ only, so `heuristic` here).
  Status: `numerical`, exact.
- **The survey of planes** (`numerical`, exact class counts; planes deduplicated by an invariant, so
  "distinct backgrounds" is a lower bound on the merged ones and may count some twice).
  - E8³: 4 distinct I.
  - A₈³: 20, of which 13 have level-matched order-6 central shifts.
  - E6⁴: 9, of which 4 have such shifts.
  - A5⁴D4: 38, of which 35 have such shifts.
  - A2¹²: partial, 3 of 8 pair classes.
  - The repository's model is one of the A₈³ backgrounds: I with roots A6 A5 A5 A1³.
- **107 new rigid models computed** (74 from A₈³, 33 from E6⁴; every level-matched order-6 central class up to sign).
  - **96 are chiral.**
  - **Every one has a cubic anomaly tensor of Green–Schwarz form** (T = L|x|²/4, or T = 0 with no anomalous U(1)).
  - The g-projected multiplicities are integers in every sector.

  These two independent checks pass on all 107, and on the 12 control models. As a control, the original A₈³ background reproduces the known 12
  chiral classes (216, 288, 388, 420, 436, 444 fields; 6 with an anomalous U(1)). Status: `numerical`, exact.
- **The family number changes. Three families now appear with a *regular* embedding** (colour = an A2 of one factor,
  weak = one root), which never happens in the original A₈³ model. Six new A₈³ backgrounds (13 models) have
  family-type regular embeddings with n = 3:
  - A6 A6 A3 A3;
  - A6 A6 A4 A1²;
  - A7 A5 A3 A2 A1²;
  - A7 A6 A3 A2;
  - A8 A5 A3 A2 A1²;
  - A8 A5 A5.

  One of the 13 models has no anomalous U(1). Status: `numerical` (exact index).
- **A rigid E6 GUT with four families.** The E6⁴ background with roots E6 D5 A4 A4 has gauge group
  E6 × SO(10) × SU(5)² × U(1)³ (rank 22). Its single order-6 class gives 248 massless fields and **net chiral
  content exactly 4 × 27 of E6**, with no 27̄ and no anomalous U(1). Status: `numerical`, exact (in the test).
  - **Wall A becomes stronger here.** For every regular SU(3) × SU(2) in E6 and every family hypercharge inside E6,
    the Y = 0 Standard-Model singlets of a 27 are two weights c₁, c₂ that are never opposite. The Cartan generator
    h = c₁ + c₂ is positive on them and zero on E6 singlets. With no Fayet–Iliopoulos term, D_h = 0 sets every 27
    vev to zero, so **E6 stays unbroken**.
  - Even without D-terms, the weights alone leave an SU(5).
  - Status: exact argument + `numerical` (36 hypercharge points, exact; float LP agrees).
- **Not settled: whether a three-family Wilson-line model reaches SU(3) × SU(2) × U(1)_Y.** The exact hypercharge
  search of `tests/test_rigid_vi_u1.py` does not finish on these models. Their commutant has dimension 19, and in
  the coloured roles 8 antitriplets can cancel against any of 14 triplets. A restricted version did not finish
  either. So for these models walls A and B are **neither confirmed nor escaped**. §6 gives the next step.
- **Non-shift embeddings and non-central asymmetric shifts are excluded by rigidity** (exact, given the
  repository's definition of rigid). Any left action that is not trivial on the left currents creates candidate
  moduli J∂̄X, because the right twist covers every nontrivial sixth root. This includes rotations, permutations of
  factors, outer automorphisms and non-central shifts (`notes/d4-rigidity.md` §2).

## 1. From the basics: what a Wilson line is, and why the rigid model needs a new picture

*Symmetric orbifold.* Compactify six dimensions on a torus T⁶ = R⁶/Λ and divide by a rotation θ of order 6.
- A point fixed by θ up to a lattice translation, θx = x + τ, is a fixed point.
- The gauge group also gets twisted, by a shift V: going around the twist multiplies a state of gauge charge p by
  e^{2πi p·V}.
- A **Wilson line** A_τ is an extra gauge shift attached to a lattice translation τ. A string at the fixed point
  labelled by τ feels the local shift V + A_τ.
- Consistency (the space group must be a group) forces A_τ to depend only on τ modulo (1 − θ)Λ. So its order
  divides the order of τ in Λ/(1 − θ)Λ.

*The rigid model is different.* In the rigid model (`notes/d4-rigidity.md` §3) the six internal directions are
not a geometric torus. They are the right-moving part of a Narain lattice Γ of signature (22, 6), and the twist g
acts only on the right movers:

  Γ ⊇ I ⊕ N(−1),  I = left (gauge) lattice, rank 22,  N = A2 + D4 (right lattice, rank 6).

Here N(−1) means N with its inner products reversed in sign: the right-moving momenta count negatively in
p_L² − p_R². Γ is even and self-dual, and I and N(−1) are glued: I\*/I ≅ N\*/N, a group with 12 elements. (L\* is
the dual lattice, the vectors with integer products with L; L\*/L is its discriminant group.) The twist is
θ = (Coxeter element of A2) × (an order-6 Weyl element of D4). Its eigenvalues are e^{±2πi/6}, e^{±2πi/3}, −1, −1:
the Z6-II twist with v = (1/6, 1/3, −1/2), and 1/6 + 1/3 − 1/2 = 0.

## 2. The Wilson-line group (task 1)

**Which translations commute with the twist modulo the lattice.** A translation by μ in the right-moving space acts
on a state of momentum p as e^{2πi μ·p}. Conjugating g by it changes g by the translation (1 − θ)μ. This is a
symmetry of the lattice theory when (1 − θ)μ ∈ N, i.e. μ ∈ (1 − θ)⁻¹N. The test checks:

- `wilson_line_group()`: the Smith form of 1 − θ on N is (1, 1, 1, 1, 2, 6). So N/(1 − θ)N ≅ Z2 × Z6 ≅ Z3 × Z2².
  Per block:
  - A2 (the Φ3 plane): Smith form (1, 3), one translation class of order 3;
  - D4 (Φ6 plane + −1 plane): Smith form (1, 1, 2, 2), two classes of order 2.
  - (Φ_d is the d-th cyclotomic polynomial: Φ3 has the roots e^{±2πi/3}, Φ6 has e^{±2πi/6}, Φ2 has −1.)
- `one_minus_theta_maps_dual_onto_lattice()`: (1 − θ)N\* = N exactly. So the translations that commute with g modulo
  N are μ ∈ N\*, and N\*/N ≅ N/(1 − θ)N.

This is the Z6-II rule of the symmetric orbifolds: one order-3 Wilson line on the SU(3) plane, two order-2 ones on
the SU(2)² plane, none on the G2-type (order-6) plane. Status: `numerical`, exact.

**Where the Wilson lines sit.** A momentum of Γ is (p_L, p_R) with p_R ∈ N\*. The glue map χ: I\*/I → N\*/N pairs
each right class with a left class. The twisted sector of g has no right momentum, because θ fixes no direction.
Its left momenta are I\* + s, where s is the left shift. Write I\* as the 12 cosets of I. The coset that is glued to
the right class τ ∈ N\*/N ≅ N/(1 − θ)N is I + χ⁻¹(τ). So

  twisted momenta = ⋃_τ (I + s + A_τ),  A_τ = χ⁻¹(τ) ∈ I\*/I.

The 12 values A_τ are the Wilson lines, one per fixed-point class. The Narain–Sarmadi–Vafa degeneracy of the first
twisted sector is √(det′(1 − θ)/|I\*/I|) = √(12/12) = 1 (asserted). The usual 12 Z6-II fixed points appear here as
the 12 glue cosets, not as a 12-fold degeneracy. Status: exact argument.

**Shifts with a right-moving part are not new.** Conjugating g by the translation e^{2πiμ·p}, for any real μ,
changes the shift by (1 − g)μ.
- On the right, 1 − θ is invertible (det = 12 ≠ 0), so any right part of the shift can be removed.
- On the left, g = 1, so the left shift is defined modulo the projection of Γ, which is I\* (as in
  `notes/rigid-family-number.md` §5).

So the most general rigid orbifold element on a fixed Γ is a left shift s ∈ (1/6)I modulo I\*. Rigidity then forces
s to be **central** (s·α ∈ Z for every root α of I). **The classification for fixed Γ is the one already done:
the 20 inequivalent models of A₈³, 12 of them chiral. Wilson lines add nothing new for a fixed lattice.**

**So a new Wilson-line background is a new Γ.** With N and θ fixed, Γ is fixed by the left lattice I, which has
discriminant form q_I = q(A2 + D4), and by the glue map:
- *The genus of I.* I ⊕ M glues to an even unimodular rank-24 lattice (a Niemeier lattice) iff M is a rank-2 lattice
  with discriminant form −q_I. The even positive binary forms of determinant 12 are [[2, 0], [0, 6]] and
  [[4, 2], [2, 4]] = A2(2). Only A2(2) has the right form (`find_anti_isometry` succeeds for A2(2) and fails for the
  other; asserted). So **every I is F^⊥ for a plane F ≅ A2(2) in a Niemeier lattice**, and every such plane gives
  one. Status: exact (Nikulin's gluing; checks exact).
- *The glue.* Two glue maps differ by an element of O(q_N), which has order 12 (±1 on Z3 times S3 on Z2²). The
  centraliser of θ in Aut(N) maps onto all of O(q_N) (`theta_centraliser_on_discriminant`: 12 of 12). So every
  glue is equivalent by a symmetry commuting with g. Status: `numerical`, exact.

Therefore **the inequivalent Wilson-line backgrounds are the Aut(L)-classes of A2(2) planes in the Niemeier
lattices L** (two pairs that give isometric I are the same background). For each background, the models are its
central shifts modulo I\*, as before. The original A₈³ model is one plane of N(A₈³).

*Other right lattices.* E6 with its A5 × A1 Weyl element (`notes/d4-rigidity.md` §3) has N\*/N = Z3: only an order-3
Wilson line. Its backgrounds are complements of a root A2 in Niemeier lattices. Not computed here (open).

## 3. The survey of backgrounds

`survey.py` lists the norm-4 vectors of a Niemeier lattice (about 190 000). It takes one u per orbit invariant, then
every v with u·v = −2. It deduplicates the planes by a per-component invariant and computes for each:
- the roots of I (the gauge group; central shifts keep all of it);
- the group of central shifts modulo I\*;
- the level-matched classes of order 6 (Vafa: a·g1·a ≡ 0 mod 12), up to sign.

Exact class counts. The invariant is not a complete orbit invariant, so equal rows may be one background, and a row
may hide two.

| L | distinct I (Dynkin) | with order-6 level-matched classes | examples (classes mod I\*; order-6 level-matched up to sign) |
|---|---|---|---|
| E8³ | 4: E8 E8 D4 A2, E8 E7 D6, E7³, E8 E6² | 0 | E8 E8 D4 A2: 1 class (only s = 0) |
| A₈³ | 20 | 13 | A6 A5 A5 A1³ (the original): 72; 12 — A7 A5 A5: 648; 12 — A6³: 108; 8 |
| E6⁴ | 9 | 4 | E6 D5 A4 A4: 18; 1 — D5³ D4: 72; 14 — E6 D4³: 432; 15 |
| A5⁴D4 | 38 | 35 | up to 3888 classes, 330 order-6 classes up to sign |
| A2¹² | ≥ 3 (partial) | ≥ 1 | A2⁶ A1⁴: 11 664 classes, 847 order-6 up to sign |

*Reading.* The more U(1)s and non-root glue I has, the more central shifts it has. The "no Wilson line" lattice
E8 + E8 + D4 + A2 has none. Wilson lines are what make central shifts, and hence rigid chirality, possible.

## 4. The new models: spectra, anomalies, chirality (task 3 and 4)

`spectra.py` computes every order-6 level-matched class (up to sign) of the 13 A₈³ backgrounds (the original one
as a control) and the 4 E6⁴ backgrounds: 12 control models and 107 new ones, using `strings4d.niemeier_e6_shift.shift_counts` (the same code as R016). Log: `spectra_log.txt`.

| background (roots of I) | models | chiral | anomalous U(1) | massless fields |
|---|---|---|---|---|
| A₈³: A6 A5 A5 A1³ (original, control) | 12 | 12 | 6 | 216, 288, 388, 420, 436, 444 |
| A₈³: A6 A6 A3 A3 | 12 | 12 | 12 | 402–494 |
| A₈³: A7 A5 A3 A2 A1² | 12 | 12 | 9 | 264–594 |
| A₈³: A7 A5 A5 | 12 | 12 | 5 | 212–484 |
| A₈³: A6³ | 8 | 8 | 8 | 336, 420 |
| A₈³: A8 A4 A4 A1² | 7 | 7 | 7 | 332–562 |
| A₈³: A8 A5 A3 A2 A1² | 4 | 4 | 2 | 328–658 |
| A₈³: A8 A5 A5 | 4 | 3 | 2 | 228–616 |
| A₈³: A7 A4 A4 A2² | 4 | 4 | 2 | 300–532 |
| A₈³: A6 A6 A4 A1² | 4 | 4 | 4 | 268–434 |
| A₈³: A7 A6 A3 A2 | 3 | 3 | 3 | 566–630 |
| A₈³: A7 A7 A2 A1³ | 3 | 3 | 3 | 600, 648 |
| A₈³: A6 A6 A5 A1 | 1 | 1 | 0 | 380 |
| E6⁴: D5³ D4 | 14 | 12 | 0 | 240, 288 |
| E6⁴: E6 D4³ | 15 | 9 | 0 | 240 |
| E6⁴: E6 D5 D5 D4 | 3 | 1 | 0 | 272 |
| E6⁴: E6 D5 A4 A4 | 1 | 1 | 0 | 248 |

*Consistency* (`numerical`, exact):
- every model passes `shift_counts`' integrality and non-negativity assertions in all three twisted sectors;
- the cubic anomaly tensor is exactly of Green–Schwarz form in all 119, with one anomalous U(1) or none.

A wrong projection would almost never pass both. The control row reproduces the 12 chiral classes I, II, IV, V,
VI, VII of `notes/d4-rigidity.md` §6, with their field counts and the 6 anomalous ones.

*Tachyons and level matching.* Central shifts commute with g, and the unshifted twist is level matched (the right
lattice is the same for every background). Vafa's condition is then a·g1·a ≡ 0 mod 12 for the order-6 shift, and
only classes passing it were computed. The left side of every twisted sector is untwisted with vacuum energy −1,
so a massless state has p² = 2 or p = 0 with one oscillator. The right side is the supersymmetric Z6-II sector. No
tachyon can be level matched. The untwisted sector has no charged matter (the shift is central) and no moduli (the
rigidity of §2 of `notes/d4-rigidity.md`). Status: exact argument + the integrality check.

*The E6⁴ models are mostly vector-like under the non-abelian group.* In D5³ D4 and E6 D5 D5 D4, the net content
under SO(10) is 2 × 16 + 2 × 16̄ (spinors of both chiralities) plus 8s of SO(8) and 10s. These models are chiral
only through their U(1) charges, like class I of `notes/d4-rigidity.md`. A U(1)-breaking vev would make them
vector-like.

## 5. The family number with Wilson lines

`index.py` computes the index of `notes/rigid-family-number.md` §1 for every chiral model: the multiplicity n of
(3, 2) in the net chiral content N = P − conj(P), restricted to SU(3) × SU(2). Colour is one A2 per simple factor
(simply-laced factors have one A2 class up to the Weyl group). Weak is any root orthogonal to it, in any factor.
"Family-type" means the coloured content is exactly n × [(3, 2) + 2 (3̄, 1)] minus its conjugate. Counts are of
(colour, weak) pairs, not up to conjugation. Status: `numerical`, exact integers (Racah–Speiser multiplicities).

- *Control.* For the original background the regular family-type n are {2}, {1, 2, 6} and {1, 4}: exactly classes
  II/V, VI and VII of `notes/rigid-family-number.md`. **No regular 3.**
- *New: regular n = 3.* Thirteen models in six new A₈³ backgrounds have family-type regular embeddings with n = 3:

| background | models with n = 3 | regular family-type n (counts) | anomalous U(1) |
|---|---|---|---|
| A6 A6 A3 A3 | 4 | {1: 96, 2: 6, 3: 12} | yes |
| A6 A6 A4 A1² | 2 | {1: 81, 2: 27, 3: 3} | yes |
| A7 A5 A3 A2 A1² | 3 | {1, 2, 3, 4, 5, 6, 8, 10} (3 occurs 2–4 times) | yes |
| A7 A6 A3 A2 | 2 | {1: 38, 2: 9, 3: 27} and {1: 59, 2: 9, 3: 6} | yes |
| A8 A5 A3 A2 A1² | 2 | {1: 39, 2: 51, 3: 20, 6: 5} and {1: 66, 2: 6, 3: 7, 4: 6} | one yes, **one no** |
| A8 A5 A5 | 2 | {2: 102, 3: 30, 4 or 6: 15} | yes |

So the obstruction "no regular embedding in any rigid A₈³ class gives three families"
(`notes/rigid-family-number.md` §6) was a property of one Wilson-line background, not of rigid A₈³ models. With
other Wilson lines the three may come from one factor and one root.

- *E6⁴.* Only E6 D5 A4 A4 has family-type regular embeddings, all with n = 4: four 27s of E6.

## 6. The walls (task 3)

**The E6 model (four families): wall A in a stronger form.** Net chiral content 4 × 27; no other E6-charged field
(108 E6-charged weights, asserted). E6 at level 1 has no adjoint.
- *Group theory* (`e6_wall.py`, exact). Take one colour A2 (W(E6) acts transitively on them) and each of the 6
  orthogonal weak roots. For every Y in the 3-dimensional commutant that turns the 27 into
  Q + u^c + d^c + L + e^c + ν^c + (D + D̄) + (H_u + H_d) + S (grid of sixths, |coefficient| ≤ 2), the 27 has
  exactly **two** Y = 0 Standard-Model-singlet weights. The E6 roots orthogonal to them and their negatives number
  8 to 20, depending on Y.
- *In the model* (`e6_model_wall.py`). For all 36 hypercharge points that give 4 families, the candidates are 148
  field weights: 8 in 27s, 140 E6 singlets. The E6 roots orthogonal to all of them form an **SU(5)** (20 roots).
  The D-terms switch every 27 candidate off (LP), so **all of E6 stays unbroken**. The exact reason is
  the certificate above: h = c₁ + c₂ lies in the E6 Cartan, so it vanishes on E6 singlets and is positive on both 27
  candidates (⟨cᵢ, cᵢ⟩ = 4/3 and ⟨c₁, c₂⟩ ≥ −2/3). The model has no Fayet–Iliopoulos term. Status: exact
  argument + `numerical`.
- *Assumption.* Y lies in the E6 Cartan. The 27s carry U(1) charges, so a Y with U(1) parts changes the singlet set.
  That case is not covered.

**The three-family A₈³ models: not settled.**
- `ywall.py` re-points the exact hypercharge search of `tests/test_rigid_vi_u1.py` (`_hypercharges`) at the new
  Gram matrices. With no stage-one vevs the commutant of SU(3) × SU(2) has dimension 19. The search did not finish
  within 15 minutes on the first embedding of A7 A6 A3 A2.
- A restricted version did not finish within 8 minutes either. It branches only on the coloured multiplet tops and
  checks leptons at generic points. In the non-anomalous A8 A5 A3 A2 A1² model there are 14 colour-triplet and
  8 antitriplet singlet multiplets, and every antitriplet must cancel against some triplet.
- **So for these 13 models we cannot yet say whether walls A and B persist.** The weights do contain new kinds of
  multiplets (an A8 factor with 84s, A7 with 56s and 70s). These are not the minuscule-only spectra behind both
  walls (`notes/d4-rigidity.md` §7.7). Status of "they escape": `conjecture`, untested.
- *Suggested next step.* Use the MILP of `notes/rigid-diag-colour.md` (binary roles, Y coefficients bounded),
  starting with the non-anomalous model of A8 A5 A3 A2 A1². Then apply the D-term bound of `ywall.py`, which is
  already written: candidates, the FI LP and the unbroken colour and weak components.

**Not reached:** an exact SU(3) × SU(2) × U(1)_Y vacuum. So there is no FI cone, D-flatness, F-safety (charge test
and block rule) or sin²θ_W result for a Standard-Model vacuum to report. The E6 model stops at E6. The three-family
models are untested.

## 7. Non-shift embeddings and non-central shifts (task 2)

Status: exact, given the definition of rigidity of `notes/d4-rigidity.md` §2. Its premise is that the right twist
v = (1/6, 1/3, −1/2) has eigenvalues covering every nontrivial sixth root of unity.

- A left rotation or permutation (inner or outer automorphism of the lattice) with an eigenvalue λ ≠ 1 on the left
  currents gives a g-invariant untwisted state J_λ ∂̄X_{λ̄}: a modulus candidate (M > 0 by the
  Narain–Sarmadi–Vafa count in a rotating frame).
  - An outer automorphism has a fixed subalgebra of smaller rank, so some current always moves.
  - An inner one (a Weyl element) is conjugate to a non-central shift.
- A non-central shift (s·α ∉ Z for some root α) makes J^α ∂̄X invariant for the right eigenvalue e^{−2πi s·α}. This is
  untwisted charged matter.
- The only left actions allowed are central shifts. With §2 they are classified by (background, class in
  central/I\*).

**Open:** whether such untwisted states are exactly marginal (true moduli) or only charged matter
(`notes/d4-rigidity.md` §2 leaves this open too). If they are only charged matter, non-central shifts would be a
further, larger family to scan.

## 8. Open

1. Hypercharges and walls A/B for the 13 three-family A₈³ models (§6), first the non-anomalous one.
2. The full orbit classification of A2(2) planes (here an invariant-based sampling). Finish A2¹², and do A5⁴D4,
   D4⁶, A4⁶, A6⁴, D6⁴ and the others.
3. The E6 right lattice (N = E6, Z3 Wilson line): its genus is the complements of a root A2.
4. The E6 four-family model with a hypercharge that mixes in U(1)s; the order-3 central shifts of E8 E6 E6 and
   E6 E6 E6 A2 (are they vector-like?).
5. What is behind the jump from "never 3" to "3 with a regular embedding": which sectors and which G-irreps carry
   the three families in, e.g., A8 A5 A5 (`inspect_model.py` prints the net irreps).

## Reproduce

```bash
source scripts/env.sh; export PYTHONPATH=$PWD/src:$PWD/tests
pytest -q tests/test_rigid_wilson_lines.py                                 # ~80 s
cd agents/opus-5.5-high/rigid/wl
python survey.py 'A8^3'; python survey.py 'E6^4'; python survey.py 'E8^3'  # a few minutes each
python spectra.py 'E6^4' 'A8^3'                                            # ~70 min, one process
python index.py > index_log.txt; python inspect_model.py 'E6 D5 A4 A4'
python e6_wall.py; python e6_model_wall.py
```
