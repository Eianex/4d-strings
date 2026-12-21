# The complete census of Wilson-line backgrounds of the rigid Z6-II models

*opus-5.5-high (subagent), 2026-12-15. Follows `notes/rigid-wilson-lines.md` (which this replaces as the list of
backgrounds) and `notes/rigid-family-number.md`. Code: `src/strings4d/niemeier_glue.py` (the 23 Niemeier lattices with
roots, from their glue codes) and `src/strings4d/rigid_lattice_census.py` (exact orbit census, shift orbits, a faster
exact spectrum, family indices, wall flags). Test: `tests/test_rigid_lattice_census.py`. Scratch scripts, logs and the
full per-background table: `agents/opus-5.5-high/rigid/census/` (`census_table.md`). The pickles are not committed.*

## Summary

All statuses are `numerical` (exact integer or rational arithmetic in this repository), except where a line says
otherwise.

- **382 backgrounds, the complete list.** Each background is a plane F ≅ A2(2) in a Niemeier lattice, up to
  automorphisms: 381 in the 23 lattices with roots and 1 in Leech. Every count is certified by the orbit–stabiliser
  identities of §2.3. The old hash survey had 20 for A8³; the exact count is **21**, because the hash merged two
  different "A8 A5²" lattices.
- **Leech gives one background with no gauge group beyond U(1)²².** I has no roots, so SU(3) cannot appear. It has
  1 829 860 966 335 600 level-matched order-6 shift classes, hence at least 16 581 models. None of them can carry
  colour, so no spectra were computed.
- **4411 models.** A model is a level-matched, order-6, central shift up to O(I). The models sit on 229 backgrounds;
  150 backgrounds admit none. Two backgrounds were not run, A2¹² #6 "A2⁶" and A1²⁴ #3 "A1¹²", because they have 15
  and 20 million shift classes. A1¹² cannot carry colour; A2⁶ can, so it is a real gap (open).
- **Every spectrum was computed: 4348 of the 4411 models are chiral.** The Green–Schwarz relation passes in all of
  them (checked exactly on 6 random integer charge directions per model). At least 4102 spectra are different from
  each other. Some O(I)-orbits share one spectrum: this already happens on the original background (§3).
- **1592 models have three families in a regular embedding,** on 93 backgrounds. Regular means colour is an A2 inside
  one simple factor and weak is a root orthogonal to it; three families means the net coloured content is exactly
  3 × [(3, 2) + 2 (3̄, 1)]. Eleven of these models are the known A8³ ones: the 13 earlier models, counted up to sign
  only, are 11 orbits under O(I) on the same 6 backgrounds. **The other 1581, on 87 backgrounds, are new.** Those
  backgrounds lie in A12², A11D7E6, A9²D6, A7²D5², A6⁴, A5⁴D4, D4⁶, A4⁶, A3⁸ and A2¹². With a diagonal weak SU(2)
  instead, 2240 models have three families.
- **107 three-family models have no anomalous U(1)** (106 of them new). By lattice: A4⁶ 29, A3⁸ 28, A2¹² 20,
  A5⁴D4 19, A7²D5² 4, A11D7E6 2, A6⁴ 2, D4⁶ 2, A8³ 1. Seventeen models give exactly 3 for every regular embedding that
  carries families. Five of those have no anomalous U(1), all in A2¹² and A5⁴D4.
- **Wall flags (group theory only, `heuristic` as a vacuum statement; §6):**
  - **Wall A (SU(5)).** In 198 models a three-family embedding sits in an SU(5) and has fields that could break it:
    Standard-Model singlets charged under the SU(5) and outside it.
  - **Wall B (SU(4)).** In 489 models some SU(4) × SU(2)_R containing the colour has both (4, 1, 2) and (4̄, 1, 2)
    multiplets, which is the partner that wall B lacked.
  - **Both flags off.** 111 models clear both. Without an anomalous U(1) there are 4, of which 3 are new:
    A5⁴D4 #24, A6⁴ #2 and A7²D5² #25.
  - **No such relative.** 806 models have no SU(5) and no SU(4) relative of the three-family embedding at all; all
    293 A2¹² models are among them. For these, walls A and B in their usual form do not arise.
- **Most promising new model: A7²D5² #25** (§7). Gauge group SU(8) × SU(6) × SU(3)² × SU(2)³ × U(1)³, 582 massless
  left-handed fields, no anomalous U(1). Colour and weak sit together in the SU(6). The net coloured content is
  exactly three quark families. In 3 of its 4 three-family embeddings both wall flags are off.
- **A precision bug in a shared routine.** `strings4d.niemeier_e6_shift.shift_counts` searches lattice points in
  floating point with a 1e-9 margin. On some backgrounds it misses vectors and stops with a non-integer count; the
  first case is A11D7E6 #42. The fast spectrum here searches around the fractional part of the centre with a wider
  margin and keeps only exact norms. It agrees with an exact rational enumeration on that model, and with every
  earlier spectrum in a 40-model sample. The shared routine itself is not edited here.

## 1. From the basics: what is being counted

*The setting* (`notes/rigid-wilson-lines.md` §1–2). A rigid model is a heterotic string whose six internal right-moving
directions form the lattice N = A2 + D4, twisted by the Z6-II rotation θ (eigenvalues e^{±2πi/6}, e^{±2πi/3}, −1, −1),
while the 22 left-moving (gauge) directions are only shifted by a vector s. The left lattice I (rank 22) and N are glued
into one even self-dual Narain lattice Γ of signature (22, 6). The glue group I\*/I ≅ N\*/N has 12 elements: these
twelve classes *are* the discrete Wilson lines (one of order 3, two of order 2). So:

- a **background** = a choice of left lattice I with the right discriminant form;
- a **model** = a background plus a shift s (central: s·α is an integer for every root α of I, so that the full
  gauge group of I survives and no moduli appear), of order 6 and level matched, up to symmetries.

*Why Niemeier lattices.* Add a rank-2 lattice F to I so that I + F glues to an even unimodular lattice L of rank 24.
Only F = A2(2) works (Gram matrix [[4, −2], [−2, 4]]: two vectors u, w of norm 4 with u·w = −2). Even unimodular
lattices of rank 24 are the 24 Niemeier lattices (Niemeier 1973; Conway–Sloane, SPLAG ch. 16–18, `literature`): the
Leech lattice and 23 lattices labelled by a root system R of rank 24 (A1²⁴, A2¹², …, D24). So every background is
I = F^⊥ for a plane F ≅ A2(2) inside some Niemeier lattice L.

*When two planes give the same background.* Two planes give isometric I exactly when an automorphism of L maps one
to the other (§2.3). So the backgrounds are the **orbits of A2(2) planes under O(L)**, over the 24 lattices. The old
survey (`notes/rigid-wilson-lines.md` §3) sampled planes and merged them by a hash invariant; here every orbit is
found exactly and the list is proved complete.

## 2. The method and the proof of completeness

### 2.1 The lattices and their symmetry groups

`niemeier_glue.py` builds each lattice with roots as Q(R) plus the glue words of SPLAG Table 16.1, written as minuscule
weights in root coordinates. The test checks for all 23: the Gram matrix is even with determinant 1, the glue code
is self-dual (|C|² = det R), and every nonzero glue word has norm ≥ 4, so there are no roots beyond R. A Niemeier
lattice is fixed by its root system, so these are the right lattices. (The D4⁶ code needed the full hexacode, the
F4-span of the generators.) Status: `numerical`, exact.

The automorphism group is O(L) = W ⋊ G: W is the Weyl group of R and G the subgroup that maps the fundamental
Weyl chamber to itself. G permutes the 24 simple roots, so it acts on root coordinates by permutations.

- For 19 lattices G is found by running over all diagram automorphisms (≤ 46 080 candidates).
- For D4⁶, A3⁸, A2¹² and A1²⁴ the diagram group is too large. G is extracted from the generators PARI's `qfauto`
  (Plesken–Souvignier) gives for O(L): each generator σ is reduced to its chamber part. These permutations are stored
  in `G_GENERATORS`.
- In both cases |G| (Schreier–Sims) equals SPLAG Table 16.1: 1, 1, 6, 2, 2, 2, 2, 2, 6, 4, 2, 48, 4, 24, 12, 8, 24,
  48, 2160, 240, 2688, 190 080, 244 823 040.
- Independent check: Σ_L 1/|O(L)| over the 24 lattices (Leech: |Co0| = 8 315 553 613 086 720 000, confirmed by
  `qfauto`) equals the Siegel mass |B₁₂|/24 · Π_{j<12} |B_{2j}|/(4j) exactly (`test_mass_formula_…`).

### 2.2 Orbits of planes without any hash

Two standard facts make the orbit problem finite and exact (`literature`: Bourbaki, Lie groups ch. V–VI; Steinberg
1964):

1. every vector is W-conjugate to exactly one *dominant* vector (v·αᵢ ≥ 0 for every simple root αᵢ);
2. the vectors of W fixing a vector u form the reflection group W(R_u) of the roots orthogonal to u.

So for dominant u the stabiliser is Stab(u) = W(R_u) ⋊ G_u, and G_u keeps the chamber of R_u that contains the
fundamental one. The algorithm (`plane_census`) is:

1. list the norm-4 vectors (about 190 000), keep the dominant ones (a few hundred), and split them into G-orbits: these
   are the O(L)-orbits of u;
2. for each representative u, keep the w with w·w = 4, u·w = −2 that are dominant for R_u, and split them into
   G_u-orbits (G_u from Schreier generators). These are the O(L)-orbits of ordered pairs (u, w); the stabiliser of the
   pair is W(R_uw) ⋊ G_uw, and R_uw is exactly the root system of I;
3. a plane F has 12 ordered bases (u, w) (the six vectors ±u, ±w, ±(u + w); two partners each). Each basis is brought
   to canonical form (reflect to dominant, move by G, reflect inside R_u, move by G_u), and pair orbits that are bases
   of the same plane are merged. These are the plane orbits.

### 2.3 Why this is the complete list

- **No plane is missed.** Every pair (u, w) is in some pair orbit by construction.
- **No orbit is counted twice.** Orbit–stabiliser gives each pair orbit |W||G| / (|W(R_I)||G_uw|) pairs. The sum over
  pair orbits must equal N2, the number of ordered pairs (counted directly from the vector list). A split orbit would
  make the sum too large. In addition, the u-orbit sizes |W|/|W(R_u)| × |G-orbit| must add up to the number of
  norm-4 vectors. Both identities hold exactly in all 23 lattices (`certified` in `plane_census`).
- **Orbits = backgrounds.** O(F) (order 12) acts on F\*/F through 12 different maps (`test_a2_2_glue_is_unique`), so
  O(F) → O(q_F) is a bijection. Hence the gluing I + F → L is unique up to O(I) × O(F): isometric I give the same
  (L, F) up to isometry, and the stabiliser of F in O(L) is O(I). With `notes/rigid-wilson-lines.md` §2 (the glue to
  N is unique up to the centraliser of θ), a background is exactly an O(L)-orbit of planes. The order of O(I) comes
  out of the census as |W(R_I)| |G_uw| × (number of the 12 bases in the orbit of (u, w)).
- **Leech.** It has no roots, so the method above does not apply. PARI gives |O(Leech)| = |Co0| and, for
  I = F^⊥ of one plane, |O(I)| = 110 361 968 640 = 12 · |U6(2)|. Every minimal vector has exactly 4600 partners with
  u·w = −2 (computed for one; Co0 is transitive on minimal vectors, `literature`), so there are
  196 560 · 4600 / 12 = 75 348 000 planes, and |Co0| / |O(I)| = 75 348 000: **one orbit**. Status: `numerical`
  (PARI, exact integers) + `literature`.

**Which Niemeier lattices admit a plane: all 24.** If r₁, r₂, r₃ are mutually orthogonal roots, then u = r₁ + r₂ and
w = −r₁ + r₃ have norm 4 and u·w = −2; every lattice with roots has such triples (rank 24 root systems). The Leech
lattice has no roots, but its minimal vectors (norm 4) have the inner products 0, ±1, ±2, ±4, and −2 occurs 4600 times
per vector. What the Leech lattice lacks is not a plane but a gauge group: I has no roots, so the gauge group is U(1)²²
(§4).

## 3. Models on each background: central shifts up to symmetry

*Shift classes.* Write the shift as s = a · b₁ / 6, where b₁ is a basis of the θ-invariant lattice and a is a vector
of 22 integers taken mod 6. Shifts that differ by a vector of I\* give the same string, so the classes are taken
modulo I\*. A class is used when it meets three conditions:

- **central:** a · (root charges) ≡ 0 mod 6, so every root of I survives and the gauge group is that of I;
- **order 6:** it is not of order 1, 2 or 3;
- **level matched:** a · g₁ · a ≡ 0 mod 12, where g₁ is the Gram matrix of b₁. This holds for the whole class.

*Equivalence.* Two classes give the same model when a symmetry of I maps one to the other. O(I) is generated by the
permutations in G_uw, together with automorphisms that realise the twelve symmetries of F (§2.3). The Weyl group
W(R_I) acts trivially on central classes, because a reflection changes s by a multiple of a root, and that change is
a vector of I\*. So the models are the orbits of the finite group generated by these maps on the class set
(`shift_orbits`). The size of the class set comes from Smith normal forms (`central_class_count`). Status:
`numerical`, exact.

*Control: the original background.* The repository's original background is A8³ #6, roots A6 A5² A1³. It has 72
central classes. The 24 that are level matched of order 6 fall into **7 orbits**, of sizes 2, 2, 4, 4, 4, 4, 4. The
earlier hash survey listed them as 12 classes up to sign. Their field counts are 216, 420, 388, 436, 288, 444 and 288.
Class V of `notes/rigid-family-number.md` appears as two O(I)-orbits with the same spectrum. So "models" (orbits) is
an upper bound on the number of different spectra, and the fingerprint count below is a lower bound
(`test_original_background_shift_orbits`).

*Spectra.* `spectrum_fast` computes the same quantity as `strings4d.niemeier_e6_shift.shift_counts`: the
left-handed massless twisted and untwisted fields. Each orbifold projection is evaluated with an exact integer
lattice sum and every count is checked to be a non-negative integer. It is checked against the old routine
(`test_fast_spectrum_agrees_with_shift_counts`) and against exact enumeration (`test_twisted_momenta_match_exact_…`).
For each model the pipeline records:

- the number of chiral fields, i.e. the unpaired part of the net content N = P − conj(P);
- the Green–Schwarz relation T(x) = L(x) |x|² / 4, the convention of `strings4d.z6ii_anomaly`, checked exactly on 6
  random integer x;
- whether an anomalous U(1) exists (L ≠ 0);
- the family number of every regular and every diagonal-weak SU(3) × SU(2) embedding.

*Family number.* For an embedding, n is defined when the net coloured content is exactly n × [(3, 2) + 2 (3̄, 1)] up
to overall conjugation, with nothing else coloured left over; multiplicities come from Racah–Speiser. It is computed
for two kinds of embedding:

- **regular:** colour is an A2 inside one simple factor of the gauge group (one choice per factor), and weak is any
  positive root orthogonal to it;
- **diagonal:** weak is the sum of two orthogonal such roots.

The lepton doublets are not counted: SU(2) doublets have no net chirality.

### 3.1 Per lattice

| L | backgrounds | with models | models | distinct spectra (≥) | chiral | 3 fam. regular (backgrounds) | 3 fam. diagonal | 3 fam. regular, no anom. U(1) |
|---|---|---|---|---|---|---|---|---|
| D24 | 2 | 0 | 0 | 0 | 0 | 0 (0) | 0 | 0 |
| D16E8 | 8 | 1 | 1 | 1 | 1 | 0 (0) | 0 | 0 |
| E8^3 | 4 | 0 | 0 | 0 | 0 | 0 (0) | 0 | 0 |
| A24 | 3 | 0 | 0 | 0 | 0 | 0 (0) | 0 | 0 |
| D12^2 | 8 | 1 | 4 | 2 | 4 | 0 (0) | 0 | 0 |
| A17E7 | 13 | 2 | 2 | 2 | 2 | 0 (0) | 0 | 0 |
| D10E7^2 | 19 | 5 | 8 | 8 | 7 | 0 (0) | 0 | 0 |
| A15D9 | 17 | 6 | 8 | 8 | 8 | 0 (0) | 0 | 0 |
| D8^3 | 14 | 4 | 17 | 11 | 15 | 0 (0) | 0 | 0 |
| A12^2 | 11 | 4 | 8 | 8 | 8 | 3 (2) | 3 | 0 |
| A11D7E6 | 45 | 28 | 82 | 81 | 78 | 13 (6) | 17 | 2 |
| E6^4 | 9 | 4 | 8 | 8 | 5 | 0 (0) | 0 | 0 |
| A9^2D6 | 34 | 23 | 91 | 86 | 88 | 16 (8) | 18 | 0 |
| D6^4 | 15 | 9 | 49 | 35 | 45 | 0 (0) | 0 | 0 |
| A8^3 | 21 | 14 | 61 | 60 | 60 | 11 (6) | 21 | 1 |
| A7^2D5^2 | 54 | 41 | 408 | 386 | 398 | 73 (13) | 96 | 4 |
| A6^4 | 19 | 17 | 238 | 229 | 238 | 102 (13) | 153 | 2 |
| A5^4D4 | 39 | 36 | 763 | 732 | 751 | 212 (21) | 310 | 19 |
| D4^6 | 9 | 5 | 119 | 77 | 114 | 9 (2) | 16 | 2 |
| A4^6 | 15 | 14 | 763 | 738 | 762 | 371 (13) | 504 | 29 |
| A3^8 | 13 | 11 | 1269 | 1148 | 1259 | 489 (6) | 729 | 28 |
| A2^12 | 6 | 3 | 490 | 477 | 487 | 293 (3) | 373 | 20 |
| A1^24 | 3 | 1 | 22 | 5 | 18 | 0 (0) | 0 | 0 |
| Leech | 1 | 1 | ≥ 16 581 | not run | – | 0 (0) | 0 | 0 |
| **total** | **382** | **230** | **4411 + Leech** | **4102** | **4348** | **1592 (93)** | **2240** | **107** |

The Green–Schwarz relation holds in all 4411 models. In this table "3 fam. regular" counts models with at least one
regular embedding with n = 3. The full per-background table is in the appendix and in
`agents/opus-5.5-high/rigid/census/census_table.md`.

*Pattern.* Three families need colour inside a factor with room for several (3, 2) multiplets, together with many
inequivalent shifts. They come from the lattices with many small factors: A2¹², A3⁸, A4⁶, A5⁴D4, A6⁴ and A7²D5². In
those lattices almost every model is chiral, and between a fifth (A7²D5²) and three fifths (A2¹²) of the models have a regular
three-family embedding. The lattices with E8,
D16 or D24 give few or no models: their backgrounds have big factors and few central classes.

## 4. The Leech background

I = F^⊥ in the Leech lattice has determinant 12, rank 22 and no roots. Every shift in I\*/6 is therefore central, and
the gauge group is U(1)²². The level-matched classes of order 6 were counted by the Chinese remainder theorem:

- for p = 2, the form a · g · a mod 4 over F₂²² was evaluated by brute force;
- for p = 3, the count over F₃²² was taken from the rank and the radical.

The result is 1 829 860 966 335 600 classes. Since |O(I)| = 110 361 968 640, there are at least 16 581 models
(`agents/opus-5.5-high/rigid/census/leech_shifts.py`). None has a non-abelian gauge group, so this background cannot
give colour: SU(3) needs roots. Status: `numerical` for the count; the bound on the number of models is just
count ÷ |O(I)|.

## 5. The three-family models

Of the 4411 models, 1592 have a regular embedding with n = 3, on 93 backgrounds. Six of these backgrounds and 11 of
the models are the known A8³ ones of `notes/rigid-wilson-lines.md` §6 (13 models there, counted up to sign). The
backgrounds, with the number of models that have n = 3 (and, in brackets, how many of those have no anomalous U(1));
those marked *known* are the six A8³ backgrounds of the earlier survey:

A12^2 #5 A11 A5 A2 A1^2: 2; A12^2 #6 A9 A7 A2 A1^2: 1; A11D7E6 #28 A11 D4 A2^2: 3 (2); A11D7E6 #33 A8 A5 D5 A1: 2; A11D7E6 #37 A9 D5 A4 A1: 1; A11D7E6 #42 A8 D6 A4: 1; A11D7E6 #43 A8 E6 D4: 4; A11D7E6 #44 A9 A5 D4: 2; A9^2D6 #11 A9 A5 A2^2 A1^2: 1; A9^2D6 #15 A6 A5 D5 A2 A1: 2; A9^2D6 #17 A7 A6 D4 A2: 2; A9^2D6 #22 A8 D5 A4 A1^2: 1; A9^2D6 #26 A6^2 D6: 1; A9^2D6 #27 A7 A5 D5 A1: 5; A9^2D6 #31 A8 A5 D4 A1: 3; A9^2D6 #33 A9 A6 A3: 1; A8^3 #5 A8 A5 A3 A2 A1^2: 2 (1) *known*; A8^3 #9 A7 A5 A3 A2 A1^2: 3 *known*; A8^3 #11 A6^2 A3^2: 1 *known*; A8^3 #12 A6^2 A4 A1^2: 1 *known*; A8^3 #15 A7 A6 A3 A2: 2 *known*; A8^3 #17 A8 A5^2: 2 *known*; A7^2D5^2 #25 A7 A5 A2^2 A1^3: 2 (1); A7^2D5^2 #32 A5 D5 A3 A2^2 A1: 7; A7^2D5^2 #34 A5 D5 A4 A3 A1: 6; A7^2D5^2 #36 A5^2 A4 D4: 1; A7^2D5^2 #39 A6 A5 D4 A2 A1: 8; A7^2D5^2 #40 A6 D4 A3^2 A2: 17 (1); A7^2D5^2 #41 A6 D5 A3 A2 A1^2: 5; A7^2D5^2 #44 A7 A4^2 A2 A1: 2; A7^2D5^2 #45 A7 D4 A3 A2^2: 6 (2); A7^2D5^2 #49 D5 A4^2 A3 A1^2: 3; A7^2D5^2 #52 A5^2 D4 A3: 6; A7^2D5^2 #53 A6 A5 A3^2: 2; A7^2D5^2 #54 D5 A4^2 D4: 8; A6^4 #2 A6 A5 A3 A2^2 A1^2: 2 (1); A6^4 #3 A5 A4 A3^2 A2 A1^2: 8; A6^4 #4 A5^3 A2 A1^2: 4; A6^4 #6 A5 A4^2 A2^2 A1: 6; A6^4 #8 A5^2 A3 A2 A1^3: 47; A6^4 #9 A6 A3^3 A1^3: 1; A6^4 #10 A6 A4 A2^3 A1^2: 6 (1); A6^4 #11 A6 A4 A3^2 A2: 1; A6^4 #12 A6 A4^2 A2 A1^2: 1; A6^4 #14 A6^2 A3^2: 1; A6^4 #17 A5 A4^2 A3 A1: 18; A6^4 #18 A5^2 A4 A3: 2; A6^4 #19 A6 A5 A3 A2 A1: 5; A5^4D4 #9 A5^2 A3 A2^2 A1^2: 6; A5^4D4 #15 A4 D4 A3^2 A2^2: 5 (2); A5^4D4 #16 A4^2 A3 A2^3 A1: 7 (2); A5^4D4 #18 A5 A3^2 A2^2 A1^3: 23 (2); A5^4D4 #20 A5 A4 A3^2 A1^3: 6; A5^4D4 #23 A5^2 A2^2 A1^4: 17 (2); A5^4D4 #24 A5^2 D4 A2^2: 13 (2); A5^4D4 #26 A4 D4 A3 A2^2 A1^2: 5 (2); A5^4D4 #27 A4^2 A3^2 A2 A1: 12; A5^4D4 #28 A4^2 A3^2 A2 A1: 3; A5^4D4 #29 A4^2 D4 A3 A1^2: 10; A5^4D4 #30 A4^3 A2 A1^3: 2; A5^4D4 #31 A5 A3^3 A1^3: 8; A5^4D4 #32 A5 A4 A2^3 A1^2: 33 (5); A5^4D4 #33 A5 A4 A3^2 A2: 6; A5^4D4 #34 A5 A4^2 A2 A1^2: 8; A5^4D4 #35 A5 D4 A3 A2^2 A1: 20 (1); A5^4D4 #36 A5^2 A3 A1^4: 12; A5^4D4 #37 A5^3 A2: 3; A5^4D4 #38 D4 A3^3 A2^2: 2; A5^4D4 #39 A5 A3^3 A2: 11 (1); D4^6 #7 D4 A3^3 A2^2: 8 (2); D4^6 #8 D4^2 A2^4: 1; A4^6 #1 A4^2 A3^2 A2 A1^3: 2 (1); A4^6 #2 A3^3 A2^3 A1^3: 13 (3); A4^6 #3 A4^2 A2^4 A1^2: 4 (3); A4^6 #4 A4^3 A2^3: 2 (1); A4^6 #7 A3^4 A2 A1^3: 14; A4^6 #8 A4 A3 A2^4 A1^2: 44 (12); A4^6 #9 A4 A3^2 A2 A1^5: 62 (2); A4^6 #10 A4 A3^3 A2^2: 4; A4^6 #11 A4^2 A3 A2^2 A1^2: 21 (3); A4^6 #12 A3^4 A2^2: 77 (2); A4^6 #13 A4 A3^2 A2^2 A1^2: 69; A4^6 #14 A4^2 A2^2 A1^4: 27 (2); A4^6 #15 A4^2 A3^2 A1^2: 32; A3^8 #7 A3^3 A2^2 A1^4: 23; A3^8 #8 A3 A2^5 A1^3: 171 (11); A3^8 #9 A3^2 A2^2 A1^6: 81 (6); A3^8 #10 A3^3 A2^3 A1: 14 (4); A3^8 #12 A3^2 A2^3 A1^3: 159 (7); A3^8 #13 A3^3 A1^6: 41; A2^12 #3 A2^6 A1^4: 34 (7); A2^12 #4 A2^3 A1^9: 70 (5); A2^12 #5 A2^4 A1^6: 189 (8).

## 6. Walls A and B: group-theory flags for every three-family embedding

Walls A and B are the two obstructions found on the original background (`notes/rigid-wilson-lines.md`, wl-three
work):

- **wall A:** SU(5) cannot be broken to the Standard Model by a light field;
- **wall B:** SU(4) × SU(2)_R lacks the (4̄, 1, 2) partner of (4, 1, 2), so it cannot break along a D-flat direction.

They are *not* settled by this note: the hypercharges and vacua of the 13 known models belong to the wl-three line.
What is done here is a group-theory screening of all 1592 three-family models, over every regular embedding with
n = 3 (`wall_flags`, `walls.py`). The screen uses all massless fields P, not only the net content.

- **A (SU(5)).** The embedding is "in SU(5)" when a root z of I extends the chain colour–weak to an A4. A field is a
  candidate SU(5) breaker when it is a singlet of SU(3) × SU(2), has z-charge ≠ 0 (like e^c) and has charge outside the
  SU(5). Only such a field can be neutral under a hypercharge of the form Y = Y₅ + (U(1) admixture), and so break
  SU(5) to the Standard Model with a vev. When there is none, the wall-A obstruction holds for that embedding. When
  there are some, the escape is only possible: it needs a hypercharge that also gives the families their charges,
  which is not checked here.
- **B (SU(4) × SU(2)_R).** For every SU(4) ⊃ SU(3)_c (a root d extending the colour chain, orthogonal to weak) and
  every SU(2)_R (a root e orthogonal to the SU(4) and to weak), the screen counts the multiplets (4, 1, 2) and
  (4̄, 1, 2) in P. Having both is what wall B lacked.

Results:

- **All 1592 models.** 205 have an SU(5) embedding, 198 of them with candidate breakers. 738 have some (4, 1, 2) or
  (4̄, 1, 2), 489 have both. 111 have both an SU(5) with breakers and a complete pair. 806 have neither an SU(5) nor
  any SU(4) relative: all 293 A2¹² models (only SU(3)s and SU(2)s), 337 of the 489 A3⁸ models, 111 A4⁶ models, and
  65 others.
- **The 107 models without an anomalous U(1).** 66 have no SU(5) or SU(4) relative at all. 29 have a complete
  (4, 1, 2) + (4̄, 1, 2) pair and 6 have an SU(5) with breakers. Both hold in 4:

| L | # | background | shift a | fields | n = 3 embeddings | in SU(5) / with breakers | SU(4) × SU(2)_R with a (4,1,2) or (4̄,1,2) / with both |
|---|---|---|---|---|---|---|---|
| A8³ | 5 | A8 A5 A3 A2 A1² (known) | (0,0,2,2,4,0,0,0,0,0,4,0,3,2,3,0,0,0,0,0,0,0) | 658 | 7 | 3 / 3 | 7 / 7 |
| A5⁴D4 | 24 | A5² D4 A2² | (0,0,0,0,0,0,0,0,0,0,2,4,3,0,3,0,0,0,0,0,0,0) | 654 | 21 | 3 / 3 | 6 / 3 |
| A6⁴ | 2 | A6 A5 A3 A2² A1² | (0,0,0,0,0,0,3,0,3,0,3,0,0,2,4,3,0,0,0,0,0,0) | 618 | 5 | 3 / 3 | 5 / 5 |
| A7²D5² | 25 | A7 A5 A2² A1³ | (0,0,0,0,0,0,0,3,0,0,0,3,3,0,2,0,0,0,0,0,1,0) | 582 | 4 | 3 / 3 | 4 / 4 |

  Two more models without an anomalous U(1) have an SU(5) with breakers but no complete pair: A4⁶ #11 and A5⁴D4 #39.
  The 25 models with only a complete pair are listed in `walls_log.txt`; they lie in A3⁸, A4⁶, A5⁴D4 and A7²D5².

Status: `numerical` for the multiplicities (exact Racah–Speiser), `heuristic` for reading them as escapes from the
walls. No hypercharge, D-flat direction or vacuum is constructed here.

## 7. The most promising new model: A7²D5² #25

Why this one:

- it is new;
- it has no anomalous U(1), so there is no Fayet–Iliopoulos term and the vacuum need not shift;
- its net coloured content is exactly three families;
- colour and weak sit in one simple factor, so a grand-unified reading is possible;
- in 3 of its 4 three-family embeddings both wall flags are off.

Script: `report.py`, output `report_A72D52_25.txt`; `test_best_new_three_family_model_passes_both_wall_flags`.

- **Background.** The Niemeier lattice is A7² D5², with plane u, w as in the test. The roots of I are
  A7 A5 A2² A1³ and the rank is 22, so the gauge group is
  **SU(8) × SU(6) × SU(3) × SU(3) × SU(2)³ × U(1)³**. Because the shift is central, the shift keeps it whole.
  |O(I)| = 66 886 041 600; the background has 216 central classes and 7 models.
- **Shift.** a = (0,0,0,0,0,0,0,3,0,0,0,3,3,0,2,0,0,0,0,0,1,0), s = a · b₁ / 6, level matched, order 6.
- **Spectrum.** There are 582 massless left-handed fields, 382 of them chiral. The Green–Schwarz relation holds and
  no U(1) is anomalous.
- **Families.** The regular embeddings give n = 1 (43 embeddings), 2 (8), 3 (4), 4 (15) and 10 (1). The diagonal-weak
  ones give n = 3 in 600 cases.
- **Standard-Model reading of the first three-family embedding** (colour and weak both inside the SU(6)):

  | SU(3)_c × SU(2)_w | all fields P | sectors (twist label t: number of multiplets) |
  |---|---|---|
  | (3, 2) | 4 | t = 1: 2; t = 3: 2 |
  | (3̄, 2) | 7 | t = 1: 2; t = 2: 3; t = 3: 2 |
  | (3, 1) | 25 | t = 1: 12; t = 2: 3; t = 3: 8; t = 4: 2 |
  | (3̄, 1) | 19 | t = 1: 8; t = 2: 3; t = 3: 8 |
  | (1, 2) | 33 | |
  | (1, 1) | 318 | charged under the hidden SU(8) × SU(3)² × SU(2)³ and the U(1)s |

  - **Net content.** It is 3 × (3̄, 2) + 6 × (3, 1), the conjugate of 3 × [(3, 2) + 2 (3̄, 1)]: exactly three quark
    doublets Q and three pairs u^c, d^c. On top of that come 4 vector-like (3, 2) + (3̄, 2) pairs and 19 vector-like
    (3, 1) + (3̄, 1) pairs.
  - **Doublets.** The 33 (1, 2) contain the lepton and Higgs candidates; their number is not fixed by chirality.
  - **Sectors.** The net doublets all have twist label t = 2: those fields contain 3 (3̄, 2) and no (3, 2), while
    labels t = 1 and t = 3 give (3, 2) and (3̄, 2) in equal numbers (2 + 2 each).
  - **Singlets.** There are 318 SM singlets, and 11 of them are SU(5)-breaking candidates in the sense of §6.
  - **Walls.** An SU(4) × SU(2)_R containing the colour carries 4 (4, 1, 2) + 4 (4̄, 1, 2).

  Status: `numerical`, exact multiplicities. *Not* established: a hypercharge giving the Standard-Model charges, a
  D-flat vacuum that breaks the extra gauge factors, a mass for the vector-like pairs, or proton stability. These are
  the next steps (§8).

*Runner-up, without any SU(5) or SU(4) relative.* A11D7E6 #28 "A11 D4 A2²", shift
a = (0,…,0,3,0,0,3,2,4,2,2,0,…,0), has 528 fields, 480 of them chiral, and no anomalous U(1). Every regular colour ×
weak embedding that gives a family-type content gives **3 (138 embeddings) or 10 (24)**, and nothing else
(`test_new_three_family_model_without_anomalous_u1`). It has no SU(5) around the colour, and its SU(4)s carry
(4, 1, 2) or (4̄, 1, 2) but never both. In the A2¹² models (only SU(3)s and SU(2)s; 20 without an anomalous U(1),
e.g. #5 with all 8 regular embeddings giving n = 3) the walls do not arise. The Standard-Model gauge group would then
have to come from SU(3) × SU(2) × U(1)s directly.

## 8. Open

1. **The two backgrounds not run.** A2¹² #6 "A2⁶" has 15 116 544 classes and can carry colour. A1²⁴ #3 "A1¹²" has
   20 155 392 classes and cannot. Both need a smarter orbit count, e.g. Burnside with the class-set structure.
2. **Leech.** The models (≥ 16 581) were not enumerated. They have no colour.
3. **Different spectra.** O(I)-orbits are an upper bound on different models and spectrum fingerprints a lower
   bound (4102). Whether two orbits with equal spectra are equivalent string models is not decided.
4. **Hypercharge and vacua** for the 107 non-anomalous three-family models, first the 3 new ones of §6 and
   A11D7E6 #28. This is the wl-three line of work, applied to the new models.
5. **Diagonal colour** (SU(3) embedded diagonally in two factors) was not scanned. Diagonal *weak* was.
6. **The precision bug** in `niemeier_e6_shift.shift_counts` (float margin 1e-9) should be fixed in that module, by
   the same fractional-centre plus margin approach or exact enumeration. The routine stops with an assertion
   instead of returning a fractional count, so earlier results that passed through it are not silently wrong in that
   way. A miss that happens to keep every count integral is not excluded for it. In this census three models hit it,
   one each in A11D7E6, A9²D6 and A7²D5².
7. **The Green–Schwarz check** is exact but tested on 6 random directions per model, not proved as a polynomial
   identity.

## Appendix: all 382 backgrounds

"central classes" is the number of central shift classes mod I\*. "models" is the number of level-matched order-6
orbits. "3 fam." gives the models with a regular / a diagonal-weak three-family embedding. "not run" marks the two
skipped backgrounds.

| Niemeier L | # | roots of I | gauge group (before the shift) | central classes | models | chiral | 3 fam. regular / diagonal | regular, no anom. U(1) |
|---|---|---|---|---|---|---|---|---|
| D24 | 1 | D20 A2 | D20 A2 | 1 | 0 | 0 | 0 / 0 | 0 |
| D24 | 2 | D18 A1^3 | D18 A1^3 + U(1)^1 | 4 | 0 | 0 | 0 / 0 | 0 |
| D16E8 | 1 | A11 E8 A3 | A11 E8 A3 | 1 | 0 | 0 | 0 / 0 | 0 |
| D16E8 | 2 | D12 E8 A2 | D12 E8 A2 | 1 | 0 | 0 | 0 / 0 | 0 |
| D16E8 | 3 | D16 D4 A2 | D16 D4 A2 | 2 | 0 | 0 | 0 / 0 | 0 |
| D16E8 | 4 | D10 E8 A1^3 | D10 E8 A1^3 + U(1)^1 | 4 | 0 | 0 | 0 / 0 | 0 |
| D16E8 | 5 | D12 E7 A1^2 | D12 E7 A1^2 + U(1)^1 | 4 | 0 | 0 | 0 / 0 | 0 |
| D16E8 | 6 | D14 D6 A1 | D14 D6 A1 + U(1)^1 | 4 | 0 | 0 | 0 / 0 | 0 |
| D16E8 | 7 | D14 E7 | D14 E7 + U(1)^1 | 2 | 0 | 0 | 0 / 0 | 0 |
| D16E8 | 8 | D13 E6 | D13 E6 + U(1)^3 | 18 | 1 | 1 | 0 / 0 | 0 |
| E8^3 | 1 | E8^2 D4 A2 | E8^2 D4 A2 | 1 | 0 | 0 | 0 / 0 | 0 |
| E8^3 | 2 | E7^3 | E7^3 + U(1)^1 | 2 | 0 | 0 | 0 / 0 | 0 |
| E8^3 | 3 | E8 E7 D6 | E8 E7 D6 + U(1)^1 | 2 | 0 | 0 | 0 / 0 | 0 |
| E8^3 | 4 | E8 E6^2 | E8 E6^2 + U(1)^2 | 9 | 0 | 0 | 0 / 0 | 0 |
| A24 | 1 | A17 A2 A1^2 | A17 A2 A1^2 + U(1)^1 | 6 | 0 | 0 | 0 / 0 | 0 |
| A24 | 2 | A18 A1^3 | A18 A1^3 + U(1)^1 | 2 | 0 | 0 | 0 / 0 | 0 |
| A24 | 3 | A18 | A18 + U(1)^4 | 108 | 0 | 0 | 0 / 0 | 0 |
| D12^2 | 1 | A11 D11 | A11 D11 | 1 | 0 | 0 | 0 / 0 | 0 |
| D12^2 | 2 | D12 D8 A2 | D12 D8 A2 | 2 | 0 | 0 | 0 / 0 | 0 |
| D12^2 | 3 | D10 D8 A1^3 | D10 D8 A1^3 + U(1)^1 | 8 | 0 | 0 | 0 / 0 | 0 |
| D12^2 | 4 | D10^2 A1 | D10^2 A1 + U(1)^1 | 4 | 0 | 0 | 0 / 0 | 0 |
| D12^2 | 5 | D11 A7 A3 | D11 A7 A3 + U(1)^1 | 2 | 0 | 0 | 0 / 0 | 0 |
| D12^2 | 6 | D12 D6 A1^3 | D12 D6 A1^3 + U(1)^1 | 8 | 0 | 0 | 0 / 0 | 0 |
| D12^2 | 7 | D10 A9 A1 | D10 A9 A1 + U(1)^2 | 12 | 0 | 0 | 0 / 0 | 0 |
| D12^2 | 8 | D9^2 | D9^2 + U(1)^4 | 108 | 4 | 4 | 0 / 0 | 0 |
| A17E7 | 1 | A17 A2 A1^3 | A17 A2 A1^3 | 6 | 0 | 0 | 0 / 0 | 0 |
| A17E7 | 2 | E7 A5^3 | E7 A5^3 | 6 | 0 | 0 | 0 / 0 | 0 |
| A17E7 | 3 | A11 E6 A2^2 | A11 E6 A2^2 + U(1)^1 | 9 | 0 | 0 | 0 / 0 | 0 |
| A17E7 | 4 | A11 E7 A1^3 | A11 E7 A1^3 + U(1)^1 | 12 | 0 | 0 | 0 / 0 | 0 |
| A17E7 | 5 | A14 D5 A2 | A14 D5 A2 + U(1)^1 | 3 | 0 | 0 | 0 / 0 | 0 |
| A17E7 | 6 | A17 D4 | A17 D4 + U(1)^1 | 6 | 0 | 0 | 0 / 0 | 0 |
| A17E7 | 7 | A9 E7 A3 A1^2 | A9 E7 A3 A1^2 + U(1)^1 | 4 | 0 | 0 | 0 / 0 | 0 |
| A17E7 | 8 | A12 E6 A1^2 | A12 E6 A1^2 + U(1)^2 | 6 | 0 | 0 | 0 / 0 | 0 |
| A17E7 | 9 | A15 D4 A1 | A15 D4 A1 + U(1)^2 | 12 | 0 | 0 | 0 / 0 | 0 |
| A17E7 | 10 | A13 D5 A1 | A13 D5 A1 + U(1)^3 | 36 | 1 | 1 | 0 / 0 | 0 |
| A17E7 | 11 | A13 D6 | A13 D6 + U(1)^3 | 36 | 0 | 0 | 0 / 0 | 0 |
| A17E7 | 12 | A14 A5 | A14 A5 + U(1)^3 | 54 | 0 | 0 | 0 / 0 | 0 |
| A17E7 | 13 | A11 E7 | A11 E7 + U(1)^4 | 108 | 1 | 1 | 0 / 0 | 0 |
| D10E7^2 | 1 | D10 E7 A2 A1^3 | D10 E7 A2 A1^3 | 4 | 0 | 0 | 0 / 0 | 0 |
| D10E7^2 | 2 | E7^2 D6 A2 | E7^2 D6 A2 | 2 | 0 | 0 | 0 / 0 | 0 |
| D10E7^2 | 3 | A9 E7 D5 | A9 E7 D5 + U(1)^1 | 2 | 0 | 0 | 0 / 0 | 0 |
| D10E7^2 | 4 | D10 D6 D4 A1 | D10 D6 D4 A1 + U(1)^1 | 8 | 0 | 0 | 0 / 0 | 0 |
| D10E7^2 | 5 | D10 E7 D4 | D10 E7 D4 + U(1)^1 | 4 | 0 | 0 | 0 / 0 | 0 |
| D10E7^2 | 6 | D8 D6^2 A1 | D8 D6^2 A1 + U(1)^1 | 8 | 0 | 0 | 0 / 0 | 0 |
| D10E7^2 | 7 | D8 E7 D4 A1^2 | D8 E7 D4 A1^2 + U(1)^1 | 8 | 0 | 0 | 0 / 0 | 0 |
| D10E7^2 | 8 | D8 E7 D6 | D8 E7 D6 + U(1)^1 | 4 | 0 | 0 | 0 / 0 | 0 |
| D10E7^2 | 9 | D9 E6^2 | D9 E6^2 + U(1)^1 | 3 | 0 | 0 | 0 / 0 | 0 |
| D10E7^2 | 10 | E7 D6^2 A1^2 | E7 D6^2 A1^2 + U(1)^1 | 8 | 0 | 0 | 0 / 0 | 0 |
| D10E7^2 | 11 | E7 E6 A5 A3 | E7 E6 A5 A3 + U(1)^1 | 6 | 0 | 0 | 0 / 0 | 0 |
| D10E7^2 | 12 | E7^2 D4 A1^3 | E7^2 D4 A1^3 + U(1)^1 | 8 | 0 | 0 | 0 / 0 | 0 |
| D10E7^2 | 13 | A7 E7 D5 A1 | A7 E7 D5 A1 + U(1)^2 | 12 | 0 | 0 | 0 / 0 | 0 |
| D10E7^2 | 14 | A8 E6^2 | A8 E6^2 + U(1)^2 | 9 | 0 | 0 | 0 / 0 | 0 |
| D10E7^2 | 15 | D10 A5^2 | D10 A5^2 + U(1)^2 | 36 | 1 | 1 | 0 / 0 | 0 |
| D10E7^2 | 16 | D9 E6 D5 | D9 E6 D5 + U(1)^2 | 6 | 1 | 1 | 0 / 0 | 0 |
| D10E7^2 | 17 | D7 E7 A5 | D7 E7 A5 + U(1)^3 | 36 | 1 | 1 | 0 / 0 | 0 |
| D10E7^2 | 18 | D8 E6 D5 | D8 E6 D5 + U(1)^3 | 36 | 3 | 2 | 0 / 0 | 0 |
| D10E7^2 | 19 | D9 D5^2 | D9 D5^2 + U(1)^3 | 36 | 2 | 2 | 0 / 0 | 0 |
| A15D9 | 1 | A11 D8 A3 | A11 D8 A3 | 2 | 0 | 0 | 0 / 0 | 0 |
| A15D9 | 2 | A15 D5 A2 | A15 D5 A2 | 1 | 0 | 0 | 0 / 0 | 0 |
| A15D9 | 3 | A11 A8 A1^2 | A11 A8 A1^2 + U(1)^1 | 6 | 0 | 0 | 0 / 0 | 0 |
| A15D9 | 4 | A13 A4 A3 A1 | A13 A4 A3 A1 + U(1)^1 | 2 | 0 | 0 | 0 / 0 | 0 |
| A15D9 | 5 | A15 A3 A1^3 | A15 A3 A1^3 + U(1)^1 | 4 | 0 | 0 | 0 / 0 | 0 |
| A15D9 | 6 | A9 D9 A1^3 | A9 D9 A1^3 + U(1)^1 | 4 | 0 | 0 | 0 / 0 | 0 |
| A15D9 | 7 | D8 A7 A3^2 | D8 A7 A3^2 + U(1)^1 | 4 | 0 | 0 | 0 / 0 | 0 |
| A15D9 | 8 | D9 A5^2 A1^2 | D9 A5^2 A1^2 + U(1)^1 | 12 | 1 | 1 | 0 / 0 | 0 |
| A15D9 | 9 | A11 A7 A1^2 | A11 A7 A1^2 + U(1)^2 | 12 | 1 | 1 | 0 / 0 | 0 |
| A15D9 | 10 | A13 D5 A1^2 | A13 D5 A1^2 + U(1)^2 | 12 | 0 | 0 | 0 / 0 | 0 |
| A15D9 | 11 | A13 D7 | A13 D7 + U(1)^2 | 6 | 0 | 0 | 0 / 0 | 0 |
| A15D9 | 12 | A9 D8 A1^3 | A9 D8 A1^3 + U(1)^2 | 24 | 0 | 0 | 0 / 0 | 0 |
| A15D9 | 13 | A10 D7 A2 | A10 D7 A2 + U(1)^3 | 18 | 1 | 1 | 0 / 0 | 0 |
| A15D9 | 14 | A11 D7 A1 | A11 D7 A1 + U(1)^3 | 36 | 1 | 1 | 0 / 0 | 0 |
| A15D9 | 15 | A12 A6 A1 | A12 A6 A1 + U(1)^3 | 18 | 0 | 0 | 0 / 0 | 0 |
| A15D9 | 16 | A12 D6 | A12 D6 + U(1)^4 | 108 | 2 | 2 | 0 / 0 | 0 |
| A15D9 | 17 | A9 D9 | A9 D9 + U(1)^4 | 108 | 2 | 2 | 0 / 0 | 0 |
| D8^3 | 1 | D8^2 D4 A2 | D8^2 D4 A2 | 4 | 0 | 0 | 0 / 0 | 0 |
| D8^3 | 2 | A7 D7^2 | A7 D7^2 + U(1)^1 | 2 | 0 | 0 | 0 / 0 | 0 |
| D8^3 | 3 | A7^3 | A7^3 + U(1)^1 | 2 | 0 | 0 | 0 / 0 | 0 |
| D8^3 | 4 | D6^3 A1^3 | D6^3 A1^3 + U(1)^1 | 16 | 0 | 0 | 0 / 0 | 0 |
| D8^3 | 5 | D8 A7 A3^2 | D8 A7 A3^2 + U(1)^1 | 4 | 0 | 0 | 0 / 0 | 0 |
| D8^3 | 6 | D8 D6 D4 A1^3 | D8 D6 D4 A1^3 + U(1)^1 | 16 | 0 | 0 | 0 / 0 | 0 |
| D8^3 | 7 | D8 D6^2 A1 | D8 D6^2 A1 + U(1)^1 | 8 | 0 | 0 | 0 / 0 | 0 |
| D8^3 | 8 | D8^2 A1^5 | D8^2 A1^5 + U(1)^1 | 16 | 0 | 0 | 0 / 0 | 0 |
| D8^3 | 9 | D7^2 A3^2 | D7^2 A3^2 + U(1)^2 | 12 | 0 | 0 | 0 / 0 | 0 |
| D8^3 | 10 | D8 A5^2 A1^2 | D8 A5^2 A1^2 + U(1)^2 | 72 | 3 | 2 | 0 / 0 | 0 |
| D8^3 | 11 | A7 D6^2 | A7 D6^2 + U(1)^3 | 72 | 0 | 0 | 0 / 0 | 0 |
| D8^3 | 12 | D7 A6^2 | D7 A6^2 + U(1)^3 | 18 | 1 | 1 | 0 / 0 | 0 |
| D8^3 | 13 | D7 D6 A5 A1 | D7 D6 A5 A1 + U(1)^3 | 72 | 3 | 2 | 0 / 0 | 0 |
| D8^3 | 14 | D8 D5^2 | D8 D5^2 + U(1)^4 | 216 | 10 | 10 | 0 / 0 | 0 |
| A12^2 | 1 | A12 A6 A1^3 | A12 A6 A1^3 + U(1)^1 | 2 | 0 | 0 | 0 / 0 | 0 |
| A12^2 | 2 | A9 A8 A2 A1^2 | A9 A8 A2 A1^2 + U(1)^1 | 6 | 0 | 0 | 0 / 0 | 0 |
| A12^2 | 3 | A10 A4^2 A2 | A10 A4^2 A2 + U(1)^2 | 3 | 0 | 0 | 0 / 0 | 0 |
| A12^2 | 4 | A10 A7 A1^3 | A10 A7 A1^3 + U(1)^2 | 12 | 0 | 0 | 0 / 0 | 0 |
| A12^2 | 5 | A11 A5 A2 A1^2 | A11 A5 A2 A1^2 + U(1)^2 | 36 | 4 | 4 | 2 / 2 | 0 |
| A12^2 | 6 | A9 A7 A2 A1^2 | A9 A7 A2 A1^2 + U(1)^2 | 12 | 1 | 1 | 1 / 1 | 0 |
| A12^2 | 7 | A10 A6 A3 | A10 A6 A3 + U(1)^3 | 18 | 0 | 0 | 0 / 0 | 0 |
| A12^2 | 8 | A10 A8 | A10 A8 + U(1)^4 | 108 | 0 | 0 | 0 / 0 | 0 |
| A12^2 | 9 | A12 A6 | A12 A6 + U(1)^4 | 108 | 0 | 0 | 0 / 0 | 0 |
| A12^2 | 10 | A9 A8 A1 | A9 A8 A1 + U(1)^4 | 108 | 1 | 1 | 0 / 0 | 0 |
| A12^2 | 11 | A9^2 | A9^2 + U(1)^4 | 108 | 2 | 2 | 0 / 0 | 0 |
| A11D7E6 | 1 | A11 D7 D4 | A11 D7 D4 | 2 | 0 | 0 | 0 / 0 | 0 |
| A11D7E6 | 2 | A11 E6 A3 A2 | A11 E6 A3 A2 | 3 | 0 | 0 | 0 / 0 | 0 |
| A11D7E6 | 3 | D6 E6 A5^2 | D6 E6 A5^2 | 6 | 0 | 0 | 0 / 0 | 0 |
| A11D7E6 | 4 | A11 A5 A3 A1^2 | A11 A5 A3 A1^2 + U(1)^1 | 12 | 1 | 1 | 0 / 0 | 0 |
| A11D7E6 | 5 | A11 A5 D5 | A11 A5 D5 + U(1)^1 | 6 | 0 | 0 | 0 / 0 | 0 |
| A11D7E6 | 6 | A7 D7 D4 A3 | A7 D7 D4 A3 + U(1)^1 | 4 | 0 | 0 | 0 / 0 | 0 |
| A11D7E6 | 7 | A8 E6 A3 A2^2 | A8 E6 A3 A2^2 + U(1)^1 | 9 | 0 | 0 | 0 / 0 | 0 |
| A11D7E6 | 8 | A9 D6 D5 A1 | A9 D6 D5 A1 + U(1)^1 | 4 | 0 | 0 | 0 / 0 | 0 |
| A11D7E6 | 9 | D7 E6 A5 A1^3 | D7 E6 A5 A1^3 + U(1)^1 | 12 | 1 | 0 | 0 / 0 | 0 |
| A11D7E6 | 10 | A10 A6 D4 | A10 A6 D4 + U(1)^2 | 6 | 0 | 0 | 0 / 0 | 0 |
| A11D7E6 | 11 | A10 D5 A3 A2 | A10 D5 A3 A2 + U(1)^2 | 6 | 1 | 1 | 0 / 0 | 0 |
| A11D7E6 | 12 | A11 D5 A3 A1 | A11 D5 A3 A1 + U(1)^2 | 12 | 1 | 1 | 0 / 0 | 0 |
| A11D7E6 | 13 | A11 D7 A2 | A11 D7 A2 + U(1)^2 | 18 | 1 | 1 | 0 / 0 | 0 |
| A11D7E6 | 14 | A11 E6 A1^3 | A11 E6 A1^3 + U(1)^2 | 36 | 1 | 1 | 0 / 0 | 0 |
| A11D7E6 | 15 | A6^2 E6 A1^2 | A6^2 E6 A1^2 + U(1)^2 | 6 | 0 | 0 | 0 / 0 | 0 |
| A11D7E6 | 16 | A7 A6 D5 A2 | A7 A6 D5 A2 + U(1)^2 | 6 | 1 | 1 | 0 / 0 | 0 |
| A11D7E6 | 17 | A7 D6 D5 A1^2 | A7 D6 D5 A1^2 + U(1)^2 | 24 | 0 | 0 | 0 / 0 | 0 |
| A11D7E6 | 18 | A9 A5 D5 A1 | A9 A5 D5 A1 + U(1)^2 | 12 | 1 | 1 | 0 / 0 | 0 |
| A11D7E6 | 19 | A9 D6 D4 A1 | A9 D6 D4 A1 + U(1)^2 | 24 | 0 | 0 | 0 / 0 | 0 |
| A11D7E6 | 20 | A9 E6 A3 A1^2 | A9 E6 A3 A1^2 + U(1)^2 | 12 | 1 | 1 | 0 / 0 | 0 |
| A11D7E6 | 21 | A9 E6 D5 | A9 E6 D5 + U(1)^2 | 6 | 0 | 0 | 0 / 0 | 0 |
| A11D7E6 | 22 | D6 A5 D5 A3 A1 | D6 A5 D5 A3 A1 + U(1)^2 | 24 | 3 | 3 | 0 / 0 | 0 |
| A11D7E6 | 23 | D6 E6 A3^2 A1^2 | D6 E6 A3^2 A1^2 + U(1)^2 | 24 | 2 | 1 | 0 / 0 | 0 |
| A11D7E6 | 24 | D7 A5 D5 A1^3 | D7 A5 D5 A1^3 + U(1)^2 | 24 | 3 | 3 | 0 / 0 | 0 |
| A11D7E6 | 25 | D7 D4 A3^3 | D7 D4 A3^3 + U(1)^2 | 24 | 0 | 0 | 0 / 0 | 0 |
| A11D7E6 | 26 | E6 A5^2 A2^2 | E6 A5^2 A2^2 + U(1)^2 | 54 | 0 | 0 | 0 / 0 | 0 |
| A11D7E6 | 27 | A10 A4^2 A1 | A10 A4^2 A1 + U(1)^3 | 18 | 0 | 0 | 0 / 0 | 0 |
| A11D7E6 | 28 | A11 D4 A2^2 | A11 D4 A2^2 + U(1)^3 | 108 | 7 | 7 | 3 / 3 | 2 |
| A11D7E6 | 29 | A7 D6 D4 A1^2 | A7 D6 D4 A1^2 + U(1)^3 | 144 | 0 | 0 | 0 / 0 | 0 |
| A11D7E6 | 30 | A7 D7 A5 | A7 D7 A5 + U(1)^3 | 36 | 1 | 1 | 0 / 0 | 0 |
| A11D7E6 | 31 | A7 E6 A4 A1^2 | A7 E6 A4 A1^2 + U(1)^3 | 36 | 1 | 0 | 0 / 0 | 0 |
| A11D7E6 | 32 | A7 E6 D5 A1 | A7 E6 D5 A1 + U(1)^3 | 36 | 1 | 1 | 0 / 0 | 0 |
| A11D7E6 | 33 | A8 A5 D5 A1 | A8 A5 D5 A1 + U(1)^3 | 36 | 4 | 4 | 2 / 2 | 0 |
| A11D7E6 | 34 | A8 D7 A2^2 | A8 D7 A2^2 + U(1)^3 | 54 | 4 | 4 | 0 / 0 | 0 |
| A11D7E6 | 35 | A9 A6 A4 | A9 A6 A4 + U(1)^3 | 18 | 0 | 0 | 0 / 0 | 0 |
| A11D7E6 | 36 | A9 D5 A4 A1 | A9 D5 A4 A1 + U(1)^3 | 36 | 1 | 1 | 0 / 0 | 0 |
| A11D7E6 | 37 | A9 D5 A4 A1 | A9 D5 A4 A1 + U(1)^3 | 36 | 1 | 1 | 1 / 1 | 0 |
| A11D7E6 | 38 | A9 D7 A3 | A9 D7 A3 + U(1)^3 | 36 | 2 | 2 | 0 / 0 | 0 |
| A11D7E6 | 39 | D7 A6 A4 A2 | D7 A6 A4 A2 + U(1)^3 | 18 | 1 | 1 | 0 / 0 | 0 |
| A11D7E6 | 40 | E6 D5 A4^2 | E6 D5 A4^2 + U(1)^3 | 18 | 1 | 1 | 0 / 0 | 0 |
| A11D7E6 | 41 | A8 D5^2 | A8 D5^2 + U(1)^4 | 108 | 12 | 12 | 0 / 0 | 0 |
| A11D7E6 | 42 | A8 D6 A4 | A8 D6 A4 + U(1)^4 | 108 | 1 | 1 | 1 / 1 | 0 |
| A11D7E6 | 43 | A8 E6 D4 | A8 E6 D4 + U(1)^4 | 108 | 12 | 11 | 4 / 4 | 0 |
| A11D7E6 | 44 | A9 A5 D4 | A9 A5 D4 + U(1)^4 | 216 | 12 | 12 | 2 / 6 | 0 |
| A11D7E6 | 45 | D7 E6 A5 | D7 E6 A5 + U(1)^4 | 108 | 4 | 4 | 0 / 0 | 0 |
| E6^4 | 1 | E6^3 D4 | E6^3 D4 | 3 | 0 | 0 | 0 / 0 | 0 |
| E6^4 | 2 | E6 A5^3 | E6 A5^3 + U(1)^1 | 18 | 0 | 0 | 0 / 0 | 0 |
| E6^4 | 3 | E6 D5^2 D4 | E6 D5^2 D4 + U(1)^2 | 12 | 2 | 1 | 0 / 0 | 0 |
| E6^4 | 4 | E6^2 A2^4 | E6^2 A2^4 + U(1)^2 | 81 | 0 | 0 | 0 / 0 | 0 |
| E6^4 | 5 | E6^2 A5 A3 | E6^2 A5 A3 + U(1)^2 | 18 | 0 | 0 | 0 / 0 | 0 |
| E6^4 | 6 | E6^3 A2 | E6^3 A2 + U(1)^2 | 27 | 0 | 0 | 0 / 0 | 0 |
| E6^4 | 7 | D5^3 D4 | D5^3 D4 + U(1)^3 | 72 | 3 | 2 | 0 / 0 | 0 |
| E6^4 | 8 | E6 D5 A4^2 | E6 D5 A4^2 + U(1)^3 | 18 | 1 | 1 | 0 / 0 | 0 |
| E6^4 | 9 | E6 D4^3 | E6 D4^3 + U(1)^4 | 432 | 2 | 1 | 0 / 0 | 0 |
| A9^2D6 | 1 | A9^2 A2 A1^2 | A9^2 A2 A1^2 | 2 | 0 | 0 | 0 / 0 | 0 |
| A9^2D6 | 2 | A8 A6 D5 A2 | A8 A6 D5 A2 + U(1)^1 | 3 | 0 | 0 | 0 / 0 | 0 |
| A9^2D6 | 3 | A9 A4^2 A3 A1 | A9 A4^2 A3 A1 + U(1)^1 | 2 | 0 | 0 | 0 / 0 | 0 |
| A9^2D6 | 4 | A9 D6 A3 A1^3 | A9 D6 A3 A1^3 + U(1)^1 | 8 | 0 | 0 | 0 / 0 | 0 |
| A9^2D6 | 5 | A9^2 A1^3 | A9^2 A1^3 + U(1)^1 | 4 | 0 | 0 | 0 / 0 | 0 |
| A9^2D6 | 6 | D6 A5^2 A3 A1^2 | D6 A5^2 A3 A1^2 + U(1)^1 | 24 | 3 | 1 | 0 / 0 | 0 |
| A9^2D6 | 7 | A7 A5 A4 A3 A1 | A7 A5 A4 A3 A1 + U(1)^2 | 12 | 1 | 1 | 0 / 0 | 0 |
| A9^2D6 | 8 | A7 D6 A3 A1^4 | A7 D6 A3 A1^4 + U(1)^2 | 48 | 0 | 0 | 0 / 0 | 0 |
| A9^2D6 | 9 | A8 A5^2 A1^2 | A8 A5^2 A1^2 + U(1)^2 | 36 | 4 | 4 | 0 / 0 | 0 |
| A9^2D6 | 10 | A8 A7 A3 A1^2 | A8 A7 A3 A1^2 + U(1)^2 | 12 | 1 | 1 | 0 / 0 | 0 |
| A9^2D6 | 11 | A9 A5 A2^2 A1^2 | A9 A5 A2^2 A1^2 + U(1)^2 | 36 | 3 | 3 | 1 / 1 | 0 |
| A9^2D6 | 12 | A9 A7 A1^4 | A9 A7 A1^4 + U(1)^2 | 24 | 0 | 0 | 0 / 0 | 0 |
| A9^2D6 | 13 | A9 A7 D4 | A9 A7 D4 + U(1)^2 | 12 | 0 | 0 | 0 / 0 | 0 |
| A9^2D6 | 14 | D6 A5 A3^2 A1^3 | D6 A5 A3^2 A1^3 + U(1)^2 | 48 | 5 | 5 | 0 / 0 | 0 |
| A9^2D6 | 15 | A6 A5 D5 A2 A1 | A6 A5 D5 A2 A1 + U(1)^3 | 36 | 4 | 4 | 2 / 2 | 0 |
| A9^2D6 | 16 | A7 A5^2 A1^2 | A7 A5^2 A1^2 + U(1)^3 | 72 | 7 | 7 | 0 / 0 | 0 |
| A9^2D6 | 17 | A7 A6 D4 A2 | A7 A6 D4 A2 + U(1)^3 | 36 | 3 | 3 | 2 / 2 | 0 |
| A9^2D6 | 18 | A7 D5 A3 A2^2 | A7 D5 A3 A2^2 + U(1)^3 | 36 | 9 | 9 | 0 / 0 | 0 |
| A9^2D6 | 19 | A7^2 A3 A1^2 | A7^2 A3 A1^2 + U(1)^3 | 72 | 3 | 3 | 0 / 0 | 0 |
| A9^2D6 | 20 | A7^2 D4 A1 | A7^2 D4 A1 + U(1)^3 | 72 | 0 | 0 | 0 / 0 | 0 |
| A9^2D6 | 21 | A8 A4^2 A2 A1 | A8 A4^2 A2 A1 + U(1)^3 | 18 | 0 | 0 | 0 / 0 | 0 |
| A9^2D6 | 22 | A8 D5 A4 A1^2 | A8 D5 A4 A1^2 + U(1)^3 | 36 | 1 | 1 | 1 / 1 | 0 |
| A9^2D6 | 23 | A9 A3^3 A1 | A9 A3^3 A1 + U(1)^3 | 72 | 0 | 0 | 0 / 0 | 0 |
| A9^2D6 | 24 | A9 A5 D4 A1 | A9 A5 D4 A1 + U(1)^3 | 72 | 3 | 3 | 0 / 0 | 0 |
| A9^2D6 | 25 | A6 D6 A4 A2 | A6 D6 A4 A2 + U(1)^4 | 108 | 1 | 1 | 0 / 0 | 0 |
| A9^2D6 | 26 | A6^2 D6 | A6^2 D6 + U(1)^4 | 108 | 2 | 2 | 1 / 1 | 0 |
| A9^2D6 | 27 | A7 A5 D5 A1 | A7 A5 D5 A1 + U(1)^4 | 216 | 12 | 12 | 5 / 4 | 0 |
| A9^2D6 | 28 | A7 A6 A4 A1 | A7 A6 A4 A1 + U(1)^4 | 108 | 4 | 4 | 0 / 0 | 0 |
| A9^2D6 | 29 | A7 A6 A5 | A7 A6 A5 + U(1)^4 | 108 | 1 | 0 | 0 / 0 | 0 |
| A9^2D6 | 30 | A7 D6 A5 | A7 D6 A5 + U(1)^4 | 216 | 3 | 3 | 0 / 0 | 0 |
| A9^2D6 | 31 | A8 A5 D4 A1 | A8 A5 D4 A1 + U(1)^4 | 216 | 12 | 12 | 3 / 5 | 0 |
| A9^2D6 | 32 | A8 A6 A3 A1 | A8 A6 A3 A1 + U(1)^4 | 108 | 1 | 1 | 0 / 1 | 0 |
| A9^2D6 | 33 | A9 A6 A3 | A9 A6 A3 + U(1)^4 | 108 | 2 | 2 | 1 / 1 | 0 |
| A9^2D6 | 34 | A9 D6 A3 | A9 D6 A3 + U(1)^4 | 216 | 6 | 6 | 0 / 0 | 0 |
| D6^4 | 1 | D6^3 A2 A1^2 | D6^3 A2 A1^2 | 8 | 0 | 0 | 0 / 0 | 0 |
| D6^4 | 2 | D6 A5^2 D5 | D6 A5^2 D5 + U(1)^1 | 12 | 1 | 1 | 0 / 0 | 0 |
| D6^4 | 3 | D6 D4^3 A1^3 | D6 D4^3 A1^3 + U(1)^1 | 32 | 0 | 0 | 0 / 0 | 0 |
| D6^4 | 4 | D6^2 D4 A1^5 | D6^2 D4 A1^5 + U(1)^1 | 32 | 0 | 0 | 0 / 0 | 0 |
| D6^4 | 5 | D6^2 D4^2 A1 | D6^2 D4^2 A1 + U(1)^1 | 16 | 0 | 0 | 0 / 0 | 0 |
| D6^4 | 6 | D6^3 A1^3 | D6^3 A1^3 + U(1)^1 | 16 | 0 | 0 | 0 / 0 | 0 |
| D6^4 | 7 | D5^4 | D5^4 + U(1)^2 | 12 | 0 | 0 | 0 / 0 | 0 |
| D6^4 | 8 | D6 A5 D5 A3 A1 | D6 A5 D5 A3 A1 + U(1)^2 | 24 | 3 | 3 | 0 / 0 | 0 |
| D6^4 | 9 | A5^2 D5 A4 | A5^2 D5 A4 + U(1)^3 | 36 | 3 | 3 | 0 / 0 | 0 |
| D6^4 | 10 | D6 A5 D4 A3 A1 | D6 A5 D4 A3 A1 + U(1)^3 | 144 | 7 | 6 | 0 / 0 | 0 |
| D6^4 | 11 | D6 D5 A3^2 A1^2 | D6 D5 A3^2 A1^2 + U(1)^3 | 144 | 5 | 5 | 0 / 0 | 0 |
| D6^4 | 12 | D5^2 A4^2 | D5^2 A4^2 + U(1)^4 | 108 | 5 | 5 | 0 / 0 | 0 |
| D6^4 | 13 | D5^2 D4^2 | D5^2 D4^2 + U(1)^4 | 432 | 15 | 12 | 0 / 0 | 0 |
| D6^4 | 14 | D6 A4^3 | D6 A4^3 + U(1)^4 | 108 | 2 | 2 | 0 / 0 | 0 |
| D6^4 | 15 | D6^2 A3^2 | D6^2 A3^2 + U(1)^4 | 432 | 8 | 8 | 0 / 0 | 0 |
| A8^3 | 1 | A5^3 A2^3 | A5^3 A2^3 + U(1)^1 | 54 | 0 | 0 | 0 / 0 | 0 |
| A8^3 | 2 | A8^2 A2 A1^3 | A8^2 A2 A1^3 + U(1)^1 | 18 | 0 | 0 | 0 / 0 | 0 |
| A8^3 | 3 | A7 A6 A4 A1^3 | A7 A6 A4 A1^3 + U(1)^2 | 12 | 0 | 0 | 0 / 0 | 0 |
| A8^3 | 4 | A8 A2^6 | A8 A2^6 + U(1)^2 | 81 | 0 | 0 | 0 / 0 | 0 |
| A8^3 | 5 | A8 A5 A3 A2 A1^2 | A8 A5 A3 A2 A1^2 + U(1)^2 | 36 | 4 | 4 | 2 / 2 | 1 |
| A8^3 | 6 | A6 A5^2 A1^3 | A6 A5^2 A1^3 + U(1)^3 | 72 | 7 | 7 | 0 / 1 | 0 |
| A8^3 | 7 | A6^2 A4 A3 | A6^2 A4 A3 + U(1)^3 | 18 | 0 | 0 | 0 / 0 | 0 |
| A8^3 | 8 | A7 A4^2 A2^2 | A7 A4^2 A2^2 + U(1)^3 | 18 | 3 | 3 | 0 / 0 | 0 |
| A8^3 | 9 | A7 A5 A3 A2 A1^2 | A7 A5 A3 A2 A1^2 + U(1)^3 | 72 | 12 | 12 | 3 / 8 | 0 |
| A8^3 | 10 | A7^2 A2 A1^3 | A7^2 A2 A1^3 + U(1)^3 | 72 | 2 | 2 | 0 / 1 | 0 |
| A8^3 | 11 | A6^2 A3^2 | A6^2 A3^2 + U(1)^4 | 108 | 4 | 4 | 1 / 3 | 0 |
| A8^3 | 12 | A6^2 A4 A1^2 | A6^2 A4 A1^2 + U(1)^4 | 108 | 3 | 3 | 1 / 0 | 0 |
| A8^3 | 13 | A6^2 A5 A1 | A6^2 A5 A1 + U(1)^4 | 108 | 1 | 1 | 0 / 0 | 0 |
| A8^3 | 14 | A6^3 | A6^3 + U(1)^4 | 108 | 2 | 2 | 0 / 0 | 0 |
| A8^3 | 15 | A7 A6 A3 A2 | A7 A6 A3 A2 + U(1)^4 | 108 | 3 | 3 | 2 / 2 | 0 |
| A8^3 | 16 | A8 A4^2 A1^2 | A8 A4^2 A1^2 + U(1)^4 | 108 | 4 | 4 | 0 / 2 | 0 |
| A8^3 | 17 | A8 A5^2 | A8 A5^2 + U(1)^4 | 324 | 4 | 3 | 2 / 2 | 0 |
| A8^3 | 18 | A8 A5^2 | A8 A5^2 + U(1)^4 | 324 | 3 | 3 | 0 / 0 | 0 |
| A8^3 | 19 | A8 A6 A4 | A8 A6 A4 + U(1)^4 | 108 | 0 | 0 | 0 / 0 | 0 |
| A8^3 | 20 | A8^2 A2 | A8^2 A2 + U(1)^4 | 324 | 0 | 0 | 0 / 0 | 0 |
| A8^3 | 21 | A7 A5^2 | A7 A5^2 + U(1)^5 | 648 | 9 | 9 | 0 / 0 | 0 |
| A7^2D5^2 | 1 | A5^2 D5 D4 A1^2 | A5^2 D5 D4 A1^2 + U(1)^1 | 24 | 3 | 1 | 0 / 0 | 0 |
| A7^2D5^2 | 2 | A7 D4^2 A3^2 | A7 D4^2 A3^2 + U(1)^1 | 8 | 0 | 0 | 0 / 0 | 0 |
| A7^2D5^2 | 3 | A7 D5^2 A1^4 | A7 D5^2 A1^4 + U(1)^1 | 8 | 0 | 0 | 0 / 0 | 0 |
| A7^2D5^2 | 4 | A7^2 A3^2 A1 | A7^2 A3^2 A1 + U(1)^1 | 4 | 0 | 0 | 0 / 0 | 0 |
| A7^2D5^2 | 5 | A7^2 D5 A2 | A7^2 D5 A2 + U(1)^1 | 6 | 0 | 0 | 0 / 0 | 0 |
| A7^2D5^2 | 6 | A5 D5 D4 A3 A1^3 | A5 D5 D4 A3 A1^3 + U(1)^2 | 48 | 7 | 5 | 0 / 0 | 0 |
| A7^2D5^2 | 7 | A6 D5 A4 A3 A2 | A6 D5 A4 A3 A2 + U(1)^2 | 6 | 1 | 1 | 0 / 0 | 0 |
| A7^2D5^2 | 8 | A6^2 A4 D4 | A6^2 A4 D4 + U(1)^2 | 6 | 0 | 0 | 0 / 0 | 0 |
| A7^2D5^2 | 9 | A7 A4^2 A3 A1^2 | A7 A4^2 A3 A1^2 + U(1)^2 | 12 | 0 | 0 | 0 / 0 | 0 |
| A7^2D5^2 | 10 | A7 A5 A3^2 A1^2 | A7 A5 A3^2 A1^2 + U(1)^2 | 24 | 2 | 2 | 0 / 0 | 0 |
| A7^2D5^2 | 11 | A7 A5 A4 A3 A1 | A7 A5 A4 A3 A1 + U(1)^2 | 12 | 1 | 1 | 0 / 0 | 0 |
| A7^2D5^2 | 12 | A7 A5 D5 A3 | A7 A5 D5 A3 + U(1)^2 | 12 | 1 | 1 | 0 / 0 | 0 |
| A7^2D5^2 | 13 | A7^2 A3 A1^3 | A7^2 A3 A1^3 + U(1)^2 | 24 | 0 | 0 | 0 / 0 | 0 |
| A7^2D5^2 | 14 | D4^2 A3^4 | D4^2 A3^4 + U(1)^2 | 48 | 0 | 0 | 0 / 0 | 0 |
| A7^2D5^2 | 15 | D5^2 A3^2 A1^4 | D5^2 A3^2 A1^4 + U(1)^2 | 48 | 0 | 0 | 0 / 0 | 0 |
| A7^2D5^2 | 16 | A5 A4^3 A2 | A5 A4^3 A2 + U(1)^3 | 18 | 0 | 0 | 0 / 0 | 0 |
| A7^2D5^2 | 17 | A5 D4^2 A3 A1^3 | A5 D4^2 A3 A1^3 + U(1)^3 | 288 | 9 | 7 | 0 / 0 | 0 |
| A7^2D5^2 | 18 | A5 D5 A4 A2^2 A1 | A5 D5 A4 A2^2 A1 + U(1)^3 | 108 | 4 | 4 | 0 / 0 | 0 |
| A7^2D5^2 | 19 | A5^2 A4 A3 A1^2 | A5^2 A4 A3 A1^2 + U(1)^3 | 72 | 9 | 9 | 0 / 0 | 0 |
| A7^2D5^2 | 20 | A5^2 D5 A3 A1 | A5^2 D5 A3 A1 + U(1)^3 | 72 | 9 | 9 | 0 / 0 | 0 |
| A7^2D5^2 | 21 | A6 A4^2 A2^2 A1 | A6 A4^2 A2^2 A1 + U(1)^3 | 18 | 0 | 0 | 0 / 0 | 0 |
| A7^2D5^2 | 22 | A6 D5 A4 A2 A1^2 | A6 D5 A4 A2 A1^2 + U(1)^3 | 36 | 1 | 1 | 0 / 0 | 0 |
| A7^2D5^2 | 23 | A6^2 D4 A3 | A6^2 D4 A3 + U(1)^3 | 36 | 3 | 3 | 0 / 0 | 0 |
| A7^2D5^2 | 24 | A7 A3^4 | A7 A3^4 + U(1)^3 | 72 | 0 | 0 | 0 / 0 | 0 |
| A7^2D5^2 | 25 | A7 A5 A2^2 A1^3 | A7 A5 A2^2 A1^3 + U(1)^3 | 216 | 7 | 6 | 2 / 3 | 1 |
| A7^2D5^2 | 26 | A7 A5 D5 A1^2 | A7 A5 D5 A1^2 + U(1)^3 | 72 | 3 | 3 | 0 / 0 | 0 |
| A7^2D5^2 | 27 | A7 D4^2 A1^4 | A7 D4^2 A1^4 + U(1)^3 | 288 | 0 | 0 | 0 / 0 | 0 |
| A7^2D5^2 | 28 | A7 D5 A3^2 A1 | A7 D5 A3^2 A1 + U(1)^3 | 72 | 3 | 3 | 0 / 0 | 0 |
| A7^2D5^2 | 29 | D5 A4 A3^2 A2^2 | D5 A4 A3^2 A2^2 + U(1)^3 | 36 | 7 | 7 | 0 / 0 | 0 |
| A7^2D5^2 | 30 | D5 D4 A3^2 A1^4 | D5 D4 A3^2 A1^4 + U(1)^3 | 288 | 11 | 10 | 0 / 0 | 0 |
| A7^2D5^2 | 31 | A5 A4^2 D4 A1 | A5 A4^2 D4 A1 + U(1)^4 | 216 | 3 | 3 | 0 / 0 | 0 |
| A7^2D5^2 | 32 | A5 D5 A3 A2^2 A1 | A5 D5 A3 A2^2 A1 + U(1)^4 | 216 | 27 | 27 | 7 / 9 | 0 |
| A7^2D5^2 | 33 | A5 D5 A4 A3 A1 | A5 D5 A4 A3 A1 + U(1)^4 | 216 | 12 | 12 | 0 / 0 | 0 |
| A7^2D5^2 | 34 | A5 D5 A4 A3 A1 | A5 D5 A4 A3 A1 + U(1)^4 | 216 | 12 | 12 | 6 / 6 | 0 |
| A7^2D5^2 | 35 | A5 D5^2 A3 | A5 D5^2 A3 + U(1)^4 | 216 | 7 | 7 | 0 / 0 | 0 |
| A7^2D5^2 | 36 | A5^2 A4 D4 | A5^2 A4 D4 + U(1)^4 | 216 | 7 | 7 | 1 / 0 | 0 |
| A7^2D5^2 | 37 | A6 A4^2 A3 A1 | A6 A4^2 A3 A1 + U(1)^4 | 108 | 4 | 4 | 0 / 2 | 0 |
| A7^2D5^2 | 38 | A6 A5 A4 A3 | A6 A5 A4 A3 + U(1)^4 | 108 | 1 | 1 | 0 / 0 | 0 |
| A7^2D5^2 | 39 | A6 A5 D4 A2 A1 | A6 A5 D4 A2 A1 + U(1)^4 | 216 | 12 | 12 | 8 / 8 | 0 |
| A7^2D5^2 | 40 | A6 D4 A3^2 A2 | A6 D4 A3^2 A2 + U(1)^4 | 216 | 49 | 49 | 17 / 22 | 1 |
| A7^2D5^2 | 41 | A6 D5 A3 A2 A1^2 | A6 D5 A3 A2 A1^2 + U(1)^4 | 216 | 12 | 12 | 5 / 6 | 0 |
| A7^2D5^2 | 42 | A6^2 A3 A2 A1 | A6^2 A3 A2 A1 + U(1)^4 | 108 | 1 | 1 | 0 / 1 | 0 |
| A7^2D5^2 | 43 | A7 A3^3 A1^2 | A7 A3^3 A1^2 + U(1)^4 | 432 | 12 | 12 | 0 / 0 | 0 |
| A7^2D5^2 | 44 | A7 A4^2 A2 A1 | A7 A4^2 A2 A1 + U(1)^4 | 108 | 4 | 4 | 2 / 2 | 0 |
| A7^2D5^2 | 45 | A7 D4 A3 A2^2 | A7 D4 A3 A2^2 + U(1)^4 | 216 | 17 | 16 | 6 / 6 | 2 |
| A7^2D5^2 | 46 | A7 D5 A4 A1^2 | A7 D5 A4 A1^2 + U(1)^4 | 216 | 6 | 6 | 0 / 0 | 0 |
| A7^2D5^2 | 47 | A7 D5^2 A1 | A7 D5^2 A1 + U(1)^4 | 216 | 4 | 4 | 0 / 0 | 0 |
| A7^2D5^2 | 48 | A7^2 A1^4 | A7^2 A1^4 + U(1)^4 | 432 | 6 | 6 | 0 / 0 | 0 |
| A7^2D5^2 | 49 | D5 A4^2 A3 A1^2 | D5 A4^2 A3 A1^2 + U(1)^4 | 216 | 9 | 9 | 3 / 3 | 0 |
| A7^2D5^2 | 50 | D5^2 A2^4 | D5^2 A2^4 + U(1)^4 | 324 | 12 | 11 | 0 / 0 | 0 |
| A7^2D5^2 | 51 | D5^2 A4^2 | D5^2 A4^2 + U(1)^4 | 108 | 6 | 6 | 0 / 0 | 0 |
| A7^2D5^2 | 52 | A5^2 D4 A3 | A5^2 D4 A3 + U(1)^5 | 1296 | 48 | 48 | 6 / 17 | 0 |
| A7^2D5^2 | 53 | A6 A5 A3^2 | A6 A5 A3^2 + U(1)^5 | 648 | 21 | 21 | 2 / 3 | 0 |
| A7^2D5^2 | 54 | D5 A4^2 D4 | D5 A4^2 D4 + U(1)^5 | 648 | 35 | 35 | 8 / 8 | 0 |
| A6^4 | 1 | A6^3 A1^3 | A6^3 A1^3 + U(1)^1 | 2 | 0 | 0 | 0 / 0 | 0 |
| A6^4 | 2 | A6 A5 A3 A2^2 A1^2 | A6 A5 A3 A2^2 A1^2 + U(1)^2 | 36 | 4 | 4 | 2 / 2 | 1 |
| A6^4 | 3 | A5 A4 A3^2 A2 A1^2 | A5 A4 A3^2 A2 A1^2 + U(1)^3 | 72 | 12 | 12 | 8 / 9 | 0 |
| A6^4 | 4 | A5^3 A2 A1^2 | A5^3 A2 A1^2 + U(1)^3 | 216 | 13 | 13 | 4 / 7 | 0 |
| A6^4 | 5 | A6 A5 A4 A1^4 | A6 A5 A4 A1^4 + U(1)^3 | 72 | 3 | 3 | 0 / 0 | 0 |
| A6^4 | 6 | A5 A4^2 A2^2 A1 | A5 A4^2 A2^2 A1 + U(1)^4 | 108 | 13 | 13 | 6 / 8 | 0 |
| A6^4 | 7 | A5 A4^3 A1 | A5 A4^3 A1 + U(1)^4 | 108 | 4 | 4 | 0 / 2 | 0 |
| A6^4 | 8 | A5^2 A3 A2 A1^3 | A5^2 A3 A2 A1^3 + U(1)^4 | 432 | 91 | 91 | 47 / 61 | 0 |
| A6^4 | 9 | A6 A3^3 A1^3 | A6 A3^3 A1^3 + U(1)^4 | 432 | 10 | 10 | 1 / 7 | 0 |
| A6^4 | 10 | A6 A4 A2^3 A1^2 | A6 A4 A2^3 A1^2 + U(1)^4 | 108 | 9 | 9 | 6 / 7 | 1 |
| A6^4 | 11 | A6 A4 A3^2 A2 | A6 A4 A3^2 A2 + U(1)^4 | 108 | 3 | 3 | 1 / 2 | 0 |
| A6^4 | 12 | A6 A4^2 A2 A1^2 | A6 A4^2 A2 A1^2 + U(1)^4 | 108 | 4 | 4 | 1 / 4 | 0 |
| A6^4 | 13 | A6 A4^3 | A6 A4^3 + U(1)^4 | 108 | 0 | 0 | 0 / 0 | 0 |
| A6^4 | 14 | A6^2 A3^2 | A6^2 A3^2 + U(1)^4 | 108 | 6 | 6 | 1 / 2 | 0 |
| A6^4 | 15 | A6^2 A4 A2 | A6^2 A4 A2 + U(1)^4 | 108 | 1 | 1 | 0 / 0 | 0 |
| A6^4 | 16 | A6^3 | A6^3 + U(1)^4 | 108 | 2 | 2 | 0 / 0 | 0 |
| A6^4 | 17 | A5 A4^2 A3 A1 | A5 A4^2 A3 A1 + U(1)^5 | 648 | 39 | 39 | 18 / 29 | 0 |
| A6^4 | 18 | A5^2 A4 A3 | A5^2 A4 A3 + U(1)^5 | 648 | 12 | 12 | 2 / 5 | 0 |
| A6^4 | 19 | A6 A5 A3 A2 A1 | A6 A5 A3 A2 A1 + U(1)^5 | 648 | 12 | 12 | 5 / 8 | 0 |
| A5^4D4 | 1 | A5^3 D4 A1^3 | A5^3 D4 A1^3 | 24 | 1 | 0 | 0 / 0 | 0 |
| A5^4D4 | 2 | A5^4 A2 | A5^4 A2 | 18 | 0 | 0 | 0 / 0 | 0 |
| A5^4D4 | 3 | A5^2 A3 A2^4 | A5^2 A3 A2^4 + U(1)^1 | 54 | 0 | 0 | 0 / 0 | 0 |
| A5^4D4 | 4 | A5 A4^2 A3^2 A1 | A5 A4^2 A3^2 A1 + U(1)^2 | 12 | 1 | 1 | 0 / 0 | 0 |
| A5^4D4 | 5 | A5 D4 A3^2 A1^5 | A5 D4 A3^2 A1^5 + U(1)^2 | 96 | 9 | 6 | 0 / 0 | 0 |
| A5^4D4 | 6 | A5^3 A3 A1^2 | A5^3 A3 A1^2 + U(1)^2 | 72 | 9 | 9 | 0 / 0 | 0 |
| A5^4D4 | 7 | A5 A2^7 | A5 A2^7 + U(1)^3 | 486 | 0 | 0 | 0 / 0 | 0 |
| A5^4D4 | 8 | A5 A4^2 A3 A1^3 | A5 A4^2 A3 A1^3 + U(1)^3 | 72 | 3 | 3 | 0 / 0 | 0 |
| A5^4D4 | 9 | A5^2 A3 A2^2 A1^2 | A5^2 A3 A2^2 A1^2 + U(1)^3 | 216 | 16 | 16 | 6 / 6 | 0 |
| A5^4D4 | 10 | A5^2 A3^2 A1^3 | A5^2 A3^2 A1^3 + U(1)^3 | 144 | 10 | 10 | 0 / 0 | 0 |
| A5^4D4 | 11 | A5^3 A1^4 | A5^3 A1^4 + U(1)^3 | 432 | 8 | 8 | 0 / 0 | 0 |
| A5^4D4 | 12 | A5^3 D4 | A5^3 D4 + U(1)^3 | 216 | 3 | 3 | 0 / 0 | 0 |
| A5^4D4 | 13 | D4 A3^3 A1^6 | D4 A3^3 A1^6 + U(1)^3 | 576 | 11 | 10 | 0 / 0 | 0 |
| A5^4D4 | 14 | A4 A3^4 A1^2 | A4 A3^4 A1^2 + U(1)^4 | 432 | 17 | 17 | 0 / 0 | 0 |
| A5^4D4 | 15 | A4 D4 A3^2 A2^2 | A4 D4 A3^2 A2^2 + U(1)^4 | 216 | 17 | 16 | 5 / 6 | 2 |
| A5^4D4 | 16 | A4^2 A3 A2^3 A1 | A4^2 A3 A2^3 A1 + U(1)^4 | 108 | 9 | 9 | 7 / 7 | 2 |
| A5^4D4 | 17 | A4^3 D4 A1^2 | A4^3 D4 A1^2 + U(1)^4 | 216 | 3 | 3 | 0 / 0 | 0 |
| A5^4D4 | 18 | A5 A3^2 A2^2 A1^3 | A5 A3^2 A2^2 A1^3 + U(1)^4 | 432 | 53 | 53 | 23 / 29 | 2 |
| A5^4D4 | 19 | A5 A3^4 A1 | A5 A3^4 A1 + U(1)^4 | 432 | 5 | 5 | 0 / 0 | 0 |
| A5^4D4 | 20 | A5 A4 A3^2 A1^3 | A5 A4 A3^2 A1^3 + U(1)^4 | 432 | 28 | 27 | 6 / 11 | 0 |
| A5^4D4 | 21 | A5 D4 A1^9 | A5 D4 A1^9 + U(1)^4 | 3456 | 6 | 5 | 0 / 0 | 0 |
| A5^4D4 | 22 | A5 D4 A3^3 | A5 D4 A3^3 + U(1)^4 | 432 | 13 | 13 | 0 / 0 | 0 |
| A5^4D4 | 23 | A5^2 A2^2 A1^4 | A5^2 A2^2 A1^4 + U(1)^4 | 1296 | 34 | 33 | 17 / 20 | 2 |
| A5^4D4 | 24 | A5^2 D4 A2^2 | A5^2 D4 A2^2 + U(1)^4 | 648 | 22 | 21 | 13 / 13 | 2 |
| A5^4D4 | 25 | A5^2 D4 A3 A1 | A5^2 D4 A3 A1 + U(1)^4 | 432 | 17 | 17 | 0 / 0 | 0 |
| A5^4D4 | 26 | A4 D4 A3 A2^2 A1^2 | A4 D4 A3 A2^2 A1^2 + U(1)^5 | 1296 | 17 | 17 | 5 / 5 | 2 |
| A5^4D4 | 27 | A4^2 A3^2 A2 A1 | A4^2 A3^2 A2 A1 + U(1)^5 | 648 | 39 | 39 | 12 / 25 | 0 |
| A5^4D4 | 28 | A4^2 A3^2 A2 A1 | A4^2 A3^2 A2 A1 + U(1)^5 | 648 | 24 | 24 | 3 / 13 | 0 |
| A5^4D4 | 29 | A4^2 D4 A3 A1^2 | A4^2 D4 A3 A1^2 + U(1)^5 | 1296 | 29 | 29 | 10 / 15 | 0 |
| A5^4D4 | 30 | A4^3 A2 A1^3 | A4^3 A2 A1^3 + U(1)^5 | 648 | 8 | 8 | 2 / 4 | 0 |
| A5^4D4 | 31 | A5 A3^3 A1^3 | A5 A3^3 A1^3 + U(1)^5 | 2592 | 61 | 61 | 8 / 14 | 0 |
| A5^4D4 | 32 | A5 A4 A2^3 A1^2 | A5 A4 A2^3 A1^2 + U(1)^5 | 648 | 64 | 64 | 33 / 47 | 5 |
| A5^4D4 | 33 | A5 A4 A3^2 A2 | A5 A4 A3^2 A2 + U(1)^5 | 648 | 12 | 12 | 6 / 8 | 0 |
| A5^4D4 | 34 | A5 A4^2 A2 A1^2 | A5 A4^2 A2 A1^2 + U(1)^5 | 648 | 22 | 22 | 8 / 15 | 0 |
| A5^4D4 | 35 | A5 D4 A3 A2^2 A1 | A5 D4 A3 A2^2 A1 + U(1)^5 | 1296 | 53 | 53 | 20 / 26 | 1 |
| A5^4D4 | 36 | A5^2 A3 A1^4 | A5^2 A3 A1^4 + U(1)^5 | 2592 | 34 | 33 | 12 / 12 | 0 |
| A5^4D4 | 37 | A5^3 A2 | A5^3 A2 + U(1)^5 | 1944 | 9 | 9 | 3 / 3 | 0 |
| A5^4D4 | 38 | D4 A3^3 A2^2 | D4 A3^3 A2^2 + U(1)^5 | 1296 | 36 | 36 | 2 / 12 | 0 |
| A5^4D4 | 39 | A5 A3^3 A2 | A5 A3^3 A2 + U(1)^6 | 3888 | 60 | 59 | 11 / 19 | 1 |
| D4^6 | 1 | D4^5 A2 | D4^5 A2 | 16 | 0 | 0 | 0 / 0 | 0 |
| D4^6 | 2 | D4^3 A1^9 | D4^3 A1^9 + U(1)^1 | 128 | 0 | 0 | 0 / 0 | 0 |
| D4^6 | 3 | D4^4 A1^5 | D4^4 A1^5 + U(1)^1 | 64 | 0 | 0 | 0 / 0 | 0 |
| D4^6 | 4 | D4^2 A3^4 | D4^2 A3^4 + U(1)^2 | 48 | 0 | 0 | 0 / 0 | 0 |
| D4^6 | 5 | A3^6 | A3^6 + U(1)^4 | 432 | 5 | 5 | 0 / 0 | 0 |
| D4^6 | 6 | D4^2 A3^2 A1^4 | D4^2 A3^2 A1^4 + U(1)^4 | 1728 | 26 | 23 | 0 / 0 | 0 |
| D4^6 | 7 | D4 A3^3 A2^2 | D4 A3^3 A2^2 + U(1)^5 | 1296 | 39 | 38 | 8 / 12 | 2 |
| D4^6 | 8 | D4^2 A2^4 | D4^2 A2^4 + U(1)^6 | 11664 | 25 | 24 | 1 / 4 | 0 |
| D4^6 | 9 | D4^4 | D4^4 + U(1)^6 | 15552 | 24 | 24 | 0 / 0 | 0 |
| A4^6 | 1 | A4^2 A3^2 A2 A1^3 | A4^2 A3^2 A2 A1^3 + U(1)^3 | 72 | 2 | 2 | 2 / 2 | 1 |
| A4^6 | 2 | A3^3 A2^3 A1^3 | A3^3 A2^3 A1^3 + U(1)^4 | 432 | 23 | 23 | 13 / 17 | 3 |
| A4^6 | 3 | A4^2 A2^4 A1^2 | A4^2 A2^4 A1^2 + U(1)^4 | 324 | 7 | 6 | 4 / 5 | 3 |
| A4^6 | 4 | A4^3 A2^3 | A4^3 A2^3 + U(1)^4 | 108 | 5 | 5 | 2 / 3 | 1 |
| A4^6 | 5 | A4^4 A1^2 | A4^4 A1^2 + U(1)^4 | 108 | 2 | 2 | 0 / 0 | 0 |
| A4^6 | 6 | A4^4 A2 | A4^4 A2 + U(1)^4 | 108 | 0 | 0 | 0 / 0 | 0 |
| A4^6 | 7 | A3^4 A2 A1^3 | A3^4 A2 A1^3 + U(1)^5 | 2592 | 50 | 50 | 14 / 31 | 0 |
| A4^6 | 8 | A4 A3 A2^4 A1^2 | A4 A3 A2^4 A1^2 + U(1)^5 | 648 | 72 | 72 | 44 / 53 | 12 |
| A4^6 | 9 | A4 A3^2 A2 A1^5 | A4 A3^2 A2 A1^5 + U(1)^5 | 2592 | 102 | 102 | 62 / 73 | 2 |
| A4^6 | 10 | A4 A3^3 A2^2 | A4 A3^3 A2^2 + U(1)^5 | 648 | 17 | 17 | 4 / 7 | 0 |
| A4^6 | 11 | A4^2 A3 A2^2 A1^2 | A4^2 A3 A2^2 A1^2 + U(1)^5 | 648 | 39 | 39 | 21 / 28 | 3 |
| A4^6 | 12 | A3^4 A2^2 | A3^4 A2^2 + U(1)^6 | 3888 | 172 | 172 | 77 / 110 | 2 |
| A4^6 | 13 | A4 A3^2 A2^2 A1^2 | A4 A3^2 A2^2 A1^2 + U(1)^6 | 3888 | 152 | 152 | 69 / 93 | 0 |
| A4^6 | 14 | A4^2 A2^2 A1^4 | A4^2 A2^2 A1^4 + U(1)^6 | 3888 | 57 | 57 | 27 / 42 | 2 |
| A4^6 | 15 | A4^2 A3^2 A1^2 | A4^2 A3^2 A1^2 + U(1)^6 | 3888 | 63 | 63 | 32 / 40 | 0 |
| A3^8 | 1 | A3^4 A1^8 | A3^4 A1^8 + U(1)^2 | 192 | 0 | 0 | 0 / 0 | 0 |
| A3^8 | 2 | A3^3 A2^4 A1^2 | A3^3 A2^4 A1^2 + U(1)^3 | 216 | 5 | 4 | 0 / 0 | 0 |
| A3^8 | 3 | A3^6 A1 | A3^6 A1 + U(1)^3 | 144 | 0 | 0 | 0 / 0 | 0 |
| A3^8 | 4 | A3^2 A1^12 | A3^2 A1^12 + U(1)^4 | 6912 | 13 | 11 | 0 / 0 | 0 |
| A3^8 | 5 | A3^5 A1^3 | A3^5 A1^3 + U(1)^4 | 864 | 7 | 7 | 0 / 0 | 0 |
| A3^8 | 6 | A3^6 | A3^6 + U(1)^4 | 432 | 8 | 8 | 0 / 0 | 0 |
| A3^8 | 7 | A3^3 A2^2 A1^4 | A3^3 A2^2 A1^4 + U(1)^5 | 2592 | 65 | 64 | 23 / 31 | 0 |
| A3^8 | 8 | A3 A2^5 A1^3 | A3 A2^5 A1^3 + U(1)^6 | 3888 | 267 | 267 | 171 / 220 | 11 |
| A3^8 | 9 | A3^2 A2^2 A1^6 | A3^2 A2^2 A1^6 + U(1)^6 | 15552 | 205 | 203 | 81 / 116 | 6 |
| A3^8 | 10 | A3^3 A2^3 A1 | A3^3 A2^3 A1 + U(1)^6 | 3888 | 23 | 23 | 14 / 17 | 4 |
| A3^8 | 11 | A3^4 A1^4 | A3^4 A1^4 + U(1)^6 | 15552 | 97 | 94 | 0 / 0 | 0 |
| A3^8 | 12 | A3^2 A2^3 A1^3 | A3^2 A2^3 A1^3 + U(1)^7 | 23328 | 345 | 345 | 159 / 243 | 7 |
| A3^8 | 13 | A3^3 A1^6 | A3^3 A1^6 + U(1)^7 | 93312 | 234 | 233 | 41 / 102 | 0 |
| A2^12 | 1 | A2^10 | A2^10 + U(1)^2 | 729 | 0 | 0 | 0 / 0 | 0 |
| A2^12 | 2 | A2^9 | A2^9 + U(1)^4 | 2916 | 0 | 0 | 0 / 0 | 0 |
| A2^12 | 3 | A2^6 A1^4 | A2^6 A1^4 + U(1)^6 | 11664 | 46 | 45 | 34 / 38 | 7 |
| A2^12 | 4 | A2^3 A1^9 | A2^3 A1^9 + U(1)^7 | 93312 | 121 | 120 | 70 / 80 | 5 |
| A2^12 | 5 | A2^4 A1^6 | A2^4 A1^6 + U(1)^8 | 139968 | 323 | 322 | 189 / 255 | 8 |
| A2^12 | 6 | A2^6 | A2^6 + U(1)^10 | 15116544 | not run | 0 | 0 / 0 | 0 |
| A1^24 | 1 | A1^21 | A1^21 + U(1)^1 | 1024 | 0 | 0 | 0 / 0 | 0 |
| A1^24 | 2 | A1^16 | A1^16 + U(1)^6 | 248832 | 22 | 18 | 0 / 0 | 0 |
| A1^24 | 3 | A1^12 | A1^12 + U(1)^10 | 20155392 | not run | 0 | 0 / 0 | 0 |
| Leech | 1 | none | U(1)^22 | 1 829 860 966 335 600 of order 6, level matched | ≥ 16 581 | not run | 0 / 0 (no SU(3)) | 0 |

