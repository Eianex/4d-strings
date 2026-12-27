# 551D40AD725A, character 39: a second, independent code for the point of 551d-chosen

Task `551d-second`, `opus-5.5-high`, 25 December 2026. Proposed IDs R7710 to R7718 (proposals only); the second part,
forces, proton and neutrinos (R7719, R7740 to R7745), is the addendum further down and replaces every "not computed" of this first part.
The criteria at the end were pushed before any computation (346619bc) and are unchanged.
Code: `scripts/s551d_second.py` on top of my `scripts/b565_second_terms.py` and `b565_second_eval.py` (nothing of the
first code is imported). Results: `data/s551d_second_*.json`. Peak memory 92 MB of private bytes; one process at a time.

## Result in plain words

**The best point of 551d-chosen is what the first code says it is. All 16 stored points are zeros of the stored W in
my evaluator (V equal to theirs within 0.3 %, relative F below 1e-24), with the same D terms. At the best point
(W cut at degree 7) my masses, mu, top and Yukawa ratios agree with theirs, the exact cubic and quartic ones to the
last digit given. Of the 13 checks, the 8 that I recomputed come out as they say.**

Three things differ or need a caveat:

1. **Rule I drops true terms here too, but none that touches a stored point at its degree.** The mechanism is not
   the one of B565D9970A05 (no multiplet forms a singlet alone). Here two hidden multiplets are charged under both
   hidden factors, SU(3) x SU(2); two copies of one of them contracted with the antisymmetric symbol of SU(2) form an
   antitriplet, which a triplet closes. Along the SU(2) root that multiplet carries all the spin, so rule I says "no
   singlet", wrongly. Missing in their table: W monomials 0 up to degree 7, then 6, 2 and 34 at degrees 8, 9, 10
   (3, 1 and 14 invariants); mass and Yukawa terms 28 up to total degree 7 (first at degree 6) and 1034 up to degree 10.
   At every stored point these terms vanish, because they need fields that are off there (one exception, a product
   of vevs of 2e-6 at one degree-10 point). So the tables do not coincide, and the numbers at these points do.
2. **"11 of 13 in 40 % of draws" depends on the law of the draws.** With coefficient moduli uniform in 0.5 to 1.5 my
   six recomputed checks pass together in 61 % of 200 draws, against 59 % from their stored pass fractions: agreement.
   With the law written in their criteria (moduli between 1/3 and 3) it is 37 % of 800 draws. Their quantiles match the
   first law, not the second (my inference from the spreads; I did not read their drawing code). If the proton check
   that I did not recompute behaves the same in both, 40 % becomes about 24 % under their stated law.
3. **Degree 8.** Their degree-8 zeros are not stored, so the sentence "the nearest zeros lose one d pair and mu falls
   to 0.4 GeV" cannot be reproduced. What I can show is stronger for the point itself: with the 38 fields that are
   on, 12 F equations get exactly one term of degree 8 and no term of lower degree. That support cannot be a zero at
   degree 8 unless those coefficients vanish (exact, by counting). The complete rules do not change this.

Under the owner's rule nothing here sets the content aside: (M) the point is a true zero at degree 7, of the complete
W as well; it is not a zero at degree 8, and convergence of the series is not shown (below). *Numerical; one second
code, one author.*

## Their number, my number

Best point = "seed 1 start 1 | joint descent" of `chosen_551d_cert_degree7_best`. Quantiles are 5 %, median, 95 %.
"Complete rules" = invariance under the whole hidden group, computed on full multiplets with the stored generators.

### 1. Spectrum and rule I

| item | theirs | mine | agree? |
|---|---|---|---|
| states, Standard Model multiplets, neutral multiplets | 272, -, 128 | 272, 179, 128 | yes |
| net families Q, u, d, e, L | 3 each | 3 each | yes |
| extra pairs L, e, d, Q, octet, W3 | 5, 2, 8, 1, 1, 1 | 5 (2 lepton-like, 3 Higgs-like besides the light one), 2, 8, 1, 1, 1 | yes |
| d pairs of even triplets | 6 | 6 | yes |
| even neutral fields, names and charges | 62 | 62, all found with equal charges | yes |
| colourless states with non-integer electric charge | none | 0 of 170 | yes |
| D terms: directions, charge matrix, FI vector | 14 | 14; equal to 5e-15 and 8e-17 after a rotation | yes |
| anomalies (not in their report) | - | SU(3)^2, SU(2)^2 and the four hidden roots parallel to Tr q (cosine 1.000000); sizes 2, 2, 1 | consistent |
| hidden group | SU(3) x SU(2), 16 stored generators | 4 positive roots, factors of 3 and 1 roots; 8 of the 16 generators are hidden | yes |
| stored root operator | 1 operator, 8 links | equal to the stored generator of one SU(3) root; the other 3 hidden roots are odd and take 49 states out of the 62 | yes, note a |
| stored W invariant under that root | to 1e-30 | 1.0e-34 | yes |
| multiplets charged under two hidden factors | - | 2 (numbers 0 and 23, six components each, three of each among the 62) | **yes, they exist** |
| a multiplet that alone forms a hidden singlet (degree 2 to 6) | - | none | - |
| W monomials by G, S, H, P, N, degree 3 to 10 | - | 16, 13, 10, 51, 108, 270, 617, 2823 | - |
| the same minus those rule I flags | 16, 13, 10, 51, 107, 263, 606, 2746 | 16, 13, 10, 51, 107, 263, 606, 2746, same sets | **yes, exactly** |
| monomials inside an invariant of the whole hidden group | (assumed equal) | 16, 13, 10, 51, 107, 269, 608, 2780 | **NO from degree 8** |
| flagged by rule I but inside a true invariant | 0 (assumed) | 0, 0, 0, 0, 0, 6, 2, 34 | **NO from degree 8** |
| in their table but outside every true invariant | - | 0 at every degree | yes |
| free coefficients of W (dimension of the invariants; theirs computed by me on their monomials) | 12, 9, 9, 35, 73, 165, 352, 1408 | 12, 9, 9, 35, 73, 168, 353, 1422 | **3, 1, 14 missing at degrees 8, 9, 10** |
| their stored coefficients inside the invariants of the whole group | - | part outside: 2e-16 to 6e-16 of the norm, every degree 3 to 10 | yes, note b |
| exact cubic and quartic numbers in the certificate | 16, 13, none zero | 16, 13, equal to the stored list (difference 0.0) | yes |
| mass and Yukawa terms to total degree 7 / 10 | - | 675 / 30 819 by G, S, H, P, N | - |
| of them flagged by rule I but inside a true invariant | 0 (assumed) | **28 / 1034** (Md 2, 4 and yd 2, 2 and ye 4, 4 at degrees 6, 7; ML 10 at degree 7) | **NO from degree 6** |
| unflagged but outside every true invariant | - | 0 / 2 (ye, degree 10) | - |
| those dropped terms at the 15 stored points with exact W, at the degree of each point | - | all zero; 2.3e-6 at one degree-10 point | no effect |

a. The parity is an element of the gauge torus that does not commute with three of the four hidden roots. So the
62 even fields are single components of hidden multiplets (15 doublets, 10 triplets, 2 of six components), and
gauge invariance of W under the whole hidden group is more than invariance under the one stored root. I computed
the invariants on all components (blocks up to 2190 monomials) and restricted them to the even fields.
b. This was not guaranteed: their W is drawn per invariant of the stored root only. For this field set the two
spaces have the same dimension wherever their table is complete, so their random W is a legitimate one.

**Smallest examples of the difference.**
- Yukawa, total degree 6: Q (34,0), d (102,0), L (5,0) with the vevs (23,1) (23,2) (31,2). (23,1) and (23,2) are two
  components of the multiplet 23 with hidden SU(2) weights -1 and +1; (31,2) is a component of a triplet. The first
  code's rule I returns "no singlet"; the true invariant is epsilon_ij A_ai A_bj epsilon^abc T_c.
- Mass, total degree 6: db (77,0), d (30,1) with (0,0) (0,5) (101,1) (123,0).
- W, degree 8: (0,0) (0,5) (1,0) (2,0) (28,1) (101,1) (120,0) (123,0); six such monomials form 3 invariants.
One term of degree 4 allowed by my rules is stored by them as an exact zero (Q (117,0), d (55,0), L (5,0), vev (56,0)):
consistent, not a difference.

### 2. F and D at the stored points (mpmath, 50 digits, my evaluator)

| point | degree | fields on | V, theirs | V, mine | relative F, D | a zero? |
|---|---|---|---|---|---|---|
| best | 7 | 38 | 1.5818e-63 | 1.5818e-63 | 4e-26, 4e-32 | yes |
| degree 7, other five | 7 | 37 to 38 | 4.0e-65 to 4.9e-64 | equal to 0.1 % | below 1e-24, 2e-31 | yes |
| degree 6, six | 6 | 42 or 49 | 1.3e-64 to 1.3e-62 | equal to 0.1 % | below 4e-27, 2e-31 | yes |
| degree 10, three | 10 | 26 to 30 | 1.9e-65 to 2.7e-64 | equal to 0.3 % | below 2e-25, 1e-31 | yes |
| R7326 (fully random W) | 6 | 42 | 1.510e-62 | 1.511e-62 | 1e-28, 2e-31 | yes, of that W |

(Their report gives V = 2.7e-69 for the best point; the certificate stores 1.58e-63 "at storing". I compare with the
stored number.) No monomial of W has all its fields on at any of the 16 points. Best point, V with W cut at degree
3, 4, 5, 6, 7: 1.4e-3, 4.8e-9, 2.8e-8, 1.4e-11, 1.6e-63. Gradient from missing terms: there are none up to degree 7,
and at the three degree-10 points every missing monomial of degree 8, 9, 10 has zero gradient. **So all 15 points
with exact coefficients are zeros of the complete W as well, each at its stated degree.**

### 3. Masses, mu, top and Yukawas at the best point, total degree 7 (masses to 5 vevs, Yukawas to 4)

Mine: 200 draws with moduli uniform in 0.5 to 1.5 (law A) and 800 with moduli log-uniform in 1/3 to 3 (law B); free
phase; exact numbers for total degree 3 and 4. Their selection and the complete rules give identical numbers here.

| quantity | theirs (200 draws) | mine, law A | mine, law B | agree? |
|---|---|---|---|---|
| massless extra pairs | none | none in 200 of 200 | none in 800 of 800 | yes |
| y_t, weight of the cubic-top H_u | 0.891, 1.00 | 0.891, 1.00 | 0.891, 1.00 | yes (cubic entry 0.8909) |
| log10 masses fixed by exact numbers: Q; e; three d; one L | 16.76; 17.46, 17.57; 16.74, 17.36, 17.43; 17.48 | the same | the same | yes, to the digits given |
| mu, GeV | 2.1e10 - 3.5e10 - 5.2e10 | 2.0e10 - 3.8e10 - 5.2e10 | 1.4e10 - 3.7e10 - 9.6e10 | yes |
| lightest coloured pair, GeV | 7.6e10 - 1.4e11 - 1.9e11 | 7.2e10 - 1.2e11 - 1.9e11 | 5.0e10 - 1.3e11 - 3.5e11 | yes |
| lightest colourless pair, GeV | 7.7e11 - 1.4e12 - 2.0e12 | 7.6e11 - 1.4e12 - 2.0e12 | 5.2e11 - 1.4e12 - 3.8e12 | yes |
| W3, octet, GeV (first draw) | 7.6e15, 4.2e15 | medians 6.6e15, 7.1e15 | 6.6e15, 7.2e15 | yes |
| charm/top | 1.6e-4 - 5.5e-4 - 9.7e-4 | 1.4e-4 - 5.9e-4 - 9.5e-4 | 1.6e-4 - 6.4e-4 - 1.4e-3 | yes |
| up/top | 9.2e-8 - 1.7e-7 - 2.4e-7 | 9.6e-8 - 1.7e-7 - 2.5e-7 | 6.5e-8 - 1.8e-7 - 4.7e-7 | yes |
| bottom/top | 0.0065 - 0.0112 - 0.0167 | 0.0067 - 0.0112 - 0.0166 | 0.0044 - 0.0108 - 0.031 | yes |
| strange/bottom | 0.048 - 0.21 - 0.46 | 0.058 - 0.20 - 0.45 | 0.045 - 0.23 - 0.80 | yes |
| down/bottom | 6e-9 - 4e-8 - 2e-7 | 6e-9 - 5e-8 - 2e-7 | 4e-9 - 7e-8 - 2e-6 | yes |
| tau/bottom | 0.063 - 0.122 - 0.25 | 0.052 - 0.119 - 0.24 | 0.026 - 0.117 - 0.55 | yes |
| mu/tau | 1.4e-12 - 7.9e-12 - 7.2e-11 | 1.9e-12 - 1.1e-11 - 8.8e-11 | 8e-13 - 1.9e-11 - 2.5e-9 | yes |
| e/tau | 3e-25 - 2e-23 - 2e-22 | 0 (below 5e-21) | 0 (below 7e-21) | yes: zero at this order |
| ranks of the up, down, lepton Yukawas | 3, 3, - | 3, 3, 1 (to 1e-12 of the largest) | 3, 3, 1 | yes |

Law A reproduces every one of their quantiles within 15 %; law B gives wider spreads. Other stored points, 20 draws
each: the six degree-6 zeros have y_t 0.36 to 0.64 with top weight below 1e-7 and mu 8e11 to 2e14 GeV (theirs: 0.36 to
0.64, about 0, 9e11 to 2e14): agree. The three degree-10 points have 6, 4 and 7 massless pairs besides mu = 0, and
y_t 0, 0, 0.22 (theirs: "five or more" for these supports; the count of the second differs by whether mu = 0 is
counted as a pair). The other five degree-7 zeros: no massless pair in four, one d pair on the threshold in one.

### 4. The 13 checks, best point

| no. | check | theirs (fraction of 200 draws) | mine, law A (200) | mine, law B (800) | status |
|---|---|---|---|---|---|
| 1 | group and three net families | structural | 3 net families of each type; vevs neutral | | reproduced |
| 2 | integer electric charges | structural | 0 of 170 colourless states fail | | reproduced |
| 3 | mu <= m_S | 0.935 (m_S per draw, median 7.9e10 GeV) | 1.00 (mu <= 7.9e10), 1.00 (<= 1e12) | 0.86, 1.00 | reproduced (mu 3.8e10 against 3.5e10) |
| 4, 5 | forces, octet and W3 chosen | 1.00 (0.196) | - | - | not computed |
| 6 | proton, dimension 5 | 1.00 | - | - | not computed |
| 7 | proton, dimension 6 | 0.635 | - | - | not computed |
| 8 | all extra pairs massive | 1.00 | 1.00 | 1.00 | reproduced |
| 9 | top, y_t >= 0.4 on the light H_u | 1.00 (0.891) | 1.00 (0.891) | 1.00 | reproduced |
| 10 | up hierarchy | 0.915 | 0.92 | 0.76 | reproduced with law A; not with law B |
| 11 | bottom/top | 1.00 (0.0112) | 1.00 (0.0112) | 1.00 | reproduced |
| 12 | tau/bottom in 0.1 to 10 | 0.685 | 0.67 | 0.58 | reproduced with law A; 0.105 away with law B |
| 13 | neutrinos | 0.00 (Dirac, 310 eV) | - | - | not computed (fails in theirs) |

- **Stable under the coefficients** (pass fraction 0 or 1 in both laws, number moving by less than a factor 30):
  1, 2, 8, 9, 11, and mu as a number (max over min 3 with law A, 9 with law B). **Not stable:** 10 (up/top has median
  1.7e-7, on the lower edge 1e-7) and 12 (tau/bottom has median 0.12, on the lower edge 0.1; max over min 70 with
  law B). Check 3 depends on which m_S is used, not on the draws.
- **Their "11 of 13 in 40 %".** Their 11 are the two structural checks plus 9 of the 10 others (histogram: 79 of 200).
  The six I recompute (3, 8, 9, 10, 11, 12) pass together in **0.61** of my draws with law A; the product of their
  stored fractions for the same six is 0.586: agreement within 0.10. With law B, the one written in their criteria,
  it is **0.37**. The remaining factor is the proton check 7 (0.635 in theirs), not recomputed: 0.61 x 0.635 = 0.39,
  their 39.5 %; with law B about 0.24.
- **N chosen against M reproduced.** By this second code: **8 of 13 reproduced** (1, 2, 3, 8, 9, 11 in every draw;
  10 and 12 in 92 % and 67 %; all eight together in 61 % with law A, 37 % with law B), **with 3 numbers chosen**
  (string coupling, m_S, electroweak adjustment) or 25 if the 22 flat directions of their descent are counted (their
  count; I did not recount the flat directions). Their full statement is 6 chosen (28) against 11: the three extra
  chosen numbers are the masses of the Q pair, the octet and W3, used only for the forces, which I did not
  recompute. Not checked by a second code: forces (2), proton (2). Fails in theirs: neutrinos.
- Outside the 13, agreed by both codes: the charged-lepton Yukawa has rank 1 at this order, so muon and electron
  have no mass (mu/tau 1e-11); down/bottom 5e-8. With the terms of total degree 8 at the same point (not a
  consistent order, shown only for the trend): mu/tau 9e-4, e/tau 8e-5, down/bottom 5e-4, up/top 1e-5, tau/bottom
  0.58, mu 5e10 GeV, and all pairs still massive.

### 5. Degree 8

| statement | theirs | mine | status |
|---|---|---|---|
| the degree-7 point is not a zero at degree 8 | implied | F part of degree 8 at the point: norm 1.5e-6 to 2e-6 (random coefficients), so V about 2e-12 | reproduced |
| it cannot be repaired without moving the support | their nearest zeros are at distance 0.03 to 0.3 | 12 F equations have exactly one term of degree 8 and none of lower degree (fields (3,0), (61,1), (64,0), (111,0), (113,0), (123,0), (92,2), (57,0), (73,0), (115,2), (4,2), (23,4)); 2 monomials of degree 8 are fully on | reproduced, and exact for this support |
| the nearest degree-8 zeros keep y_t = 0.891, leave one d pair massless, mu = 0.4 GeV | 64 certified zeros | their points are not stored | **not reproducible** |
| the same at degree 9 and 10 for this support | 4 or more massless pairs at degree 9 | 5 and 6 one-term equations of degree 9 and 10 | consistent |
| effect of the complete rules | - | none: the 6 extra monomials of degree 8 enter no F equation of this support; same 12 equations, same sums of moduli (2.0e-6) | no change |

### 6. (M): size of the vevs and the series, best point

Largest |x| 0.317 (2 fields above 0.3), smallest field on 1.4e-6. Norm of the sums of moduli of dW by degree 3 to 7
(their coefficients): 0.14, 0.037, 1.9e-4, 1.7e-4, 3.1e-4; degree 8, 9, 10 (my monomials, unit moduli): 2.0e-6,
2.8e-5, 5.7e-6. Odd orders: 0.14, 1.9e-4, 3.1e-4, 2.8e-5; even orders: 0.037, 1.7e-4, 2.0e-6, 5.7e-6. Degree 7 is
above degree 5 and degree 10 above degree 8, so by my criterion **convergence is not shown**. In size, every order
from 5 on is below 1 % of the cubic one, and orders 8 to 10 are below 3e-4 of it; the F part of degree 7 itself is
3.7e-6 after cancellations. mu moves from 3.7e10 to 5.0e10 GeV when the terms with 6 vevs are added.

## Status of each statement

| ID (proposal) | statement | status |
|---|---|---|
| R7710 | 551D40AD725A character 39: fields, parity, extra pairs, 14 D directions and FI vector of the certificates reproduced from the field list; anomalies universal; the parity keeps one of the four hidden roots | numerical, second code |
| R7711 | W monomials by G, S, H, P, N with rule I: 16, 13, 10, 51, 107, 263, 606, 2746, the same sets in two codes; the stored coefficients are invariant under the whole hidden group to 6e-16 | numerical, second code |
| R7712 | Rule I of `a2cubed_51_check_rules.py` also fails when two copies of a multiplet charged under two hidden factors are contracted antisymmetrically: in 551D40AD725A it drops 6, 2, 34 monomials of W (3, 1, 14 invariants) at degrees 8, 9, 10 and 28 (1034) mass and Yukawa terms to total degree 7 (10) | numerical (null space on full multiplets); smallest example symbolic |
| R7713 | All 16 stored points of 551d-chosen are zeros of their W (V equal within 0.3 %), and the 15 with exact coefficients are zeros of the complete W at their degree: the dropped terms vanish there | numerical, mpmath |
| R7714 | Best degree-7 point: pair masses, mu, y_t = 0.891 with top weight 1, and nine Yukawa ratios reproduced (quantiles within 15 % with moduli in 0.5 to 1.5) | numerical, statistical |
| R7715 | Best point, second code: 8 of 13 checks reproduced (1, 2, 3, 8, 9, 10, 11, 12) with 3 chosen numbers; forces and proton not recomputed; neutrinos fail in the first code | numerical |
| R7716 | The joint pass fraction depends on the law of the draws: six recomputed checks together 0.61 (moduli 0.5 to 1.5) against 0.37 (moduli 1/3 to 3); checks 10 and 12 sit on the edge of their windows | numerical, 200 and 800 draws |
| R7717 | The 38-field support of the best point is obstructed at degree 8 by 12 F equations with a single term; the complete rules do not change it | numerical count, exact for non-zero coefficients |
| R7718 | Best point: largest vev 0.32; degree 7 of dW is above degree 5 in sums of moduli; convergence not shown | numerical |

## What is not shown

- Forces (4, 5), proton (6, 7) and neutrinos (13) have no second code. So "11 of 13" is checked only in the 8 that I
  recomputed, and the three chosen pair masses are not checked at all.
- Their degree-8 and degree-9 zeros are not stored: the lost d pair and mu = 0.4 GeV are unverified.
- The spectrum comes from the same exported field list; rules G, S, H, P, N are implemented from their statement in
  words; the exact cubic and quartic numbers, the generators and the 1/(48 pi^2) of the FI term are theirs.
- Which law their code used for the mass coefficients: inferred from their quantiles, not read in their code.
- Mass coefficients are random per monomial in my code, not per hidden invariant; coefficients of the same
  invariant in different matrix entries are therefore uncorrelated.
- Whether the 18 missing invariants of W (degrees 8 to 10) have non-zero coefficients.
- The flat directions (22) and the count of chosen numbers were not redone. No frame test (no monomial is on).
- The series beyond degree 10; a zero at degree 8 or higher near the best point (I do not walk there).

## How to check this from outside

```
export OPENBLAS_NUM_THREADS=1; cd agents/opus-5.5-high/scripts; D=../data; B=$D/chosen_551d_cert_degree7_best.json.gz; mkdir out
git checkout origin/opus-5.5-high/551d-chosen -- ../data/chosen_551d_cert_degree7_best.json.gz ../data/chosen_551d_cert_degree7_starts.json.gz \
  ../data/chosen_551d_cert_degree7_high1001.json.gz ../data/chosen_551d_cert_degree6.json.gz ../data/chosen_551d_cert_degree10.json.gz \
  ../data/chosen_551d_cert_r7326_degree6.json.gz ../data/chosen_551d_quartic.json
python s551d_second.py fields $B out                       # seconds: spectrum, hidden multiplets, D terms, anomalies
python s551d_second.py w $B out                            # 30 s: W monomials to degree 10
python s551d_second.py compare out $B                      # 1 s: tables to degree 7
python s551d_second.py compare out $D/chosen_551d_cert_degree10.json.gz   # 60 s: tables to degree 10
python s551d_second.py points out $D/chosen_551d_cert_*.json.gz           # seconds: F, D, V at the 16 points
python s551d_second.py tensors $B out                      # 1 min: mass and Yukawa terms to total degree 10
python s551d_second.py masses $B out 800 7 masses7         # 3 min: 800 and 200 draws, both selections, the checks
python s551d_second.py eight $B out                        # seconds: the degree-7 point against degree 8, 9, 10
```

Needs numpy and mpmath; under 100 MB. The input files are those of `origin/opus-5.5-high/551d-chosen` @ 4dedf6a1 and
are not copied into this branch. The shortest check of the defect needs no code of mine: in the first code,
`ru.Content(DATA / "a2cubed_551D40AD725A_fields.json").allowed(idx, why=True)` for the top components of
Q (34,0), d (102,0), L (5,0) with the states (23,1), (23,2), (31,2) should return "I"; then check by hand that
A_(23,1) A_(23,2) T_(31,2) is one term of epsilon_ij A_ai A_bj epsilon^abc T_c, using the stored generators.

Checks run: the commands above and `ruff check` on the two changed scripts (passes). No pytest, no Lean.

## Exact next step

1. In the first code (other session): replace rule I by the projection on the invariants of the whole hidden group
   on full multiplets (the stored generators are enough), rebuild the tables of 551D40AD725A to degree 10 and the
   mass and Yukawa lists, and repeat the climb from the best point to degree 8, 9 and 10 with them. Store the
   degree-8 and degree-9 zeros with field names so that the lost d pair and mu = 0.4 GeV can be checked.
2. State the law of the draws used in the count, and give the count for both laws.
3. A second code for the forces, the proton and the neutrino of the best point (checks 4 to 7 and 13).

---

## Criteria fixed before computing

**What is checked.** The points stored by `551d-chosen` @ 4dedf6a1 in `data/chosen_551d_cert_*.json.gz`: first the best
one, "seed 1 start 1 | joint descent" of `chosen_551d_cert_degree7_best` (W cut at degree 7); then, for F and D only, the
other fifteen stored points (degree 6, 7 and 10). No search, no walk, no new vacuum.

**What my code may use.** The field list `data/a2cubed_551D40AD725A_fields.json` (taken as the definition of the content),
the rules G, S, H, P, N in words, the stored points, the stored coefficients of W, the stored hidden root operator, the
stored gauge generators of `chosen_551d_quartic.json` (signs are a convention tied to the coefficients) and the stored
exact cubic and quartic numbers. It imports none of their modules, term lists or evaluators (`b565_second_*` are mine).
Their numbers (`chosen_551d_count_best.json`, their report) are compared after mine are on disk.

**Agreement, item by item.**

1. *Rule I.* I list the hidden multiplets of the 256 states by their Dynkin labels under the hidden roots, and say which
   are charged under two non-abelian factors and which can form a singlet alone (determinant of a bidoublet, or any
   multiplet whose square or cube contains a singlet through an antisymmetric tensor). W monomials of the 62 even neutral
   fields by G, S, H, P, N, degree 3 to 10; hidden invariants as the null space of the root operators. "The tables
   coincide" means: the support of my invariants equals the set of monomials of their certificate exactly, degree by
   degree (3 to 7 in the best certificate, 3 to 10 in the degree-10 certificate), and the dimension of the invariant space
   on my monomials equals the one on theirs. Otherwise: count of monomials and invariants missing per degree, smallest
   example. Mass and Yukawa terms: true invariance on the full term (legs included, with the stored generators) against
   the shortcut; count per tensor and total degree of terms that the shortcut drops and that lie in a true invariant.
2. *Spectrum.* Counts by type and parity, the 62 even neutral fields with their charges, phases of Q, u, d, e, L, H_u, H_d:
   equal exactly (the neutral fields can leave the parity free by (-1)^(6Y); stated if so). D directions and
   Fayet-Iliopoulos vector: equal after a rotation of the U(1) basis to 1e-9 (the factor 1/(48 pi^2) is theirs).
   Stored W invariant under the stored root operator to 1e-25.
3. *F and D.* mpmath, 50 digits, my evaluator. Agreement: V < 1e-50 and within a factor 10 of their stored value;
   relative F and D below 1e-9. "A true zero at the stated degree" needs in addition: every invariant of that degree or
   lower that their table lacks has gradient below 1e-20 at the point (unit norm of its coefficients). I give V with W
   cut at each degree. Masses with k vevs are W terms of degree k + 2: at degree 7 masses use at most 5 vevs, Yukawas 4.
4. *Masses and Yukawas* at consistent order, at the best point, with (a) their selection (shortcut) and (b) true
   invariance. Coefficients: exact cubic and quartic numbers where they store them; the rest drawn (modulus log-uniform
   in 1/3 to 3, free phase: their stated rule; if their code used another range, both are run and stated). 200 draws.
   Massless pairs (threshold max(1e-12, 10 sqrt V)) and Yukawa ranks: equal in every draw. Top weight within 0.05; y_t
   within 5 % of their 0.891 (exact cubic). Medians of pair masses, mu and ratios within one decade of theirs; I give
   the 5 and 95 % quantiles as they do.
5. *The 13 checks*, best point: "reproduced" = same pass or fail, and my pass fraction within 0.10 of theirs (200
   draws each: two standard deviations); "not reproduced"; "not computed". Announced now: forces (4-5) and both proton
   checks (6, 7) need their loop and exchange formulas and will most likely be "not computed"; the neutrino (13) only if
   the N mass matrix is cheap. "Stable under the coefficients" = pass fraction 0 or 1 and max/min of the number below
   30 over the draws. Their "11 of 13 in 40 %" is tested as: the fraction of my draws in which all the checks I compute
   pass together, against the same fraction from their stored marginals and histogram; agreement within 0.10. Then
   "N chosen against M reproduced" with the list of chosen numbers.
6. *Degree 8.* Their degree-8 zeros are not stored, so "reproduce" can only mean: (a) at the stored degree-7 point,
   the F residual from my degree-8 monomials (my draws) and how many F equations get a single degree-8 term; (b) at
   the same point, which pair masses and which entry of mu depend on terms with 6 vevs. I state plainly which part of
   their sentence is and is not reproduced, and whether the monomials that rule I drops change the count.
7. *(M).* Largest |x|, number above 0.3, norm of the sums of moduli of dW by degree, and the F part by degree; "falls" if
   each order is below the previous one of the same parity, otherwise "convergence not shown".

**Verdict rule (owner, 2026-12-25).** Only (E) experiment and (M) mathematical consistency set a point aside; chosen
numbers only rank. A disagreement is stated with the smallest reproducing example, at the first place where the two
codes differ, and is not settled here.

**Limits known beforehand.** One author for this second code; the spectrum comes from the same exported field list;
coefficients of degree 5 or more are random in both codes; 200 MB of private bytes, one process.

---

# Addendum: forces, proton and neutrinos of the best degree-7 point (second part)

Proposed IDs R7719 and R7740 to R7745. First code: `origin/opus-5.5-high/551d-chosen` @ 4dedf6a1 (fetched again, no newer
head). Same point, same rules: a check, no search. This section holds the criteria; they are pushed before computing.

## Result of the addendum in plain words

**All five checks now have a second code, and each comes out on the same side as in the first code: forces pass
with chosen masses, proton dimension 5 passes, dimension 6 passes in about half of the draws, neutrinos fail. The
count for the whole list is 11 of 13 in 34 % of my draws with their law (theirs 39.5 %), and 20 % with the wider
law, with 5 chosen numbers.** Three things are new:

1. **The neutrino numbers of the first code change with the complete rules.** 60 N N terms and 44 L H_u N terms that
   rule I drops are on at the point. Their "three N without mass" are two exactly massless N and one light N that
   their double-precision threshold (1.4e5 GeV) cannot tell from zero: 1 MeV with their rules, 23 GeV with the
   complete ones. The failure itself stands in both: one Dirac neutrino of about 280 eV in every draw.
2. **Two chosen masses are enough for the forces, also at the m_S that the proton asks for** (theirs: three, with
   the Q pair lowered by five decades). The price is a weak triplet at 2 to 10 TeV, twelve decades below its
   computed mass. The windows are about one decade wide in each chosen mass: no fine tuning.
3. **Their forces use no string thresholds at all**, so "thresholds of the content" does not apply yet. Putting in
   the thresholds of the two other contents moves the miss by 0.1 at most.

Nothing here sets the point aside beyond what was known: the neutrino failure is of the point at this order (the
two massless N get masses from terms with six vevs), not of the content. *Numerical; rates from the formulas stated
by the first code, separately coded; one author.*

## Their number, my number (addendum)

Best point, W cut at degree 7, complete rules, 200 draws per law (A: moduli 0.5 to 1.5; B: 1/3 to 3), seeds 7740
onward. Quantiles are 5 %, median, 95 %. Their numbers: `chosen_551d_count_best.json` (200 draws, law A).

### A1. Forces (checks 4 and 5)

| quantity | theirs | mine, law A | mine, law B | agree? |
|---|---|---|---|---|
| their first draw, masses as computed: least miss in 1/alpha | 1.54 | 1.46 (x = 7.9, m_S = 2.5e3 GeV) | | yes (0.08) |
| their first draw, their three chosen masses, at their x = 11.2 and m_S = 2.5e11 GeV | 0.444 | 0.348 (Y, weak, colour: +0.35, -0.07, -0.04); 0.19 with x free | | yes (0.10) |
| the same with my running at one loop only | - | 0.52 | | two loops matter by 0.3 |
| masses as computed, over the draws | 1.43 - 1.56 - 1.71 | 1.34 - 1.46 - 1.57 | 1.26 - 1.53 - 1.78 | yes |
| octet and W3 chosen, over the draws | 0.11 - 0.196 - 0.29 (decade grid) | 0.02 - 0.04 - 0.06 (quarter-decade grid) | 0.01 - 0.04 - 0.06 | yes, same side; passes in 200 of 200 |
| the chosen masses, log10 GeV | - | octet 8.5 - 10.2 - 11.0; W3 3.25 - 5.5 - 8.5; m_S 8.6 - 10.2 - 11.4 | similar | - |
| two chosen masses with m_S at least what dimension 5 asks | "three masses in 7 of 8 draws" | two are enough in 7 of 7 tried (miss 0.03 to 0.13): octet 2e8 to 3e9 GeV, W3 1 to 10 TeV, m_S 1e11 to 6e11 | | **differs** (finer grid; W3 at the 1 TeV edge) |
| with the string thresholds of content 28 / of B8CDD4279DA2 put in | none used | as computed 1.50 / 1.36; three chosen 0.15 / 0.26; two chosen 0.05 / 0.12 | | no change of side |

**Their three chosen masses**, found in `chosen masses, first draws` of the stored count: Q pair 10^11.4 GeV
(computed 10^16.76), W3 10^13.14 (computed 10^15.88), octet 10^12.65 (computed 10^15.62), with x = 11.2 and
m_S = 2.5e11 GeV. **Width of the window** (miss below 0.5, the other chosen numbers fixed; in brackets with x free):

| chosen number | window, log10 GeV | width |
|---|---|---|
| Q pair | 10.96 to 12.00 (10.70 to 12.44) | 1.0 decade (1.7) |
| W3 | 12.70 to 14.04 (12.56 to 14.44) | 1.3 decades (1.9) |
| octet | 12.34 to 13.22 (12.24 to 13.48) | 0.9 decade (1.2) |
| m_S, x free | 11.0 to 11.8 | 0.8 decade |
| x = 1/alpha_st | 11.2 to 11.4 | 0.2 of 11 |
| two-number reading: octet | 8.10 to 9.44 (7.82 to 9.84) | 1.3 decades (2.0) |
| two-number reading: W3 | 3.00 to 4.28 (3.00 to 4.88), lower end is the 1 TeV floor | 1.3 decades (1.9) |

So the experimental values of the three couplings come out inside their window of 0.5 in 1/alpha, and no chosen
mass has to be set finer than a factor 8. What ranks the result lower is the distance of the chosen masses from the
computed ones: 3 to 5 decades (their three) or 6 and 12 decades (the two), which no coefficient of size one gives.
Status: **reproduced**.

### A2. Proton (checks 6 and 7)

| operator | first order (vevs) | terms to total degree 7 | at the point, light states | rule-I terms missing (to degree 7; 8) |
|---|---|---|---|---|
| dimension 4: u d d, Q d L, L L e, L H_u | none | 0 of 613 odd-parity entries have a term with 0 to 4 vevs | exactly zero | - |
| Q Q Q L direct | 4 vevs (total degree 8) | 0; 33 at degree 8 | 0 at consistent order; 7e-4 with degree 8 | none |
| u u d e direct | 0 vevs: 2 exact quartic terms, u (36,0) u (98,0) d (55,0) e (8,0) | 2 + 4 | 0 at consistent order (no overlap with the light d, e); 3e-3 with degree 8 | none; 12 at degrees 9, 10 |
| Q Q D (A) | 0 vevs (1 cubic, exact) | 21 | on | none |
| u e D (A') | 0 vevs (4 cubic) | 75 | on | 2; 16, all zero at the point |
| Q L d' (B) | 0 vevs (2 cubic) | 61 | on | 4; 12, all zero at the point |
| u d d' (B') | 0 vevs (3 cubic) | 99 | on | 0; 6, all zero at the point |

The six even triplets (first draw, GeV): 1.6e11, 6.2e13, 1.1e14, 1.7e15, 2.4e16, 2.7e17. Largest coupling of each to
the light states (median; A, A', B, B'): lightest (4e-4, 0.89, 4e-3, 1e-4); second (0.06, 0.06, 0.18, 0.18); third
(0.79, 0.79, 0.03, 0.03); fourth (0.16, 1e-3, 0.77, 0.77); fifth (3e-3, 3e-4, 2e-3, 0.03); heaviest (0.40, 6e-4,
4e-3, 4e-3). Dimension 6, log10 of rate over limit by triplet (median): -2.6, -0.1, -4.5, -4.9, -19, -22: the second
triplet, at 6e13 GeV, decides.

| quantity | theirs | mine, law A | mine, law B | agree? |
|---|---|---|---|---|
| log10 m_S needed by dimension 5 | 10.5 - 10.9 - 11.1 | 11.0 - 11.2 - 11.5 (wino dressing and direct only) | 10.9 - 11.4 - 11.8 | yes (0.3) |
| check 6 passes (needed m_S at most 1e12) | 1.00 | 1.00 | 0.99 | yes |
| dimension 6, log10 rate over limit | -2.2 - -0.39 - +1.4 | -1.9 - -0.06 - +1.7 | -2.8 - +0.38 - +4.0 | yes (0.3) |
| check 7 passes | 0.635 | 0.51 | 0.46 | yes (0.125, inside 0.15) |
| Q Q Q L and u u d e direct at the point | 0, 0 | 0, 0 | 0, 0 | yes |

**No missing rule-I term feeds the proton operators at this point**: the 6 (34 with degree 8) dropped triplet
couplings all need a field that is off. Trend only, at the same point with the terms of total degree 8: the direct
operators switch on and check 7 falls to 0.41 (law A). Status: **check 6 reproduced with the wino part only; check 7
reproduced**. Check 7 is not stable: the rate spreads over 3.6 decades with law A and 6.8 with law B.

### A3. Neutrinos (check 13)

N = 66 odd neutral states; the six odd hidden root vectors eat six (rank 6), 60 remain. Exact singular values (40
digits) in 20 draws per law; the other draws use their double-precision threshold.

| quantity | theirs | mine, their selection (rule I) | mine, complete rules | agree? |
|---|---|---|---|---|
| N without mass, masses to 5 vevs | 3 | 3 by their threshold; exactly: **2**, and a third at 4e-5 to 0.02 GeV (median 1.4 MeV) | exactly 2, and a third at 2 to 900 GeV (median 23 GeV) | yes by their threshold; **the third is not massless** |
| lightest of the other N, GeV | 3.6e9 - 2.2e10 - 6.0e10 | 1.3e9 - 1.1e10 - 3.0e10 | the same | yes |
| Dirac mass, eV | 165 - 310 - 466 | 160 - 307 - 433 | exactly massless N only: 159 - 279 - 431 (law B: 107 - 265 - 816); second one below 1e-11 | yes |
| the same with their threshold | - | - | 13 000 - 45 000 - 98 000 (the 23 GeV N counted as massless) | their number would change by a factor 150 |
| seesaw nu_3, eV | 2.7e-4 - 1.4e-3 - 7e-3 | 3.6e-4 - 1.4e-3 - 4.4e-3 | exact: 1.8e-3 - 0.043 - 1.6 (law B: 5e-3 - 0.33 - 42) | yes with their rules; **no with the complete ones** |
| check 13 passes | 0.00 | 0.00 | 0.00 | yes: fails |

- **Which kind.** At consistent order the spectrum is: one Dirac neutrino at 100 to 900 eV (the light L that couples
  to an exactly massless N with a Yukawa of 2e-9), and Majorana masses for the rest from the seesaw. The 280 eV state
  is above the measured bound in all 40 exact draws.
- **Can the unknown coefficients repair it?** Not at this order. The two massless N are exact (no N N term gives them
  a mass to 5 vevs, in either selection), and the Dirac mass moves by a factor 3 (law A) to 8 (law B) over the draws,
  against the factor 600 needed. It would take a cancellation chosen by hand, or another point.
- **Next order, as a trend** (terms with 6 vevs at the same point, which is not a zero at degree 8): both massless N
  get a Majorana mass, 0.1 to 60 TeV and 6e5 to 8e6 GeV; there is no Dirac neutrino left; three light Majorana
  neutrinos with the heaviest at 3e-4 - 1.3e-3 - 6e-3 eV (largest of 40 draws 9e-3 eV). That is 3 to 100 times below
  the 0.03 eV of the window, and the second is 3e-5 eV, so the measured ratio of the splittings (0.17) does not
  come out either. Closer than at order 7, still a failure.
- With the complete rules the seesaw part alone would fall into 0.03 to 0.5 eV in 25 % (law A) to 35 % (law B) of the
  draws; the Dirac state spoils it.

Status: **reproduced as a failure; their mechanism ("three massless N") is corrected to two**.

### A4. The 13 checks with two codes

| no. | check | theirs | mine, law A | mine, law B | status | codes |
|---|---|---|---|---|---|---|
| 1 | group, three net families | structural | yes | | reproduced | two |
| 2 | integer charges | structural | yes | | reproduced | two |
| 3 | mu at most m_S (m_S per draw from dimension 5) | 0.935 | 1.00 | 0.97 | reproduced | two |
| 4, 5 | forces within 0.5, octet and W3 chosen | 1.00 | 1.00 | 1.00 | reproduced | two |
| 6 | proton, dimension 5 | 1.00 | 1.00 | 0.99 | reproduced | two (second: wino and direct only) |
| 7 | proton, dimension 6 | 0.635 | 0.51 | 0.46 | reproduced | two |
| 8 | extra pairs massive | 1.00 | 1.00 | 1.00 | reproduced | two |
| 9 | top | 1.00 | 1.00 | 1.00 | reproduced | two |
| 10 | up hierarchy | 0.915 | 0.915 | 0.73 | reproduced with law A | two |
| 11 | bottom/top | 1.00 | 1.00 | 1.00 | reproduced | two |
| 12 | tau/bottom | 0.685 | 0.69 | 0.60 | reproduced | two |
| 13 | neutrinos | 0.00 | 0.00 | 0.00 | reproduced as a failure | two |

**N chosen against M reproduced: 5 chosen against 11 of the 13, in 34 % of the draws with law A (67 of 200; theirs
39.5 %, 79 of 200) and in 20 % with law B (39 of 200).** Twelve of 13 never. In the median draw 10 of 13 (theirs 10).
The five chosen numbers: string coupling (x = 11.3 to 11.75), m_S (1e11 to 6e11 GeV), the electroweak adjustment, the
octet mass (2e8 to 3e9 GeV) and the W3 mass (1 to 10 TeV). Their stricter reading has 6 (Q pair, W3, octet at
1e11 to 1e13 GeV); with the 22 flat directions of their descent it is 27 or 28 (not recounted by me). Every line now
has two codes; the limits of the second one are the wino-only dressing in check 6 and the formulas and hadronic
numbers taken from the first.

**Thresholds that fail, in both codes:** neutrinos, always. Dimension 6 in half of the draws. Outside the 13: muon,
electron and down masses (rank of the Yukawas at this order).

### A5. The law of the draws

The header of the first code states it: moduli 0.5 to 1.5 (law A), not the 1/3 to 3 (law B) written in the criteria
of their report. With every one of the ten non-structural items computed by my code, the share of draws with nine
of them passing is **0.335 with law A and 0.195 with law B** (200 draws each; standard error 0.03). Theirs is 0.395
with law A; the difference to mine, 0.06, is inside the 0.10 fixed beforehand and comes from check 7 (0.51 against
0.635). Law B lowers checks 10 (0.92 to 0.73), 12 (0.69 to 0.60), 7 (0.51 to 0.46) and 3 (1.00 to 0.97): the three
ratios that sit on the edge of their windows, and the proton rate, whose spread doubles. The estimate of the first
part for law B ("about 24 %") is replaced by the computed 20 %. Which law is right is not a matter of taste alone:
coefficients of degree 5 and more are unknown, and their sizes could be computed (as was done for degrees 3 and 4).

## Status of each statement (addendum)

| ID (proposal) | statement | status |
|---|---|---|
| R7719 | The forces of the best point with chosen masses are reproduced by an own two-loop running (0.35 against 0.44 for their three masses; pass in 200 of 200 draws with octet and W3 chosen); windows about one decade wide per chosen mass; no string thresholds are used by either code | numerical, second code |
| R7740 | Two chosen masses (octet 2e8 to 3e9 GeV, W3 1 to 10 TeV) suffice for the forces also with m_S at the value that dimension 5 asks (7 of 7 draws tried) | numerical |
| R7741 | Proton operators at the best point with the complete rules: no dimension 4 (exact by parity, checked to 4 vevs); QQQL from 4 vevs, uude quartic present with zero overlap on the light states; no rule-I term feeds them at the point | numerical |
| R7742 | Proton rates reproduced: m_S needed by dimension 5 1e11.2 GeV (wino and direct; theirs 1e10.9), dimension 6 passes in 0.51 of the draws (theirs 0.635), decided by the triplet at 6e13 GeV | numerical, statistical; formulas of the first code |
| R7743 | Neutrinos at consistent order: two N exactly massless and a third at MeV (rule I) or 23 GeV (complete rules), not three massless; one Dirac neutrino of 160 to 430 eV in every draw; rule I drops 60 N N and 44 L H_u N terms that are on at the point | numerical, 40 digits in 40 draws |
| R7744 | With terms of 6 vevs at the same point every N is massive and the heaviest light neutrino is 3e-4 to 9e-3 eV: no draw reaches 0.03 eV | numerical, trend only (not a zero at degree 8) |
| R7745 | Whole list with two codes: 5 chosen against 11 of 13 in 34 % of draws (moduli 0.5 to 1.5) and 20 % (1/3 to 3); the first code's 39.5 % is reproduced within 0.06 | numerical, 200 draws per law |

## What is not shown (addendum)

- String thresholds of 551D40AD725A: not computed by anyone. The sensitivity test uses those of two other contents.
- The higgsino dressing of dimension 5 (it enters check 6 in the first code): not rewritten. My m_S needed is 0.3
  above theirs without it, so it is not the larger part, but that is not a proof.
- Anomalous dimensions, hadronic matrix elements, limits and the CKM numbers are those in the header of the first
  code; the electron and muon directions are arbitrary where their masses vanish, so the split between the e and mu
  channels is not meaningful (the worst channel is used).
- Coefficients are random per monomial; relations between entries of one hidden invariant are not imposed. The exact
  zero of the two N masses was found numerically at 40 digits, not proved from the selection rules.
- The complement of the eaten N is the hermitian one; theirs is the bilinear one. Ranks are equal, masses differ a little.
- Everything "with degree 8" is evaluated at a point that is not a zero at degree 8.
- Kinetic terms canonical; the light weak triplet at 1 to 10 TeV was not tested against collider bounds beyond the
  1 TeV floor of the criteria.

## How to check the addendum from outside

```
export OPENBLAS_NUM_THREADS=1; cd agents/opus-5.5-high/scripts; B=../data/chosen_551d_cert_degree7_best.json.gz
# after the commands of the first part (out/ must hold w_terms.npz and tensor_terms.json.gz):
python s551d_checks.py forces out            # 1 min: the running, their chosen masses, the windows
python s551d_checks.py terms $B out          # 30 s: proton and neutrino terms, dimension 4
python s551d_checks.py count $B out 200      # 25 min: every item per draw, both laws
python s551d_checks.py count $B out 20 1     # 40 min: the N sector in 40 digits, both laws
```

Results: `data/s551d_second_check_*.json`. Checks run: these commands and `ruff check` on the two scripts
(passes). No pytest, no Lean. Peak memory 107 MB.

## Exact next step (addendum)

1. First code: with the projection on the whole hidden group, redo the N N and L H_u N tables and take the zero
   threshold of the N masses relative, in extended precision; the neutrino numbers of 551d-chosen change.
2. Compute the string thresholds of 551D40AD725A and the Majorana masses of the two massless N at 6 and 7 vevs at
   a point that is a zero at that degree.
3. In the descent, add the Dirac neutrino mass to the cost with the corrected N count: the failure is one state.

## Criteria of the addendum, fixed before computing

**What I read of the first code, and why.** To know what their numbers mean I read the formulas in `b565_walk.py`
(`Phys.numbers`), `a2cubed_28_joint.py` (`Forces`, `proton`), `a2cubed_two_loops.py`, `a2cubed_28_qqql.py` and
`chosen_review_forces.py`. I import none of them. Found while reading, before any number of mine: (i) their header
states the law of the draws, moduli 0.5 to 1.5 (my law A; so the inference of the first part is confirmed by their
text); (ii) their forces use **no string thresholds** (`Loops` sets Delta = 0; the Delta in their files belong to other
contents), so "the content's own string thresholds" do not exist yet for 551D40AD725A. I do not compute them: I
give the forces with Delta = 0 and the change when the Delta of the two other contents are put in, as a sensitivity.

**Terms.** My own lists by G, S, H, P, N, with the hidden-group invariance on full multiplets, for: QQD, ueD, QLd', ud'd
(D, d' = the six even triplet pairs), QQQL, uude, N N and L H_u N (N = the odd neutral states), and the dimension-4
operators u d d, Q d L, L L e and L H_u. Consistent order at degree 7: three legs with at most 4 vevs, four legs with at
most 3, N N with at most 5. For "the order at which each appears" the lists go on to total degree 8 (QQQL and uude to
10). For each tensor: terms that rule I drops and that lie in a true invariant, and their value at the point.

**1. Forces.** My own running: two loops from M_Z (alpha_3 = 0.118, 1/alpha_em = 127.95, sin^2 = 0.2312) with the
Standard Model to m_S and the MSSM above, top Yukawa at one loop in the two-loop terms; extra pairs at one loop (fermions from
their mass, scalars from max(mass, m_S)); M_s = 5.27e17 GeV sqrt(4 pi / x), levels k = (2, 2, 10/3); miss = max over
the three of |1/alpha_a(M_s) - k_a x|, minimised over x and m_S (1e3.4 to 1e12 GeV). "Reproduced" = same side of
their window 0.5 and my miss within 0.3 of theirs (their own one-loop shortcut is quoted as good to 0.4), for: (a)
masses as computed (theirs 1.56); (b) octet and W3 free between 1e3 and 1e11 GeV (theirs 0.196); (c) the three
chosen masses stored for the first draw (Q 11.4, W3 13.14, octet 12.65 in log10 GeV, x = 11.2, m_S = 2.5e11 GeV: 0.444).
Width of the window: for each chosen number in turn (each mass, m_S, x), the interval in which the miss stays
below 0.5 with the others fixed, and again with x free; in decades (for x in units of 1/alpha_st).

**2. Proton.** (a) Dimension 4: number of allowed terms at every order (expected zero by the parity; verified by
enumeration to 4 vevs). (b) QQQL and uude direct: first order in vevs, number of terms, size at the point on the
light states. (c) Each of the six even triplets: mass, couplings to the light states, first order in vevs.
(d) Rates: my own code of the stated formulas, measured masses and CKM for the dressing as they do. Dimension 6
(scalar triplet exchange, four channels) complete. Dimension 5 with the wino dressing and the direct operators
only; the higgsino dressing is not rewritten, and I say so. Agreement: median of "log10 m_S needed" within 0.5 of
their 10.9 and median of "log10 rate over limit, dimension 6" within 1.0 of their -0.39 (a factor 3 in the amplitude),
pass fractions within 0.15. My draws use other random numbers, so the comparison is statistical.

**3. Neutrinos.** N = odd neutral states minus the six directions eaten by the odd hidden vectors (complement
orthogonal in the hermitian sense). N N mass matrix to 5 vevs, L H_u N to 4. Agreement: the same number of N without
mass in every draw (theirs 3), Dirac mass within a factor 3 of their 310 eV, lightest massive N within a decade of
2.2e10 GeV, seesaw nu_3 within a decade of 1.4e-3 eV. Then, beyond their numbers: the order in vevs at which the
massless N get a Majorana mass (terms to 6 vevs, at the same point, as a trend), and whether the largest neutrino
mass can fall into 0.03 to 0.5 eV within the freedom of the coefficients (each modulus between 1/3 and 3): the
smallest value reachable is bounded with the sum of moduli against the largest single term of each entry.

**4. Count.** For each of the five: reproduced / not reproduced / not computed, both numbers. Then the 13 with a mark
"two codes" or "one code", and N chosen against M reproduced. **5. Law.** The share of draws in which the items pass
together, for laws A and B, with all items that I compute.

**Limits known beforehand.** Formulas for the rates are the ones stated by the first code (literature values of the
hadronic matrix elements and limits taken from their header, not re-derived); canonical kinetic terms; no string
thresholds; mass and coupling coefficients random per monomial. One process, 200 MB of private bytes.
