# 551D40AD725A: the second lever on the degree-7 zero set of the real W

> **Nota de integración 81 (30 de diciembre de 2026).** **CORRECCIÓN** (`core-m1both`, R13261): la fuerza oculta que queda en los puntos de R7824 y R7833 es SU(2), no U(1): son 15 portadores.

> **Nota de integración (26 de diciembre de 2026).** Los N sin masa a grado 7 son siete, no cinco (R8063, `goldstone-review.md`). La comprobación 13 falla igual; las demás masas sorteadas son provisionales.

Task `551d-levers`, `opus-5.5-high`, 26 December 2026. Base: `opus-5.5-high/local-551d-unify` @ ab7adbbb. Proposed IDs
R7820 to R7829 used (R7830 to R7832 unused). The criteria at the end were pushed before computing (7211d61e) and are
unchanged; deviations are in "What is not shown".
Code: `scripts/s551d_levers.py` (on `s551d_unify.py`, `s551d_checks.py`). Results: `data/s551d_levers_{rules,search,
neutral}.json` and the point `data/s551d_levers_point_A2.json`. Peak memory 117 MB, one process at a time.

**Label of every number: W real to degree 5, degree-7 point of 551d-real @ d30f8c98** (first point of
`real_551d_cert_Z0_A0_degree7.json.gz`; W drawn from degree 6, their draw A0; mass coefficients of total degree 5
and more drawn, except the degree-6 term of the octet and W3, the computed -9.89 for both).

Words: "miss" is the largest difference, over the three forces, between the measured coupling run up to the string
scale and what the string asks there, in units of 1/alpha (cut 0.5). m_S is the mass of the superpartners. A "pair"
is an extra vector-like particle with its partner. N are the parity-odd neutral fermions.

## Result in plain words

**A point passes. Inside the 34-field support of the 551d-real vacuum there is a certified zero (V = 2.4e-66) at
which the three forces come out with nothing fitted and m_S above what proton dimension 5 asks: miss 0.03, against
4.9 at the stored point. It does so for all eight draws of the mass coefficients tried (0.03 to 0.17). It is not a
candidate vacuum as it stands: the Higgs mass term, proton dimension 6, the up-quark hierarchy and the neutrinos
fail there.**

1. **The lever.** By selection rules the d and L pairs act on the two conditions along one and the same line, so
   they cannot supply what is missing; the Q pair (its mass is the vev of (56,0) times an exact cubic number) and
   the common octet/W3 mass can. The point found uses both: (56,0) from 0.050 to 8.6e-5 puts the Q pair at
   9e13 GeV, (48,0) from 0.13 to 1.8e-7 puts the octet and W3 at 1.2e11 GeV, and the three lightest L pairs sit
   at 1e14.0 to 1e14.6.
2. **Three residuals** (nothing fitted at the stored point / octet and W3 fitted by hand there / best point, nothing
   fitted; m_S from dimension 5): **4.8 to 5.1 / 0.03 to 0.06 / 0.03**.
3. **Count at the point:** 3 chosen numbers (string coupling, m_S, electroweak adjustment), no mass by hand,
   against 8 of 13 reproduced. The stored point with two masses by hand has 11 of 13 in 5 % to 15 % of draws with 5
   chosen. So the masses by hand are gone, at the price of three items.
4. **Neutral sector.** Four N are massless at every order while the hidden U(1) stays unbroken (5 states of charge
   +1, 9 of charge -1, one of each eaten: 4 against 8), and they do not couple to L H_u at all. The Dirac neutrino
   is real at order 7 and belongs to a fifth, neutral N that is massless only to this order: 1.1 to 6.6 keV at the
   stored point.
5. Of the 16 searches (2 laws x 4 draws x 2 sets), 2 end on a passing point, 9 on certified points that miss by
   1.3 to 4.0 or cannot be evaluated because dimension 5 asks more than the grid, and 5 on points where the
   octet/W3 monomial collapsed (not usable). The search is local and short; "not found" in a draw is not absence.

## 1. Selection rules and first derivatives (R7820, R7821)

At the stored point, mass monomials whose vevs are all on (to 5 vevs): Q 1, d 29, e 4, L 19, W3 1, octet 1.

| type | fields of the support in its mass terms |
|---|---|
| Q | (56,0) only |
| octet, W3 | (3,0), (35,1), (48,0), (111,0) |
| e | (2,0), (3,0), (61,1), (79,0), (123,0) |
| d | 30 fields; only in d: (90,0), (92,1), (120,0) |
| L | 29 fields; only in L: (60,0), (113,0) |

(4,1) enters no mass term. There are **20 real flat directions** in the support after the gauge directions (the
number of 551d-real). The matrix of first derivatives of the 18 pair masses along them has **rank 12**; its largest
entries come from the small vevs ((64,0) at 1.6e-4 moves the lightest d and L pairs together).

The two conditions (D_1, D_2), per pair and per unit of ln(M_s / m) / 2 pi: d (-1, -0.2), L (+1, +0.2), Q (+1, +1.4),
e (0, -0.6), W3 (+2, +1), octet (-3, 0). **d and L are collinear**, so any motion of d and L masses moves the
conditions along (1, 0.2): the cosine between the gradients of D_1 and D_2 without the octet and W3 is 0.9998 at
the stored point. What is missing there is D_2 (by 3.8) with D_1 already met, so the second lever has to be the Q
pair or the common octet/W3 mass, with d or L compensating D_1. That is the structural reason behind the table of
freed types of the earlier part. *Selection rules and one-loop coefficients; the derivative numbers are numerical.*
The level-sum zero rule is in their W; I could not apply it to my mass lists.

## 2. The search (R7822, R7823)

Objective: miss with every pair at its generated mass, m_S at least 1e11 GeV in the search, then recomputed with
m_S at least what dimension 5 asks at the point. Three starts per case (stored point; the line with the octet at
1e13.7 and at 1e10 GeV), 500 steps each. (S): inside the support. (O): 14 fields outside allowed to switch on
((1,0), (10,1), (20,0), (23,2), (28,1), (52,0), (58,0), (62,0), (101,1), (104,1), (110,0), (115,1), (116,0),
(124,0)); (69,0), the three forced by D and the 14 charged under the unbroken U(1) stay off.

| law, draw | (S) miss, m_S from dimension 5 | (S) items 3 to 12 passed | (O) miss | (O) note |
|---|---|---|---|---|
| A 0 | 1.52 (0.16 with m_S free) | 2 | 3.93 | octet/W3 collapsed |
| A 1 | 3.52 | collapsed | 3.99 | collapsed |
| **A 2** | **0.03** | **6 of 9** | need above the grid (1.57 with m_S at the grid end) | top lost |
| A 3 | need 1e12.7, above the grid (0.43 with m_S free) | 2 | 3.85 | collapsed |
| B 0 | 1.53 (0.15 free) | 2 | need above the grid (1.98) | top lost |
| B 1 | 3.59 | collapsed | 1.68 | top lost |
| B 2 | 1.27 (0.50 free) | 7 of 9 (all but forces and the up hierarchy) | need above the grid (1.58) | top lost |
| B 3 | need 1e12.7 (0.46 free) | 2 | **0.30** | passes the forces; top Yukawa zero, 5 of 9 |

All points listed are certified (V from 7e-68 to 1.4e-49; three of the (O) points sit at 1e-50 to 1e-49, at the
edge of the criterion). "Collapsed": the search drove (48,0) so low that after the refinement the octet/W3 mass is
below the floor; those five points are not usable and are a defect of the search, not a property of the vacuum.
In (O) every best point has the top Yukawa at zero: switching the outside fields on moves the light Higgs away
from the one with the cubic top coupling.

**Stored point, the same eight draws:** nothing fitted, m_S from dimension 5: 4.80 to 5.12 (2.01 to 2.25 with m_S
free); octet and W3 fitted by hand: 0.03 to 0.06.

## 3. The passing point (R7824, R7825, R7826)

`data/s551d_levers_point_A2.json` (vevs to 45 digits). Certified zero of the degree-7 W, V = 2.4e-66, 34 fields on
(the support of the stored point), largest vev 0.336, distance 0.26 from the stored point.

| vev | stored | here | what it does |
|---|---|---|---|
| (48,0) | 0.131 | 1.8e-7 | octet = W3 from 7e16 to 1.2e11 GeV |
| (56,0) | 0.050 | 8.6e-5 | Q pair from 5e16 to 9e13 GeV |
| (33,1) | 0.071 | 0.0032 | |
| (64,0), (113,0), (70,1), (87,1) | 8e-5 to 1.6e-4 | 0.003 to 0.010 | lightest L pairs from 4e12 up to 1e14 GeV |
| (80,0) | 0.0053 | 0.132 | |
| (60,0) | 3.6e-5 | 1.8e-3 | |
| (79,0) | 7.7e-6 | 4.8e-9 | |

Pair masses there, log10 GeV: Q 13.97; d 13.1, 13.7, 15.4, 16.1, 16.4, 16.9, 17.4, 17.5; e 17.5, 17.6; L 14.0, 14.3,
14.6, 16.2, 17.5; octet = W3 = 11.10.

**Forces, nothing fitted:** miss 0.025 at x = 12.35 (string coupling 1.01), m_S = 1e11 GeV; dimension 5 asks only
m_S at least 1e9.0 GeV there. With the other seven draws of the mass coefficients at the same point (double
precision, m_S at least 1e11): 0.03, 0.07, 0.14 (law A), 0.05, 0.17, 0.07, 0.16 (law B). So the pass does not hang on
one draw: the Q pair and the octet/W3 have exact or computed coefficients, and the L and d pairs that matter are
dominated by few terms.

**All checks at the point** (its own draw, masses and neutral states in 40 digits):

| no. | check | here | stored point (share of draws, A / B, table of 551d-real) |
|---|---|---|---|
| 1, 2 | group and families; integer charges | yes (structural) | yes |
| 3 | mu at most m_S | **no**: mu = 4e12 GeV | 0.4 / 0.55 |
| 4, 5 | forces | **yes, nothing fitted**: 0.03 | yes only with two masses by hand |
| 6 | proton dimension 5 | yes (needs m_S 1e9.0) | 1.0 |
| 7 | proton dimension 6 | **no**: rate 5.6 times the limit | 0.6 |
| 8 | no pair below the floors | yes | 1.0 |
| 9 | top | yes, y_t = 0.891 | 1.0 |
| 10 | up hierarchy | **no**: up/top 1.7e-10 (charm/top 4.5e-3) | 0.9 / 0.8 |
| 11 | bottom/top | yes, 0.0074 | 1.0 |
| 12 | tau/bottom | yes, 0.25 | 0.65 |
| 13 | neutrinos | **no**: 5 N without mass, Dirac state of 2.3 MeV | no |

**N chosen against M reproduced: 3 chosen (string coupling, m_S, electroweak adjustment), no mass by hand, against
8 of 13.** For comparison the stored point: 5 chosen, two of them masses by hand, against 11 of 13 in 5 % / 15 % of
draws. What the new point loses: the light Higgs (mu rises from 1e11 to 4e12 GeV), dimension 6, the up quark.
Muon and electron have no mass at this order at either point.

**What blocks the rest.** mu and the L pairs come from the same matrix: raising the light L pairs to 1e14 raised mu
with them. The up hierarchy depends on the small vevs that the search enlarged. Dimension 6 misses by 0.75 decade.
None of these was in the objective; a search with them in the cost is the next step.

## 4. The neutral sector (R7827, R7828)

Second code: my `s551d_checks.count` and, separately, a count sector by sector written for this task.

By charges only. The unbroken U(1) is the direction under which no field of the support is charged. Under it: no
Standard Model multiplet is charged (largest 2e-15 of the unit); 14 even singlets are (all off); of the 66 odd
neutral states 5 have +1, 9 have -1 and 52 are neutral. The four directions eaten by the odd hidden roots are one
+, one - and two neutral. No mass or coupling term that is on violates the charge (0 of the terms).

| sector | physical states | singular values, string units (40 digits) | coupling L H_u N of the lightest |
|---|---|---|---|
| charged (4 with +, 8 with -) | 12 | four at 1e-42 to 1e-53 (zero), then 4.5e-7 | exactly 0 for all (charge) |
| neutral | 50 | one at 4e-43 (zero), then 3.6e-16, 3.8e-16, 6e-4 | 2.5e-8 for the massless one |

(law A; law B the same pattern: 1e-42 to 7e-53; 1e-42, then 2.7e-16; coupling 1.9e-8.)

- **Are the four massless N exact? Yes.** A mass term pairs + with -, so at least |4 - 8| = 4 states of charge -1
  stay massless at every order, as long as that U(1) is unbroken. This is the statement of 551d-real, found again
  from the charges with my field list.
- **Is the Dirac neutrino real? Yes, at this order, and it is not one of the four.** The four cannot couple to
  L H_u (the product would carry charge). A fifth N, neutral, is massless to 5 vevs and couples with 1e-8 to 4e-8:
  Dirac mass 1.1 to 6.6 keV over 12 draws (theirs: 1700 to 4400 eV, law A). Nothing protects that fifth state; a
  term with more vevs can give it a Majorana mass, and then the keV state becomes a seesaw.
- **A defect of my own check code, found here.** `s551d_checks.count` removes the eaten directions with the
  double-precision vevs and then works in 40 digits. That leaves one of the four protected states with a false
  mass of 60 to 250 eV, so it reports "five massless" in 10 of 12 draws and "four" in 2, for the wrong reason (it is
  the neutral fifth that is exactly massless at this order, and the false mass is on a protected one). The Dirac
  mass it prints is right. The sector count above does not have the defect. The same pattern is what the
  coordinator warned about in another content. *Reading of the numbers, not yet fixed in the code.*

## 5. The count, three things apart (R7829)

| | stored point, fitted | the passing point |
|---|---|---|
| flat directions that select the point | 20 real directions of the support, used by the descent of 551d-real | the same 20, moved again (distance 0.26); two of them do the work: (48,0) and (56,0) |
| masses chosen by hand | 2 (octet, W3; 8 and 13 decades below the generated ones) | 0 |
| other chosen numbers | 3 | 3 |
| light states outside the score | massless vector multiplet of the hidden U(1); 4 massless N; W3 at 1 to 10 TeV | massless vector multiplet; 4 massless N and a fifth at this order; none of the pairs light (octet and W3 at 1.2e11 GeV) |
| reproduced of 13 | 11 in 5 % / 15 % of draws | 8 |

## Status of each statement

| ID | statement | status |
|---|---|---|
| R7820 | At the point the Q pair mass depends on (56,0) only, the octet and W3 on (3,0)(35,1)(48,0)(111,0); 20 real flat directions; the derivative of the 18 pair masses along them has rank 12 | numerical count from my term table; drawn coefficients for the rank |
| R7821 | d and L pairs act on the two conditions along one line, so the second lever must be the Q pair or the common octet/W3 mass | symbolic, one loop |
| R7822 | Search, 16 cases: 2 passing points, 9 certified misses, 5 unusable | numerical; local search, 500 steps, 3 starts |
| R7823 | With fields outside the support on, every best point loses the top Yukawa | numerical, 8 cases |
| R7824 | Certified zero inside the support (V = 2.4e-66) with miss 0.025, nothing fitted, m_S 1e11 GeV against 1e9.0 asked by dimension 5 | numerical; masses in 40 digits; one code |
| R7825 | The same point passes with the seven other draws of the mass coefficients: 0.03 to 0.17 | numerical, double precision, m_S at least 1e11 |
| R7826 | At that point: 3 chosen, no mass by hand, 8 of 13; mu, dimension 6, up hierarchy and neutrinos fail | numerical |
| R7827 | Four N massless at every order while the hidden U(1) is unbroken (4 against 8 after the eaten ones), with zero coupling to L H_u | charges: symbolic on the field list; singular values numerical, 40 digits |
| R7828 | The Dirac neutrino of 1.1 to 6.6 keV is real at order 7 and belongs to a fifth, unprotected N; `s551d_checks.count` attributes a false mass of 60 to 250 eV to one protected state | numerical; the attribution of the false mass is my reading |
| R7829 | Count kept apart as in section 5 | - |

Nothing is proved in Lean. Nothing is set aside: the content stays open, and now has a point with the forces and no
mass by hand.

## What is not shown

- **One code, one point.** The passing point has no second code and no independent certification with exact
  charges; 551d-real should recheck it (the vevs are stored).
- The search is local, 500 steps, 4 draws per law; five of sixteen runs ended unusable. No statement about how
  common such points are.
- For the seven other draws the m_S of dimension 5 was not recomputed at the point (floor 1e11 used).
- mu, dimension 6 and the Yukawas were not in the objective. Whether a point exists with the forces and those
  together is open; it is the next step.
- The lever table of the earlier part was not recomputed at the best points; the hand fit at each is in the file.
- Thresholds at the orbifold point; the differential correction with the vevs on is unknown (the fitted verdict
  flipped from 0.27 per unit of level in the earlier part; not redone here).
- The point is a zero of the degree-7 W with their draw A0 from degree 6; it is not climbed to degree 8.
- Level-sum zero rule not applied to my mass lists. Running of the pair masses not included.
- Process: two runs failed on bugs of mine before the one reported (generator replaced before the content was
  loaded; rounding noise switching frozen fields on). The first of them wrongly showed no certified point.

## How to check this from outside

```
cd agents/opus-5.5-high/scripts; D=../data; B=$D/real_551d_cert_Z0_A0_degree7.json.gz; mkdir out7
git checkout origin/opus-5.5-high/551d-real -- $B; git checkout origin/opus-5.5-high/551d-chosen -- $D/chosen_551d_quartic.json
python s551d_second.py fields $B out7; python s551d_second.py w $B out7; python s551d_second.py tensors $B out7; python s551d_checks.py terms $B out7
python s551d_levers.py rules $B out7 $D/s551d_levers_rules.json                               # 1 min
python s551d_levers.py search $B out7 $D/s551d_thresholds.json $D/s551d_levers_search.json 4  # 15 min; law A draw 2, set S is the passing point
python s551d_levers.py neutral $B out7 $D/s551d_levers_neutral.json 6                         # 6 min
```

Without my search: take the vevs of `s551d_levers_point_A2.json`, check F = D = 0 with the W of the certificate,
compute the mass of the Q pair (cubic term with (56,0)), of the octet and W3 (-9.89 times (3,0)(35,1)(48,0)(111,0)),
and of the L and d pairs with any term table, and run the couplings with those masses and m_S = 1e11 GeV.
Checks run: the commands above, `ruff check` on the scripts (passes). No pytest, no Lean.

## Exact next step

1. 551d-real (or a second local code): recheck the stored point with exact charges and its own masses.
2. Put mu at most m_S, dimension 6 and the up hierarchy into the cost and search again from this point; 20 flat
   directions are available and only two are used by the forces.
3. Fix the removal of eaten directions in `s551d_checks.count` (use the 40-digit vevs).

---

## Criteria, fixed before computing

**Where the search runs.** The zero set of F = D = 0 of that W cut at degree 7, connected to the stored point by
paths of zeros. Two sets, kept apart: (S) inside the 34-field support (fields that are off stay off); (O) with
fields outside the support allowed to switch on, except (69,0), the three fields that D forces to zero with it,
and the fields charged under the unbroken hidden U(1) (switching those on is another branch). No climb in degree,
no R-symmetric supports. Largest vev at most 0.5.

**Objective.** The forces residual with NOTHING fitted: every pair at its generated mass (double precision in the
search, 40 digits at the points reported), thresholds of the content at the orbifold point, the grid of the base
(x from 5.6 to 14; the x of every reported point is given, and the value with x from 10 is given too), m_S at
least a floor. In the search the floor is 1e11 GeV; at every candidate the proton operators are recomputed and
the residual is given again with m_S at least what dimension 5 asks there; if that differs from 1e11 by more
than 0.4 decade, a second search runs with the new floor. Constraint in the search: every pair above its
experimental floor (2.5 TeV coloured, 1 TeV colourless).

**1a. Selection rules first.** From my term table of this certificate (rules G, S, H, P, N with the hidden-group
projection, masses to 5 vevs): for each pair type the fields of the support that enter its mass monomials, and
the fields that enter one type and not another. Then, at the point: the matrix of first derivatives of the
logarithms of all pair masses and of the two conditions D_1, D_2 along the flat directions, its rank and its
largest singular values. A "candidate direction" is a flat direction along which D_2 changes at first order
without the octet/W3 monomial being the only cause. The level-sum zero rule is used only as far as it is already
in their W; I cannot apply it to my mass lists and say so.

**1b. Numerical search.** Local search on the zero set (random flat steps with projection back, and steps along
the finite-difference gradient), from the stored point and from the points of the line found in the earlier part,
for 4 draws of the mass coefficients per law, in (S) and in (O). At the best point of each: certification in 50
digits (V below 1e-50), masses in 40 digits, residual with nothing fitted and m_S from dimension 5, proton
dimension 5 and 6. The three residuals side by side: nothing refitted at the stored point, octet and W3 fitted by
hand there, best point found.

**2. Verdict.** "A point passes" = a certified zero with miss at most 0.5, nothing fitted, m_S at least what
dimension 5 asks at that point. Then: all checks there with the neutral states counted as in 3, N chosen against M
reproduced, and I report at once. Otherwise: the least miss, which masses would still have to be put by hand to
pass (fewest types, from the lever table recomputed at the best point), and what blocks: a shared monomial, a
missing term (to which order), the vev bound, or loss of another check. A pass in one draw of the coefficients is
reported as one draw, not as a property of the vacuum.

**3. Neutral sector, second code.** My own code (`s551d_checks.count`, which shares nothing with the first code):
the parity-odd neutral states, the directions eaten by every broken generator that acts on them removed first
(odd hidden roots on the vevs; the broken U(1) directions are parity-even and do not act there, which I verify by
the rank), then singular values in 40 digits, 6 draws per law. Separately, by charges only: the charge of every
odd neutral state under the unbroken U(1) (found as the direction under which no field of the support is
charged), the numbers with + and -, and of the lepton and Higgs doublets. Answers: (i) the massless N are "exact"
if their number equals the difference of the + and - counts (then no order can lift them while that U(1) is
unbroken), otherwise "to this order"; (ii) the Dirac neutrino is "real at this order" if a massless N has a
non-zero coupling L H_u N in 40 digits, and I say whether that N is one of the protected ones.

**4. Count**, three lines apart: flat directions that select the point (real numbers moved), masses chosen by
hand, light states outside the score.

**Limits known beforehand.** One code for the search; rounded charge matrix in the certificate (certification to
about 1e-65); mass coefficients drawn; 4 draws per law in the search; thresholds at the orbifold point; (O) may
fail to certify where the rounded charges matter, and is then reported as not certified.

---

# Addendum: everything in the cost (fifth part)

Proposed IDs R7830 to R7845. Same branch, same label. This section holds the criteria; pushed before computing.

**Read this before the sections above.** Two things in them are corrected here: (1) their certified V refers to a W
whose coefficients my reader had rounded to 16 digits (A5.0); the points are repaired and nothing else changes;
(2) "8 of 13" counts the forces as one check, the convention of the whole series; see A5.3.

## A5. Result in plain words

**No point passes everything but the neutrinos. The best points with nothing fitted fail one check besides the
neutrinos: the forces (8 of the 9 items 3 to 12 pass). The best point with the forces passes 7 of 9: mu and the
up quark fail. The obstacle that could be traced to selection rules is mu: it shares two vevs with a light lepton
pair that the forces want heavy.** 32 certified end points, 3 or 4 chosen numbers, no mass by hand anywhere.

### A5.0 Repairs (R7830, R7831, R7832)

- **Precision of W.** `s551d_unify.Zero` read the coefficients of W and the vevs before raising the precision, so
  they were rounded to 16 digits. Every point I called certified up to commit e52aca51 (this report and the two
  addenda of `local-551d-unify.md`) is a zero of that rounded W; with the exact W they have V about 7e-34. Found by
  checking the stored files alone. Now fixed: A2 and the 32 end points were corrected to zeros of W as stored
  (V at most 8e-66, moved by at most 1e-16); every pass or fail is unchanged and no judged number moves by more than
  2e-7. The older points of `local-551d-unify.md` were not redone. **`s551d_levers_point_A2.json` is the old file: a
  check against the exact W will give V near 7e-34; use A2 in `s551d_levers_points_quoted.json`.**
- **Neutral count.** Eaten directions and N masses now come from the 40-digit vevs. 5 N at numerical zero in 12 of 12
  draws at the stored point and at A2 (before: 4 or 5, one protected state with a false 60 to 250 eV). The Dirac mass at the stored
  point does not change (1.1 to 6.6 keV); at A2 it is 1.5 to 9.1 MeV.
- **Zero rule.** Run from the code of 551d-structure @ f2fd6337 (control on the 651 exact quartics as theirs, 0 false
  zeros). Of the 41 mass terms of degree 5 to 7 that are on, one is zero (an L term of degree 7). It was in my mass
  list and is out of it now (checked); A2 does not change to three digits. All of A5 is without it.
- **Dimension 5 at A2** asks m_S 1e8.7 to 1e9.75 GeV (12 draws), not 1e11. A2 passes the forces in 8 of 8 draws.

### A5.1 The Pareto set (R7833, R7834)

2 laws x 4 draws x (S inside the support, O with 14 outside fields allowed) x (M1: mu below m_S; M2: mu free, one
more chosen number); six starts each. One m_S is used for forces, dimension 5 and mu together. All 32 end points
certified, none collapsed.

| | end point 28 | end point 23 | A2 (previous part) |
|---|---|---|---|
| found with | law B, draw 3, S, M1 | law B, draw 1, O, M2 | law A, draw 2 |
| chosen numbers | 3 | 4 (mu tuned) | 3, mu fails; 4 if mu is tuned |
| items 3 to 12 passed | **8 of 9** | 7 of 9 | 6 of 9 |
| forces, nothing fitted | **fails: 2.46** (cut 0.5) | passes, 0.48 | passes, 0.03 |
| m_S used; asked by dimension 5 | 1e11.8; 1e10.2 | 1e9.4; 1e9.05 | 1e11; 1e9.0 |
| mu | 4e11 GeV, passes | **1.6e14 GeV, 4.8 decades above m_S** | **4e12 GeV, 1.6 decades above m_S** |
| dimension 6, rate over limit | 0.65 | 0.025 | **5.6** |
| up/top (window from 1e-7) | 2.0e-6 | **8.9e-9** | **1.7e-10** |
| top, bottom/top, tau/bottom | 0.891, 0.014, 0.117 | 0.891, 0.022, 0.115 | 0.891, 0.0074, 0.25 |
| neutrinos: Dirac state | **1.6 MeV** | **5.3 MeV** | **2.3 MeV** |
| octet = W3; Q pair, GeV | 2.5e11; 7e16 | 7e9; 2.3e16 | 1.2e11; 9e13 |

Share of 8 draws with the point held fixed:

| | stored point | 28 | 23 | A2 |
|---|---:|---:|---:|---:|
| forces, nothing fitted (mu left free) | 0 | 0 | 0.75 | 1.00 |
| forces, dimension 5 and dimension 6 together | 0 | 0 | **0.50** | 0.125 |
| all of 3 to 12 except the forces | 0.375 | 0.375 | 0 | 0 |

- **Best with forces, dimension 5 and dimension 6, nothing fitted: end point 23**, the only end point of the 32 where
  its own draw does it. The price is mu at 1.6e14 GeV, to be cancelled by hand, and no mechanism is offered.
- **Most checks: end point 28**, but the stored point already has the same pattern in the same share of draws. What
  the search gained there is the miss of the forces, from 4.8 - 5.1 to 2.3 - 2.7, not a check.
- Over the 32 end points: dimension 5, pairs, top and bottom/top always pass; dimension 6 in 53 %, tau/bottom 66 %, up
  31 %, mu 19 %, forces 19 %.

### A5.2 Does the end of the m_S grid decide it? Partly (R7835)

In those 32 points mu and the forces never pass together, but the base grid ends at m_S = 1e11.8 GeV. Judged again
with m_S up to 1e13.8 (no new search; m_S above 1e12 is outside the convention of the series):
- the incompatibility softens: **end point 26** (law B, draw 2, O) has mu = 3.1e12, m_S = 4e12 GeV and miss 0.54, with
  dimension 5 and 6 passing (rate 0.84 of the limit); over 8 draws the forces, mu and dimension 5 pass together in 1.
  It also fails the up quark (3.3e-10). So "forces against mu" is a tension, not an exclusion;
- end points 5, 13, 21 and 29 reach 8 of 9 like 28, again with only the forces failing (miss 2.2 to 4.6).

### A5.3 The count, kept apart (R7836)

| | 28 | 23 | stored point with two masses by hand |
|---|---|---|---|
| flat directions | 20 real in the support | the same plus fields switched on: (52,0), (101,1), (104,1) | 20 |
| masses by hand | 0 | 0 | 2 |
| other chosen numbers N | 3 | 4 | 3 |
| reproduced M of 13 | **10** | **9**, or 10 if a tuned mu is counted as passing | 11, in 5 % / 15 % of draws |
| light states outside the score | massless vector multiplet of the hidden U(1); 4 protected N; a fifth massless at this order | the same | the same, and W3 at the TeV scale |

M = 2 structural checks + items passed, with the forces (numbers 4 and 5 of the list) counted once, as in the whole
series; counted twice, 23 and the last column gain one. The check also counts a sixth N as massless in 28 and 23: its
mass is about 2 eV and 40 eV, below its threshold, not zero.

### A5.4 What pulls against what (R7837)

At the four points one monomial dominates each of these numbers (logarithmic derivative 1.0 in each vev, 0 in others;
draw 0 of law A):

| number | proportional to |
|---|---|
| mu (S) | (3,0) (35,1) (64,0) (65,0) (131,0) |
| a light L pair | (61,1) (64,0) (94,0) (131,0) |
| another light L pair | (2,0) (3,0) (65,0) (80,0) |
| octet = W3 | (3,0) (35,1) (48,0) (111,0) |
| Q pair | (56,0) |
| up Yukawa | (54,0) (79,0) (131,0) |
| Dirac coupling of the unprotected N | (3,0) (35,1) (60,0) (80,0) |

- **mu against the forces: structural link.** mu / (that L pair) = (3,0)(35,1)(65,0) / ((61,1)(94,0)) up to
  coefficients: (64,0) and (131,0) drop out. At A2 the ratio is about 1/100, so bringing mu under 6e11 GeV through
  (64,0) takes that L pair down from 4e14 to 6e13. Escapes: change the ratio through vevs that are large already, or
  a larger m_S (A5.2). In (O) mu gets another term, (3,0)(104,1), and is worse.
- **Forces against the up quark: not explained by the monomials.** The levers (48,0) and (56,0) are in neither of the
  three vevs of the up mass. It falls because (79,0) falls at the points with the forces (7.7e-6 stored, 9.4e-5 in
  28, 3.1e-7 in 23, 4.8e-9 in A2); whether F and D force that was not derived.
- **Dirac neutrino: made worse by the search**, keV to MeV, because (60,0) and (80,0) grew (3.6e-5 to 1.8e-3, 0.005 to
  0.13), and (80,0) also carries an L pair. The gradient along the flat directions is not zero, so directions
  that lower the coupling exist at first order; none was followed. About 0.05 eV needs the product 3e7 times
  smaller than here. That would still leave the seesaw part, not evaluated at these points.

### Status (addendum)

| ID | statement | status |
|---|---|---|
| R7830 | Points up to e52aca51 were zeros of W rounded to 16 digits; A2 and 32 end points repaired, V at most 8e-66 with the exact W, no check changes | numerical, 60 digits; confirmed from the stored file by a separate short script |
| R7831 | Neutral count in multiprecision: 5 N at numerical zero in 24 of 24 cases; Dirac 1.1 to 6.6 keV (stored), 1.5 to 9.1 MeV (A2) | numerical |
| R7832 | One of 41 mass terms is zero by the rule of 551d-structure; A2 is unaffected and asks m_S 1e8.7 to 1e9.75 | numerical; rule theirs |
| R7833 | End point 23: forces, dimension 5 and 6 with nothing fitted (4 of 8 draws); fails mu (1.6e14 GeV), up, neutrinos | numerical, certified zero |
| R7834 | End point 28: 8 of items 3 to 12 with 3 chosen numbers, fails the forces (2.46); same pattern as the stored point | numerical, certified zero |
| R7835 | With m_S up to 1e13.8 GeV the forces and mu are close to compatible (end point 26, miss 0.54; 1 draw of 8 passes) | numerical |
| R7836 | 28: 3 chosen against 10 of 13; 23: 4 against 9 (10 if tuned mu counts) | count, conventions stated |
| R7837 | mu and one light L pair share (64,0)(131,0); the dominant monomials of the table | selection rules for the monomials; dominance numerical at four points |

R7838 to R7845 unused. No experiment or consistency condition excludes the content on this basis: it stays open.

### What is not shown

- Local search, 6 starts of 250 steps, 4 draws per law: 32 failures to pass all are not absence. m_S above 1e11.8
  was not in the cost of the search.
- No second code for any of these points; A2 is with the other session (551d-rsym). Not repeated here.
- Neutrinos not in the cost; no direction followed to lower the Dirac mass.
- Degree 7 only, W drawn from degree 6; orbifold-point thresholds; the differential threshold with the vevs on.
- The per-draw shares hold the point fixed and use double precision.

### How to check this from outside

`data/s551d_levers_points_quoted.json` is self-contained: field names with charges, Q, xi to 58 digits, W, the hidden
root, and A2 and end points 28, 23, 26 to 58 digits. `python s551d_levers_filecheck.py` (20 lines, mpmath only) gives
sum |F|^2 between 7e-91 and 1.4e-88 and D at 1e-33. Q is stored in double precision, so D along the unbroken U(1)
is 5e-18: exact integer charges remove it. All 32 points: `s551d_levers_pareto.json` (before the repair) and
`s551d_levers_recertified.json` (V before and after).

```
python s551d_levers.py pareto $B out7 $D/s551d_thresholds.json $D/s551d_levers_point_A2.json $D/s551d_levers_pareto.json 4 250   # 70 min
python s551d_levers.py front $B out7 $D/s551d_levers_pareto.json $D/s551d_levers_front.json
python s551d_levers.py pulls|longgrid $B out7 $D/s551d_thresholds.json $D/s551d_levers_point_A2.json $D/s551d_levers_pareto.json OUT.json
python s551d_levers.py recertify $B out7 $D/s551d_thresholds.json $D/s551d_levers_point_A2.json $D/s551d_levers_pareto.json OUT.json QUOTED.json
```

B and out7 as in the first part ($B from 551d-real @ d30f8c98, `chosen_551d_quartic.json` from 551d-chosen @ 4dedf6a1; neither is
copied into this branch). `ruff check` passes. No pytest, no Lean.

### Exact next step

Search again with m_S up to 1e13 GeV in the cost, from end point 26, with (79,0) and the ratio mu / L of A5.4 as
explicit targets; then the Dirac monomial.

---

## Criteria of the addendum, fixed before computing

**0a. The neutral count.** In `s551d_checks.count` the eaten directions and the N mass matrix are built from the
40-digit vevs (not from their double-precision copies) and the complement is taken in 40 digits. Then the count is
rerun at the stored point and at the point A2, 6 draws per law. "What changes" = number of N without mass, the
least singular values, the Dirac mass, before and after. Expected from the sector count: four protected states at
numerical zero, one neutral state massless at this order, no state at 60 to 250 eV.
**0b. The level-sum zero rule.** The rule of 551d-structure @ f2fd6337, called from their code extracted outside
the commit, applied to every mass term of total degree 5 to 7 (two legs plus vevs) that is on at the point A2.
"Survives" = with the terms that the rule calls zero removed, the forces miss at A2 with nothing fitted stays at
most 0.5 (all 8 draws). If their code cannot be run here in reasonable time (Windows, its own tables), I say so and
give only what can be read from their published list of zeros.
**0c.** The m_S that dimension 5 asks at A2, recomputed for each of the 8 draws, and the miss with that floor.

**1. Cost.** Items as in the base, evaluated by a double-precision copy of the per-draw part of `count` (checked
against `count` at the stored point and at A2 to 1e-6 in every number used): forces with nothing fitted; dimension
5 (m_S needed at most 1e12 GeV); dimension 6; no pair below the floors; top (y_t at least 0.4 on the light H_u);
up hierarchy; bottom/top; tau/bottom; mu. **One m_S for all**: a point passes forces, dimension 5 and mu together
only if a single m_S of the grid is at least what dimension 5 asks, at least mu (version M1) and gives miss at
most 0.5. (The base took item 3 at the least allowed m_S and the forces at any larger one; the base items are also
given at every reported point.) Version M2: mu left free and counted as one more chosen number.
The cost is the sum of the violations (in units of 1/alpha for the forces, in decades for the others); neutrinos
are not in the cost. To stop the collapse: the octet/W3 mass at least 1e6 GeV in the search, tolerance of the
zero 2e-15, and the certification holds the octet/W3 monomial fixed.
**Search.** From A2, from the stored point, from the line points and from random displacements of A2 along flat
directions; laws A and B, 4 draws each, inside the support (S) and with the 14 outside fields (O), versions M1 and
M2. Every end point is certified (V below 1e-50) and run through `count` (40 digits, corrected neutral count).

**2. Output.** The Pareto set over certified points: no point of the set passes a subset of checks of another
with the same or more chosen numbers. For each: the checks passed with nothing fitted, the chosen numbers (3, or
4 with mu), and for the two named points (best with forces, dimension 5 and 6; most checks) the share of the 8
draws in which each check passes at that fixed point. "Pull against each other" is stated from which vevs enter
which term (selection rules), and from the sign of the first derivatives where rules alone do not decide.
**3. Neutrinos** at the named points with the corrected count: the unprotected N, its Dirac mass, the monomials
that carry the coupling, and the first derivative of the Dirac coupling along the flat directions.
**4. Files.** Every quoted point: field names, vevs to 45 digits, V, the W used (monomials as exponents of the 62
fields and coefficients as stored in the certificate), the draw, the checks.
**Stop rule.** A certified point passing all items but the neutrinos, or all: report at once.
**Limits known beforehand.** The cost uses double precision (the report uses 40 digits at the end points); local
search; drawn mass coefficients above degree 4 except the computed ones; thresholds at the orbifold point.
