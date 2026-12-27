# 551D40AD725A: can the vacuum itself generate the masses that unification needs?

> **Integration note (26 December 2026).** The dimension-5 proton scale here depends on arbitrary phases chosen by the solver (up to 0.22 decades at the known points; `551d-joint.md`). No verdict changes.

**Correction, 26 December 2026.** Every "certified" V of this report was computed with the coefficients of W rounded to
16 digits by my reader (`local-551d-levers.md`, A5.0, R7830). The points checked again there keep all their verdicts
after a shift of 1e-16; the points of this report were not redone.

Task `551d-unify`, `opus-5.5-high`, 25 and 26 December 2026. Base: `opus-5.5-high/local-551d-thresholds` @ 74d77e6b.
Proposed IDs R7766 to R7775 (proposals only). The criteria at the end were pushed before any computation (650a3a24)
and are unchanged; the deviations are listed in "What is not shown".
Code: `scripts/s551d_unify.py`. Results: `data/s551d_unify_{local,target,reach,joint,delta}.json`. Peak memory 133 MB
of private bytes, one process at a time.

**Label of every number below: drawn W below degree 6, stored vacuum.** The other session showed
(`551d-structure` @ f2fd6337, R7670 to R7678) that the stored degree-7 point is a zero of the W with *drawn*
coefficients from degree 5 on, not of the string W: with the computed degree-5 coefficients the equation of (0,5)
forces (112,0) or (69,0) off. So this report is a map of that stored vacuum. Section 7 says which statements are
structural and should survive, and which depend on the draw.

Words: x is 1/alpha of the string; m_S the mass of the superpartners; "miss" the largest difference, over the three
forces, between the measured coupling run up to the string scale and what the string asks there, in units of
1/alpha (cut 0.5); a "pair" is an extra vector-like particle with its partner. Law A: unknown coefficients with
modulus 0.5 to 1.5; law B: 1/3 to 3. Quantiles are 5 %, median, 95 % of 20 draws per law.

## Result in plain words

**No: at the stored vacuum the masses that the fit needs are not generated, and the reason is structural. The octet
and the weak triplet W3 get their masses from the same single product of four vevs, so their ratio is a fixed
number of order one along every flat direction, while the fit that respects the proton bound needs the octet
3 to 6.75 decades heavier than W3.**

1. **The requirement is a ratio.** After removing the string coupling, the three measured couplings leave two
   conditions. The octet and W3 enter them so that one condition depends only on the ratio octet / W3. Required:
   0.9 decades at m_S = 1e3.4 GeV, growing to 3.6 decades at m_S = 1e11.8 GeV (one loop; with the cut 0.5 the
   allowed band is 0 to 6.75 decades with m_S free, 3.5 to 6.75 with m_S at least what proton dimension 5 asks).
2. **The vacuum gives a ratio of order one, on a line.** Both masses come from the same seven vev monomials to
   5 vevs (the same 106 to degree 10). At the stored point only one is on, b = (3,0)(35,1)(48,0)(111,0). The six
   others need (62,0), (0,0) or a (23,.) field, none of which has a flat direction there. So W3 / octet = ratio of
   two coefficients (drawn: 0.5 to 1.5 in law A, 0.3 to 2.9 in law B; the one coefficient that is known exactly, of
   degree 4, is equal for both to 11 digits). The reachable set in the plane of the two masses is a line of slope 1,
   and it is swept over at least 12 decades by certified zeros (V = 3e-63).
3. **Line against target.** With m_S at least what dimension 5 asks: the line misses the target region by 2.4
   decades (2.2 to 2.6), best miss on the line 1.33. With m_S free the line touches the target: miss 0.33 at
   octet = W3 = 4e13 GeV and m_S = 2.5 TeV. So unification without chosen masses exists on the flat set only with
   superpartners at a few TeV, where proton dimension 5 fails by 7 decades in m_S.
4. **Together.** At the best point of the line (masses as generated, one real number of the flat set used) the
   forces pass with m_S free in 90 % (law A) and 65 % (law B) of the draws, miss 0.40; with m_S at least what
   dimension 5 asks there (6e10 GeV) the miss is 3.3. No draw has all conditions at once: at most 7 of the 9 items
   3 to 12, usually 5 or 6. What breaks first when b is lowered is the up-quark hierarchy and proton dimension 6.
5. **Off the line** (only if the two degree-6 coefficients differ). (62,0) can be switched on after the vev of
   (120,0) is sent to zero; then a cancellation of one part in 1e7 to 1e9 between a quartic and a sextic term gives
   the fitted W3. Certified zeros with exactly the fitted masses were reached in 11 of 20 (A) and 6 of 20 (B)
   draws, but every one has a d pair without mass at this order and loses 10 to 14 fields of the support: 1 to 4
   of the 9 items.
6. **Unknown differential threshold.** The fitted verdict survives up to 0.27 per unit of level; the unfitted one
   would need 0.66 (m_S free) or more than 1.5 (m_S from the proton). The differences computed at the orbifold point
   in four contents of the class are at most 0.06.

Nothing is set aside: the content stays open. What falls is the reading of the forces check as evidence, on this
vacuum: with nothing chosen it fails by 1.4 (m_S free) or 4.4 (m_S from the proton).

## 1. The target (R7766)

F_a = 1/alpha_a(M_s) - k_a x - Delta_a / 4 pi for hypercharge, weak, colour. Eliminating x:
D_1 = F_3 - F_2 and D_2 = 0.3 F_Y - 0.5 F_2 must both vanish within the band of the cut. Change per pair, per unit
of ln(M_s / m) / 2 pi (one loop; b in the order Y, weak, colour):

| pair | b | D_1 | D_2 | D_1 + D_2 |
|---|---|---:|---:|---:|
| octet | 0, 0, 3 | -3 | 0 | -3 |
| W3 | 0, 2, 0 | +2 | +1 | +3 |
| Q | 1/3, 3, 2 | +1 | +1.4 | +2.4 |
| L | 1, 1, 0 | +1 | +0.2 | +1.2 |
| d | 2/3, 0, 1 | -1 | -0.2 | -1.2 |
| e | 2, 0, 0 | 0 | -0.6 | -0.6 |

So **the octet and W3 enter D_1 + D_2 only through their ratio**, as (3 / 2 pi) ln(M_octet / M_W3): a common factor
on both masses drops out. The relation is

log10(M_octet / M_W3) = -(2 pi / 3 ln 10) (D_1 + D_2) of everything else, and D_2 alone then fixes M_W3.

With the other pairs of the first draw of the first code, thresholds of the content in, x = 12.2:

| m_S, GeV | D_1, D_2 of the rest | required log10(octet / W3) | one-loop solution: log10 W3, log10 octet |
|---|---|---:|---|
| 1e3.4 | 0.69, -1.68 | 0.91 | 13.1, 14.0 |
| 1e5.8 | 0.59, -2.46 | 1.70 | 11.0, 12.7 |
| 1e8.2 | 0.48, -3.23 | 2.50 | 8.9, 11.4 |
| 1e10.6 | 0.36, -3.99 | 3.29 | 6.9, 10.1 |
| 1e11.8 | 0.37, -4.35 | 3.62 | 5.9, 9.5 |

Each decade of m_S asks for a third of a decade more in the ratio. Other light pairs move the requirement: a lighter
Q or L pair or a heavier d pair lowers the ratio asked.

Target region T (miss at most 0.5, two loops, quarter-decade grid, same draw):

| | cells | octet, log10 GeV | W3, log10 GeV | log10(octet / W3) inside |
|---|---:|---|---|---|
| m_S free | 332 | 7.5 to 14.5 | 3.0 to 13.75 | 0 to 6.75 |
| m_S at least 1e10.96 GeV (dimension 5) | 100 | 7.5 to 10.25 | 3.0 to 5.5 | 3.5 to 6.75 |

W3 interval for each octet mass (log10 GeV), m_S free: 7.5: 3.0-3.5; 8.5: 3.0-5.0; 9.5: 3.0-6.25; 10.5: 4.0-8.75;
11.5: 7.25-10.25; 12.5: 9.5-12.0; 13.5: 11.0-13.5; 13.75: 11.5-13.75; 14.5: 12.75-13.75. With m_S from the
proton: 7.5: 3.0-3.5; 8.5: 3.0-5.0; 9.5: 3.0-5.5; 10.25: 3.75-5.5. The full maps are in `s551d_unify_target.json`.
Over the 20 draws the region with m_S from the proton spans ratios from 3.0-3.4-3.75 up to 6.0-6.5-6.75 decades.

**Control** (the row of `local-551d-thresholds.md`, reproduced once): masses as computed, nothing chosen: 1.458
without thresholds, 1.361 with (base 1.46, 1.36); octet and W3 chosen: 0.057 and 0.064 (base the same).

## 2. What the vacuum generates (R7767, R7768, R7769)

**Flat directions.** Rank of the second derivatives of W at the stored point: 32 of 62 (four of them tiny, 2.9e-7
and 2.4e-9 twice). 16 broken gauge directions. Flat directions: **14 complex** (18 if the four nearly flat ones
are counted). The first code speaks of 22 real directions used by its descent; I did not reconcile the two counts.
Sum of |vev|^2: 1.004.

**The mass terms.** Octet and W3, mass with k vevs = term of degree k + 2, complete rules:

| monomial | total degree | coefficient | at the stored point |
|---|---|---|---|
| a = (62,0)(91,0) | 4 | exact, 2.5035 x g for both | 0: (62,0) is off |
| b = (3,0)(35,1)(48,0)(111,0) | 6 | drawn, separately for each | 2.4e-3 |
| (0,0)(23,1)(31,2)(62,0)(76,2); (0,0)(23,4)(33,1)(35,1)(91,0); (0,2)(23,1)(31,1)(62,0)(76,2); (0,2)(23,2)(33,1)(35,1)(91,0); (62,0)^2(64,0)(65,0)(91,0) | 7 | drawn | 0 |

The two lists are identical, also to degree 10 (106 terms each). Of those 106, b is the only one without (62,0),
(0,0) or a (23,.) field. The two states carry the same charges except for the root they sit on. At the stored
point (62,0), (0,0), (23,1), (23,2) have no flat direction at first order (13 of the 24 fields that are off have
none). (62,0) is held by the cubic term (9,0)(62,0)(120,0) of W: a supersymmetric mass 0.138 through the vev of
(120,0).

**Consequence.** On the branch of the stored point M_W3 / M_octet = |c_W3 / c_octet| of the term b, the same at
every point. In the draws: 0.49 - 1.13 - 1.52 (A), 0.28 - 1.36 - 2.9 (B). Both codes draw the two coefficients
independently; if they are equal, as the degree-4 pair is, the ratio is exactly 1. *Idea to check:* they are
equal at every order because the two states differ only by the root they carry.

**Reach.** (i) Free sampling, 240 random walks on the flat set up to distance 1.5 (163 completed inside the vev
bound 0.5): |b| from 4e-22 to 0.049, median 2.8e-3; largest |x(62,0)| 2.5e-6 in one walk, below 1e-9 in the other
239; the five degree-7 monomials at most 2e-7. (ii) Directed: |b| lowered 12 decades by the least-norm path, end
point certified (V = 2.6e-63, largest vev 0.28, (48,0) at 1.6e-13). So the line is swept from 2e16 GeV down to the
TeV. (iii) (62,0) cannot be switched on from the stored point directly (7 of 7 sizes fail or land on another
support). After the vev of (120,0) is sent to 1e-13 of itself (also (90,0) falls) it can: certified zeros with
|a| = 5e-10 (V = 3e-97) and 1e-6 (V = 3e-87), and b then lowered seven decades with a held (V = 7e-53, 1e-85).

**Reachable against required** (20 draws per law; other pairs as generated at the stored point):

| | law A | law B |
|---|---|---|
| ratio W3 / octet generated | 0.49 - 1.13 - 1.52 | 0.28 - 1.36 - 2.9 |
| ratio octet / W3 required, m_S from the proton | 1e3 to 1e6.75 | 1e3 to 1e6.75 |
| distance from the line to T, decades, m_S from the proton | 2.19 - 2.38 - 2.59 | 1.91 - 2.29 - 2.90 |
| the same with ratio exactly 1 | 2.12 - 2.39 - 2.65 | 2.11 - 2.39 - 2.84 |
| best miss on the line, m_S from the proton | 1.26 - 1.33 - 1.42 (octet 1e7.4 to 1e8.6) | 1.18 - 1.30 - 1.50 |
| distance from the line to T, m_S free | 0.03 - 0.06 - 0.08 (0 with ratio 1) | 0.006 - 0.06 - 0.15 |
| best miss on the line, m_S free | 0.18 - 0.34 - 0.41, passes in 20 of 20 | 0.04 - 0.33 - 0.51, passes in 18 of 20 |
| where | octet 4e13 GeV, m_S 2.5 TeV (lower end of the grid) | the same |

**Reached?** By the criterion: with m_S from the proton, **not reached in any draw**, least distance 2.4 decades.
With m_S free the line enters T, which is the next section.

**What is missing.** A coupling that tells the octet from W3 while both stay light. At the orders computed the only
candidates are the terms with (62,0), and on this branch they are off. The first term for each mass is of degree 6
(four vevs); a different ratio needs either (62,0) on (degree 4, but only on another support, section 4) or
unequal coefficients of b, and then a ratio of order one, not 1e3.

## 3. The other conditions together (R7770, R7771)

For each draw the octet was put at the best place of the line with m_S free by moving |b| (the other pairs move
too, so the place was recomputed at the new point, up to three rounds), by five routes: the least-norm path and
shrinking each of the four vevs of b. Every end point but one is certified (V below 1e-59, most below 1e-70; one point of the route by (35,1) in law B is not and is left out) and all ten
items were recomputed there with the code of the base; forces with thresholds and nothing chosen; item 8 by the
floors 2.5 TeV (coloured) and 1 TeV (colourless).

| route | reached | miss, m_S free | passes | need of dimension 5, log10 GeV | miss with m_S at least that | dimension 6, log10 rate / limit | items 3 to 12 passed (of 9) |
|---|---|---|---|---|---|---|---|
| stored point (nothing moved) | - | A 1.26 - 1.38 - 1.53; B 1.17 - 1.48 - 1.71 | 0 | 10.9 - 11.2 - 11.5 | 4.17 - 4.40 - 4.59 | passes in 65 % / 60 % | 6 to 8 |
| by (48,0) | 20, 20 | A 0.22 - 0.40 - 0.47; B 0.04 - 0.41 - 0.57 | 95 %, 70 % | 10.5 - 10.8 - 11.1 | 3.07 - 3.29 - 3.48 | -0.3 - +0.8 - +1.7 | 5 or 6 |
| least norm | 20, 20 | A 0.54 - 0.70 - 0.81; B 0.39 - 0.66 - 0.90 | 0, 15 % | 11.9 - 12.2 - 12.5 | 3.8 | +5.5 - +6.7 - +7.5 | 4 to 7 |
| by (3,0) | 20, 20 | 1.5 - 1.9 - 2.4 | 0 | 10.8 - 13.1 - 14.8 | 4.2 - 4.6 | +16 | 3 or 4; mu falls to 1e4 GeV |
| by (35,1) | 7, 8 | 0.35 - 0.73 - 1.4 | 14 %, 25 % | 11 to 15 | 2.9; 0.8 - 1.1 - 1.7 (B) | +6 to +21 | 1 to 3; top Yukawa 1e-7, a d pair without mass |
| by (111,0) | 0 | stops at 28 to 48 % of the way: vev bound 0.5 | | | | | |

Best compromise of each draw: the route by (48,0) in 19 of 20, both laws; its vev goes from 0.133 to
1e-3 (4e-4 to 4e-3), distance 0.20 from the stored point, largest vev 0.32. There, per item (share of draws, A / B):

| item | stored point | best line point |
|---|---|---|
| 3 mu at most m_S | 1.00 / 0.90 | 1.00 / 1.00 (with m_S from the proton) |
| 4-5 forces, nothing chosen, m_S from the proton | 0 / 0 | 0 / 0 (miss 3.3); with m_S free 0.90 / 0.65 |
| 6 proton dimension 5 (need at most 1e12) | 1.00 / 1.00 | 1.00 / 1.00 |
| 7 proton dimension 6 | 0.65 / 0.60 | 0.10 / 0.20 |
| 8 no pair below the floors | 1.00 | 1.00 |
| 9 top | 1.00 | 1.00 (y_t 0.891) |
| 10 up hierarchy | 0.90 / 0.65 | 0.05 / 0.05 (up/top 2e-9 against the edge 1e-7) |
| 11 bottom/top | 1.00 | 1.00 |
| 12 tau/bottom | 0.70 / 0.65 | 0.40 / 0.50 |
| 13 neutrinos (40 digits) | 0 | 0: one N without mass, Dirac neutrino of 10 MeV |

**Where do all hold at once? Nowhere.** With m_S free the forces pass at the best line point, but then m_S is
2.5 TeV and dimension 5 asks 6e10 GeV; with m_S from the proton the forces miss by 3.3. Counting 3 to 12: at most
7 of 9 (one draw per law), usually 5 or 6, against 6 to 8 at the stored point with two masses chosen. **What
breaks first** on the way down in b: the up-quark Yukawa (two decades below its window), then proton dimension 6
(the lightest even triplet falls from 1.6e11 to 4e10 GeV by (48,0), to 6e9 by the least-norm path). Along the
least-norm path, first draw: lightest d pair 1e10.8 to 1e9.3, mu 1e10.0 to 1e8.8 within the first three decades,
then nothing else moves.

## 4. Off the line: the tuned point (R7772)

Only if c_octet and c_W3 of b differ. Then a and b can be chosen so that both masses are the fitted ones:
b = (M_8 - M_3) / 2 (c_8 - c_3) and a cancels c_3 b in W3. Route: vev of (120,0) to zero, (62,0) on, b down with a
held, masses refitted at the new point up to three rounds, certification with a and b held, all checks in 40 digits.

| | law A | law B |
|---|---|---|
| point found and certified (V below 1e-70) | 11 of 20 | 6 of 20 |
| (62,0) cannot be switched on / b stops | 7 / 2 | 13 / 1 |
| masses reached against asked | equal to 1e-5 in most; W3 within 0.6 decade in all | the same |
| cancellation in W3 (size of each term over the mass) | 2e5 - 5e7 - 4e8 | 5e7 - 7e7 - 3e8 |
| forces, nothing chosen: m_S free / m_S from the proton | 6 / 4 of 11 (miss 0.34 to 0.48) | 2 / 1 of 6 |
| items 3 to 12 passed | 1, 3 or 4 of 9 | 1 to 3 of 9 |
| item 8 | fails in all: one or two d pairs without mass at this order, L pairs below 1 TeV in some | fails in all |
| support | 10 to 14 fields of the stored support fall, among them (112,0) and (69,0) in most; top Yukawa kept (0.891) in 6 of 11 | 4 of 6 |

So points of the zero set exist where the vacuum generates exactly the fitted octet and W3 masses, with two complex
numbers of the flat set tuned, one of them to one part in 1e7 to 1e9. They are on another support, and a massless
d pair is excluded by experiment unless a higher order gives it a mass. *Certified zeros of the drawn W; the
tuning depends on the drawn coefficients of b.*

## 5. The three residuals side by side (R7773)

Miss in units of 1/alpha, thresholds of the content in; 20 draws per law, seeds of the base count.

| | law A | law B |
|---|---|---|
| (a) nothing refitted, stored point, m_S free | 1.26 - 1.38 - 1.53 | 1.17 - 1.48 - 1.71 |
| (a) the same without thresholds | 1.27 - 1.45 - 1.57 | 1.24 - 1.53 - 1.77 |
| (a) nothing refitted, m_S at least what dimension 5 asks | 4.17 - 4.40 - 4.59 | 4.08 - 4.53 - 4.71 |
| (b) octet and W3 fitted by hand, m_S free | 0.025 - 0.038 - 0.059 | 0.015 - 0.043 - 0.061 |
| (b) the same, m_S at least what dimension 5 asks | 0.036 - 0.055 - 0.077 | 0.022 - 0.052 - 0.107 |
| (c) best reachable point of the line, masses as generated, m_S free | 0.22 - 0.40 - 0.54 (passes in 90 %) | 0.04 - 0.41 - 0.72 (65 %) |
| (c) the same, m_S at least what dimension 5 asks there | 3.07 - 3.29 - 3.48 | 2.93 - 3.28 - 3.72 |

The base published (b) with 200 draws: 0.025 - 0.050 - 0.077 (A). Fitted masses: octet 1e8.0 to 1e9.25, W3 1e3.0 to
1e4.25 GeV; generated at the stored point: 1e15.6 and 1e15.9.

## 6. Sensitivity to an unknown differential threshold (R7774)

delta_a = unknown change of Delta_a / (4 pi k_a), in units of 1/alpha per unit of level; only p = delta_3 - delta_2
and q = delta_Y - delta_2 matter. Least size sqrt(p^2 + q^2) that changes each verdict:

| verdict | law A | law B |
|---|---|---|
| unfitted stored point starts to pass, m_S free | 0.58 - 0.66 - 0.73, at (p, q) = (0, -0.65) | 0.52 - 0.70 - 0.80 |
| unfitted stored point, m_S from the proton | none within the grid, above 1.5 | above 1.5 |
| fitted point fails with its masses held | 0.23 - 0.27 - 0.30 | 0.25 - 0.27 - 0.29 |
| best line point, m_S free: verdict flips | 0.05 - 0.10 - 0.29 | 0.03 - 0.14 - 0.39 |
| tuned point flips | 0 - 0.04 - 0.17 | 0 - 0 - 0.19 |
| refit: 0.1 of p moves the fitted octet by | +0.25 decade | +0.25 |
| refit: 0.1 of q moves octet, W3 by | -0.25, -0.12 decade | -0.25, 0 |

With the two masses free a fit exists for any delta (stated, not tested): 0.1 per unit of level is a quarter decade
in a chosen mass. **What the repository has on the size:** only orbifold-point numbers. (p, q) computed there:
551D40AD725A (-0.030, -0.043), B565D9970A05 (+0.013, -0.032), C14C91A0588D (-0.011, -0.007), content 28
(+0.037, +0.061). The whole threshold per unit of level is 0.35 to 0.61. Nothing bounds the change when the vevs
are on (sum of |vev|^2 = 1.0, so "second order in the vevs" is not small by itself). If the correction is of the
size of the whole orbifold threshold, 0.5, it would flip the fitted verdict and the line-point verdict, and not
the unfitted one with m_S from the proton.

## 7. Structural or drawn, and the finding of 551d-structure

**Structural** (selection rules and charges only; should survive the string coefficients):
- octet and W3 have the same list of mass monomials to degree 10; b is the only one without (62,0), (0,0), (23,.);
- hence, wherever those fields are off, the ratio is one number and the reachable set is a line of slope 1;
- the one-loop relation of section 1 (the requirement is a ratio that grows a third of a decade per decade of m_S);
- (62,0) is tied to (9,0) by the cubic term with (120,0), whose coefficient is exact.

**Depends on the drawn coefficients:** that the stored point is a zero at all; the flat directions and their number;
every path, every certified point and all numbers of sections 3 to 6; the value of the ratio (the draw of the two
coefficients of b); the existence and the tuning of the points of section 4.

**Their finding against this map, by selection rules only (no descent, no search).** None of the seven mass
monomials to 5 vevs contains (112,0) or (69,0); to degree 10, (112,0) appears in 6 terms of degree 9 and 6 of
degree 10, (69,0) in 2 of degree 9. So switching either off leaves a, b and the line as they are. Their second
finding is the one that matters here: the degree-8 monomial A = (3,0)(35,1)(48,0)(61,1)(64,0)(111,0)(113,0)(123,0)
must lose one of its eight fields, and four of them are exactly the fields of b. If one of those four goes, the
octet and W3 lose their mass together at this order (the ratio statement is untouched, the scale is not). The
route by (48,0) of section 3 is that case taken partly: (48,0) at 1e-3.

**Rerun on the point of 551d-real:** one command, `python s551d_unify.py all CERT DIR THR PREFIX N`, with CERT a
certificate in the format of `chosen_551d_cert_*.json.gz` (point and coefficients of W in one file) and DIR the
tables that `s551d_second.py fields|w|tensors` and `s551d_checks.py terms` build from the same CERT. It checks the
positions of the seven named fields by name and stops if the order differs. If (62,0) is on at the new point, or one
of the four fields of b is off, sections 2 to 4 change in kind and the routes (hard-wired to b and (120,0)) must be
rewritten.

## 8. The count, three things apart

| | stored point, base reading | best line point (this report) | tuned point (this report) |
|---|---|---|---|
| numbers used to select the point on the flat set | 22 real directions of their descent (their count; mine: 14 complex flat directions) | the same, plus 1 real (|b|) | the same, plus 2 complex, one tuned to 1e-7 to 1e-9 |
| masses put in by hand, outside what the vacuum gives | 2 (octet, W3), 6 and 12 decades from the generated ones | 0 | 0 |
| other chosen numbers | 3 (string coupling, m_S, electroweak adjustment) | 3 | 3 |
| light states left out of the score | W3 at 1 to 18 TeV (collider bounds not tested beyond the 1 TeV floor); extra pairs at 1e11 to 1e12 GeV counted in the running | octet and W3 at 1e14 GeV: none light | W3 at 1 to 4 TeV; d pairs without mass (excluded unless a higher order lifts them) |
| reproduced of the 13 | 11 in 34 % / 20 % of draws | 2 structural + 5 or 6 of items 3 to 12 if the forces are read with m_S from the proton; the forces item passes only with m_S at 2.5 TeV, where dimension 5 fails | 2 + 1 to 4 |

The line of the ranking for 551D40AD725A stays "5 chosen against 11 of 13", with this added: of the 5, two are
masses that the stored vacuum does not generate; with them removed the forces item fails (miss 1.4 or 4.4).

## Status of each statement

| ID | statement | status |
|---|---|---|
| R7766 | The three couplings fix log10(M_octet / M_W3) = -(2 pi / 3 ln 10)(D_1 + D_2) of the rest: 0.9 at m_S = 1e3.4 GeV to 3.6 at 1e11.8; target region 3.5 to 6.75 decades with m_S from proton dimension 5, 0 to 6.75 with m_S free | one loop: symbolic; region: numerical, two loops, thresholds of the orbifold point |
| R7767 | Octet and W3 of 551D40AD725A have identical lists of mass monomials to degree 10 (106), one of them without (62,0), (0,0), (23,.); the exact degree-4 coefficients are equal | numerical count, complete rules, second code only; structural |
| R7768 | Stored point: 14 complex flat directions; (62,0), (0,0), (23,1), (23,2) have none; on that branch M_W3 / M_octet is constant, the reachable set is a line of slope 1, swept 12 decades by certified zeros | numerical, drawn W, stored vacuum |
| R7769 | The line misses the target by 2.4 decades with m_S from the proton (best miss 1.33) and touches it with m_S free (0.33 at 4e13 GeV, m_S 2.5 TeV) | numerical, 20 draws per law |
| R7770 | Best line point (by the vev of (48,0)): forces pass with nothing chosen in 90 % / 65 % of draws only with m_S at 2.5 TeV; with m_S from the proton the miss is 3.3; no draw has items 3 to 12 together (at most 7 of 9) | numerical, certified zeros, drawn W |
| R7771 | Lowering b breaks first the up hierarchy (up/top 2e-9) and proton dimension 6 (passes in 10 to 20 %) | numerical, statistical |
| R7772 | With (120,0) off, (62,0) can be on; certified zeros with exactly the fitted octet and W3 masses in 11 of 20 / 6 of 20 draws, with a cancellation of 1e7 to 1e9, a massless d pair and 1 to 4 of 9 items | numerical, drawn W; needs unequal coefficients of b |
| R7773 | Three residuals: nothing refitted 1.38 / 1.48 (m_S free), 4.4 / 4.5 (m_S from the proton); fitted 0.04 to 0.05; best reachable 0.40 (m_S free), 3.3 (m_S from the proton) | numerical |
| R7774 | A differential threshold flips the fitted verdict from 0.27 per unit of level, the unfitted one from 0.66 (m_S free) or above 1.5; orbifold-point differences in the class are at most 0.06; nothing bounds it at the vacuum | numerical; the last clause is a statement of absence |
| R7775 | Idea: the octet and W3 coefficients are equal at every order (same charges up to the root), so the ratio is exactly 1 at the string scale | conjecture; one coefficient pair checked |

No statement is proved in Lean. The formula of the thresholds and of M_s: literature (hep-th/9205070), through the
base reports, not reopened.

## What is not shown

- Everything is on the drawn W and the stored vacuum (label at the top). The point of 551d-real is not used.
- One code for the new part (zero set, paths, maps); the checks at the points are the second code of the base.
- The reachable set was searched along b, a and five routes, not over all 14 flat directions with every pair mass
  free: a combination of other light pairs (a lighter Q or L, section 1) that moves the required ratio toward 1
  with m_S from the proton was not looked for. That is the one place where "not reached" could still change.
- Deviations from the criteria: (i) the free sampling does not give a region but confirms the line (one walk of
  240 leaves it); (ii) the directed search was not "two more equations toward T" from the stored point, because
  (62,0) has no flat direction there: it became the line points and, separately, the tuned point; (iii) "reached"
  was not attained with m_S from the proton, and with m_S free it is reported as such, not counted as reached;
  (iv) at the line points other than the best one of each draw the neutral states were counted in double precision.
- Running of the pair masses between the string scale and their own scale is not included (as in the base); it
  would move octet / W3 by a factor of order one, not by 1e3.
- 20 draws per law: shares have an error of about 0.1.
- Tuned points: found in 17 of 40 draws; the failures are of the path-following, not proofs of absence.
- The m_S grid ends at 1e11.8 GeV; where dimension 5 asks more, the forces with that m_S are not evaluated.
- Coordinator's warnings: 551D40AD725A has 4 hidden positive roots and none carries hypercharge, so
  `s551d_second.Full` is not too strict here (`s551d_unify_local.json`); massless neutral states at the best line
  point and at the tuned point of every draw are counted in 40 digits.

## How to check this from outside

```
export OPENBLAS_NUM_THREADS=1 PYTHONPATH=src; cd agents/opus-5.5-high/scripts; D=../data; B=$D/chosen_551d_cert_degree7_best.json.gz; mkdir out
git checkout origin/opus-5.5-high/551d-chosen -- $B $D/chosen_551d_quartic.json     # @ 4dedf6a1; not copied into this branch
python s551d_second.py fields $B out; python s551d_second.py w $B out; python s551d_second.py tensors $B out; python s551d_checks.py terms $B out   # 3 min
python s551d_unify.py local  $B out $D/s551d_unify_local.json                       # seconds: flat directions, mass monomials
python s551d_unify.py target out $D/s551d_thresholds.json $D/s551d_unify_target.json  # 1 min: control 1.458 / 1.361, relation, region
python s551d_unify.py reach  $B out $D/s551d_unify_reach.json                       # 3 min: sampling, b down 12 decades, (62,0)
python s551d_unify.py joint  $B out $D/s551d_thresholds.json $D/s551d_unify_joint.json 20   # 50 min: line points, tuned points, all checks
python s551d_unify.py delta  out $D/s551d_thresholds.json $D/s551d_unify_joint.json $D/s551d_unify_delta.json   # 1 min
```

The shortest check needs no code of mine: list the mass terms of the octet and of W3 in any term table of the
content and see that they are the same monomials, with b = (3,0)(35,1)(48,0)(111,0) the only one on at the stored
point; then the table of section 1 (one-loop b coefficients 3 for the octet and 2 for W3) gives D_1 + D_2 by hand.

Checks run: the commands above and `ruff check scripts/s551d_unify.py` (passes). No pytest, no Lean.

## Exact next step

1. Rerun `all` on the point that 551d-real stores, after checking which of the four fields of b it keeps.
2. Decide R7775: compute the degree-6 coefficient of b for the octet and for W3 (six points, two twisted fields at
   most, within reach of the machinery that did degree 5). If equal, the ratio is 1 and section 4 is closed.
3. Search the flat set for the other lever of section 1: a Q or L pair light enough to bring the required ratio
   to 1 with m_S from the proton, with the floors and dimension 6 imposed.

---

## Criteria, fixed before computing

**What is tested.** The best degree-7 point of `551d-chosen` @ 4dedf6a1 ("seed 1 start 1 | joint descent" of
`chosen_551d_cert_degree7_best`), its stored W (cut at degree 7), and the set of zeros of F = D = 0 of that same W
that is connected to it. No search for new zeros at higher degree, no other content. The mass and Yukawa terms are
my lists with the complete rules (invariance under the whole hidden group), at consistent order: masses to 5 vevs,
Yukawas to 4. Coefficients of total degree 3 and 4 are the stored exact numbers, the others are drawn: law A
(moduli uniform in 0.5 to 1.5) and law B (log-uniform in 1/3 to 3), free phase.

**Running and miss.** Unchanged from the base (`s551d_checks.py`, two loops; `s551d_thr_forces.py`): F_a =
1/alpha_a(M_s) - k_a x for hypercharge, weak, colour (k = 10/3, 2, 2), M_s = 5.27e17 GeV sqrt(4 pi / x), every
pair of the content in the running at its mass; miss = max_a |F_a - Delta_a / 4 pi| with the thresholds of the
content at the orbifold point (R7746), least over x (5.6 to 14) and m_S (1e3.4 to 1e11.8 GeV, or only from the
value that dimension 5 of the proton asks in that draw, when said). The cut is 0.5, as in every forces check of
the project.

**1. Target.** (a) As a relation: eliminating x from the three F_a leaves two combinations,
D_1 = F_3 - F_2 and D_2 = (3/10) F_Y - (1/2) F_2. I give D_1 and D_2 as functions of m_S and of
t_p = ln(M_s / m_p) of every pair p, with the one-loop coefficients of the octet, W3 and each other pair, and the
band that the cut 0.5 leaves. (b) As a region: the set T of (log10 M_octet, log10 M_W3), on the grid 1e3 to 1e18
GeV in quarter decades, in which the miss is at most 0.5 with all other pair masses as generated at the same point
and draw. T is given for m_S free and for m_S at least what dimension 5 asks. The lower end 1 TeV for W3 and
2.5 TeV for the octet is the experimental floor used in the base (check 8).

**2. Reachable.** A point is admitted if (M) it is a zero of F = D = 0 of the stored W with V < 1e-50 in 50-digit
arithmetic, it is joined to the stored point by a continuous path of such zeros (each step corrected back onto the
zero set), and its largest vev is at most 0.5 in string units (the stored point has 0.32; the result is also given
for the bound 0.35). First the local structure: rank of the second derivatives of W at the point, complex
dimension of the flat directions after removing the gauge directions, and which of them move the octet and W3
masses at first order. Then the reachable set, two ways: (i) free sampling, random flat directions with steps up
to the vev bound; (ii) directed, following a path on the zero set that lowers the two masses toward T (the two
masses are holomorphic functions of the vevs, so this is a path-following with two more equations).
**"Reached"** = an admitted point whose (M_octet, M_W3), computed from the mass terms and not substituted, lies in
T of that point and draw: miss at most 0.5 with nothing put in by hand. Otherwise I give the least distance to T
in decades (Euclidean in the two log10 masses) and what stops the path: the vev bound, a mass that has no term at
the orders computed (then: the first order at which a term appears with the complete rules), or loss of the zero.
Statistics: the directed search needs one path per draw of the mass coefficients, so it is run on 20 draws per
law (fewer if a path costs more than five minutes; the number is stated); the free sampling on at least 200
points. "Reached in general" = in at least half of the draws of law A; a single reached draw is reported as that.

**3. Together.** At every reached point (or, if none, at the nearest one) the ten non-structural checks of the
base are evaluated with the same code and cuts (`s551d_checks.count`: mu at most m_S, forces, proton dimension 5
with m_S at most 1e12 GeV, dimension 6, no massless pair, top y_t at least 0.4, up hierarchy, bottom/top,
tau/bottom, neutrinos), all masses as generated. "All hold at once" = items 3 to 12 pass in the same draw at the
same point with no mass chosen by hand; otherwise the best compromise (most items) and which item fails first
along the path.

**4. Three residuals side by side**, both laws, 5 %, median, 95 %: (a) nothing refitted (masses as generated at
the stored point: the control row of `local-551d-thresholds.md`, 1.46 without and 1.36 with thresholds, which I
reproduce once); (b) octet and W3 fitted by hand; (c) the best admitted point of step 2, masses as generated there.

**5. Unknown differential threshold.** With delta_a an unknown correction to Delta_a / (4 pi k_a) (per unit of
level, in units of 1/alpha), only the two differences delta_3 - delta_2 and delta_Y - delta_2 matter. I give the
least size of (delta_3 - delta_2, delta_Y - delta_2) that changes each verdict: (a) makes the unfitted point pass;
(b) makes the fitted point fail with its masses held; (c) the shift of the fitted masses in decades per 0.1 of
each difference (with the masses free a fit exists for any delta: this is stated, not tested); and what in the
repository bounds delta: the spread of the computed differences between contents of the class and between
families of sectors.

**6. Count.** Three separate lines: numbers used to select the point (flat directions: real dimensions moved),
masses put in by hand outside what the vacuum generates, light states left out of the score.

**Verdict rule (owner, 2026-12-25).** Only experiment and mathematical consistency set anything aside. An unfitted
residual above the cut is published as it is, with what would repair it; it closes nothing.

**Limits known beforehand.** The stored W has random coefficients from degree 5 on (one draw, theirs); the point
is not a zero at degree 8 (R7717) and convergence of the series is not shown (R7718), so every point of the map
is a zero of the degree-7 W only. Kinetic terms canonical. Thresholds at the orbifold point. One author, one
code for the new part. One process, stop above 190 MB of private bytes.

---

# Addendum: the structural test, for every content (second part)

Proposed IDs R7790 to R7799. Same branch. This section holds the criteria; they are pushed before computing.

Code: `scripts/unify_structure.py`. Results: `data/unify_structure_KEY.json` (mass terms), `..._require.json` (what the
couplings ask), `data/unify_structure_thresholds.json`, `data/unify_structure_551D40AD725A_char39.json`.
Everything here is selection rules and the measured couplings: no vacuum, no drawn coefficient.

## Result of the addendum in plain words

**The structural test, made general, sets nothing aside: in the four contents that could be read, unification is
structurally possible. What the structure does fix is which masses can serve as levers.**

1. **The octet = W3 tie is a property of two contents, not of a vacuum.** With every Standard Model singlet allowed
   as a vev, the octet and W3 have identical lists of mass monomials in 551D40AD725A (128 terms to degree 7) and in
   B565D9970A05 (189; the first term only at degree 6). In 0D0A9B9832EE the lists differ (55 against 49).
   C14C91A0588D has neither state.
2. **No pair lacks a mass term** to degree 7 in any of the four (the structural rank of every mass matrix is full).
   So no line of the third kind ("needs a mass with no term") appears.
3. **The tie does not block unification once the other pairs are counted.** In 551D40AD725A and B565D9970A05, with
   octet = W3 exactly and m_S at least 1e11 GeV, the three couplings can be met (miss 0) if the d, e and L pairs sit
   at suitable masses; their lists are not tied to the octet. With the other pairs out of the running (at M_s) and
   m_S from the proton, no ratio of octet to W3 up to 8 decades is enough (miss 4.0 and 3.6).
4. So the finding of the first part is sharpened: at the stored vacuum of 551D40AD725A the fit used the wrong two
   levers. The structure allows the fit only through the d, L, e or Q pairs, with the octet and W3 near each other.
   The three-mass fit of the first code (Q pair lowered, W3 / octet = 3) was of that kind.

## A1. Mass terms by selection rules (R7790, R7791)

Vevs: every component of every Standard Model singlet (190 states in 551D40AD725A). Rules G, S, H, P, N. Total
degree 7 (5 vevs); 2 to 20 seconds per content.

| | 551D40AD725A | B565D9970A05 | C14C91A0588D | 0D0A9B9832EE |
|---|---|---|---|---|
| extra pairs | Q 1, d 8, e 2, L 5, W3 1, octet 1 | Q 1, d 6, e 3, L 4, W3 1, octet 1 | Q 1, d 5, e 8, L 4 | Q 1, u 1, d 4, e 8, L 2, W3 1, octet 1 |
| b (colour, weak, Y) from the pairs; equal to the b of the thresholds function | 10, 11, 77/3 | 8, 10, 58/3 | 4, 8, 68/3 | 7, 8, 68/3 |
| Delta/k (colour, weak, Y), orbifold point | -6.657, -6.277, -6.820 | -4.933, -5.096, -5.504 | -4.551, -4.415, -4.501 | **-2.600, -2.566, -3.208** (new) |
| mass terms to degree 7: Q, u, d, e, L, W3, octet | 591, -, 9829, 547, 7364, 128, 128 | 624, -, 6047, 1260, 2983, 189, 189 | 248, -, 3764, 5093, 3366, -, - | 241, 455, 2378, 3958, 1754, 55, 49 |
| degree at which every pair of the type can have a mass: Q, u, d, e, L, W3, octet | 3, -, 3, 3, 4, 4, 4 | 3, -, 5, 3, 5, 6, 6 | 3, -, 4, 4, 5, -, - | 3, 4, 4, 5, 4, 4, 4 |
| pairs with no mass term to degree 7 | 0 | 0 | 0 | 0 |
| forced to order one | **W3 / octet** | **W3 / octet** | none | none |
| entries of different types with the same list (not used as constraints) | 23: d with L (386, 386, 214, 201, 155 terms), Q with d and L (199), Q with L (117) | 19: d with L (469, 469, 265), Q with d and L (495) | 24: d with L (422, 164, 108), Q with d (80, 69, 50) | 16: d with L (524, 143, 108, 98), Q with d (73) |
| other representations | none | none | none | none |

"L" counts the pairs of weak doublets beyond the Higgs pair of the MSSM. The d-with-L coincidences are what one
expects of states that would fill one multiplet of a larger group; they tie single entries of matrices up to
8 x 11, not masses, so they are listed and not imposed. For 551D40AD725A the same analysis on the character-39
table of the first part (62 even fields, complete hidden rules, degree 10) gives the same tie (106 terms) and no
pair without mass term; there the d pairs reach full rank at degree 6 and the L pairs at degree 6.

## A2. What the couplings ask, as inequalities (R7792)

With t_p = ln(M_s / m_p) / 2 pi for each pair p (both members above m_S; below m_S the scalars stop at m_S and the
pair counts 2/3), and x between 10 and 14:

D_1 = D_1^0(m_S) + sum_L t + sum_Q t - sum_d t - sum_u t + 2 t_W3 - 3 t_octet,
D_2 = D_2^0(m_S) + 0.2 sum_L t + 1.4 sum_Q t - 0.2 sum_d t - 0.8 sum_u t - 0.6 sum_e t + t_W3,

and both must vanish within the band that the cut 0.5 leaves (|D_1| at most 1, |D_2| at most 0.4 is necessary).
D_1^0, D_2^0 of the MSSM alone with the thresholds of each content, at x = 12:

| m_S, GeV | 551D40AD725A | B565D9970A05 | C14C91A0588D | 0D0A9B9832EE |
|---|---|---|---|---|
| 1e3.4 | 2.54, -1.65 | 2.46, -1.66 | 2.50, -1.69 | 2.49, -1.64 |
| 1e6.6 | 2.41, -2.69 | 2.32, -2.70 | 2.37, -2.72 | 2.36, -2.68 |
| 1e9.8 | 2.26, -3.70 | 2.17, -3.71 | 2.22, -3.74 | 2.20, -3.69 |
| 1e11.8 | 2.16, -4.33 | 2.07, -4.34 | 2.12, -4.36 | 2.10, -4.32 |

Reading: D_1 has to be lowered by about 2.2 and D_2 raised by 1.7 to 4.3. Only Q, L and W3 raise D_2; only d, u
and the octet lower D_1. With the octet and W3 tied, t_octet = t_W3 = t gives (-t, +t): the tied pair alone moves
along one line, and reaching (-2.2, +4.3) needs a second lever with D_2 > 0 and little D_1: the Q pair (1, 1.4)
together with d pairs, or L pairs with d pairs. As ratios: sum_d t - sum_L t - sum_Q t + t must be 2.2 +- 1 and
0.2 (sum_L t - sum_d t) + 1.4 sum_Q t - 0.6 sum_e t + t must be 4.3 +- 0.4 at m_S = 1e11.8 GeV.

## A3. Least miss by linear programme (R7793 to R7796)

Two-loop grid of the base, thresholds of the content, every pair between its floor and M_s, x from 10 to 14.
"Reference" = m_S at least 1e11 GeV.

| | 551D40AD725A | B565D9970A05 | C14C91A0588D | 0D0A9B9832EE |
|---|---|---|---|---|
| no extra pair in the running: m_S free / reference | 3.63 / 12.9 | 3.60 / 12.6 | 3.66 / 12.5 | 3.60 / 12.2 |
| every pair free: m_S free / reference | 0 / 0 | 0 / 0 | 0 / 0 | 0 / 0 |
| octet = W3 exactly, other pairs free: m_S free / reference | 0 / 0 | 0 / 0 | - | - |
| octet and W3 only, others at M_s, m_S free: ratio 1 / within a decade | 0.07 / 0.03 | 0.11 / 0.02 | - | - |
| octet and W3 only, others at M_s, reference: any ratio up to 8 decades | 3.99 | 3.64 | - | - |
| types that cannot be spared (miss with that type at M_s: m_S free / reference) | none | none | Q (2.75 / 5.8), d (2.0 / 4.0) | none |

Example for 551D40AD725A with octet = W3, m_S = 2.5e11 GeV, x = 11.0: the L pairs with a geometric mean of
2e13 GeV, the d pairs 5e15 GeV, the e pairs 5e16 GeV, the Q pair at M_s. For comparison the stored vacuum generates
L pairs from 1e12 to 3e17 and d pairs from 2e11 to 3e17 GeV: the same decades, other values.

## A4. One paragraph per content, and what would falsify it (R7797)

**551D40AD725A: structurally possible** (kind 1), with the octet and W3 forced to a ratio of order one. The fit of
the ranking, which opens that ratio to 3.5 to 6.75 decades, needs *hierarchical coefficients of at least 3.5
decades* between two terms with the same monomial (kind 2, it only ranks) or the tuned support of section 4. The
structural route is the other one: octet near W3 and the d, L, e, Q pairs as levers. *Falsified* if an exact rule
makes the octet and W3 coefficients differ by decades (then the tie is not of order one), or if the level-sum rule
removes the mass terms of the d or L pairs that the fit needs light or heavy (not applied here), or if no zero of
the string W puts those pairs where A3 asks.

**B565D9970A05 (other session's): structurally possible**, same tie. Its octet and W3 get their first mass term
only at degree 6 (four vevs), so both are light together unless the vevs are large: with m_S free a common mass
near 1e11 to 1e12.5 GeV is what the couplings ask (miss 0.11 to 0.02) even with nothing else. With m_S of 1e11 GeV
or more the d and L pairs must do the work. *Falsified* as for 551D40AD725A, or by a term of degree 3 to 5 for the
octet that these rules miss.

**C14C91A0588D (other session's): structurally possible**, no forced ratio, no octet and no W3. The Q pair and the
d pairs cannot be spared: with either at the string scale the miss is 2.0 to 5.8. The Q pair has to be far below
its natural mass (a cubic term exists for it). *Falsified* if the vacua of this content keep the Q pair at the
string scale by a vev that cannot be small (the other session reports at least 4 massless pairs in all its
zeros: that is the opposite problem and is not judged here).

**0D0A9B9832EE (ours): structurally possible**, no forced ratio: its octet and W3 have different lists (55 and 49
terms), so their ratio is free by structure. This is the content of the four in which a fit
with octet and W3 as the two levers is not against the structure. *Falsified* if the monomials in which the two lists differ
are zero by an exact rule or are off in every vacuum.

**0EF54B38C4FD, E62FC0CF2572: not done.** They are defined in `wide2.json` (weak SU(3)) and have no field list in
the format the code reads; `class_thresholds.py` is not tested on that file either.

No line of the third kind exists in these four: every pair has a mass term by degree 6 at the latest. No
statement "at every degree" is made anywhere.

## A5. The wrapper (R7798)

`python s551d_unify.py all CERT DIR THR PREFIX 1` was run once on the stored certificate of 551d-chosen: exit 0,
the five result files written (one draw per law; not committed). It is ready for the point of 551d-real, with the
caveat of section 7 on the field positions.

## Status of each statement (addendum)

| ID | statement | status |
|---|---|---|
| R7790 | Octet and W3 have identical mass-monomial lists with every singlet allowed as a vev in 551D40AD725A (128 terms to degree 7) and B565D9970A05 (189); different lists in 0D0A9B9832EE (55, 49); C14C91A0588D has neither | numerical count, rules G, S, H, P, N; hidden projection not imposed |
| R7791 | In the four contents every extra pair has a mass term by total degree 6 (structural rank full) | numerical count, to degree 7 |
| R7792 | The two conditions on the pair masses as linear forms, with the coefficients per type | symbolic, one loop |
| R7793 | Thresholds of 0D0A9B9832EE at the orbifold point: Delta/k = -2.60025148, -2.56625087, -3.20762406 (b = 7, 8, 68/3) | numerical, closed formula of `class_thresholds.py`; integral not run |
| R7794 | With every pair free between its floor and M_s the couplings are met (miss 0) in the four contents, also with m_S at least 1e11 GeV and octet = W3 | numerical, linear programme on the two-loop grid |
| R7795 | With only the octet and W3 as levers and m_S at least 1e11 GeV no ratio up to 8 decades suffices in 551D40AD725A (3.99) and B565D9970A05 (3.64) | numerical |
| R7796 | C14C91A0588D cannot spare its Q pair or its d pairs as levers | numerical |
| R7797 | Verdict by structure: unification is possible in the four; the ranking fit of 551D40AD725A needs coefficients 3.5 decades apart on one monomial or another support | follows from R7766 to R7769 and R7790 to R7795 |
| R7798 | The wrapper `all` runs on a stored certificate | run once |

R7799 unused.

## What is not shown (addendum)

- 0EF54B38C4FD and E62FC0CF2572.
- The level-sum zero rule of 551d-structure is not applied: it needs the first code's tables. A monomial counted
  here can have coefficient zero.
- Hidden-group invariance on full multiplets is not imposed in the content-level tables (it is in the
  character-39 table). A list can contain monomials outside every invariant; for the tie this is symmetric.
- "Structurally possible" is a statement about a linear programme with every pair free. It does not say that any
  vacuum puts the pairs there. The m_S of the proton is a proxy (1e11 GeV) outside 551D40AD725A.
- Two things changed after the first look at the numbers, before anything was published: a sign in the
  contribution of the tied pair was wrong and was corrected, and x was restricted to 10 to 14 because the
  programme otherwise used x = 6.6. A wider range of x can only add solutions, so the "possible" lines stand; the
  two "not enough" numbers (3.99, 3.64) were not recomputed with x below 10.
- The d-with-L and Q-with-d coincidences of single entries are not turned into constraints.
- Degree 7 only; one code.

## How to check the addendum from outside

```
export OPENBLAS_NUM_THREADS=1 PYTHONPATH=src; cd agents/opus-5.5-high/scripts; D=../data
python unify_structure.py terms 551D40AD725A $D/unify_structure_551D40AD725A.json 7          # 20 s; any KEY with $D/a2cubed_KEY_fields.json
python class_thresholds.py formula $D/a2cubed_wide.json 0D0A9B9832EE $D/unify_structure_thresholds.json
python unify_structure.py require $D/unify_structure_551D40AD725A.json $D/unify_structure_thresholds.json $D/unify_structure_551D40AD725A_require.json   # 10 min with a tie, seconds without
```

Without code: the table of A2 and the one-loop b of each type give D_1 and D_2 by hand; the tie is visible in any
term table as two equal lists. Checks run: these commands for the four contents, `ruff check` on the script
(passes). No pytest, no Lean.

## Exact next step (addendum)

1. In the vacuum searches of 551D40AD725A and B565D9970A05, replace the two chosen masses by the structural
   route: octet and W3 as generated, and the cost on D_1 and D_2 of A2 with every pair as generated.
2. Apply the level-sum rule to the mass lists, and decide R7775 (equal coefficients) by computing one pair.
3. Export field lists for the `wide2.json` contents so that the same two commands run on them.

## Criteria of the addendum, fixed before computing

**Idea tested.** What unification asks of the extra pairs is a set of conditions on the logarithms of their masses;
what a content can give is fixed, before any coefficient and any vacuum, by which pairs share mass monomials.

**Contents.** Those whose field list exists in the format of `data/a2cubed_*_fields.json`: 551D40AD725A,
B565D9970A05, C14C91A0588D, 0D0A9B9832EE (others of that folder if a run costs under two minutes).
0EF54B38C4FD and E62FC0CF2572 are defined in `wide2.json` and have no field list in that format: they are done only
if the same code reads them without changes; otherwise they are listed as not done. No zeros, no walks, no
coefficient is computed.

**Mass terms, content level.** For every type of extra pair (Q, u, d, e, L with H, W3, octet) the mass matrix
between all multiplets of the type and all of the conjugate type, with vevs taken from *every* component of *every*
Standard Model singlet of the content (no matter parity, no vacuum chosen), rules G, S, H, P, N of
`b565_second_terms.Content.rules`, to total degree 7 (5 vevs), or 6 if a content costs more than ten minutes
(stated). Invariance under the whole hidden group on full multiplets is imposed only for 551D40AD725A in its
character-39 table (to degree 10, the table of the first part); elsewhere it is not, and I say so. The level-sum
zero rule of 551d-structure is applied only if it can be called without the first code's files; otherwise not, stated.
From the table, per content:
- *pairs with no mass term to that degree*: number of pairs minus the structural rank of the matrix (largest
  matching of non-empty entries);
- *ratios forced to order one*: two masses whose matrices are 1 x 1 with the same set of vev monomials, or, for
  larger matrices, entries of different types with the same set (listed; only the 1 x 1 case is used as a
  constraint). "Order one" = within one decade either way, the spread of a ratio of two coefficients in law B;
- *free*: everything else.

**What is required.** One loop for the statement, as inequalities: with t_p = ln(M_s / m_p) / 2 pi,
D_1 = D_1^0(m_S) + sum_p d1_p t_p and D_2 = D_2^0(m_S) + sum_p d2_p t_p must vanish within the band of the cut 0.5
(coefficients of section 1 of the first part, extended to every type). For the number: the two-loop grid of the
base, thresholds of the content at the orbifold point from `class_thresholds.py`, each pair anywhere between its
experimental floor (2.5 TeV coloured, 1 TeV colourless) and M_s, x free; least miss by a linear programme at each
m_S. Two readings of m_S: free (1e3.4 to 1e11.8 GeV), and at least 1e11 GeV, which is what proton dimension 5
asks in 551D40AD725A and is used for the other contents as a common reference (their own value is not computed here).

**Verdict per content, one of three kinds.**
1. *Structurally possible*: least miss at most 0.5 with the forced ratios kept within one decade.
2. *Needs hierarchical coefficients of N decades*: possible only if a forced ratio is opened to N decades (least N on
   a half-decade scale up to 8). This only ranks; it sets nothing aside.
3. *Needs a mass with no term to degree d*: a pair without mass term has to be heavy for the fit, or simply has to
   be massive by experiment. This is a statement to degree d only, not at every degree, unless an exact rule is
   named; none is claimed beforehand.
For each line I state what would falsify it. **Limits known beforehand:** selection rules without the hidden-group
projection outside 551D40AD725A; identical monomial lists mean a ratio of order one only barring a cancellation
between two monomials; running of the pair masses not included; m_S of the proton is a proxy for the other contents.

---

# Second addendum: the point of 551d-real (W real to degree 5)

Proposed IDs R7813 to R7819. Input: `origin/opus-5.5-high/551d-real` @ d30f8c98, certificate
`data/real_551d_cert_Z0_A0_degree7.json.gz` (sha256 fa9a48a8...b527fe, checked), first point "69+3 off, joint
descent". No search and no descent: the wrapper of the first part, `s551d_unify.py all CERT DIR THR PREFIX 10 -9.89`,
and `unify_structure.py levers`. Results: `data/s551d_unify_real7_{local,target,reach,joint,delta,levers}.json`.
**Label of every number here: W real to degree 5, drawn from degree 6 (their draw A0), mass coefficients drawn from
total degree 5 except the octet and W3 term, set to the computed -9.89 for both; 10 draws per law.**

## What had to change before the wrapper ran (said first, because "ready" was too optimistic)

The wrapper did not run on their certificate as it stood. Four changes to the reading of the point, none to the
physics, and two repairs:
1. The stored xi is a double-precision vector; with it their point has V = 1e-33 in my evaluator. xi is now taken
   from the stored point itself in 60 digits (sum of q |v|^2); their point then has V = 2.7e-93 (theirs 1.7e-156 with
   exact charges; mine is limited by the rounded charge matrix of the file).
2. Fields that are off stay off: every path is kept inside the 34-field support. Without this the solver switches
   on, at about 1e-9, the fields that D forces to zero, the artefact their report describes. So fields outside the
   support are not explored here.
3. The D term of the hidden U(1) that the support leaves unbroken is identically zero there; with the rounded
   charges it is noise of 1e-17 and is projected out.
4. The octet and W3 coefficient of the degree-6 term is the computed one, equal for both.
5. Repairs: their file has no stored V (the checks code read it for a floor); with the support frozen the count of
   flat directions and the free sampling counted the frozen coordinates. A first run failed on these; the numbers
   below are from the rerun.
New points are certified with V at most 2.6e-65 (criterion 1e-50). The degree-8 certificate reads (V = 4.4e-70) but
the chain is not run on it: my checks are hard-wired to masses of order 7, which is not the consistent order for a
degree-8 zero. Their numbers are quoted for it.

## B1. The three residuals, W real to degree 5 (R7813)

Miss in 1/alpha, cut 0.5, thresholds of the content in; 5 %, median, 95 %.

| | law A | law B | drawn W (first part), A / B medians |
|---|---|---|---|
| (a) nothing refitted, m_S free | 2.12 - 2.15 - 2.21 | 2.04 - 2.16 - 2.26 | 1.38 / 1.48 |
| (a) the same without thresholds | 2.13 - 2.21 - 2.25 | 2.07 - 2.19 - 2.27 | 1.45 / 1.53 |
| (a) nothing refitted, m_S from proton dimension 5 | 4.87 - 4.99 - 5.08 | 4.85 - 5.02 - 5.12 | 4.40 / 4.53 |
| (b) octet and W3 fitted by hand, m_S free | 0.023 - 0.033 - 0.041 | 0.019 - 0.034 - 0.052 | 0.038 / 0.043 |
| (b) the same, m_S from the proton | 0.033 - 0.044 - 0.065 | 0.032 - 0.047 - 0.076 | 0.055 / 0.052 |
| (c) best reachable point of the line, masses as generated, m_S free | 0.27 - 0.34 - 0.41 (10 of 10 pass) | 0.22 - 0.36 - 0.54 (8 of 10) | 0.40 / 0.41 |
| (c) the same, m_S from the proton there | 3.02 - 3.12 - 3.28 | 3.03 - 3.22 - 3.59 | 3.3 / 3.3 |

Their table gives 2.16 - 2.30 - 2.41 and 4.85 - 4.96 - 5.10 for (a) with the computed coefficient: the same
numbers within the spread (20 draws there, 10 here). With the real coefficient the octet and W3 are generated at
7e16 GeV, both, a decade above the drawn value, and the unfitted residual is worse than on the old point. Fitted by
hand: octet 1e8.1 to 1e8.75, W3 1e3.1 to 1e4.0 GeV, eight and thirteen decades below what is generated.

## B2. The structural verdict with the ratio exactly 1 (R7814, R7815)

**On this branch the two-lever fit is excluded up to terms with 8 vevs. This is a mathematical statement for those
orders, with three inputs:** (i) the octet and W3 have one mass term to 8 vevs in this support,
(3,0)(35,1)(48,0)(111,0) (their rank table; in my table to 5 vevs every other monomial needs (62,0), (0,0) or a
(23,.) field, all off here); (ii) its coefficient is the same for both (their computation, equal sample by sample);
(iii) the couplings need octet / W3 between 1e3.0 and 1e6.75 when m_S is at least what dimension 5 asks (R7766; at
this point the line of ratio 1 is 1.9 - 2.1 - 2.4 decades from the target region, best miss on it 1.25). What it
does not cover: terms with 9 or more vevs, another support (with (62,0) on the quartic term enters, but its exact
coefficient is also equal for both), and the running of the two masses below the string scale, which is not in any
of these codes and separates them by a factor of order one. (62,0) cannot be switched on inside the support, also
with the vev of (120,0) sent to zero (three sizes, all fail).

The line itself is still there: the point has 9 complex flat directions inside its support (their count: 20 real,
not reconciled with my 18), |b| varies from 3.6e-4 to 0.045 in 223 completed random walks, and was lowered 12 decades
on a certified zero (V = 2.9e-66) by the vev of (48,0).

**Which pairs must be the levers.** Pair masses as generated (first draw, log10 GeV): Q 16.7; d 11.7, 13.8, 14.4,
15.0, 16.4, 16.8, 17.4, 17.5; e 17.5, 17.6; L 12.6, 12.65, 16.0, 16.2, 17.5; octet = W3 16.87. The two conditions at
x = 12 and m_S from the proton, by type (D_1, D_2): MSSM with thresholds (+2.18, -4.20); d (-6.9, -1.4);
L (+5.0, +1.0); octet (-0.95, 0); W3 (+0.63, +0.32); Q (+0.37, +0.51); e (0, -0.08). Sum: (+0.3, -3.8). So D_1 is
already met by the d and L pairs as generated; **what is missing is D_2, by 3.8**, and only W3, Q and L raise D_2.

Least miss with m_S from the proton when one or two types are freed between floor and M_s and everything else
stays as generated (x from 10 to 14; medians, law A / B; the octet and W3 move together):

| freed | least miss | passes |
|---|---|---|
| nothing | 4.99 / 5.02 | 0 |
| octet = W3 alone | 1.26 / 1.27 | 0 |
| Q alone | 1.69 / 1.70 | 0 |
| d alone, e alone, L alone | 4.9 | 0 |
| octet = W3 and d | 0.04 / 0.07 | all draws |
| octet = W3 and L | 0.04 / 0.05 | all draws |
| octet = W3 and Q | 0.04 / 0.04 | all draws |
| Q and d; Q and L | 0.04, 0.05 | all draws |
| d and L; d and e; e and L; Q and e; e and octet = W3 | 1.2 to 4.9 | 0 |

So no single type is enough, and the octet with W3 at a common mass is still the best first lever: it needs one
partner, the d pairs, the L pairs or the Q pair. With every pair as generated the miss is 5.0 (2.15 with m_S free).

## B3. The unbroken U(1) and the four massless N (R7816)

- **Running of the three couplings:** they do not enter. No state with Standard Model charge carries that U(1)
  (their statement, from the integer charges), so its vector multiplet and the N are singlets: no term at one or
  two loops, and no kinetic mixing with hypercharge at one loop from the massless spectrum.
- **Thresholds:** the orbifold-point thresholds used do not know about the vacuum at all (limit already stated).
- **Checks:** only the neutrino item. At the stored point my rerun finds 5 N without mass in the draws counted in
  40 digits and 7 in the draws counted in double precision, the same pair of numbers as their report; a Dirac
  neutrino of 2400 - 4100 - 16000 eV (law A). At the best line point: 5 N without mass and a Dirac mass of 2 to
  5 MeV. Item 13 fails everywhere.
- **Count of chosen numbers: unchanged** (string coupling, m_S, electroweak adjustment, and either two masses by
  hand or one real flat direction for the line point). What changes is the third line of the count, light states
  outside the score: one massless hidden vector multiplet and four exactly massless singlet fermions are added.
  They are neutral, so the thirteen checks do not see them; radiation at nucleosynthesis would, and that is not
  computed by anyone here. Flat directions: 9 complex inside the support (17 if fields outside it could move).

## B4. The other conditions at the best line point (R7817)

Route by the vev of (48,0) in 19 of 20 draws ((48,0) from 0.131 to about 1e-3; octet = W3 = 7e13 GeV). Share of draws,
law A / B: mu at most m_S 0.9 / 1.0; forces with m_S from the proton 0 / 0 (with m_S free 1.0 / 0.8, m_S = 2.5 TeV
against 4e10 GeV asked by dimension 5); dimension 5 1.0 / 1.0; **dimension 6 1.0 / 0.7** (it was 0.1 to 0.2 on the
old point); pairs 1.0; top 1.0; **up hierarchy 0 / 0.1**; bottom/top 1.0; tau/bottom 0.5; neutrinos 0. Items 3 to
12: 5 to 7 of 9, never all. The other routes: least norm 5 or 6 of 9 with dimension 6 failing by 4 decades; by
(3,0) 3 of 9; by (35,1) no path; by (111,0) the vev bound in 17 of 20.

## B5. What this point needs, in order (R7818)

To reproduce the forces without chosen masses, this vacuum needs, first, **a source for D_2**: about 3.8 units with
m_S from the proton, which at these orders can only come from W3 with the octet at a common mass near 1e8 to 1e11
GeV plus one partner type moved by decades (a d pair lighter, or the L pairs or the Q pair lighter), since the
ratio octet / W3 is fixed at 1; the cheapest reading is |b| lowered by five to eight decades along the vev of (48,0),
which exists on certified zeros, together with a second flat direction acting on the d, L or Q masses, which was
not searched. Second, **m_S**: every reading with the forces passing and nothing chosen has m_S at 2.5 TeV, seven
decades below what dimension 5 asks, so either the dimension-5 operators must be smaller at the moved point than
here or the partner lever must do the work at high m_S. Third, **the up-quark Yukawa survives the move**: it falls
two decades when (48,0) is lowered. Fourth, the things that fail independently of the forces: the neutrinos (four
massless N from the unbroken U(1) and a Dirac state at keV), the electron mass at order 7, and a zero at degree 9.
Fifth, the unknown differential threshold with the vevs on: the fitted verdict flips from 0.27 per unit of level,
the line-point verdict from 0.18.

## Status of each statement (second addendum)

| ID | statement | status |
|---|---|---|
| R7813 | Degree-7 point of 551d-real: miss with nothing refitted 2.15 (m_S free) and 5.0 (m_S from the proton); fitted by hand 0.03 to 0.05; best line point 0.34 / 0.36 with m_S free and 3.1 / 3.2 with m_S from the proton | numerical, 10 draws per law; W real to degree 5 |
| R7814 | On that branch the fit with the octet and W3 as the two levers is excluded to 8 vevs: one mass term, equal coefficients, required ratio 1e3 to 1e6.75 | follows from R7766, R7767 and the rank table and coefficient of 551d-real (theirs, numerical) |
| R7815 | With every pair as generated D_1 is met and D_2 misses by 3.8; no single type suffices; octet = W3 with d, L or Q, or Q with d or L, do (miss 0.04 to 0.07 in all draws) | numerical, grid of 121 values per lever |
| R7816 | The unbroken hidden U(1) and its massless N do not enter the running of the three couplings; they enter the neutrino item only; the count of chosen numbers does not change, the list of light states outside the score grows by one vector multiplet and four N | physical argument from the charges stated by 551d-real; neutrino numbers numerical |
| R7817 | Best line point on the real-W branch: items 3 to 12 pass 5 to 7 of 9; dimension 6 passes there, the up hierarchy does not | numerical, certified zeros (V at most 2.6e-65) |
| R7818 | Order of needs: a source for D_2 beyond the octet and W3, m_S, the up Yukawa, then neutrinos, electron, degree 9 | reading of R7813 to R7817 |
| R7819 | `s551d_unify.py all` runs on certificates of 551d-real after the four changes listed; before them it did not | run once, exit 0 |

## What is not shown (second addendum)

- No search over the second lever (which flat direction moves the d, L or Q masses where B2 asks, with the other
  items kept). That is the exact next step.
- Fields outside the support are frozen; branches that switch them on are not explored.
- 10 draws per law; the degree-6 coefficient of W itself is their draw A0; mass coefficients of total degree 5 and
  7 are drawn. The degree-8 zero is not run through the chain.
- The lever table uses x from 10 to 14; the joint table uses the grid of the base from 5.6 (that is why "nothing
  refitted, m_S free" is 2.15 there and 2.9 in the lever file).
- One code; the certification of new points uses the rounded charge matrix of the file.

## How to check (second addendum)

```
cd agents/opus-5.5-high/scripts; D=../data; B=$D/real_551d_cert_Z0_A0_degree7.json.gz; mkdir out7
git checkout origin/opus-5.5-high/551d-real -- $B; git checkout origin/opus-5.5-high/551d-chosen -- $D/chosen_551d_quartic.json
python s551d_second.py fields $B out7; python s551d_second.py w $B out7; python s551d_second.py tensors $B out7; python s551d_checks.py terms $B out7
python s551d_unify.py all $B out7 $D/s551d_thresholds.json $D/s551d_unify_real7 10 -9.89      # 30 min
python unify_structure.py levers $D/s551d_unify_real7_joint.json $D/s551d_thresholds.json $D/s551d_unify_real7_levers.json
```

Checks run: these commands, `ruff check` on the two scripts (passes). No pytest, no Lean.
