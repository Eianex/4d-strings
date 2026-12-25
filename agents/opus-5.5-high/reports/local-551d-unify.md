# 551D40AD725A: can the vacuum itself generate the masses that unification needs?

Task `551d-unify`, `opus-5.5-high`, 25 December 2026. Base: `opus-5.5-high/local-551d-thresholds` @ 74d77e6b.
Proposed IDs R7766 to R7775 (proposals only). This file holds, for now, only the criteria; they are pushed before
any computation.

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
