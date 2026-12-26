# 551D40AD725A: the second lever on the degree-7 zero set of the real W

Task `551d-levers`, `opus-5.5-high`, 26 December 2026. Base: `opus-5.5-high/local-551d-unify` @ ab7adbbb. Proposed IDs
R7820 to R7832 (proposals only). This file holds, for now, only the criteria; they are pushed before computing.

**Label of every number: W real to degree 5, degree-7 point of 551d-real @ d30f8c98** (certificate
`real_551d_cert_Z0_A0_degree7.json.gz`, first point; W drawn from degree 6, their draw A0; mass coefficients of
total degree 5 and more drawn, except the degree-6 term of the octet and W3, the computed -9.89 for both).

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
