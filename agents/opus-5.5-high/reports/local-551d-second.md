# 551D40AD725A, character 39: a second, independent code for the point of 551d-chosen

Task `551d-second`, `opus-5.5-high`, 25 December 2026. Proposed IDs R7710 to R7719 (proposals only).
This file holds, for now, only the criteria. They are pushed before any computation.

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
