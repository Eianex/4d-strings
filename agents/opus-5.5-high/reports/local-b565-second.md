# B565D9970A05, class 18: a second, independent code for the certified points

Task `b565-second`, `opus-5.5-high`, 25 December 2026. Proposed IDs R7700 to R7709 (proposals only).
This file was pushed with the criteria below BEFORE any computation. Results are added under them.

## Criteria fixed before computing

**What is checked.** The three points stored in `data/b565_descent_cert_draw2000.json.gz`
(`b565-descent` @ 759bc831): "A | kicks and Gauss-Newton" (their best point, first column),
"A | ..., octet and W3 chosen" (second column) and "B, degree-10 vacuum". No search, no walk, no new vacuum.

**What my code may use.** The field list `data/a2cubed_B565D9970A05_fields.json` (labels of the 256 states; this
is taken as the definition of the content: I do not rebuild the lattice or the shift), the rules G, S, H, P, N as
stated in words in the header of `a2cubed_51_check_rules.py`, the stored points, the stored coefficients of W and
the stored hidden root operators (signs are a convention tied to the coefficients). It does not import their
modules, their term lists or their evaluators. Their numbers are compared only after mine are written to disk.

**Agreement, item by item.**

1. *Spectrum and monomials.*
   - Fields: the counts by type and parity of `b565_classes.json` line 18 and the 74 even neutral fields
     (names and charges) must be equal exactly. The parity is rebuilt as a homomorphism of the charge lattice to
     Z2 that is even on exactly those 74 among the neutral fields; I report how many such homomorphisms exist.
   - W monomials by rules G, S, H, P, N (without the hidden-spin shortcut I): counts per degree 3 to 10 must equal
     theirs before zeros and projection (21, 62, 10, 236, 706, 2584, 5479, 17725) exactly, and every monomial of the
     certificate and every monomial they removed as zero must be in my list. Any monomial of theirs missing in
     mine, or of mine that neither their rule I nor the hidden invariance removes, is a DIFFERENCE and is reported
     with the smallest example and the rule that separates the two codes.
   - Hidden invariance, computed by me from the root operators: the monomials outside the support of every
     invariant must be exactly those absent from the certificate and from their list of zeros. The stored
     coefficients must be invariant (root operators applied to W give zero monomial by monomial) to 1e-25.
   - "The 83 exact ones": 21 cubic and 62 quartic monomials, same set. Their values are NOT recomputed.
2. *F and D.* Own evaluator, mpmath at 50 digits. Agreement: V within a factor 10 of their stored value and
   V < 1e-50, largest relative F and D below 1e-9, at the stated degree (10). I also give V with W cut at each
   degree 3 to 10 (same point): a "true zero at degree 10, cut consistently" means V(10) < 1e-50; the values at
   lower cuts measure the size of each order.
   The D-term matrix and the Fayet-Iliopoulos vector are rebuilt from the field list (charges through the Gram
   matrix, trace over the 256 states); agreement is equality of the D conditions up to a change of basis of the
   U(1)s, to 1e-9. The normalisation 1/(48 pi^2) of the trace is taken from them and not derived again.
3. *Masses and Yukawas at consistent order* (a mass term with k vevs counts as degree k + 2, a Yukawa as k + 3;
   everything cut at total degree 10). My own term lists for every extra pair (Q, d, e, L/H, W3, octet, u if
   present) and for Q u H, Q d L, L L e. The coefficients of these terms are random in both codes and theirs are
   not stored, so agreement is statistical: I draw six sets (modulus 0.5 to 1.5, random phase; cubic terms with
   modulus 1 as a stand-in for their exact modulus, stated) and compare with their six draws.
   - Counts of terms per tensor and degree: compared where their report gives them; otherwise only reported.
   - Massless pairs (threshold max(1e-12, 10 sqrt V), as theirs): must be equal in every draw of mine.
   - Ranks of the three Yukawa matrices on the light states: equal.
   - Weight of the cubic-top H_u in the light H_u: within 0.05.
   - Pair masses, mu, Yukawa ratios: my median within one decade of their median counts as agreement; I give my
     minimum and maximum, and call a quantity "moves by decades" if max/min > 30 over my six draws.
   - y_t: their 0.73 depends on their exact cubic modulus; I report (my light-state mixing) and compare the
     ratio y_t / (cubic coupling) only; agreement within 15 %.
4. *The twelve checks* for the best point (first column): each one "reproduced" (same pass/fail in at least 5 of
   my 6 draws as in their table, number within the tolerance of item 3), "not reproduced", or "not computed".
   Announced now: proton decay (8, 9) and the unification of forces (7) need their loop and exchange formulas;
   unless time allows a rewrite they will be "not computed", not "reproduced". Then "N chosen against M
   reproduced" with the list of the chosen numbers.
5. *(M) separately.* Largest |x|, number of |x| > 0.3, and the ratio of the degree-d part of F to the sum of the
   moduli of all lower parts for d = 5 to 10 (series under control if the ratios fall; I state the numbers and do
   not invent a threshold beyond: "not under control" if the degree-10 part is larger than the degree-9 part in
   the worst F equation). Unitary frame: after a unitary hidden rotation, the number of monomials of W with every
   field above 1e-6 of the largest; agreement with their statement means 0.

**Verdict rule (owner, 2026-12-25).** Only (E) experiment and (M) mathematical consistency or validity of the
approximation set a point aside. Chosen numbers only rank. A disagreement between the two codes is stated with
the smallest reproducing example and is not settled here.

**Limits known beforehand.** One author for this second code. The spectrum comes from the same exported field
list as theirs. Coefficients of degree 5 or more are random in both codes. Memory limit 200 MB, one process.
