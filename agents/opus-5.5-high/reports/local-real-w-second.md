# 0D0A9B9832EE, character 41: a second, independent code for the point of real-w

Task `real-w-second`, `opus-5.5-high`, 26 December 2026. Proposed IDs R7800 to R7812 (proposals only).
Checked: `agents/opus-5.5-high/reports/local-real-w.md` @ 2c7a1b60, point "7,1" (line 4 of
`data/real_w_0D0A9B9832EE_carry.jsonl`, seed 4, law A, 32 vevs, V = 1.71e-62). No search for new zeros.

*(Results go above this line when they exist. What follows was pushed before any computation.)*

---

## Criteria fixed before computing

**What my code may use.** The committed field list `data/a2cubed_0D0A9B9832EE_fields.json` (taken as the
definition of the content), the rules G, S, H, P, N in words, my own scripts `b565_second_*`, `s551d_*`
(they import nothing of the first code), their stored point, their stored tables of exact cubic and quartic numbers
(`data/real_w_0D0A9B9832EE.json`) and their stored list of zero monomials. It does not import their term lists, rules
or evaluators. The first code is run only as an exporter of data that the repository does not store (below) and,
afterwards, as an oracle for comparisons. Item 4 uses their integrator, as the task says.

**Two facts found while reading, before any computation** (they change what "their stored files" can give):

- *The stored point has names and no charges, and the names are not those of the committed field list.* With the
  (multiplet, component) numbers of the field list the 32 vevs include fields with electric charge and the Cartan
  D terms fail by 98 %. The labels of a fresh run of their label script (`allorders_labels.py`) differ from the field
  list in 21 components (multiplets 6, 7; 44, 45; 67, 68, 69 permuted). I use that fresh dictionary (label to
  charges) and accept it only through a test of mine: the stored point must be D-flat with it.
- *The W of the stored point is not stored.* The drawn coefficients of degree 6 to 8 exist only as a seed, and the
  exact numbers are stored in a numbering of the fields of the amplitude that, by their own report, changes from
  run to run, without the quantum numbers of those fields. So "V at their point with their coefficients" needs
  (a) an export of their coefficient table made by running their code (declared: an export, not an evaluation), and
  (b) for the stored exact table, an identification of its 218 field numbers made by me from the table alone.

**Agreement, item by item.**

0. *Dictionary.* Accepted if, with it, the 32 fields with vev are neutral under the Standard Model and the Cartan D
   equations hold at the stored point with relative residual below 1e-30 (40 digits), with the Fayet-Iliopoulos
   vector Tr q / (48 pi^2) rebuilt by me. Otherwise stop.
1. *Spectrum and monomials.* Counts of fields by type equal to theirs (92 neutral; H 3, L 6, Q 4, Qb 1, d 7, db 4,
   e 11, eb 8, u 4, ub 1, octet 1, weak triplet 1), three net families, phases 0 1 1 1 0 1 1. The parity is rebuilt as
   a homomorphism of the charge lattice to Z2; exactly 49 even neutral fields, containing every name of their point
   and of their zero list. W monomials: rules G, S, H, P, N and invariance under the whole hidden group on full
   multiplets (hidden roots with hypercharge included; generators built by me), degree 3 to 8. Agreement: counts per
   degree equal to 6, 28, 0, 74, 252, 99 exactly and, monomial by monomial, the same set as their export; each of
   their 228 zero monomials inside my list. "Exact / zero by rule / drawn" = 34 / 228 / 197 compared as counts; their
   zero rule itself is not implemented again (item 4 tests it by integration). Every difference: the smallest example
   and the rule that separates the codes.
2. *The exact coefficients.* No independent evaluation of an amplitude is attempted (out of reach here; said now).
   Three tests that use only the stored table:
   - (a) *Identification.* A bijection between the 218 field numbers of the stored table and the 218 states of the
     field list such that all 123 + 537 stored monomials conserve the 22 charges. Reported: whether it exists and how
     many there are. Then, with it: every stored monomial must pass S, H, P, N of my code, and every cubic and
     quartic monomial that my complete rules allow among the 218 states must be in the stored table (as a number or
     as a stored zero). Counts 123 and 537 must match exactly.
   - (b) *Gauge invariance with signs.* For each of the 24 root generators the matrix elements between states are
     unknowns; the gauge identities of the cubics and quartics are linear in them. Pass: a non-zero solution exists
     for every root with relative residual below 1e-7 (the table has 9 digits), its moduli are those of
     representation theory (root-string formula) to 1e-6, and [E(a), E(-a)] is the Cartan element of a to 1e-6.
     Sensitivity, entry by entry and not on a sample: the sign of each non-zero cubic and quartic is flipped in turn;
     the residual must rise above 1e-3. Entries whose flip is not seen are counted and listed by kind: that is what
     the test cannot see. Known beforehand: gauge invariance fixes the signs inside each invariant, not the sign or
     size of each independent invariant, and no sign that a redefinition of fields can absorb.
   - (c) *Two runs against each other.* The stored table, moved to the labels with my identification, against the
     table that a fresh run of their code exports in the labels: there must be signs of the fields (a linear system
     over GF(2)) that make every exact coefficient equal to 1e-6. Reported: dimension of the freedom left and whether
     it is gauge. This sees signs entry by entry between two runs and two identifications; it cannot see an error
     common to the amplitude program.
3. *The zero.* Their exported coefficients (multiprecision strings) on my monomial list, mpmath with at least 60
   digits. "True zero": V < 1e-50, every F equation below 1e-30 of the sum of the moduli of its terms, D likewise;
   agreement: V within a factor 10 of 1.71e-62 and the sums of the moduli of F by degree within 5 % of 0.0181, 0.0192,
   0.00346, 2.67e-6. A monomial of my list absent from theirs: its gradient per unit coefficient; "not a zero of the
   complete W" if above 1e-25. Two controls that must fail: the old point (`wide2_chosen_0D0A9B9832EE_mp.jsonl`,
   line 4) with this W must give V within 10 % of 3.6e-5; W cut at degree 4 must leave a residual of the size of the
   degree-6 terms. Gauge group: null space of the map from the whole gauge algebra (Cartan and the 24 root
   generators, on full multiplets) to the variations of the vevs; agreement: the unbroken generators that act on a
   field with Standard Model charge are exactly those of SU(3) x SU(2) x U(1) (12), and their count of unbroken
   Cartan directions (5, of which 4 of the Standard Model).
4. *Zero rule above degree 5.* Of the 48 monomials of degree 6 that their rule calls zero, the three to six with the
   largest gradient at the stored point per unit coefficient, integrated with their Monte Carlo (the method of
   551d-structure) if it runs on this content, together with one monomial that the rule does not call zero as a
   control. "Zero confirmed": |value| below 3 standard errors and the standard error below 5 % of the control, which
   must itself be non-zero by more than 5 standard errors. Degrees 7 and 8 (168 and 12 rule zeros): no method, not tested.
5. *Masses and checks.* Mass and Yukawa matrices written directly on component states (a row or column is one
   state of the field list), so that no convention between colour or weak components enters; exact numbers at total
   degree 3 and 4 from the stored table through my identification; above, drawn per monomial inside the support of
   the invariants, law A (normal plus or minus 0.5) and law B (modulus log-uniform in 1/3 to 3, random sign), 12 draws
   each. A mass with k vevs is a W term of degree k + 2; W is cut at degree 8. Singular values with 50 digits,
   massless = below 1e-30 of the largest of the block. Agreement: the same massless pairs (one u, one d, one e);
   masses made of exact terms within 5 %; the others within one decade of their range; Yukawa ranks equal (up 2);
   y_t over the cubic coupling within 1 % of 1; mu within one decade of 9e-5 to 1.6e-4 M_s; odd singlets without
   Majorana mass and massless neutral states: the counts 11 of 43 and 14 exactly; the three light neutrinos below
   1e-5 eV (same verdict). The 13 checks with the thresholds of the base, each "reproduced", "not reproduced" or
   "not computed", per law. Forces with my formulas (`s551d_checks.py`), without string thresholds (their number is
   of that kind; agreement within 0.5 of 7.5 to 8.2) and with the content's own, Delta/k = -2.60025148, -2.56625087,
   -3.20762406, which are first verified with `scripts/class_thresholds.py` (formula and integral equal to 1e-6).
6. *Count.* "N chosen against M reproduced" keeping apart (a) flat directions that select the point (rank of my
   Jacobian), (b) masses chosen by hand, (c) light states left out of the score; next to it "W real to degree d".
   (M) separately: largest vev and the sums of moduli of F by order.

**Verdict rule (owner, 2026-12-25).** Only (E) experiment and (M) mathematical consistency or validity of the
approximation set a point aside; chosen numbers only rank. A disagreement between the two codes is stated with the
smallest reproducing example; I find where the two codes first differ and stop there.

**Limits known beforehand.** One author for this second code. The spectrum comes from the same exported field list.
Coefficients of degree 6 or more are drawn in both codes; mine are drawn per monomial, theirs per invariant. Memory
limit 200 MB of private bytes, one process at a time, the stop inside every script.
