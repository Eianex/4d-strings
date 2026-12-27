# B565D9970A05, class 18: a second, independent code for the certified points

> **Nota de integración (26 de diciembre de 2026).** El sector neutro está sustituido por R8066 (`goldstone-review.md`): dos N sin masa, un tercero casi, y neutrino de Dirac de 2 a 5,5 keV, no 52 N con masa.

Task `b565-second`, `opus-5.5-high`, 25 December 2026. Proposed IDs R7700 to R7708 (proposals only; R7709 unused).
The criteria at the end were pushed before any computation (dbec0d7c) and are unchanged.
Code: `scripts/b565_second_terms.py`, `scripts/b565_second_eval.py` (they import nothing of the first code).
Results: `data/b565_second_*.json`. Peak memory 170 MB of private bytes; one process at a time.

## Result in plain words

**The stored points are what the first code says they are: zeros of the stored W to V of 1e-60 or better, with the
same D terms, and their masses and Yukawa ratios come out the same within a factor 2 in my code. But the
selection rules of the first code have one defect: the "hidden-spin shortcut" (rule I of
`a2cubed_51_check_rules.py`) removes terms that are true hidden invariants, whenever one multiplet alone can form
a singlet. Here that multiplet is a hidden bidoublet, the four fields (40, 0) to (40, 3). The table of the first
code lacks 116 hidden invariants of W (degrees 6 to 10) and 4524 mass and Yukawa terms. Two consequences at the
best point: (1) with the missing invariants and coefficients of order one, the gradient of W is of order 1e-7 and
not zero, so the point is a zero of an incomplete W and has to be solved again; (2) mu, the mass of the Higgs
pair, is 2e10 GeV and not 1.4e8: check 2 fails by a factor 2 instead of passing.** Everything else that I could
recompute agrees. *Numerical; one second code, one author.*

Under the owner's rule only (M) matters here: "a true zero of the equations" is shown for the W of the first
code, not for the complete W. The perturbation is small (about 1 % of the degree-8 part of F), so a nearby zero
probably exists; that is an expectation, not a result. Nothing is set aside.

## Their number, my number

Points: A = "A | kicks and Gauss-Newton" (best point, first column), A2 = "..., octet and W3 chosen" (second
column), B = "B, degree-10 vacuum". Mass numbers: minimum - median - maximum over six draws of the unknown
coefficients (mine: seeds 7700 to 7705; theirs: 100 to 105, a different list of numbers). "Their selection" = my
terms with the shortcut applied and their zeros removed; "invariance" = the shortcut replaced by true hidden
invariance wherever the charged fields of the term are hidden singlets (80 302 of 97 888 terms).

### 1. Spectrum and monomials

| item | theirs | mine | agree? |
|---|---|---|---|
| states, multiplets, neutral multiplets | 256, -, - | 256, 173, 126 | yes |
| even neutral fields, names and charges | 74 | 74, all found with equal charges | yes |
| charged fields by type and parity (17 numbers) | line 18 of `b565_classes.json` | equal | yes, see note a |
| phases of Q, u, d, e, L, H_u, H_d | 0 1 1 1 0 1 1 | equal | yes |
| D terms: 14 directions, charge matrix, FI vector | certificate | equal to 2e-15 and 6e-17 after a rotation | yes |
| anomalies (not in their report) | - | SU(3)^2, SU(2)^2 and the six hidden roots all parallel to Tr q (cosine 1.000000); sizes 2, 2, 1 times Tr q / 24 | consistent, note b |
| hidden root operators | 5 stored, 102 links | all 102 links are root links; no root link is missing; none leaves the 74 | yes |
| stored W invariant under the roots | to 1e-30 | largest coefficient of (root) W: 2.3e-34 | yes |
| W monomials by G, S, H, P, N, degree 3 to 10 | - | 21, 62, 10, 248, 732, 2752, 6405, 23382 | - |
| the same minus those the shortcut flags | 21, 62, 10, 236, 706, 2584, 5479, 17725 | 21, 62, 10, 236, 706, 2584, 5479, 17725 | **yes, exactly** |
| the 83 exact ones (21 cubic, 62 quartic) | 21, 62 | same sets | yes (values not recomputed) |
| certificate inside my list; their 830 zeros inside my list | - | yes; yes (90, 546, 194) | yes |
| monomials in the support of a hidden invariant, after their zeros | 21, 62, 10, 146, 160, 2346, 5443, 15133 | 21, 62, 10, 152, 166, 2370, 5935, 18409 | **NO from degree 6** |
| flagged monomials that lie in a true invariant | 0 (assumed) | 0, 0, 0, 6, 6, 24, 468, 1740 | **NO** |
| hidden invariants of W (dimension), degree 3 to 10 | 11, 8, 3, 13, 23, 149, 284, 803 (computed by me on their monomials) | 11, 8, 3, 14, 24, 150, 315, 885 | **116 missing: 1, 1, 1, 31, 82** |

a. The neutral fields fix the parity only up to the factor (-1)^(6Y): one free bit, 18 charged multiplets change
parity with it. It is the same symmetry up to hypercharge; I took the one of the two that the first code uses.
b. The factor 2 for colour and weak isospin goes with their roots of length 1 against 2 for the hidden roots
(level 2). Not used further here.

**Smallest example of the difference (degree 6).** The six monomials
(2,0) (61,0) x [(6,0)(82,2), (6,1)(82,1), (6,2)(82,0)] x [(40,0)(40,3), (40,1)(40,2)].
All six pass G, S, H, P, N in my code; `ru.Content.allowed(..., why=True)` of the first code returns "I" for
them. They form one hidden invariant (coefficients +-1/sqrt 6): a triplet times an antitriplet, times the
determinant of the bidoublet (40, h), whose weights under two hidden SU(2) are (-1,1), (1,1), (-1,-1), (1,-1).
The shortcut says "along a hidden root one multiplet carries more than half of the spin, so no singlet". For a
field that is a doublet of two factors this is false: its determinant is a singlet made of that multiplet alone.
The same will happen in any content with such a multiplet and in every table built with that rule.

### 2. F and D at the stored points (mpmath, 50 digits, my evaluator)

| | A | A2 | B | agree? |
|---|---|---|---|---|
| V, theirs | 1.436e-63 | 1.598e-64 | 5.332e-60 | |
| V, mine, W to degree 10 | 1.44e-63 | 1.60e-64 | 5.33e-60 | yes |
| largest relative F, relative D | 1.5e-29, 1.6e-34 | 1.4e-28, 1.1e-34 | 1.6e-22, 2.6e-34 | yes (theirs 1e-29, 1e-28, 2e-22; 3e-34) |
| fields on | 66 | 66 | 66 | yes |
| V with W cut at degree 3, 4, 6, 8, 9 | 1e-4, 6e-6, 2e-8, 2e-8, 5e-12 | 1e-4, 9e-6, 4e-9, 4e-9, 1e-11 | 1e-7, 1e-12, 3e-18, 4e-19, 4e-21 | - |
| a zero of their W at degree 10 | yes | yes | yes | yes |
| gradient of a missing invariant, unit norm of its coefficients: degree 8 (one invariant) | 3.7e-8 | 5.9e-8 | 2.0e-11 | **not a zero of the complete W** |
| the same, largest of the 82 of degree 10 | 1.7e-7 | 1.2e-7 | 7e-11 | |
| the same, degrees 6 and 7, and the 31 of degree 9 | 1e-22, 5e-22, 9e-15 | 1e-22, 3e-22, 2e-12 | 1e-23, 4e-24, 2e-13 | these vanish at the points |

With a coefficient c of order one for the missing degree-8 invariant, V would be about c^2 x 1e-15 at A instead
of 1e-63. For scale: the degree-8 part of F at A has norm 3.6e-6, so the missing piece is about 1 % of it. The
determinant of the bidoublet itself is zero at all three points (2e-19 in double precision), which is why the
degree-6 and degree-7 invariants do not disturb them.

### 3. Masses and Yukawas at total degree <= 10 (97 888 terms of my own lists)

Best point A. Their numbers from the table of `b565-descent.md`.

| quantity | theirs | mine, their selection | mine, invariance | agree? |
|---|---|---|---|---|
| massless extra pairs | none | none in 6 of 6 | none in 6 of 6 | yes |
| e pairs: 3 conjugates for 6 fields | two massive pairs listed | one pair eaten (vector at 0.31), two massive | same | yes |
| weight of the cubic-top H_u | 1.00 | 1.00 | 1.00 | yes |
| cubic top: Q, u, H | (64,0), (19,0), (33,0) | the same, the only cubic Q u H | | yes |
| y_t over the cubic coupling | 0.73 / 0.79 = 0.92 (0.79: their B, where my mixing is 1.00) | 0.90 - 0.93 - 1.02 | same | yes (1 %) |
| charm/top | 0.078 - 0.15 - 0.18 | 0.056 - 0.086 - 0.104 | same | yes (factor 1.7; 1.4 after the cubic modulus) |
| up/top | 8e-7 - 1.1e-6 - 1.2e-6 | 2.9e-7 - 8.2e-7 - 1.6e-6 | same | yes |
| bottom/top | 0.049 - 0.098 - 0.21 | 0.055 - 0.10 - 0.11 | same | yes |
| strange/bottom | 1e-6 - 1e-5 - 2e-5 | 1.4e-6 - 6.4e-6 - 1.7e-5 | same | yes |
| down/bottom | 2e-11 - 1e-9 - 7e-9 | 9e-11 - 3.8e-10 - 1.1e-9 | 8e-11 - 3.5e-10 - 1.0e-9 | yes |
| tau/bottom | 0.44 - 1.8 - 5.5 | 1.1 - 3.2 - 5.3 | 1.1 - 4.5 - 5.6 | yes |
| mu/tau | 0.019 - 0.12 - 0.17 | 0.008 - 0.06 - 0.36 | 0.007 - 0.025 - 0.47 | yes (moves by decades) |
| e/tau | 9e-12 - 3e-11 - 6e-10 | 5e-12 - 4e-11 - 2e-10 | 7e-12 - 4e-11 - 9e-11 | yes |
| **mu, GeV** | 9e7 - 1.4e8 - 3e8 | 6.7e7 - 1.5e8 - 3.8e8 | **1.1e10 - 2.0e10 - 5.8e10** | **their number reproduced with their rule; NO with the corrected rule** |
| Q pair, GeV | 4e17 | 4.7e17 | same | yes |
| d pairs, GeV | 1.6e12 to 1.2e15 | 1.1e12 to 1.3e15 | same | yes |
| e pairs, GeV | 4e17 (two) | 4.2e17, 4.3e17 | 4.1e17, 4.4e17 | yes |
| L pairs, GeV | 7e11 to 1e15 | 7.4e11 to 2.0e15 | 7.1e11 to 2.0e15 | yes |
| W3, octet, GeV | 3.5e14, 2.7e14 | 2.0e14, 2.3e14 | same | yes |

Where mu comes from: the entry (H_u of the top, first H_d) of the Higgs mass matrix has no term below 7 vevs that
is on; 96 terms with 7 vevs (sum of moduli 3e-10), 180 unflagged terms with 8 vevs (1e-10) and **252 flagged
terms with 8 vevs that lie in true invariants (sum of moduli 9e-8)**. Both fields of that entry are hidden
singlets, so the test is exact there. The same in A2: mu 1.0e8 with their selection, 2.8e10 with invariance
(theirs 9e7).

Point B (degree-10 vacuum): mu 2.1e4 - 3.1e4 - 5.7e4 GeV in every selection (theirs 6e3 to 4e4): agree. The
lightest L pair is at 1.2e6 GeV, on the threshold 1.36e6: massless in 3 of my 6 draws (theirs: in 2 of 5 draws):
agree. New: with their selection the down Yukawa has rank 2 at B (down/bottom 3e-21); with invariance
5e-7.

### 4. The twelve checks, best point A

| no. | check | theirs (of 6 draws) | mine, corrected rule (of 6) | status |
|---|---|---|---|---|
| 2 | mu <= 1e10 GeV | 6 pass | **0 pass** (2.0e10; 6 pass with their rule) | **not reproduced** |
| 3 | light H_u is the one of the top | 6 | 6 (weight 1.00) | reproduced |
| 4 | Q, d, octet pairs massive | 6 | 6 | reproduced |
| 5 | e pairs massive | 6 | 6 | reproduced |
| 6 | L, W3 pairs massive | 6 | 6 | reproduced |
| 7 | forces | 0 (1.1 to 1.4) | - | not computed |
| 8 | proton, dimension 5 | 1 | - | not computed |
| 9 | proton, dimension 6 | 0 | - | not computed |
| 10 | up hierarchy | 0 (charm/top 0.15) | 0 (charm/top 0.086) | reproduced (as a failure) |
| 11 | bottom/top in 1e-3 to 0.1 | 3 | 3 (0.10, on the edge) | reproduced |
| 12 | tau/bottom in 0.1 to 10 | 6 | 6 | reproduced |
| 13 | heaviest neutrino | 1 | - | not computed |

**N chosen against M reproduced.** Chosen: 40 real numbers, the 20 complex moduli of the flat set (their count;
I did not recount the moduli). Reproduced by this second code inside the threshold in every draw: **5 of 12**
(checks 3, 4, 5, 6, 12), and bottom/top in half of the draws. Their sixth, mu, fails by a factor 2 once the
missing terms are in; with a tuned mu as an allowed column it is 41 chosen against 6. Measured quantities among
them: the top mass (y_t 0.93 of the cubic coupling) and tau/bottom. Thresholds that fail in both codes:
charm/top. Not checked by a second code: forces, both proton checks, neutrino.

**Sensitivity to the unknown coefficients** (max over min of my six draws of the mass terms, point A): y_t 1.1,
top weight 1.0, pair masses 1.2 to 5, charm/top 1.8, bottom/top 2, up/top 5.5, mu 5 (25 with all my terms),
tau/bottom 5, down/bottom 13, strange/bottom 13, e/tau 14 to 40, mu/tau 50 to 120. So only the two light lepton
ratios move by more than a factor 30. This varies the mass coefficients only: the points are tied to one draw of W,
so their statement that the proton rate moves by decades between draws of W is not tested here.

### 5. (M): size of the vevs, the series, the frame

| | A | A2 | B |
|---|---|---|---|
| largest \|x\|, number above 0.3 | 0.530, 10 | 0.511, 5 | 0.227, 0 |
| norm of the sums of moduli of dW, degree 3 to 10 | 0.20, 0.084, 1.8e-3, 3.2e-3, 2.3e-4, 3.0e-4, 2.0e-4, 2.1e-5 | 0.17, 0.082, 1.1e-3, 3.6e-3, 1.5e-4, 1.7e-4, 1.0e-4, 1.2e-5 | 3.2e-2, 1.8e-3, 5.7e-8, 1.8e-6, 2.2e-9, 5.6e-9, 7.0e-10, 4.0e-10 |
| norm of the F part, degree 8, 9, 10 | 3.6e-6, 1.6e-4, 2.2e-6 | 1.3e-5, 6.5e-5, 3.7e-6 | 2.0e-10, 5.6e-10, 6.4e-11 |
| fields on whose degree-10 moduli exceed their degree-9 moduli | 43 of 66 | 43 of 66 | 37 of 66 |
| unitary hidden frame: monomials of their W that are on | 0 of 23 321 (17 fields off) | 0 of 23 321 (19) | 0 of 23 321 (18) |

- **Frame: agrees with their statement.** The five stored operators generate an algebra of complex dimension 14;
  a unitary rotation brings every point to a frame where no monomial of the stored W has all its fields on
  (fields off to 6e-9, 6e-7 and 4e-7 of the largest: limit of the minimiser, not an exact zero). Not repeated for
  the 3276 + 492 + 24 + 6 + 6 monomials that their table lacks.
- **Series.** By the letter of my criterion, written beforehand, the series is "not under control" at all three
  points, B included. That criterion was badly chosen: it measures the alternation between even and odd degrees
  (10, 160 and 5443 monomials at degrees 5, 7, 9 against 146, 2346 and 15 133 at 6, 8, 10), not convergence. What the
  numbers say: at A the even orders fall by 26, 11 and 14 per two degrees, the odd orders do not fall from 7 to 9
  (2.3e-4, 2.0e-4), and the F part of degree 9 is 40 times larger than that of degree 8. So the next order (11)
  can be expected near 1e-4 of the leading terms at A, that is, larger than degree 10. At B (largest vev 0.23)
  orders 9 and 10 are 1e-8 of the leading one. **A: convergence not shown; B: falls fast.** The Higgs mass
  entry above grows with the order (3e-10 at 7 vevs, 9e-8 at 8 vevs): mu at A is not a converged number in
  either code.

## Status of each statement

| ID (proposal) | statement | status |
|---|---|---|
| R7700 | B565D9970A05 class 18: fields, parities, D terms and FI vector of the certificate reproduced from the field list; anomalies universal | numerical, second code |
| R7701 | W monomials of class 18 by G, S, H, P, N with the shortcut: 21, 62, 10, 236, 706, 2584, 5479, 17725, equal in two codes | numerical, second code |
| R7702 | The hidden-spin shortcut of `a2cubed_51_check_rules.py` removes true invariants built from one multiplet (bidoublet determinant): 2244 monomials and 116 invariants of W of class 18, degrees 6 to 10 | numerical (null space of the root operators); smallest example symbolic |
| R7703 | The three stored points are zeros of the stored W (V 1.4e-63, 1.6e-64, 5.3e-60) and not of the complete W: gradient up to 6e-8 (degree 8) and 1.7e-7 (degree 10) per unit coefficient | numerical |
| R7704 | Pair masses and Yukawa ratios of the best point reproduced within a factor 2 by a second code, with other draws of the coefficients | numerical, statistical |
| R7705 | mu at the best point is 2e10 GeV, not 1.4e8, once the 252 terms with 8 vevs that the shortcut removed are in; check 2 fails | numerical |
| R7706 | A unitary hidden frame with 0 of 23 321 stored monomials on exists at the three points | numerical |
| R7707 | Best point: odd orders of dW do not fall between degree 7 and 9; convergence of the series in the vevs is not shown at vevs of 0.5 | numerical |
| R7708 | Best point, second code: 5 of 12 checks reproduced as passing, 2 as stated (10 fails, 11 half), mu not, 4 not computed; 40 chosen against 5 | numerical |

## What is not shown

- The spectrum is taken from the same exported field list as the first code; the lattice and the shift were not
  rebuilt. Rules G, S, H, P, N are implemented from their statement in words; I did not derive them again.
- The 83 exact coefficients, the zero rules (830 + 905 terms) and the 1/(48 pi^2) of the FI term are theirs.
- Whether the 116 missing invariants have non-zero coefficients. The three of degree 6, 7, 8 could be zero by
  the image rule; nobody has looked. The 113 of degree 9 and 10 would be random draws like the rest.
- Whether a zero of the complete W exists near the stored points (expected, not computed: I do not walk there).
- 17 586 mass and Yukawa terms have a charged field with hidden charge; there I kept the shortcut, so more terms
  may be missing in both codes.
- Mass coefficients are random per monomial in both codes, not per hidden invariant.
- Checks 7, 8, 9, 13 (forces, proton, neutrino) have no second code. The count of 20 complex moduli was not redone.
- The frame for the complete W; the series beyond degree 10.

## How to check this from outside

```
export OPENBLAS_NUM_THREADS=1 PYTHONPATH=agents/opus-5.5-high/scripts
cd agents/opus-5.5-high; C=data/b565_descent_cert_draw2000.json.gz; Z=data/b565_descent_zeros.json; mkdir out
python scripts/b565_second_terms.py fields $C out      # seconds: fields, parity, D terms, anomalies
python scripts/b565_second_terms.py w $C out           # 80 s: W monomials to degree 10
python scripts/b565_second_eval.py compare $C out $Z   # 30 s: sets, hidden invariants, missing ones at the points
python scripts/b565_second_eval.py points $C out       # 15 s: F, D, V by degree (mpmath)
python scripts/b565_second_terms.py tensors $C out     # 150 s: mass and Yukawa terms
python scripts/b565_second_eval.py masses $C out $Z    # 2 min: three selections, six draws
python scripts/b565_second_eval.py frame $C out        # 13 min: unitary frame
```

The two input files are those of `origin/opus-5.5-high/b565-descent` @ 759bc831 (`git checkout origin/opus-5.5-high/b565-descent -- agents/opus-5.5-high/data/b565_descent_cert_draw2000.json.gz agents/opus-5.5-high/data/b565_descent_zeros.json`); they are not copied into this branch.
Needs numpy, scipy (frame only) and mpmath; under 200 MB. The shortest check of the defect needs no code of
mine: in the first code, `ru.Content(DATA / "a2cubed_B565D9970A05_fields.json").allowed(idx, why=True)` for the
six states of (2,0) (6,0) (40,0) (40,3) (61,0) (82,2) returns "I"; then check by hand that
(40,0)(40,3) + (40,1)(40,2) is annihilated by the stored root operators.

Checks run: the commands above and `ruff check` on the two new files. No pytest, no Lean.

## Exact next step

1. In the first code (other session): replace rule I by the projection on hidden invariants that it already
   does for W (drop the shortcut in `Finder.terms`, keep the projection), rebuild the class-18 table, carry the
   three points to the complete W and certify them again; recompute mu and the twelve checks there.
2. List every table and verdict built with `a2cubed_51_check_rules.Content.allowed` in contents that have a
   hidden multiplet charged under two factors (bidoublets were already named in `rotation-conjecture`): the same
   terms are missing there, including in "F = 0 impossible" counts and in zero-scan sets.
3. A second code for the forces, the proton and the neutrino of the best point (checks 7, 8, 9, 13).

---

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

---

# Second round (addendum): the degree-10 vacuum on the complete W

IDs proposed: R7709, R7756 to R7765. Asked by the coordinator after the first code accepted the defect of rule I
(`rule-i-audit`, in the model branch since 04e16d1d) and carried the degree-10 vacuum to the complete W
(`exact-higher` @ d3839f0c, R7620-R7629). A check, not a search.

## Result of the second round in plain words

**The two codes now give the same table, term by term, and the degree-10 vacuum is a true zero of a complete W
built by the second code: V of 1e-71 in 70 digits, in three independent sets of coefficients. At that vacuum my
numbers agree with those of `exact-higher` in everything except the neutrino, where their number (100 to 300 eV)
is an artefact of double precision: with exact arithmetic all 52 neutral fermions are massive, the lightest at
about 1e3 GeV, and the light neutrinos are Majorana at 0.01 to 0.09 eV. The vacuum passes 4 of the 12 checks
(mu, top Higgs, coloured pairs, e pairs) and fails forces (3.0), dimension-6 proton (19 decades), the up
hierarchy (up massless), bottom/top (1e-4 to 1e-5) and, in most draws, tau/bottom. The content's own string
thresholds do not move the forces (3.0 with and without).** *Numerical; one second code, one author.*

Under the owner's rule: (M) is satisfied at this vacuum (true zero, largest vev 0.23, series falls by 1e8 from
degree 3 to degree 10). What sets it apart from our universe is (E): the proton rate through a triplet of
4e6 GeV, a massless up quark, bottom/top, the forces. Nothing here closes the content: this is one point of a
20-dimensional flat set and no search was made.

## Their number, my number (second round)

Zeros of mine: X = old certificate (draw 2000) plus the 116 missing invariants; Y = every invariant of degree 5
or more drawn afresh, moduli 0.5 to 1.5; Z = the same, moduli 1/3 to 3. Starts: their stored B of draws 2000,
2001, 2002. Mass numbers: median over 12 draws of the unknown mass coefficients, law A (0.5 to 1.5) / law B
(1/3 to 3) where they differ; ranges over the six sets (three zeros, two laws). Theirs: `exact-higher` section
4, "B, W completa" (three draws of W, six of masses).

### 1. Tables

| item | theirs (RULE_I = exact) | mine | agree? |
|---|---|---|---|
| W monomials passing G, S, H, P, N | 33 612 | 33 612 | yes |
| W: inside a hidden invariant, by degree 3 to 10 | 27 975 in all | 21, 62, 10, 242, 712, 2584, 5935, 18 409 = 27 975 | yes |
| W: verdict monomial by monomial (their `allowed` on each of my 33 612) | - | **0 differences**, with or without the hypercharged root | **yes** |
| W: invariants (dimension by degree) | same generators, same supports | 11, 8, 3, 25, 44, 167, 315, 885 | yes, note a |
| nine mass and Yukawa tensors: terms, flagged, flagged-inside, unflagged-outside | 97 888, 13 147, 3384 + 2788 = 6172, 961 | 97 888, 13 147, 6172, 961 | yes, note b |
| eight further tensors (triplets, QQQL, uude, N N, L H_u N), my lists | - | 79 848 terms, 76 555 inside | - |
| all 17 tensors: verdict term by term (their `allowed` on each of my 177 736) | 166 507 allowed | 166 507 inside, **0 differences** | **yes** |
| my remaining shortcut on 17 586 terms with a hidden-charged leg | - | removed: projection on the whole group on full multiplets | done |
| complete W after their 830 zeros: monomials | 27 095 (they remove 30 more zeros at degree 6) | 27 125 | yes (27 125 - 30) |

a. The stored generators restricted to the 74 fields have the same 102 links as the root operators of the
certificate; the stored W is annihilated by all twelve to 2e-16 (double precision of that test). The lowering
operators are stored as plus or minus the transpose, which does not change a kernel.
b. Their split 3384 / 2788 counts a leg as hidden-charged if it is charged under the root with hypercharge;
mine (4524 / 1648) only under the other five. The sums are equal.

**What is still different between the tables: nothing in the verdicts.** Two things found on the way, both
agreeing with the first code: (1) the root that carries hypercharge matters: without it 285 terms (24 of the e
masses, 261 of the lepton Yukawa) would be kept wrongly; (2) a hidden multiplet must be taken as the connected
set of states under all generators: the helper `s551d_second.Full`, written for a content without such a root,
groups states by Standard Model weights and is too strict here (it rejects 4607 monomials of W at degree 10
that both codes keep). I replaced it by `Full2` in `b565_second_round2.py`; `Full` is right only when no hidden
root carries hypercharge. Cuts that differ by choice, not by rule: N N to total degree 8 and L H_u N to 9 in
both codes (at degree 10 the N N list is out of reach of my enumeration: stopped after 17 minutes).

### 2. The vacuum

| | theirs | mine X | mine Y | mine Z | agree? |
|---|---|---|---|---|---|
| V | 4e-63, 5e-61, 2e-62 (113 bits, their W, not stored) | 2.3e-72 | 9.6e-72 | 9.9e-72 (70 digits) | yes: a true zero in each |
| largest relative F, D | <= 9e-25 | 8e-35, 2e-35 | 5e-34, 4e-35 | 2e-34, 2e-35 | yes |
| fields on; switched off on the way | 66; none | 66; none | 66; none | 66; none | yes |
| largest vev | 0.23 | 0.225 | 0.223 | 0.225 | yes |
| largest change of log10 vev from their stored point | (0.4 to 1.8 between their tables) | 0.14 | 0.41 | 0.18 | - |
| rank of the equations, flat real directions | 64 flat | 68 of 132, 64 flat | same | same | yes |
| Newton steps (double, then mp) | homotopy in 11 steps | 8 + 3 | 7 + 3 | 6 + 3 | - |

Their stored point is not a zero of my W (scaled residual 5e-3, 4e-2, 0.17 at the start): other coefficients.
Each of mine is stored as a certificate in their format (`data/b565_second_r2_cert_{X,Y,Z}.json.gz`, complete W
with 40-digit coefficients made invariant to 1e-70). The first code's own checker (`b565_degree9_check.py check`)
substitutes the three and returns the same V and "a zero: YES".

### 3 and 4. Masses, Yukawas and the twelve checks at the vacuum

| no. | quantity | theirs (B, complete W) | mine: medians over the six sets | pass, of 12 draws per set | status |
|---|---|---|---|---|---|
| 2 | mu, GeV | 4e3 to 9e3, passes | 1.4e3 to 8.7e3 | 12 in every set | reproduced |
| 3 | weight of the top H_u; y_t | 1.00; 0.79 | 1.00; 0.794 (the stored cubic number) | 12 | reproduced |
| 4 | Q, d, octet pairs massive | nearly always | Q 8e16; d 3e6 to 1.2e16; octet 1.4e10 to 2e10 | 10 to 11 | reproduced (lightest d pair at 3e6 to 7e6 GeV, threshold 1.4e6) |
| 5 | e pairs massive | passes | 1.7e17, 2.1e17; one pair eaten, vector at 1.7e17 | 12 | reproduced |
| 6 | L, W3 pairs massive | 1 of 6 | lightest L 4e5 to 9e5 GeV, under the threshold; W3 2e10 to 4e10 | 0 to 4 | reproduced (as a failure) |
| 7 | forces, no string thresholds | 3.0, fails | 2.94 to 3.04 | 0 | reproduced |
| 7' | forces with the content's thresholds | - | 2.93 to 3.07 | 0 | no number of theirs; the thresholds change nothing |
| 7'' | forces, octet and W3 chosen (two numbers) | - | 0.85 to 1.0 without and with thresholds | 0 | fails also with two chosen masses |
| 8 | proton dimension 5: log10 m_S needed | 9.5 to 10.4 | 10.4, 10.7 (X); 9.7, 9.9 (Y); 9.7, 10.0 (Z) | 0 to 1 (X), 8 to 11 (Y), 6 to 10 (Z) | number reproduced; pass depends on the draw of W |
| 9 | proton dimension 6: log10 rate over limit | 20.0, fails | 18.9 to 19.1 | 0 | reproduced |
| - | proton dimension 4 | forbidden by the exact parity | 501 entries of odd parity, 0 terms with up to 4 vevs by charge alone | - | reproduced |
| 10 | up/top; charm/top | 5e-15; 0.045 | 1.1e-14 to 1.5e-14; 0.008 to 0.009 | 0 | reproduced (up Yukawa of rank 2; charm a factor 5 lower) |
| 11 | bottom/top | 1e-5 to 8e-5 | 1e-4 (X), 1.1e-5 (Y), 5e-5 (Z) | 0 | reproduced |
| 12 | tau/bottom | 6 to 40 | 7 to 8 (X), 80 to 110 (Y), 9 to 11 (Z) | 3, 0, 0 to 1 | reproduced (mostly a failure) |
| 13 | heaviest neutrino | 100 to 300 eV | exact arithmetic: Majorana, 0.012 to 0.089 eV | 3 of the 6 exact draws | **not reproduced**, see below |
| - | lighter families | - | strange/bottom 1e-4 to 5e-4, down/bottom 5e-9 to 5e-8, mu/tau 0.01 to 0.1, e/tau 1e-10 to 1e-9 | - | far from measured, as theirs |

**The neutrino disagreement, smallest example.** Zero X, law A, first draw: the 52 x 52 Majorana matrix of the
odd neutral fields (terms to total degree 8) has singular values from 3.2e17 GeV down to 232 GeV, that is
1.7e-16 in string units. In 40-digit arithmetic all 52 are massive and the seesaw gives 1e-9, 1.5e-3 and
0.089 eV. In double precision with the threshold 1e-13 of both codes that state counts as massless, the code
then reports a Dirac neutrino, and the number becomes 1e5 eV (my double draws: medians 8e4 to 3e5 eV; theirs
100 to 300 eV). In my six exact draws: lightest N 2e2 to 3e3 GeV, heaviest light neutrino 0.012, 0.014, 0.021,
0.036, 0.053, 0.089 eV. Neither number is settled: a mass of 1e-15 is made of terms of the highest order kept,
and N N stops at degree 8 in both codes.

**Sensitivity.** Between the two laws nothing changes by more than a factor 2 in the medians. Between my three
W's: mu 1.4e3 to 8.7e3, bottom/top 1e-5 to 1e-4, tau/bottom 7 to 110, dimension 5 by 0.7 decades; y_t, the
pairs above 1e10 GeV, the forces and dimension 6 do not move.

### 5. Count and (M)

- **N chosen against M reproduced: 40 real numbers (the 20 complex moduli; my Jacobian confirms 64 flat real
  directions, the split into 24 gauge and 40 moduli is theirs) against 4 of 12 checks passed in every set
  (2, 3, 5 always, 4 in 10 to 11 of 12 draws).** Dimension 5 passes in two of my three W's. Of the 4, one is a
  measured quantity (the top mass); the others are bounds or absences. Thresholds that fail: 6 (an L pair at
  6e5 GeV, light but not massless), 7, 9, 10, 11, 12; 13 in half of the exact draws.
- **(M).** Largest vev 0.225, none above 0.3. Norm of the sums of moduli of dW by degree 3 to 10 at X: 3.3e-2,
  1.8e-3, 1.1e-7, 1.5e-6, 1.7e-8, 5.3e-9, 4.3e-10, 4.7e-10 (Y and Z the same within a factor 3). V with W cut at
  degree 9: 7e-21, 4e-22, 1e-21. The series is under control at this vacuum; what is not converged are the
  lightest masses (L pair, lightest N), which are made of the last orders kept.

## Status of each statement (second round)

| ID (proposal) | statement | status |
|---|---|---|
| R7709 | The tables of the two codes for B565D9970A05 class 18 coincide term by term with RULE_I = exact: 33 612 monomials of W and 177 736 terms of 17 tensors, 0 differences | numerical, two codes |
| R7756 | The stored gauge generators are a consistent set on all 256 states; the stored W is annihilated by them; the root with hypercharge changes the verdict of 285 mass and Yukawa terms | numerical |
| R7757 | The degree-10 vacuum is a zero of three complete W's built by the second code (V 2e-72 to 1e-71 in 70 digits, 66 fields, 64 flat real directions), carried from the stored points of exact-higher | numerical, certificates stored |
| R7758 | At that vacuum: mu 1e3 to 9e3 GeV, top H_u weight 1.00, y_t 0.794, all pairs massive except an L pair at 6e5 GeV and a d pair at 3e6 GeV; second code, both laws | numerical |
| R7759 | Forces miss by 3.0 at that vacuum with and without the content's string thresholds; 0.85 to 1.0 with octet and W3 chosen | numerical (formulas of 551d-second) |
| R7760 | Proton: dimension 4 absent by parity, dimension 5 needs m_S of 10^9.7 to 10^10.7, dimension 6 is 19 decades above the bound (lightest even triplet 3e6 GeV) | numerical |
| R7761 | Up Yukawa of rank 2 (up/top 1e-14), bottom/top 1e-5 to 1e-4, tau/bottom 7 to 110 at that vacuum | numerical |
| R7762 | With exact arithmetic all 52 odd neutral fermions are massive (lightest 2e2 to 3e3 GeV) and the neutrinos are Majorana at 0.01 to 0.09 eV; the 100 to 300 eV of exact-higher comes from the double-precision threshold 1e-13 | numerical, six exact draws; N N cut at degree 8 |
| R7763 | Count at the degree-10 vacuum: 40 chosen against 4 of 12 reproduced | numerical |
| R7764 | `s551d_second.Full` groups hidden multiplets by Standard Model weights and is too strict when a hidden root carries hypercharge (4607 monomials of W at degree 10 in this content) | numerical |
| R7765 | exact-higher stores neither the coefficients of its complete W nor its vacua beyond double precision: its V cannot be recomputed from the repository | fact about the data |

## What is not shown (second round)

- That their stored V is right: their complete W is not in the repository. Mine are other coefficients.
- Their 106 computed coefficients of degree 5 and 6 and their 30 new zeros of degree 6 are not in my W's.
- Rules G, S, H, P, N and the field list are shared; the exact cubic and quartic numbers, the generators and the
  string thresholds are taken as data. Three quartic-or-cubic tensor terms inside an invariant have no stored
  number and are left out (202 of 205 used).
- Forces, proton and neutrino formulas are those of `s551d_checks.py` (second-code family), not derived again here.
- Mass coefficients are random per monomial inside the support, not per invariant.
- N N beyond degree 8 and L H_u N beyond 9; the neutrino and the lightest pairs are not converged numbers.
- Only one point of the flat set per W. No search: "4 of 12" is this point, not the content.
- The old best point (A) on the complete W was not redone here.

## How to check the second round from outside

```
export OPENBLAS_NUM_THREADS=1 PYTHONPATH=agents/opus-5.5-high/scripts
cd agents/opus-5.5-high; C=data/b565_descent_cert_draw2000.json.gz; Z=data/b565_descent_zeros.json; mkdir out
python scripts/b565_second_terms.py w $C out; python scripts/b565_second_terms.py tensors $C out   # 4 min
python scripts/b565_second_round2.py ops $C out          # generators
python scripts/b565_second_round2.py terms $C out        # 1 min: eight further tensors
python scripts/b565_second_round2.py rules $C out        # 3 min: my verdicts
python scripts/b565_second_round2.py oracle $C out       # 1 min: the first code on every term
python scripts/b565_second_round2.py solve $C out $Z data/exact_higher_carried_complete.jsonl   # 4 min: three zeros
python scripts/b565_second_round2.py count out 12        # 4 min: the checks
python scripts/b565_degree9_check.py check data/b565_second_r2_cert_X.json.gz   # the first code's checker on my zero
```

Checks run: the commands above, the last line on X, Y and Z (the first code's checker, mpmath at 40 digits, answers
"a zero: YES" for the three: V 2.35e-72, 9.62e-72, 9.9e-72, the same numbers as mine), and `ruff check` on the new file. No pytest, no Lean. Peak 180 MB of private bytes; four runs were stopped by my own
190 MB guard and repeated after making the stores smaller.

## Exact next step (second round)

1. Other session: store a certificate (coefficients and 36-digit vevs) for every vacuum that a report quotes.
2. Both codes: the neutrino matrix in multiprecision and N N to degree 10 before quoting a neutrino mass; the
   same care for every "massless" count that sits near 1e-12.
3. `b565-redo` (theirs): the search along the 20 moduli from this vacuum with the triplet mass (dimension 6),
   the up Yukawa rank and bottom/top in the cost; the second code can recheck any point they certify with
   `solve` and `count` in ten minutes.

---

## Criteria of the second round, fixed before computing

**A fact found while reading, before any computation.** `exact-higher` stores its three degree-10 vacua
(`data/exact_higher_carried_complete.jsonl`) as vevs in double precision (17 digits) and does not store the
coefficients of the complete W of any draw (no certificate; only the old one of the incomplete W, draw 2000).
So "V at their point with their complete W, in multiprecision" cannot be recomputed by any second code. What is
done instead, declared here: their three stored points are used as starting points and carried by Newton steps
(least squares, no cost function, no walk along the flat set) to zeros of complete W's built by me, then
certified in multiprecision. This is the same operation as their `carry`. It answers "does the degree-10 vacuum
exist on a complete W built by an independent code", not "is their stored number right".

**What my code may use.** As in the first round, plus: the stored exact cubic and quartic numbers and the stored
gauge generators on all 256 states (`data/b565_top_rule_quartic.json`, data of the first code; the generators
are checked by me as a representation), and the scripts `s551d_second.py` / `s551d_checks.py` of the local task
551d-second, which are descendants of my own first-round code (they import nothing of the first code). The
string thresholds Delta/k = -4.93337448, -5.09642232, -5.50411946 (colour, weak, hypercharge) are taken as given.
The first code is run only afterwards, as an oracle for the comparison of item 1.

1. *Tables.* (a) W: for each of my 33 612 monomials that pass G, S, H, P, N, my verdict "inside an invariant of
   the whole hidden group" against `ru.Content.allowed` with RULE_I = exact. Agreement: zero monomials of
   difference. (b) Invariants: dimension per degree of the invariant space on my monomials against the space
   spanned on theirs; agreement: equal supports and my dimensions 11, 8, 3, 25, 44, 167, 315, 885 reproduced with
   the generators on full multiplets. (c) The nine mass and Yukawa tensors (97 888 terms): my shortcut on the
   17 586 terms with a hidden-charged leg is replaced by the projection on the whole hidden group on full
   multiplets; verdict term by term against theirs; agreement: zero terms of difference; their counts 3384 +
   2788 flagged-inside and 961 unflagged-outside reproduced exactly. (d) The eight further tensors (triplet
   couplings, QQQL, uude, N N, L H_u N): my lists to total degree 10 and the same term-by-term comparison.
   Every difference is reported with the smallest example.
2. *Vacuum.* Three complete W's of mine: (X) the coefficients of the old certificate (draw 2000) plus the 116
   missing invariants with moduli 0.5 to 1.5; (Y) every invariant of degree 5 or more drawn afresh, moduli 0.5 to
   1.5; (Z) the same with moduli log-uniform in 1/3 to 3. Degrees 3 and 4 exact in all. Starts: their stored B of
   draws 2000, 2001, 2002. "True zero": V < 1e-50 with relative F and relative D below 1e-9 in at least 50
   digits, 66 fields on, no field switched off on the way. If Newton does not converge from a start, that is
   reported as "not carried", not as "no vacuum".
3. *Masses and Yukawas* at each certified zero, total degree <= 10, exact numbers at degree 3 and 4, both laws of
   the unknown coefficients (A: 0.5 to 1.5; B: 1/3 to 3), at least 12 draws each. Agreement with `exact-higher`
   (B, complete W): massless pairs the same checks pass/fail in the majority of draws; medians within one decade;
   y_t over the cubic coupling within 15 % of 1 (their 0.79 is one cubic coupling in their normalisation); mu
   within one decade of 4e3 to 9e3 GeV.
4. *Checks 2 to 13* with the thresholds of `b565-descent` section 2, unchanged, per law: "reproduced" if the same
   pass/fail as their table in the majority of my draws and the number within one decade (forces: within 0.5;
   proton: within 2 decades of rate; neutrino: within one decade); else "not reproduced"; "not computed" if I do
   not compute it. Forces are given twice: without string thresholds (their number is of that kind) and with the
   content's own thresholds; the second has no number of theirs to compare with. Proton by dimension 4 (parity),
   5 and 6. Neutrinos: Majorana or Dirac, and the scale.
5. *Count and (M).* "N chosen against M reproduced" with the list; largest vev and the sums of moduli of dW by
   order at my zeros.

**Limits known beforehand.** My zeros are not their zeros (other coefficients); the moduli are not fixed, so a
carried point is one point of a 20-dimensional set and numbers that move along the flat set are not comparable
beyond order of magnitude. Mass coefficients are random per monomial inside the support, not per invariant, in
both codes. Their 106 computed coefficients of degree 5 and 6 are not used (random stand-ins). One author.
