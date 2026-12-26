# 0D0A9B9832EE, character 41: a second, independent code for the point of real-w

> **Nota de integración (26 de diciembre de 2026).** El desacuerdo de los neutros está resuelto en `m2-redo.md` (R8045): los acoplos de Dirac de 0,01 a 2,7 GeV no existen, y el bloque e impar es 0,493 y 0,238.

> **Nota de integración (26 de diciembre de 2026).** El punto de 0D0A9B9832EE de este informe usa 54 coeficientes sorteados que son cero exacto (R7973): queda en suspenso hasta resolverlo de nuevo.

Task `real-w-second`, `opus-5.5-high` (run on Fable 5.2), 26 December 2026. Proposed IDs R7800 to R7812 (proposals only).
Checked: `agents/opus-5.5-high/reports/local-real-w.md` @ 2c7a1b60, point "7,1" (line 4 of
`data/real_w_0D0A9B9832EE_carry.jsonl`, seed 4, law A, 32 vevs, V = 1.71e-62). No search for new zeros.
The criteria at the end were pushed before any computation (ddfb3326) and are unchanged; deviations are in section 8.
Code: `scripts/real_w_second.py`, `real_w_second_masses.py` (second code; they import nothing of the first code);
`real_w_second_oracle.py`, `real_w_second_six.py` (these two DO import the first code: an exporter and the integrator of item 4).
Results: `data/real_w_second_*.json`. Peak memory 130 MB of private bytes; one process at a time.

## Result in plain words

**The point is what the first code says it is. It is a true zero of the W they used (V = 1.713e-62 in my evaluator,
theirs 1.71e-62, every number of the certificate equal to the digits given), the gauge group on fields with Standard
Model charge is exactly that of the Standard Model, and the exact cubic and quartic numbers pass every test I could
make without their code, signs included. The score stands: 7 chosen against 8 to 9 of 13, W real to degree 5. Nothing
is set aside and nothing is rescued.** *Numerical; one second code, one author.*

What differs or is new, first:

1. **The stored point cannot be read with the committed field list.** It stores names and no charges, and 21 names
   (multiplets 6, 7; 44, 45; 67, 68, 69) mean other states in `data/a2cubed_0D0A9B9832EE_fields.json`. Read that way the
   point has vevs with electric charge and fails the D terms by 98 %. The dictionary is now in
   `data/real_w_second_labels.json`. The W of the point was not stored either (drawn part only as a seed): it is now in
   `data/real_w_second_export_A4.json.gz`.
2. **Their monomial list is larger than mine, with no effect.** Mine: 311 monomials (6, 25, 0, 42, 142, 96 by degree);
   theirs: 459. All of mine are in theirs. The 148 extra are 3 exact zeros of degree 4 and 145 of their 228 "rule zeros":
   all contain a combination singlet (60.0, 61.0, 62.0) and all are forbidden by my rule N. So 145 of the 228 rule zeros
   need no picture rule at all; 83 rest on it. The 31 exact non-zero and the 197 drawn monomials are the same in both.
3. **Two hidden SU(2) stay unbroken at the point** (the one of root 2, and a rotated one inside the hidden SU(3) of
   roots 0, 1, 3, because all its triplets are aligned). The first code left hidden generators uncounted. They act on
   no field with Standard Model charge. It is a light sector outside the score, not a flaw.
4. **Neutral sector: not the same picture.** Both codes fail check 13, for different reasons. Theirs: three neutrinos
   below 1e-5 eV. Mine: the light lepton doublets couple to massless odd singlets with a Dirac mass of 0.014 to 2.6 GeV
   (median 0.6 to 0.9 GeV). Their count "11 of 43 odd singlets without Majorana mass" is reproduced when the mass terms
   are drawn freely; but 4 to 5 directions among the odd singlets are Goldstone directions of broken hidden generators,
   which gauge invariance makes massless and which both codes see with a false mass of 1e-10 (the exact quartics have
   9 digits). Not settled; I stop at the first difference (section 5).
5. **Forces: same verdict, other number.** They fail in both codes; my miss is 3.3 to 4.2, theirs 7.5 to 8.2. The
   content's own string thresholds change it by 0.07.
6. **One block of heavy e pairs differs** (0.493 and 0.237 M_s in mine, 0.238 and 0.208 in theirs) although the exact
   entries of that block are equal term by term in the two codes. No effect on any check. Not settled.
7. **The zero is a zero with the Fayet-Iliopoulos constant rounded to double precision.** With the exact 1/(48 pi^2)
   the Cartan D equations miss by 4e-18 of their terms. A nearby exact zero is expected (the constant is a parameter),
   not computed.
8. **Item 4 could not be done as an integration**, and what came out instead is stronger for eight monomials and new
   for four others (section 4).

## Their number, my number

### 1. Spectrum and monomials (R7800, R7801)

| item | theirs | mine | agree? |
|---|---|---|---|
| states, components, by type | 218, 143; 92 neutral, H 3, L 6, Q 4, Qb 1, d 7, db 4, e 11, eb 8, u 4, ub 1, octet 1, weak triplet 1 | the same | yes |
| net families; phases of Q, u, d, e, L, H_u, H_d | 3 each; 0 1 1 1 0 1 1 | 3 each; the same | yes |
| parity as a homomorphism of the charge lattice | 49 even neutral fields | exists, exactly those 49; one free bit, the factor (-1)^(6Y) | yes |
| labels of the point against the committed field list | (not stated) | 21 of 143 names are other states | **defect of the stored data** |
| label dictionary accepted by the D terms of the point | - | all 32 vevs neutral; D flat, see item 3 | yes |
| hidden group | 16 root generators, 4 with hypercharge | SU(3) x SU(2) x SU(3)' x SU(2)', 8 positive roots, 2 with 6Y = 6 (inside SU(3)'); 4 odd under the parity | yes |
| W monomials by degree 3 to 8 | 6, 28, 0, 74, 252, 99 = 459 | 6, 25, 0, 42, 142, 96 = 311 | **no: 148 fewer, all zero in theirs** |
| monomials of mine absent from theirs | - | 0 | yes |
| exact non-zero / drawn | 31 / 197 | the same 31 and the same 197 | yes |
| exact zero / zero by rule | 3 / 228 | 0 / 83 in my list; the other 3 + 145 are forbidden by rule N | consistent |

Smallest example of the difference: (6.1)(45.1)(60.0)(61.0), degree 4. Their label rules allow it and their table has
an exact zero for it. Behind 60.0 and 61.0 stand five states of the field list (three and two); none of the six
monomials of states passes my rule N. The same at degree 6: (3.0)(23.2)(52.1)(53.1)(60.0)(75.1).
By degree, removed by N: 3, 32, 110, 3. *Numerical.*

### 2. The exact coefficients (R7802, R7803, R7804)

No amplitude was evaluated independently. Three tests on the stored table alone:

| test | result | pass? |
|---|---|---|
| (a) my rules G, S, H, P, N on all 218 states: allowed cubics, quartics | 123, 537: the stored counts | yes |
| identification of the 218 field numbers from the table alone | exists; exactly 1728 of them = order of the Weyl group of the gauge group (6 x 2 x 6 x 2 x 6 x 2); 3 field numbers (multiplet 77) enter no monomial | yes, unique up to gauge |
| every stored monomial conserves the 22 charges and passes S, H, P, N | 660 of 660 | yes |
| (b) gauge identities with unknown generators, 24 roots | one solution per root; residual 1e-8 or less (the table has 9 digits) | yes |
| moduli and algebra of those generators | [E, E+] = H to 3e-14; [E(a), E(b)] = +-E(a+b) or 0 to 2e-14 | yes |
| each of the 623 non-zero entries flipped in turn | 607 make every generator of some root impossible (smallest singular value 0.019 to 0.07 instead of 1e-8); 16 are not seen | see below |
| independent invariants on the support | 29 for 123 cubics, 92 for 500 quartics | - |
| (c) stored table against a freshly regenerated one | 660 of 660 entries equal in modulus (difference 0.0) and equal in sign up to signs of the fields, in all 1728 identifications; the 37 zeros coincide | yes |
| exact W on the 49 fields rebuilt from the stored table against their export | 25 monomials, largest difference 5e-9 | yes |

**What these tests see and what they cannot.** They see: every sign inside a gauge invariant (502 of the 623
non-zero numbers are fixed by gauge invariance once 121 are given), a wrong modulus inside an invariant, and any
change between two runs of their program. They cannot see: the sign or size of each of the 29 + 92 independent
invariants; the 16 entries whose flip a redefinition of fields absorbs (13 cubics and 3 quartics, none with twist
fields, for example (2.0)(33.0)(70.0)); and an error common to the amplitude program. The control "published values
entry by entry" of real-w remains undone for the published content; for this content the stored table is now tied
entry by entry to a second run.

### 3. The zero (R7805, R7806)

| | theirs | mine | agree? |
|---|---|---|---|
| V (their definition) | 1.71e-62 | 1.713e-62 | yes |
| sum of \|F\|^2 | - | 8.1e-73 | - |
| largest F over the sum of the moduli of its terms | 7.979e-35 | 7.979e-35 | yes |
| largest Cartan D, relative | 5.53e-35 | 5.53e-35 with their constant; **4.05e-18 with the exact 1/(48 pi^2)** | yes; note |
| largest root D over the largest \|x\|^2 | 1.06e-34 | 1.06e-34 | yes |
| F equations with terms | - | 6 of 49 (fields 3.0, 10.0, 26.1, 26.2, 44.2, 46.0, all without vev) | - |
| sums of the moduli of F by degree 3, 4, 6, 7 | 0.018065, 0.019234, 0.0034602, 2.667e-6 | equal to all 16 digits | yes |
| monomials of mine without a coefficient of theirs | - | 0 | a zero of the complete W of my rules |
| control: old point with the real W | 3.60e-5 | 3.602e-5 | fails, as it must |
| control: W cut at degree 4 / 6 | - | sum of \|F\|^2 = 4.9e-6 / 7.1e-12 | size of the next order |
| unbroken generators acting on a field with Standard Model charge | only those of the Standard Model | rank 4 on charged fields, 0 beyond the Standard Model; colour and weak roots act on no vev | yes |
| unbroken Cartan directions | 5, of them 4 of the Standard Model | 5, 4 | yes |
| unbroken hidden generators | not counted | 6: two SU(2) | **new** |
| vectors with hypercharge | broken, 4.700e17 and 4.705e17 GeV | broken; \|E phi\| = 0.49262 and 0.49312 (same ratio; 6.7e17 GeV in my units, a factor sqrt 2) | yes |
| flat directions: null, gauge, not gauge | 36, 16, 20 | 36, 16, 20 (gap from 1e-2 to 1e-16) | yes |

### 4. The zero rule above degree 5 (R7807, R7808)

The eight rule zeros of degree 6 whose non-zero value would move the point most (gradient 3e-7 to 3e-6 per unit
coefficient; drawn monomials of degree 6 reach 6e-4) are (10.0)(23.x)(24.0)(25.x)(25.x)(66.x) and
(3.0)(23.x)(23.x)(24.0)(25.x)(75.x). They are among the 83 that my rule N does not forbid.

- **There was nothing to integrate.** In the amplitude program of the first code the correlator of each of the eight
  has no piece at all in every one of the 360 or 720 orderings of its fields (the ordering fixes positions and
  pictures). So for these eight the rule is confirmed in every distribution the program can form, exactly, not by
  Monte Carlo. This is their amplitude, not an independent one.
- **Controls** (twist-free drawn monomials, 4 million points, two seeds, every ordering with positive margin):
  four with the singlet 62.0 give \|mu\| = 1.311 to 1.324 +- 0.005 to 0.008 in 20 different sets of pieces: non-zero and
  stable. **Their sign depends on the ordering of the fields** (about half of the orderings give each sign): whoever
  computes degree 6 must fix that sign by another argument (gauge identity, as done for four twist fields).
- **Four monomials that no rule calls zero are compatible with zero**: (23.x)(24.0)(25.x)(44.2)(69.0)(74.0) and
  (23.x)(24.0)(25.x)(46.0)(67.1)(73.1); best values 0.009 +- 0.014 and 0.002 +- 0.020, against 1.32. The drawn W has
  them of order one. At the point they are small terms of the F equations of 44.2 and 46.0 (below 6e-7 and 1e-4).
  *Numerical; "exactly zero" would be a conjecture.* The same was seen at degree 5 in 551d-structure.
- **Not tested:** the other 8 of the 16 rule zeros of degree 6 that N leaves, the 58 of degree 7 and the 9 of degree 8;
  every monomial with twist fields (16 of the 26 drawn ones of degree 6); the validity of the rule beyond what their
  amplitude gives.

### 5. Masses, Yukawas and the 13 checks (R7809, R7810, R7811)

Mine: 12 draws per law, drawn per hidden invariant; the part of every invariant that the W of the point already fixes
is taken from it (23 invariants in 18 groups, misfit 5e-10), so mass terms and W are one function. Rows and columns
are states; exact numbers at total degree 3 and 4 from the stored table (77 non-zero entries used; none allowed by my
rules is absent from the table). Minimum - median - maximum; M_s = 1.36e18 GeV. Theirs: their stored records of this zero.

| quantity | theirs | mine, law A | mine, law B | agree? |
|---|---|---|---|---|
| massless pairs (50 digits) | one u, one d, one e | one u, one d, one e in 12 of 12 | the same | yes |
| Q pair | 0.15295 | 0.15295 | 0.15295 | yes |
| d pairs | 0.389, 0.153, 2e-5 to 7e-5 | 0.389 - 0.391 - 0.397; 0.153; 1.3e-5 - 4e-5 - 1.1e-4 | 0.394; 0.153; 5.6e-5 | yes |
| e pairs, even block | 0.2716, 0.2051, 3e-5 to 2.5e-4 | 0.272, 0.205, 8e-7 - 1.3e-4 - 2e-4 | 0.272, 0.205, 1.1e-4 | yes |
| e pairs, odd block | 0.238, 0.208 | **0.493, 0.237** | 0.493, 0.238 | **no** (see below) |
| L pairs | 0.1073; 0.018 to 0.096 | 0.1073; 0.030 - 0.061 - 0.084 | 0.1074; 0.066 | yes |
| mu, GeV | 2e13 to 4e14 | 5.4e12 - 7.5e13 - 1.3e14 | 7.5e12 - 7.7e13 - 1.6e14 | yes |
| weak triplet, octet | 0.007 to 0.013; 0.010 to 0.025 | 0.017 - 0.018 - 0.023; 0.018 - 0.022 | 0.023; 0.018 | yes (within a decade) |
| y_t over the cubic coupling (0.7071) | 0.99985 | 1.000 | 1.000 | yes |
| up Yukawas: rank; charm/top; third | 2; 0.004 to 0.18; 1e-19 | 2; 0.042 - 0.067 - 0.104; 1e-53 | 2; 0.057 - 0.105 - 0.176 | yes |
| bottom/top | 0.0015 to 0.0056 | 5.6e-4 - 0.0037 - 0.0064 | 8e-4 - 0.0021 - 0.0080 | yes |
| second down Yukawa over the first | 1e-12 / 0.004 | 1e-10 to 2e-9 | the same | yes: rank 1 in practice |
| tau/bottom | 9e-4 to 0.16 | 0.013 - 0.061 - 0.55 | 0.010 - 0.17 - 0.91 | yes |
| forces, miss, no string thresholds | 7.5 to 8.2 | 3.41 - 3.50 - 4.17 | 3.41 - 3.55 - 3.66 | **verdict yes, number no** |
| forces with the content's thresholds | - | 3.34 - 3.42 - 4.10 | 3.34 - 3.48 - 3.59 | - |
| largest QQQL entry | 1.577 | 1.577 | 1.577 | yes |
| m_S asked by the direct operators | 3e10 GeV (bound from that entry) | 10^2.3 to 10^2.6 GeV (on the light states the entry is 1e-8) | the same | verdict yes |
| colour triplets of even parity | none | none | | yes |
| odd singlets without Majorana mass | 11 of 43 | 11 with free draws; 10 with the tie to W; 7 to 8 after removing 4 to 5 Goldstone directions | the same | **11 reproduced; meaning not settled** |
| neutrinos | three below 1e-5 eV | Dirac with a massless singlet: 0.014 - 0.86 - 2.0 GeV; seesaw part 3e-8 to 7e-6 eV | 0.07 - 0.61 - 2.7 GeV | **no** |

String thresholds of the content, verified with `class_thresholds.py`: formula -2.60025148, -2.56625087, -3.20762406;
integral -2.600251479, -2.566250868, -3.207624062 (colour, weak, hypercharge). Equal to the quoted numbers.

**Where the two codes first differ, and I stop there.**
- *Odd e block (3 conjugates, 6 e).* I asked their `Exact.value` for every term of total degree 3 and 4 of the e
  mass matrix: 22 of 24 equal mine (the other two contain a combination singlet without vev). With those entries
  both parity blocks give 0.27103, 0.20513, 0 and 0.49312, 0.23737, 0 in either code. Their stored block has
  0.238, 0.208, 0 in every draw. So the difference is made after the exact entries, in how their block is assembled
  or how the eaten pair is taken out. In mine the Goldstone direction is a null vector of the matrix to 1e-17.
  A related fact: the weak raising between the two components of the six lepton doublets has signs + - + + - +
  in the table, so a fixed pattern of components is not harmless.
- *Neutral sector.* The first number that differs is the coupling of the light doublets to the massless odd singlets
  through L H_u N (136 terms with every vev on in mine; their record has 31 entries with terms).

**The 13 checks**

| no. | check | theirs | mine (12 draws, A / B) | status |
|---|---|---|---|---|
| 1, 2 | group, families, charges | yes | yes; every multiplet has a Standard Model type | reproduced |
| 3 | light Higgs | with a tuned mu | mu 5e12 to 1.6e14 GeV: with a tuned mu | reproduced |
| 4, 5 | forces | no | no (3.3 to 4.2) | reproduced as a failure; number not |
| 6 | proton, dimension 5 | yes | yes | reproduced |
| 7 | proton, dimension 6 | yes | yes (no even triplet) | reproduced |
| 8 | extras out of reach | with 3 chosen masses | with the same 3 | reproduced |
| 9 | top | yes | yes | reproduced |
| 10 | three massive up quarks | no, rank 2 | no, rank 2 | reproduced as a failure |
| 11 | bottom/top | 4 of 4 | 10 of 12 / 9 of 12 (window 1e-3 to 0.1) | reproduced |
| 12 | tau/bottom | 2 of 4 (A), 3 of 4 (B) | 4 of 12 / 8 of 12 (window 0.1 to 10) | reproduced |
| 13 | neutrinos | no | no | failure reproduced, reason not |

### 6. Count

**7 chosen against 8 to 9 of 13 reproduced (mine: 8 in 10 and 9 in 2 of 12 draws with law A; 8 in 7 and 9 in 5 with
law B; theirs 8, 9, 9, 8 and 9, 8, 8, 9). W real to degree 5; 197 monomials of degree 6 to 8 drawn, of which eight
are now computed (four non-zero, four compatible with zero).**

- (a) Flat directions that select the point: 20 real, not gauge (36 null directions, 16 gauge). Equal in both codes.
- (b) Chosen by hand: the masses of one u, one d and one e pair (massless at this order in both codes), a tuned mu,
  and the 3 common numbers: 7.
- (c) Light states left out of the score: two unbroken hidden SU(2) (new); 7 to 8 odd singlets without mass after
  the Goldstone directions are taken out (theirs: 11, uncorrected); the three chosen pairs.
- Thresholds that fail: forces (4, 5), up rank (10), neutrinos (13); tau/bottom in part of the draws.
- (M) Largest vev 0.4925. Sums of the moduli of F by degree 3, 4, 6, 7: 0.0181, 0.0192, 0.0035, 2.7e-6; no term of
  degree 5 or 8 at the point. The series falls by 5 from degree 4 to 6 and by 1300 from 6 to 7. V with W cut at
  degree 6: 7e-12. Not shown: degree 9 (real-w found no continuation on this support).

## 7. Status of each statement

| ID (proposal) | statement | status |
|---|---|---|
| R7800 | The stored points of real-w for 0D0A9B9832EE name 21 components differently from the committed field list; with the dictionary of `real_w_second_labels.json` the point is D-flat | numerical |
| R7801 | Character 41: 311 W monomials to degree 8 by rules G, S, H, P, N and whole-group invariance; the first code has the same 31 exact and 197 drawn ones plus 148 that rule N forbids (3 exact zeros, 145 of its 228 rule zeros) | numerical, two codes |
| R7802 | The stored table of 123 cubics and 537 quartics is identified with the states of the field list from the table alone, uniquely up to the 1728 elements of the gauge Weyl group; my rules allow exactly those monomials | numerical |
| R7803 | The table admits generators for all 24 roots with the right algebra (residual 1e-8); 607 of 623 single sign flips destroy that; 29 + 92 invariants stay free | numerical |
| R7804 | Stored table and a regenerated one agree entry by entry, signs included, up to signs of the fields | numerical, two runs of one program |
| R7805 | The point is a zero of the complete W of the second code's rules with the first code's coefficients: V 1.713e-62, relative F 8e-35, D 5.5e-35 (FI constant in double precision; 4e-18 with the exact one) | numerical, 70 digits |
| R7806 | At the point the gauge group on charged fields is exactly that of the Standard Model; two hidden SU(2) are unbroken; 20 flat directions that are not gauge | numerical |
| R7807 | Eight rule zeros of degree 6 have no piece of the correlator in any ordering of the fields in the first code's amplitude | numerical (their amplitude) |
| R7808 | Four twist-free degree-6 coefficients are 1.31 to 1.32 in modulus with an ordering-dependent sign; four others are compatible with zero (0.009 +- 0.014) although no rule says so | numerical |
| R7809 | Pair masses, mu, top, Yukawa ranks and ratios of the point reproduced by a second code written on component states; one massless u, d and e pair | numerical |
| R7810 | Forces fail in both codes (3.3 to 4.2 here, 7.5 to 8.2 there); string thresholds -2.60025148, -2.56625087, -3.20762406 confirmed by formula and integral and worth 0.07 | numerical; heuristic for the one-loop formulas |
| R7811 | Neutral sector not reproduced: Dirac coupling of the light doublets to massless singlets of 0.01 to 2.7 GeV here; 4 to 5 Goldstone directions among the odd singlets | numerical, not settled |
| R7812 | Count at the point: 7 chosen against 8 to 9 of 13 in two codes, W real to degree 5 | numerical |

## 8. Deviations from the criteria

- Item 0 asked for a D residual below 1e-30 with the Fayet-Iliopoulos vector rebuilt by me. With the exact constant it
  is 4e-18. It is 5.5e-35 with the constant rounded to double precision, which is what their equations contain. I
  accepted the dictionary on that; the rounding is reported as a property of the certificate.
- Item 4 asked for integrals of rule zeros. The integrator has nothing to integrate for them; the test became
  "no piece in any ordering". The criterion "zero confirmed" was applied as written only to the four monomials that
  turned out compatible with zero, which the rule does not call zero.
- Item 5: agreement of the odd e block, of the forces number and of the neutrinos is not reached; each is stated
  above. The windows of checks 11 and 12 are those of my earlier second code, not re-read from the base.
- Three faults of my own, corrected before any number above: an assertion on the three fields without couplings; the
  links of multiplet 77 put by hand with inconsistent signs (it made charm/top come out 1e-7; now they follow the
  commutator of the other multiplets); a factor 2 in the masses of the octet and the weak triplet.
- The first code was run for: the label dictionary, the export of the W of the point, a fresh table, the values of 24
  mass entries (after mine), and the amplitude of item 4.

## 9. What is not shown

- No amplitude was computed by an independent program: signs and sizes of the 121 independent invariants, and the
  16 entries of section 2, rest on the first code alone.
- The spectrum comes from the same field list; rules G, S, H, P, N are mine but written from their statement.
- The 197 drawn coefficients; the 75 untested rule zeros; degree 9.
- Which code is right in the odd e block and in the neutral sector.
- Forces, proton and neutrino formulas are those of my earlier second code, not derived again; thresholds are at
  the orbifold point, not at the vacuum. Proton operators are projected on the light states without transporting
  signs between colour components (coefficients above degree 4 are drawn anyway).
- A zero with the exact Fayet-Iliopoulos constant; any other point of the 20 flat directions; other characters.

## 10. How to check this from outside

```
cd agents/opus-5.5-high; export OPENBLAS_NUM_THREADS=1 PYTHONPATH=scripts; O=out; mkdir -p $O
python scripts/real_w_second.py table data/real_w_0D0A9B9832EE.json $O                 # 1 min: identification, generators, sign flips
```
The stored table and the stored points are those of `origin/opus-5.5-high/local-real-w` @ 2c7a1b60
(`git checkout` those data files; they are not copied here). The rest needs a fresh table, the export and the
identification of that fresh table: in a checkout of that branch run the five commands in the header of
`real_w_second_oracle.py`, then `real_w.py controls W/C.f.pkl W/C.raw.pkl fresh.json`, then
```
python scripts/real_w_second.py table fresh.json $O/fresh EXPORT ; python scripts/real_w_second.py cross STORED fresh.json $O
python scripts/real_w_second.py w EXPORT $O ; python scripts/real_w_second.py diff EXPORT $O
python scripts/real_w_second.py zero EXPORT CARRY.jsonl OLD_mp.jsonl $O                 # the zero, 70 digits
python scripts/real_w_second_masses.py bridge STORED EXPORT $O CARRY.jsonl ; python scripts/real_w_second_masses.py terms $O
python scripts/real_w_second_masses.py group $O EXPORT ; python scripts/real_w_second_masses.py masses $O EXPORT 12   # 3 min
```
EXPORT is committed as `data/real_w_second_export_A4.json.gz`. Shortest checks without any code of mine:
1. Take the 32 names of the stored point, look up their charges in `data/real_w_second_labels.json` and in the
   committed field list: with the first the sum of charge times |vev|^2 is parallel to the trace of the charges
   with coefficient 1/(48 pi^2); with the second it is not, and three of the fields have electric charge.
2. In the first code, `Closure` or the amplitude on (6.1)(45.1)(60.0)(61.0): an exact zero; my rule N forbids it.
3. `mc.pieces` of the first code on the six fields of (10.0)(23.2)(24.0)(25.1)(25.1)(66.0), any ordering: empty.

Checks run: the commands above and `ruff check` on the four new scripts. No pytest, no Lean.

## 11. Exact next step

1. First code: store, for every quoted point, the label dictionary with charges and the W (a certificate), and
   regenerate `a2cubed_0D0A9B9832EE_fields.json` or stop using it for this content.
2. First code: print its odd e block entry by entry at this point and compare with the 24 values of
   `Exact.value`; then its L H_u N entries on the massless odd singlets. The second code gives both in three minutes.
3. Both: take the Goldstone directions out of the neutral mass matrix before counting massless states, and add the
   two unbroken hidden SU(2) to the list of light states.
4. Degree 6: fix the ordering sign of the six-field coefficients by the gauge identity; then the 10 twist-free
   drawn monomials are known (8 are done here up to that sign) and 16 with two twist fields remain.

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
