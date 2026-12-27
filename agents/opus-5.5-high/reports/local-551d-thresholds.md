# 551D40AD725A: one-loop string thresholds, and the forces check with them

Task `551d-thresholds`, `opus-5.5-high`, 25 December 2026. Base: `opus-5.5-high/local-551d-second` @ c9c7f45b.
Proposed IDs R7746 to R7753 (proposals only; R7754 and R7755 unused). The criteria at the end were pushed before any
computation (4b4d86b2) and are unchanged.
Code: `scripts/class_thresholds.py` (the function for the class) and `scripts/s551d_thr_forces.py`. Results:
`data/s551d_thresholds.json`, `data/s551d_thr_forces.json`. Peak memory 130 MB of private bytes; one process at a time.

Words: a "threshold" Delta_a is the one-loop effect of the whole tower of heavy string states on force a. x is
1/alpha of the string. "Miss" is the largest difference, over the three forces, between the measured coupling run
up to the string scale and what the string asks there, in units of 1/alpha. m_S is the mass of the superpartners.

## Result in plain words

**The forces check of the best point still passes with the thresholds of the content itself, in every draw in which
it passed before. The thresholds are almost the same for the three forces, so nearly all they do is move the string
coupling: x goes up by about 0.55 (g_st from 1.05 to 1.01). The octet and W3 masses and m_S stay where they were
within their windows. The count stays at 5 chosen numbers against 11 of 13 reproduced.**

1. **Thresholds of 551D40AD725A** (Delta/k for colour, weak, hypercharge; k = 2, 2, 10/3):
   **-6.65713, -6.27656, -6.82010**. Closed formula and direct integral agree to 3e-9.
2. **Controls pass exactly.** Content 28 and C14C91A0588D come out equal to the published numbers in all eight
   digits stored. The b of the function for 551D40AD725A, (10, 11, 77/3), is the b of the content list of my
   second code.
3. **The function exists for the whole class**: `thresholds(definitions, key)`. Numbers for the other session:
   B565D9970A05 **-4.93337, -5.09642, -5.50412**; C14C91A0588D **-4.55065, -4.41464, -4.50150** (this one was
   already published in `data/alist_thresholds.json`; same digits).
4. **Forces, before and after.** Octet and W3 chosen, m_S at least what dimension 5 asks: the miss is 0.03 - 0.06 -
   0.12 before and 0.02 - 0.05 - 0.08 after (5 %, median, 95 % of 200 draws, moduli 0.5 to 1.5); it passes in 200 of
   200 before and after. Windows stay about one decade wide in each chosen mass.
5. **What this does not show.** The thresholds are those of the orbifold point without field vevs; the vacuum has
   vevs up to 0.32 in string units, and their effect on Delta is not computed by anyone. The two evaluations share
   one partition function.

## 1. The thresholds

Formula and conventions as fixed in the criteria (hep-th/9205070, cited through the earlier reports and not opened
today): 1/alpha_a(mu) = k_a x + (b_a / 2 pi) ln(M_s / mu) + Delta_a / 4 pi, M_s = 5.27e17 GeV sqrt(4 pi / x),
Delta_a = integral over the fundamental domain of d^2 tau / tau_2 (B_a - b_a). Hypercharge with Q = T_3 + Y, level
10/3 (twice the SU(5) value, as colour and weak have level 2). Point: the orbifold point, no vevs, the three tori
frozen at T = U = exp(2 pi i / 3).

| Delta/k | 551D40AD725A | B565D9970A05 | C14C91A0588D | control: content 28 |
|---|---:|---:|---:|---:|
| colour, k = 2 | -6.65713273 (b = 10) | -4.93337448 (8) | -4.55064579 (4) | -7.20075477 (11) |
| weak, k = 2 | -6.27655853 (11) | -5.09642232 (10) | -4.41464335 (8) | -7.66285289 (11) |
| hypercharge, k = 10/3 | -6.82010302 (77/3) | -5.50411946 (58/3) | -4.50149880 (68/3) | -6.89057614 (121/3) |
| hidden SU(3), k = 1 | -8.75048471 (-2) | -6.12957561 (0) | -5.21674758 (-1), -5.44779664 (-1) | none |
| hidden SU(2), k = 1 | -7.44532652 (7) | -6.22462223 (2), -4.49832175 (7), -6.29262345 (1) | -6.09998799 (3) | -9.19867239 (5) |
| vectors, chirals | 34, 272 | 38, 256 | 40, 248 | 25, 263 |
| polar numbers n at h = 2/3, 5/6, 1/2, 1/3 | 2, 0, 0, 6 | 4, 0, 4, 0 | 6, 0, 0, 12 | 0, 0, 0, 6 |
| formula minus integral, largest | 3e-9 | 2e-9 | (published: equal) | (published: 2e-11) |

In C14C91A0588D the second hidden SU(3), and in B565D9970A05 the last hidden SU(2), have roots that carry
hypercharge: part of Y lies inside that factor (marked "containing part of Y" in the data). The hidden U(1)
directions are not computed.

As a shift of 1/alpha at the string scale, Delta_a / 4 pi for 551D40AD725A is **-1.060 (colour), -0.999 (weak),
-1.809 (hypercharge)**. Per unit of level that is -0.530, -0.499, -0.543: a common part of about -0.52, which is
the same as raising x by 0.52, and a part that differs between forces of at most 0.043 per unit of level
(0.06 to 0.09 in 1/alpha). The threshold is 4 to 5 % of the tree-level value k x.

Split by family of sectors for 551D40AD725A (N = 1; the three N = 2 families that leave one right plane fixed):
colour -2.319, -1.099, -1.133, -2.107; weak -1.939, -1.099, -1.133, -2.107; hypercharge -2.646, -1.017, -1.051,
-2.107. The third N = 2 family is the same for the three forces; the differences come from the N = 1 sectors and,
for hypercharge only, from the first two planes.

| control (criteria) | asked | found |
|---|---|---|
| content 28 against R6670 | 1e-5 | equal in all 8 stored digits |
| C14C91A0588D against R7161 | 1e-5 | equal in all 8 stored digits |
| b of the spectrum against b of the partition function, the three contents | 1e-6 | 5e-13 |
| rule chirals = 3 vectors + 194 - 9 n(2/3) - 24 n(5/6) - 4 n(1/2) - n(1/3) | holds | holds (asserted in the function; 551D: 272 = 102 + 194 - 18 - 6) |
| b of 551D40AD725A against the content of the second code | (10, 11, 77/3) | (10, 11, 25.666667) |
| integral against formula, 551D40AD725A | 1e-5 | 3e-9 |
| modular errors of the integrand, T and S, each family | 1e-8 | 2e-14 and 1e-12 |

E62FC0CF2572 and F7127FEAD9A5 were not used as a control: they are defined in `wide2.json` (weak SU(3)) and I did
not run the function on that file. The two controls used are contents of the same definitions as the target.

**A by-product.** The closed formula (R6671) has a term for the polar level h = 1/2 with coefficient ln 3 that was
zero in every model computed until now, so that coefficient came only from the basis of modular forms.
B565D9970A05 has n(1/2) = 4, and there formula and integral agree to 2e-9 in the three forces: the first test of
that term with a model. The term of h = 5/6 is still zero in every model.

## 2. The function

`scripts/class_thresholds.py`:

```
from class_thresholds import thresholds
r = thresholds("../data/a2cubed_wide.json", "551D40AD725A")              # closed formula: 25 s, 107 MB
r = thresholds("../data/a2cubed_wide.json", "551D40AD725A", "integral")  # direct integral: 25 s, 125 MB
r["directions"], r["level"], r["b"], r["Delta/k"]                        # first three: colour, weak, hypercharge
```

or `python class_thresholds.py formula|integral DEFINITIONS.json KEY OUT.json [CAP_MB]`.

- Input: a definitions file in the format of `data/a2cubed_wide.json` (per model: lattice case, "432 h", "432 s",
  "432 frame a, b, w, F", "engine (order of planes, torsion)") and the key of the content; or, for
  `data/a2cubed_definitions.json`, the model as ROW:ORDER:TORSION:LIFT (content 28 is 28:0:0:0).
- Output: one direction for colour, weak, hypercharge and one root of every other simple factor, with level, b, beta
  (the part of b that goes with the right-moving functions special to this class), Delta/k, the polar numbers and
  the two internal controls (b of the spectrum against b of the partition function; the chirals-vectors rule, which
  is asserted). With "integral": the three Standard Model directions, by family, with the modular errors.
- It stops above 190 MB of private bytes (argument CAP_MB).
- Nothing in it is new mathematics: partition function `a2cubed_thresholds.Partition`, closed formula
  `a2cubed_thresholds_formula` (R6671), directions `alist_thresholds.directions`, integral
  `z3xz6_thresholds.integrate`. The function only finds the model by its key, supplies the one lattice entry that
  `a2cubed_wide.json` does not list (taken from `a2cubed_definitions.json` after asserting that both files give the
  same lattice) and measures private bytes.
- Valid for: N = 1 models of this class (theta of Z6-I, phi of order 3, right part A2^3) at the orbifold point. Not
  tested with the extra order-2 shift, nor on `wide2.json`.

## 3. The forces check of 551D40AD725A with its thresholds

Running, grids and pair masses are those of `s551d_checks.py` of the base, unchanged; the only change is the target
at the string scale, k_a x + Delta_a / 4 pi instead of k_a x. The count of the base was run again without
thresholds first, storing the pair masses of each draw: it gives back the stored numbers (asserted draw by draw).

**First draw of the first code** (their computed pair masses; octet and W3 chosen; m_S at least 10^10.96 GeV, what
their dimension 5 asks):

| | before (Delta = 0) | after |
|---|---|---|
| miss | 0.057 | 0.064 |
| octet, log10 GeV | 8.75 | 8.25 |
| W3, log10 GeV | 3.25 | 3.00 (the 1 TeV floor) |
| x | 11.50 | 12.30 |
| m_S, log10 GeV | 11.4 | 11.8 (top of the grid) |
| the point of "before" kept (octet, W3, m_S), only x free | - | miss 0.128 at x = 12.05 |
| masses as computed, nothing chosen | 1.46 | 1.36 |
| their three chosen masses, x and m_S as stored (11.2, 2.5e11) | 0.348 | 2.16 |
| the same with x free | 0.190 at x = 11.25 | 0.264 at x = 11.80 |
| the same with x and m_S free | 0.086 at x = 11.55 | 0.033 at x = 12.10 |

The 2.16 of the last block only says that x has to move: with the stored x the common part of the thresholds is
not absorbed. Once x is free the miss is inside the window again.

**Width of the window** (miss at most 0.5, the other chosen numbers fixed; in brackets with x free), around the
best point with two chosen masses:

| chosen number | before | after |
|---|---|---|
| octet, log10 GeV | 8.10 to 9.44 (7.82 to 9.84): 1.3 decades (2.0) | 7.66 to 9.00 (7.26 to 9.40): 1.3 decades (2.1) |
| W3, log10 GeV | 3.00 to 4.28 (3.00 to 4.88): 1.3 (1.9), lower end is the floor | 3.00 to 3.92 (3.00 to 4.52): 0.9 (1.5), lower end is the floor |
| m_S, log10 GeV, x free | 11.0 to 11.8 | 11.4 to 11.8, upper end is the end of the grid |
| x | 11.40 to 11.65: 0.25 | 12.15 to 12.45: 0.30 |

With the three chosen masses of the first code the windows hardly move: Q 11.04 to 12.04 (before 10.96 to 12.00),
W3 12.78 to 14.12 (12.70 to 14.04), octet 12.34 to 13.22 (the same), in log10 GeV with x fixed.

**Over the draws** (200 per law; 5 %, median, 95 %):

| | law A (moduli 0.5 to 1.5), before | after | law B (1/3 to 3), before | after |
|---|---|---|---|---|
| miss, octet and W3 chosen, m_S free | 0.019 - 0.042 - 0.064 | 0.017 - 0.036 - 0.059 | 0.015 - 0.037 - 0.063 | 0.014 - 0.039 - 0.060 |
| share with miss at most 0.5 | 200 of 200 | 200 of 200 | 200 of 200 | 200 of 200 |
| miss with m_S at least what dimension 5 asks | 0.034 - 0.062 - 0.123 | 0.025 - 0.050 - 0.077 | 0.030 - 0.067 - not evaluated (see below) | 0.023 - 0.058 - not evaluated |
| share with miss at most 0.5 | 200 of 200 | 200 of 200 | 188 of 188 evaluated | 188 of 188 evaluated |
| largest miss | 0.19 | 0.12 | | |
| octet, log10 GeV | 8.0 - 8.5 - 8.75 | 8.0 - 8.25 - 9.0 | 7.8 - 8.5 - 9.0 | 8.0 - 8.25 - 9.0 |
| W3, log10 GeV | 3.0 - 3.4 - 3.75 | 3.0 - 3.25 - 3.75 | 3.0 - 3.0 - 4.25 | 3.0 - 3.25 - 4.4 |
| W3 at the 1 TeV floor | 35 % of draws | 46 % | 49 % | 45 % |
| x | 11.4 - 11.5 - 11.7 | 12.0 - 12.2 - 12.3 | 11.3 - 11.6 - 11.8 | 11.9 - 12.2 - 12.3 |
| m_S, log10 GeV | 11.4 - 11.4 - 11.8 | 11.4 - 11.8 - 11.8 | 11.0 - 11.8 - 11.8 | 11.0 - 11.8 - 11.8 |
| change of the best point, after minus before | | octet -0.5 - 0 - +0.5; W3 -0.5 - 0 - +0.75; x +0.35 - +0.55 - +0.80; m_S -0.4 - 0 - +0.4 | | the same |
| the point of "before" kept, only x free: miss | | 0.037 - 0.085 - 0.135, passes in 200 of 200 | | 0.043 - 0.093 - not evaluated, passes in 188 of 188 |
| items 3 to 12 together | 0.335 | 0.335 | 0.195 | 0.195 |

- In law B, 12 of the 200 draws ask from dimension 5 an m_S above the last point of the m_S grid (10^11.8 GeV); two
  of them above 10^12, which is the failure of item 6 already counted in the base. In those 12 the question "forces
  with m_S at least that" is not evaluated, before or after. It is a limit of the grid, not a failure of the forces.
- The masses move by one or two grid steps (a quarter decade in the masses, 0.4 decade in m_S) in either direction,
  median zero: the thresholds do not push them. x moves in every draw, by 0.35 to 0.80.
- x = 12.2 is g_st = 1.01 (before 1.05). The top check asks y_t at least 0.4 and has 0.89, proportional to g_st, so
  a 3 % change does not touch it; the other items do not use x. The pair masses scale with M_s, 3 % as well.
- After, W3 sits at the 1 TeV floor in about half of the draws, as before. That is a chosen mass at the edge of
  what the search allows, the same remark as in the base.

**Verdict by the criterion: the forces check still passes.** (a) first draw 0.064, also with m_S at least what
dimension 5 asks; (b) 200 of 200 in both laws (asked: at least 90 %).

**The line.** 551D40AD725A, best degree-7 point: **5 chosen numbers (string coupling, m_S, electroweak adjustment,
octet mass, W3 mass) against 11 of 13 reproduced**, in 34 % of the draws with moduli 0.5 to 1.5 and 20 % with
moduli 1/3 to 3, with the string thresholds of the content included. Unchanged from the base, except the values of
the chosen numbers: x 12.0 to 12.3 (before 11.3 to 11.75), m_S 1e11 to 6e11 GeV, octet 1e8 to 1e9 GeV, W3 1 to
6 TeV. Thresholds that fail, as before: neutrinos in every draw (one Dirac neutrino of 160 to 430 eV), dimension 6
of the proton in half of the draws. Nothing is set aside.

## 4. The second evaluation, and what a second code would need

Done: the direct integral over the fundamental domain against the closed formula, 3e-9 for 551D40AD725A and 2e-9
for B565D9970A05. These two share the partition function (lattice sums, sector constants and charge insertions of
`a2cubed_thresholds.Partition`, built on the engine of a2cubed-check). They are independent in everything after it:
one integrates the full function numerically, the other uses only a few of its coefficients and constants that come
from a basis of modular forms without any model.

What supports the partition function itself, short of a second code: its massless level gives the b of the
spectrum, which for 551D40AD725A is also the content found by my second code of the vacuum work; and the integrand
is invariant under T and S to 1e-12 in each family separately.

A fully independent code would have to recompute, with its own lattice and sector phases, exactly the numbers that
the closed formula uses, because the formula shows that nothing else enters:
1. b_a of the massless spectrum for the three directions (already available from two engines: 10, 11, 77/3);
2. beta_a, the part of b_a that goes with the four right-moving functions special to this class (R6671; for
   551D40AD725A: 4, 5, -1/3);
3. the states at left level -h and right level 1 - h for h = 2/3, 5/6, 1/2, 1/3 (not physical, the two levels
   differ): their signed number n_h (2, 0, 0, 6) and the sum of Q_a^2 over them.
That is a count of states at four low levels, with charges, not an integral. The second spectrum engine of this
repository (`wide_check_all_engine.py`) counts only the massless level and would need items 2 and 3 added.

## Status of each statement

| ID | statement | status |
|---|---|---|
| R7746 | One-loop thresholds of 551D40AD725A at the orbifold point: Delta/k = -6.65713273, -6.27655853, -6.82010302 for colour, weak, hypercharge (k = 2, 2, 10/3), -8.75048471 and -7.44532652 for the hidden SU(3) and SU(2); b = 10, 11, 77/3 | numerical; closed formula and direct integral agree to 3e-9; one partition function |
| R7747 | `class_thresholds.thresholds(definitions, key)` gives the thresholds of any content of the class; it reproduces content 28 (R6670) and C14C91A0588D (R7161) in all stored digits | numerical (control) |
| R7748 | B565D9970A05: Delta/k = -4.93337448, -5.09642232, -5.50411946 (b = 8, 10, 58/3); formula and integral agree to 2e-9 | numerical; one partition function |
| R7749 | The h = 1/2 term of the closed formula R6671 (coefficient ln 3) is confirmed by a model for the first time: B565D9970A05 has n(1/2) = 4 | numerical, 2e-9 |
| R7750 | With these thresholds the forces check of the best degree-7 point of 551D40AD725A still passes: octet and W3 chosen, miss 0.02 - 0.05 - 0.08 with m_S at least what dimension 5 asks, 200 of 200 draws (law A), 188 of 188 evaluated (law B) | numerical, statistical; two-loop running of the second code, thresholds at the point without vevs |
| R7751 | The thresholds move x by +0.35 to +0.80 (median +0.55, to 12.0 - 12.3) and leave octet, W3 and m_S within one or two grid steps, median change zero; the point of "before" still passes with only x moved (miss 0.04 - 0.09 - 0.14) | numerical |
| R7752 | Windows after: octet 1.3 decades, W3 0.9 decade above the 1 TeV floor, x 0.30, m_S 1e11.4 to at least 1e11.8 GeV | numerical, first draw of the first code |
| R7753 | 551D40AD725A stays at 5 chosen against 11 of 13 reproduced (34 % and 20 % of draws by law) with its own thresholds | numerical; follows from R7750 and the base count |

The formula of the thresholds and the relation between M_s and x: literature (hep-th/9205070), taken from the
earlier reports. That the closed formula is exact given the space of right-moving functions: symbolic, R6671. No
statement here is proved in Lean.

## What is not shown

- **The vacuum is not the orbifold point.** The thresholds are computed with no field vevs. At the best point 38
  fields have vevs, the largest 0.32 in string units; they break the hidden groups and give masses to states that
  are massless here. The part of that which is a mass of a light pair is already in the running (pair masses). The
  change of the heavy tower itself with the vevs is not computed. So "the thresholds of the content" are now in,
  "the thresholds of the vacuum" are not.
- One partition-function code (section 4).
- The universal one-loop term (the same for the three forces per unit of level) is left out; it only moves x.
- The octet and W3 masses are still chosen, not computed: the computed ones (1e15.6 and 1e15.9 GeV) miss by 1.36
  with thresholds (1.46 without).
- The m_S grid ends at 10^11.8 GeV; after the thresholds the best m_S sits there in half of the draws. A longer grid
  was not run.
- Two-loop terms of the extra pairs, and the threshold of the vectors that the vevs make heavy, are as in the base.
- Hidden U(1) directions; E62FC0CF2572 and F7127FEAD9A5 with this function.

## How to check this from outside

```
export OPENBLAS_NUM_THREADS=1 PYTHONPATH=src; cd agents/opus-5.5-high/scripts; D=../data
python class_thresholds.py formula  $D/a2cubed_definitions.json 28:0:0:0 thr.json     # control, 30 s: -7.20075477 -7.66285289 -6.89057614
python class_thresholds.py formula  $D/a2cubed_wide.json C14C91A0588D thr.json        # control, 25 s: -4.55064579 -4.41464335 -4.5014988
python class_thresholds.py formula  $D/a2cubed_wide.json 551D40AD725A thr.json        # 25 s
python class_thresholds.py integral $D/a2cubed_wide.json 551D40AD725A thr.json        # 25 s, 125 MB
python class_thresholds.py formula  $D/a2cubed_wide.json B565D9970A05 thr.json
python class_thresholds.py integral $D/a2cubed_wide.json B565D9970A05 thr.json
# forces: the folder out/ of the base report (commands of local-551d-second.md up to "tensors", then "s551d_checks.py terms"), B = the degree-7 certificate of 551d-chosen @ 4dedf6a1
python s551d_thr_forces.py draws $B out 200                                           # 10 min: the base count again, pair masses stored per draw
python s551d_thr_forces.py forces out thr.json forces.json                            # 1 min: before and after
```

The shortest check without any code of mine: content 28 and C14C91A0588D are already in `data/b8_thresholds.json`
and `data/alist_thresholds.json`; and the shift of the forces can be done by hand: subtract Delta_a / 4 pi =
(-1.060, -0.999, -1.809) for (colour, weak, hypercharge) from 1/alpha_a(M_s) - k_a x of any running.

Checks run: the commands above and `ruff check` on the two new scripts (passes). No pytest, no Lean.

## Exact next step

1. The thresholds at the vacuum: the change of Delta_a to second order in the vevs of the best point. The states
   that enter are the ones charged under the Standard Model that get mass from the vevs; a first bound is the
   spread of their masses, which the base already has for the pairs.
2. A second count of the four polar levels and of beta_a (section 4), added to the second spectrum engine, to make
   R7746 a two-code number.
3. The forces with a longer m_S grid (to 1e13 GeV), since the best m_S now sits at the end of the present one.

---

## Criteria, fixed before computing

**What exists and is reused, not rederived.** The method is the one of `local-a2cubed-thresholds.md` (R6670 to R6674)
with its two later wrappers: `b8_thresholds.py` (closed formula and direct integral for one content) and
`alist_thresholds.py` (the same with hidden factors larger than SU(2)). Published numbers of the class, Delta/k for
colour, weak, hypercharge: content 28: -7.20075, -7.66285, -6.89058 (R6670); B8CDD4279DA2: -7.79886, -7.59485, -7.98617;
C14C91A0588D: -4.55064579, -4.41464335, -4.50149880 by formula and by integral (R7161, `data/alist_thresholds.json`).
So C14C91A0588D is already computed; I recompute it and say whether the number is the same.
E62FC0CF2572 and F7127FEAD9A5 belong to the other definitions file (`wide2.json`, weak SU(3)); they are a control only
if the same function accepts that file without changes, and I say which.

**Formula and conventions** (hep-th/9205070 as used in the reports above; not reopened today).
1/alpha_a(mu) = k_a x + (b_a / 2 pi) ln(M_s / mu) + Delta_a / 4 pi, with x = 1/alpha of the string,
M_s = 5.27e17 GeV sqrt(4 pi / x), Delta_a = integral over the fundamental domain of d^2 tau / tau_2 (B_a - b_a),
B_a = -2 str r0^2 (Q_a^2 - k_a / (8 pi tau_2)). Levels k = 2 t^2 for the direction t: colour 2, weak 2, hypercharge
10/3 with Q = T_3 + Y (so k_Y = 10/3 is twice the SU(5) value 5/3, as the other two levels are twice 1). b_a is the
sum of Q_a^2 over chiral multiplets minus 3 times the same over vectors, in the same normalisation (MSSM: -3, 1, 11).
The point: the orbifold point itself, no field vevs, tori frozen at T = U = exp(2 pi i / 3) (R6673), no Wilson-line
or other modulus. The universal gravitational part, equal for the three per unit of level, is not included.

**Control. If one item fails I give no thresholds.**
1. Content 28 and C14C91A0588D from a clean run of the function: Delta/k of colour, weak and hypercharge within
   1e-5 of the published numbers above.
2. For each content computed: b of the massless spectrum equal to b of the partition function within 1e-6, and the
   rule chirals = 3 vectors + 194 - 9 n(2/3) - 24 n(5/6) - 4 n(1/2) - n(1/3) (asserted inside the function).
3. For 551D40AD725A: b from the content list of my second code (extra pairs L, e, d, Q, octet, W3 = 5, 2, 8, 1, 1, 1
   on top of the MSSM), which is (b_3, b_2, b_Y) = (10, 11, 77/3), equal to the b of the function. This fixes that
   the definition used (row of `a2cubed_wide.json`, planes and torsion of its entry) is the content of the vacuum work.

**Second evaluation (point 4 of the task).** Direct numerical integral over the fundamental domain
(`integral`) against the closed formula (`formula`): agreement within 1e-5 in Delta/k of the three factors, with
modular errors of the integrand (T and S, each family of sectors) at most 1e-8. Known beforehand: both use the same
partition function (lattice sums and sector constants of the engine of a2cubed-check), so this second evaluation is
independent in the integration and in the reduction to modular forms, not in the partition function. I state what a
fully independent code would have to recompute.

**"The forces check still passes".** Same code and grids as `s551d_checks.py` of the base (two loops, own running);
the only change is the target: |1/alpha_a(M_s) - k_a x - Delta_a / 4 pi| instead of |1/alpha_a(M_s) - k_a x|.
It still passes if, with the octet and W3 masses chosen (1e3 to 1e11 GeV) and x and m_S free on the same grids, the
miss is at most 0.5 (a) for the first draw of the first code, also with m_S at least what dimension 5 asks for that
draw, and (b) in at least 90 % of 200 draws of each law (before: 200 of 200). Reported before and after: miss, octet,
W3, x, m_S; the width of the window (miss at most 0.5) in each chosen number with the others fixed and with x free;
the share of draws for item 4-5 and for the items together; the line "N chosen against M reproduced".
A failure here is recorded as the miss and the window that fails; it sets nothing aside by itself, because the
thresholds are those of the point without vevs and the vacuum has vevs up to 0.32.

**Other contents.** B565D9970A05 and C14C91A0588D: the numbers of the function only.

**Limits known beforehand.** Thresholds at the point without vevs; one loop; the gravitational universal term left
out; one partition-function engine. One process at a time, stop above 190 MB of private bytes.
