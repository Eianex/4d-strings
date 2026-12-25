# 551D40AD725A: one-loop string thresholds, and the forces check with them

Task `551d-thresholds`, `opus-5.5-high`, 25 December 2026. Base: `opus-5.5-high/local-551d-second` @ c9c7f45b.
Proposed IDs R7746 to R7755 (proposals only). In progress: this file holds, for now, only the criteria.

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
