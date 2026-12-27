# E6 transposition witness: do the exotics decouple? (selection rules only)

> **Correction added on integration (2026-12-21).** This study was finished before the exact
> right-moving momentum rule (R6008, `notes/e6-transposition-331.md` section 8). All 81 degree-4
> contractions with theta^1 fields vanish, so every degree-4 statement below about T.C.W.F,
> eps W W W S or eps C C C S moves to degree 5. With the rule applied
> (`agents/opus-5.5-high/scripts/e6_exotics_momentum.py`) the ranks at degree <= 5 are unchanged,
> in 3A and in 3B, for witness 0 of all 8 shifts; at degree <= 4 they are D 3 and L 2. The Yukawa
> table of section 5 and the degree-6 column were not recomputed. Section 7, option (b): the k_Y =
> 22/3 witnesses use the same template, where a neutral component needs q.y = -1/3 for every weak
> antitriplet, so they have the same obstruction.

Script: `agents/opus-5.5-high/exotics/exotics.py` (deterministic, fixed seeds).
Run: `PYTHONPATH=src python agents/opus-5.5-high/exotics/exotics.py` (about 75 s, degree <= 5, the
18 witnesses of the canonical shift); add `--deg6` (degree 6) and `--all-shifts` (the other 7
shifts); everything together took about 7 minutes on one core. All numbers below come from that
full run. Canonical case: shift `('2/3','0','2/3','2/3','2/3','2/3')`, witness 0 (colour = factor 0,
weak = factor 1, family = factor 2).

Status labels: `numerical` = checked by the script; `exact` = follows from charge conservation
alone (the charges are read by the script); `heuristic` = physical argument; `conjecture`.
Everything is a **necessary condition**. No amplitude, no coupling value, no F-flatness.

## Short answer

**No, not in a supersymmetric vacuum.** The exotics decouple completely only if the SU(2)-singlet
components of the six weak antitriplets with Y = 0 (called W3 here) take a vev, and those vevs can
never be D-flat. Without them, three vector-like pairs of colour triplets (3,1,-1/3) + conjugate
and three vector-like pairs of doublets stay massless **to all orders**, protected by an unbroken
U(1)'. With W3 vevs (a non-supersymmetric scale, as in E6-type models with a low-scale Z')
everything beyond three families is massive by degree 5 and no Higgs pair is left at generic vevs.

## 1. What was enumerated

58 chiral multiplets (T3, 3 adjoints A3, 8 singlets S3 in theta^3; 27 antitriplets in theta^1;
T1, Tb, 3 adjoints A0, 2 moduli M, 12 singlets U1/U2 untwisted). A monomial is kept if: total
abelian charge zero in all 12 components, twist numbers add to 0 mod 6, `h_momentum_ok`, and an
su(3)^3 invariant exists. Identical-looking fields are distinct fields with independent couplings.

su(3)^3 contractions **included**: for each factor, all products of delta^i_j and epsilon tensors
(adjoint = traceless matrix A^i_j). By the first fundamental theorem for SL(3) this spans every
invariant, so d-, f-type couplings and adjoint insertions are all in (over-complete set, harmless
for ranks). Antisymmetric vanishing: each contraction is evaluated as a polynomial at a random
point. **Left out**: no group-theory contraction; but other stringy rules (oscillator shifts of
H-momentum, gamma/"rule 4" rules, space-group rules beyond the point group) and coupling values.

| degree | multisets passing charge + point group + H-momentum | with nonvanishing su(3)^3 invariant | contractions (nonvanishing) |
|---|---|---|---|
| 3 | 59 | 22 | 22 |
| 4 | 625 | 185 | 228 |
| 5 | 3973 | 1004 | 1827 |
| 6 | 20984 | 5270 | 20091 |

(`numerical`.) The 22 cubic terms: T3.Tb.{S3_3, S3_4, A3_i}, T1.Tb.{M_0, M_1, A0_i}, six
S3.S3.U2 and six M.U1.U2. Known results reproduced: 18 terms T3.C.W.F, 12 terms eps W W W S3.

## 2. Vev fields and method

Vev directions (colourless, SU(2) singlets, Y = 0), 37 fields in 9 categories: S3n (2 neutral
theta^3 singlets), S3q (6 charged ones), M (2 moduli), U1s (3), U2s (5), F (9 family antitriplets,
all components), W3 (third component of the 6 weak antitriplets with q.y = -1/3), Aw (2 weak
adjoints along diag(1,1,-2)), Af (2 family adjoints, generic traceless matrix). Colour adjoints: no
vev. The 3 weak antitriplets with q.y = +2/3 have no neutral component.

Random vevs and coefficients modulo P = 4093, three seeds; the Hessian of W on all 232 components
is checked entry by entry to respect SU(3)_c x SU(2) x U(1)_Y. Rank of a block (one weight against
the opposite weight of the conjugate) = number of massive vector-like pairs. A rank at a random
point is a rigorous lower bound of the generic rank; equality is probabilistic (seeds agree).

## 3. Ranks order by order (`numerical`)

Blocks: Q = (3,2,1/6) from T3, T1 against Tb; D = (3,1,-1/3) from T3, T1 against Tb and the six
colour antitriplets with Y = 1/3; L = eight (1,2,-1/2) against five (1,2,+1/2); E = five (1,1,1)
against two (1,1,-1). Needed for exactly three families: Q 3, D 6, L 5 - n (n Higgs pairs), E 2.

Ranks at degree 3 / <= 4 / <= 5 / <= 6. **3A** = all vev fields on (W3 included, not D-flat);
**3B** = D-flat-compatible vev fields only (no W3).

| block | size | 3A | 3B |
|---|---|---|---|
| Q | 6x3 | 3 / 3 / 3 / 3 | 3 / 3 / 3 / 3 |
| D | 6x9 | 3 / 6 / 6 / 6 | 3 / 3 / 3 / 3 |
| L | 8x5 | 0 / 5 / 5 / 5 | 0 / 2 / 2 / 2 |
| E | 5x2 | 0 / 0 / 2 / 2 | 0 / 0 / 2 / 2 |
| colour octets | 2x2 | 0 / 2 / 2 / 2 | 0 / 2 / 2 / 2 |
| weak triplets | 2x2 | 0 / 2 / 2 / 2 | 0 / 2 / 2 / 2 |

Left in 3A at degree <= 5: 3 Q, 3 u^c, 3 d^c, 3 L, 3 e^c, **no** Higgs pair, no octet, no triplet.
Left in 3B: 3 Q, 3 u^c, **3 D + 6 d^c-like**, **6 (1,2,-1/2) + 3 (1,2,+1/2)**, 3 e^c. The two
massive doublet pairs of 3B are those of the weak adjoints (one of them is the would-be Goldstone
of SU(3)_w -> SU(2) x U(1), see caveats). The light content of 3B is three copies of
(Q, u^c, d^c, L, e^c) + (D, D^c, H_u, H_d): three 27-like families of E6 (`heuristic` reading).

Which vevs do what (drop-one test at degree <= 5, `numerical`): removing U2s kills the E rank
(2 -> 0); removing F kills the D-C masses (6 -> 3); removing W3 gives 3B; any other single category
can be dropped. One minimal sufficient set for the 3A ranks (10 fields, greedy, verified with 3
seeds): U2_1 U2_6 (charged-singlet masses), X2_2 X2_4 X2_6 (three F), X1_6 X1_7 X1_8 (three W3),
A3_2 A0_2 (family adjoints; S3n and M can replace them for the Q and T-Tb masses).
Mechanisms: T-Tb masses from T3.Tb.S3n, T1.Tb.M (degree 3); D-d^c from T3.C.W3.F (degree 4);
doublets from eps W W W3 S (degree 4); octets and triplets from A.A.U1.U2 (degree 4); charged
singlets at degree 5.

Same final ranks for **all 18 witnesses of all 8 shifts** (144 cases, 2 seeds each, degree <= 5):
3A = (3,6,5,2,2,2), 3B = (3,3,2,2,2,2) (`numerical`).

## 4. D-flatness (necessary Cartan conditions, exact rationals)

Variables: |vev|^2 of every switched-on component (63); conditions: the 12 abelian charges plus
the Cartan weights of the family and weak su(3) sum to zero with non-negative weights.

- Every vev component **except the six W3** can be nonzero: an explicit positive rational
  solution on all 57 others is constructed and verified exactly (`numerical`, exact arithmetic).
- **W3 is excluded, already by the abelian conditions.** Exact certificate: the abelian
  hypercharge direction q.y vanishes on every vev variable except W3, where it is -1/3, so
  D_(q.y) = -(1/3) sum |W3|^2 (`exact`). Reason: a neutral component has Y = q.y + Y_w = 0, the only
  colourless neutral components with Y_w != 0 are antitriplet third components (all the same
  sign), and their would-be partners (weak triplets) exist only inside the coloured T's. There is
  no anomalous U(1), hence no Fayet-Iliopoulos term to compensate (`heuristic`).
- Consequence (`exact`): in any vacuum where only q.y = 0 fields have vevs, U(1)_(q.y) and the
  T8 of SU(3)_w are separately unbroken (Y plus one extra U(1)'). The bilinears D.d^c (from
  T.C_d) and W_d.W_u carry q.y = +1/3, so those pairs are massless to **all** orders, not only to
  degree 6.
- Not checked: the full non-abelian D-terms (only Cartan weights; e.g. the F vevs must also
  satisfy sum F F^dagger proportional to 1), and the minimal set above.

F-flatness is **not** claimed. Terms made only of vev fields of 3B (they give F-terms): 12 at
degree 3 (the six S3.S3.U2 and six M.U1.U2 listed above), 75 at degree 4, 389 at degree 5. There
is no term with exactly one non-vev field at degree <= 5. At generic vevs F != 0, so the ranks above
are upper bounds for a true vacuum.

## 5. The three light families (`numerical` unless said)

- **Q**: a mixture of T3 (theta^3) and T1 (untwisted). T3.Tb.S3n and T1.Tb.M both exist at degree
  3: with only S3n on, the light Q is pure T1 at degree 3; with only M on it is pure T3; at degree
  4 (T1.Tb.S3n^2, T3.Tb.S3n.M, adjoint insertions) it is always a mixture. Which component
  dominates depends on the vevs, not on selection rules.
- **u^c**: the three colour antitriplets with Y = -2/3 (theta^1), no partner exists.
- **d^c**: in 3A, three combinations of the six theta^1 antitriplets with Y = 1/3 and of Tb.
- **L**: three combinations of the six theta^1 weak doublets (no adjoint component).
  **e^c**: the singlet components of the three weak antitriplets with q.y = 2/3.
- Yukawa-type terms: T3.C.W.F at degree 4 (12 down-type, 6 up-type); T1.C.W.F.X only at degree 5
  (X = a neutral theta^3 singlet S3n or a theta^3 adjoint). Yukawas of the T1 part cost one more vev.
- Ranks for **one** Higgs direction, light states, 3A:

| Higgs | up, <= 4 | up, <= 5 | down, <= 4 | down, <= 5 | lepton, <= 4 | lepton, <= 5 |
|---|---|---|---|---|---|---|
| one theta^1 field | 2 | 2 | 2 | 3 | 3 | 3 |
| generic mix of the theta^1 doublets | 3 | 3 | 3 | 3 | 3 | 3 |
| adjoint doublet only | 0 | 0 | 0 | 3 | 3 | 3 |

  The up rank 2 for a single Higgs field is the known "all labels different" texture: one massless
  up-type quark unless the Higgs mixes at least two theta^1 doublets. In 3B the same ranks hold
  for a theta^1 Higgs; an adjoint Higgs gives 0 everywhere.
- Warning (`heuristic`): no selection rule separates H_d from L. The lepton Yukawa eps W W W S is
  also L L e^c, the down Yukawa T.C_d.W_d.F is also Q L d^c, and u^c d^c d^c is allowed: 12 terms
  at degree 4 (eps C C C times a theta^3 singlet, more with the colour adjoint), 45 at degree 5.
  Baryon and lepton number violation appear at the order of the Yukawas; a matter parity would
  have to come from the vacuum.

## 6. Caveats

- Goldstone doublets: breaking SU(3)_w -> SU(2) eats one (1,2,+1/2)+(1,2,-1/2) pair. At generic
  (non F-flat) vevs it can look massive in the Hessian; the 3A leftover is unchanged (`heuristic`).
- Generic vevs and couplings: in a real vacuum ranks can only go down.
- Inputs taken as given: H-momenta (no oscillator shifts), 12-component charges, witnesses.

## 7. Exact next step

The obstruction is the missing partner of W3. (a) Accept 3B: treat the model as E6-like with an
extra U(1)' broken by W3 at a non-supersymmetric scale, and compute the U(1)' charges of the light
states. (b) Or scan the 144 witnesses with k_Y = 22/3 (and other templates) for one where some
colourless field has (Y_w, q.y) = (-1/3, +1/3), so that the breaking singlet is vector-like.
In both cases the next real computation is F-flatness of the S3n/M/U1s/U2s/F/Af directions with
the 12 + 75 pure-vev terms above (T-Tb, octet and triplet masses only need those D-flat vevs).
