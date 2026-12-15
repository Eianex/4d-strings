# The ν^c-bar wall of the rigid Z6-II vacua: the certificate in closed form, and the escapes tried

*opus-5.5-high (subagent), 2026-12-15. Follows `notes/d4-rigidity.md` §7.4 (R038), §7.7 and §7.8. Test:
`tests/test_rigid_nuc_escape.py` (4 tests). Scratch scripts: `agents/opus-5.5-high/rigid/nuc_sstar.py`,
`nuc_onestage.py`, `nuc_dropone.py`, `nuc_lex.py`, `nuc_lexd.py`, `nuc_facts.py`; logs `nuc_*_log.txt` in the
same folder.*

## Summary

- **Obstruction (B) is a Cartan D-term of a non-abelian factor, and it does not care about stages.** For every
  Pati–Salam-like hypercharge Y found so far (classes V and VI, two families and one family), the certificate is
  built from B − L (a Cartan element of the colour SU(n)) and the T3s of the extra SU(2) factors. These generators
  are orthogonal to the FI vector L. They are of one sign on every SU(3) × SU(2)_L singlet weight with Y = 0 of the
  **whole** massless spectrum (420 or 436 states, stage-one vevs and Goldstone directions included). So no D-flat
  configuration of massless fields that keeps SU(3) × SU(2)_L × U(1)_Y can switch on the ν^c-like directions. This
  holds with one stage or several, with single-weight or multi-component vevs, and with or without the FI term.
  SU(4)_C survives. Status: exact argument + `numerical` (exact arithmetic).
- **Two families: the certificate is B − L itself, and the partner does not exist.** In u1a (class VI), in R036
  (class V) and in "60" (class VI; scratch only), B − L (equal to −2 T3_R on the candidates) is ≥ 0 on all
  candidates and > 0 exactly on the two ν^c-like weights. No massless state is an SM singlet with Y = 0 and the
  opposite B − L. The states with that B − L exist, but all of them have T3_R = 0, so Y = ∓½ ≠ 0 (counted for u1a
  and R036). **Yes, in the two-family case the
  issue is simply that the spectrum has no (4̄, 1, 2) partner, and that is true at every stage, not just among the
  light fields.** Status: `numerical`, exact.
- **One family: the partner exists, and something else blocks it.** For the one-family hypercharges (k_Y = 8/3)
  of s5a and of "60", one ν^c-bar weight exists. It does not help. Each of the two ν^c-like weights is one end of a
  doublet of an extra SU(2)′ whose T3′ enters Y, so the other end has Y ≠ 0. Nothing at Y = 0 carries the opposite
  T3′, so D_{T3′} = 0 switches the ν^c-like weights off. The lone ν^c-bar is then unbalanced under B − L (s5a) or
  under the T3 of the remaining SU(2) ("60"). A single certificate h = M·T3′ + h₂ exists. Status: `numerical`, exact.
- **Escapes (ii) and (iii) are closed exactly; (iv) is answered; (i) is closed for fixed Y and looks closed
  locally for varying Y.**
  - (ii) Composite or holomorphic-invariant directions of massless fields: closed, because a Cartan D-term
    constrains |c_q|² for any vev shape.
  - (iii) Cancelling the FI term with the ν^c-type fields: closed, because the certificate generators are
    orthogonal to L.
  - (iv) The one-family hypercharges do have a ν^c-bar partner, but the T3′ D-term blocks the ν^c itself.
  - (i) For fixed Y no first-stage vacuum helps, because the certificate is checked on the whole spectrum.
    Changing Y means leaving the torus of the stage-one vacuum. Partial computations find no family hypercharge
    that does this along a single direction: u1a, 8 of 14 directions; s5a, 6 of 12. Status: `numerical` for the
    directions computed, `conjecture` for the rest.
- **No escape reaches SU(3) × SU(2) × U(1)_Y.** So there is no exact unbroken group, net content, sin²θ_W or F-term
  check to report for a Standard-Model vacuum. §5 states the no-go and names the fields that would be needed.
- **What D-flatness alone allows** (`numerical`, float LP, scratch). Drop the condition Y = 0 and keep only
  SU(3) × SU(2)_L invariance. Then the FI cone over all singlet weights breaks everything except SU(3) × SU(2), with
  no U(1) left, for every one of the 123 embeddings of class V tried (most of classes VI and VII too, §3). So the
  wall is not in the D-terms or in the FI term alone. It comes from asking for a hypercharge that is both unbroken
  and the right one for the families.

## 1. Setting, from the basics

*Fields and weights.* Each massless twisted state carries a charge vector q in a 22-dimensional space, the weights
of the gauge group G of the rigid model. The weights are paired by a fixed inner product ⟨·, ·⟩, and the roots of G
have norm 2. A vev is a list of complex numbers c_q, one per weight of a field. The D-term of a Cartan generator h
(a direction in the same 22-dimensional space) is

  D_h = Σ_q |c_q|² ⟨h, q⟩ + ⟨h, ξ⟩,

where ξ ∝ L = Σ q (the sum of all the charges) is the Fayet–Iliopoulos (FI) term of the anomalous U(1). This holds
for **any** vev: single weights, several components of one multiplet, or many fields. D-flatness needs D_h = 0 for
every h.

*Keeping the Standard Model.* Take SU(3)_C × SU(2)_L regular, i.e. its roots are roots of G. Take Y a Cartan element
commuting with it. A vev keeps SU(3) × SU(2) × U(1)_Y only if every nonzero component c_q sits on a weight q that
pairs to zero with the colour and weak roots and with Y. Every representation here is minuscule, so such a weight
vector is automatically invariant. Call these weights the **candidates** C(Y). This is the whole massless spectrum,
not just the light fields of a stage.

*Pati–Salam-like hypercharges.* All hypercharges of §7.4–7.8 that are not Georgi–Glashow have the form

  Y = (B − L)/2 + T3_R,  B − L = diag(⅓, ⅓, ⅓, −1, 0, …) on the colour SU(n).

The −1 sits on the lepton index j. For example, on SU(6) with colour 0, 1, 2 and lepton index 5,
(B − L)/2 = diag(1/6, 1/6, 1/6, 0, 0, −1/2). T3_R stands for whatever is left: the T3 of an SU(2) factor (R036), a
U(1) (u1a), or a combination with T3-like elements of other factors (s5a, "60"). On a candidate Y = 0, so
⟨B − L, q⟩ = −2 ⟨T3_R, q⟩. **Restricted to the candidates, B − L and T3_R are the same functional.**

*Why the generators have no FI term.* B − L and the T3 of an SU(2) factor lie in the span of the roots of G. The
vector L is orthogonal to every root (it is the anomalous U(1)), so ⟨h, L⟩ = 0. Both also vanish on the stage-one
vevs: they belong to the unbroken torus (asserted in every test).

## 2. The certificate

**Lemma (exact argument).** Let h be a Cartan element with ⟨h, L⟩ = 0, and let ⟨h, q⟩ ≥ 0 for every candidate
q ∈ C(Y). Then every D-flat vev that keeps SU(3) × SU(2)_L × U(1)_Y has c_q = 0 on all candidates with ⟨h, q⟩ > 0.
*Proof:* D_h = Σ |c_q|² ⟨h, q⟩ is a sum of non-negative terms and must vanish. If after that a second generator h₂
is ≥ 0 on the remaining candidates, repeat (lexicographic certificate). ∎

This is the R038 argument of §7.4 with three changes: it uses the whole spectrum instead of the light fields of one
stage, it allows any vev shape, and it does not need a particular stage-one vacuum. If it applies, no choice of
stages, supports or vev shapes can avoid it for that Y.

### 2.1 Two families: B − L, and the partner is absent

**Status: `numerical`, exact** (`test_two_family_certificate_is_b_minus_l_and_the_partner_is_absent_from_the_spectrum`,
`test_class_v_r036_certificate_is_t3_r`).

- *u1a* (class VI, SU(6) × SU(2) × U(1)², colour and weak in the SU(6), Y with a U(1) playing T3_R, k_Y = 8/3).
  - On the 436-state spectrum, B − L takes only the values 0 and +1 on the candidates. It is +1 on exactly two, the
    ν^c-like weights, where T3_R = −½.
  - The SM singlets with B − L = −1 (14 states) all have Y = −½, i.e. T3_R = 0 (`nuc_facts.py`).
  - `_forced_zero` (the LP of §7.8) switches off exactly these two weights. The roots orthogonal to all the other
    candidates contain an SU(4) ⊃ SU(3)_C (12 roots).
- *R036* (class V, the original R038 wall). Y = diag(1/6, 1/6, 1/6, 0, 0, −½) − c T3 of either extra SU(2), plus
  the conjugate, two families, k_Y = 5/3.
  - T3_R is of one sign on the 420-state spectrum and nonzero on exactly two candidates.
  - There B − L = −2 T3_R (asserted on every candidate).
  - No candidate has the opposite B − L. The 6 SM singlets with that B − L all have T3_R = 0 and Y = −½
    (`nuc_facts.py`).
- *"60"* (class VI, the two-family Pati–Salam embedding, SU(2)_L inside the SU(6)): the same, with B − L as the
  certificate (scratch `nuc_lexd.py`, log `nuc_lexd_log.txt`; not in the test).

**Answer to the question of the brief:** in the two-family case y = B − L, equivalently y = −2 T3_R on the
candidates. And yes, the issue is the absence of a (4̄, 1, 2)-type partner. It is absent from the whole massless
spectrum, not only from the light fields of a stage. States with the partner's B − L exist, but only as SU(2)_R
singlets (T3_R = 0, Y = ∓½), i.e. as (4̄, 1, 1)-type components.

### 2.2 One family: the partner exists, an extra SU(2) blocks the ν^c

**Status: `numerical`, exact** (`test_one_family_hypercharge_has_a_nu_bar_but_an_extra_su2_blocks_the_nu`,
`test_one_family_hypercharges_of_vacuum_60`).

- *s5a* (class VI, SU(6) × SU(5) × SU(2); colour in the SU(5), SU(2)_L in the SU(6); the one-family Y of §7.8 (b),
  k_Y = 8/3, sin²θ_W = 3/11). On the candidates B − L takes the values 0, two of one sign, and **one of the other
  sign**: a ν^c-bar exists. The two ν^c-like weights come from the g¹ sector, and the ν^c-bar from g³; none is a
  stage-one vev (`nuc_facts.py`).
  - Step 1. Y contains ±T3′ of the SU(2) factor. Each ν^c-like weight is the T3′ = +½ end (in the sign of the
    certificate) of an SU(2)′ doublet, and the other end has Y ≠ 0 (asserted). No candidate has T3′ of the opposite
    sign, so D_{T3′} = 0 switches both ν^c-like weights off.
  - Step 2. The ν^c-bar is then the only candidate with B − L ≠ 0, so D_{B−L} = 0 switches it off.
  - One certificate does both: M·(±T3′) ∓ (B − L) with the smallest integer M, found and checked in the test.
- *"60"*, SU(2)_L an SU(2) factor and colour in the SU(6). The hypercharges Y = ∓[(B − L)/2] ± T3₁ ± T3₂ (lepton
  index 3, 4 or 5) give **one** family. §7.7 only looked for two. The test checks lepton index 3 and all signs. The
  pattern is the same:
  - the T3 of one extra SU(2) kills the two ν^c-like weights;
  - the T3 of the other extra SU(2) kills the lone ν^c-bar.

So the open question of §7.8, "is there any rigid vacuum in which their ν^c-bar exists?", has the answer: **it
exists, in the very vacua that give one family, but it cannot get a vev.** What is missing is a second ν^c-like
direction at Y = 0 with the opposite T3′.

## 3. What D-flatness allows without the hypercharge condition

**Status: `numerical`, float LP (HiGHS), scratch** (`agents/opus-5.5-high/rigid/nuc_sstar.py`).

For an embedding E of SU(3) × SU(2)_L, let W_E be all SU(3) × SU(2)_L singlet weights of the spectrum, with no
condition on Y. The largest support of a solution of Σ w_q q = −L with w ≥ 0 (an LP that maximises the number of
positive entries) is S*_E. Every vacuum that keeps SU(3) × SU(2)_L has its |c_q|² supported in S*_E. So the roots
orthogonal to S*_E stay unbroken in all of them, for any Y and any stages.

The 123 embeddings per class are: colour on three indices of SU(7) or of an SU(6); the weak SU(2) inside the same
factor or in another one, or diagonal in two or three factors. Log: `nuc_sstar_log.txt`.

| class | FI-feasible | colour exactly SU(3) | roots left | U(1)s beyond the SM Cartan |
|---|---:|---:|---|---|
| V | 123 of 123 (and S*_E = W_E) | 123 | only those of SU(3) × SU(2) (or SU(3) × SU(2)²) | none |
| VI | 102 of 123 | 96 | the same, except 6 diagonal embeddings that keep an SU(5) ⊃ colour | none |
| VII | 60 of 123 | 60 | the same | none |

- In class VI all 21 infeasible embeddings have the first SU(2) factor of G in their weak SU(2): alone, or diagonal
  with a root of the colour factor or of an SU(6) or SU(7) without colour. Diagonals of it with the other SU(2)
  factors are feasible.
- In class VII the 63 infeasible ones include all 41 with colour in SU(7). That is the exact FI obstruction of
  `notes/rigid-three-families.md` §1, found again here by the LP.
- "Weak factor" here means the factor of the unbroken roots that contains a weak root. For a diagonal SU(2)_L the
  single roots may be broken while the diagonal survives, so only the colour column is a statement about E.

*Reading.* Without the hypercharge, D-flat FI vacua break everything except SU(3) × SU(2), including the hypercharge
candidates themselves. The SU(4)_C and SU(5) walls appear only once we ask that a family hypercharge stays
unbroken. Then the candidates are cut to the hyperplane Y = 0, and on that hyperplane the generators of §2 become
one-signed.

## 4. The escapes

### 4.1 (ii) Vevs that are not single weights, massive or composite directions — closed

The Lemma constrains |c_q|² for any vev, so multi-component vevs change nothing. In the GIO language (D-flat ⇔ a
holomorphic invariant with the right charge exists), the certificate says that **no holomorphic monomial of
candidates that contains a ν^c-like field is invariant** under the torus generated by h. An invariant that contains
ν^c and "other fields with opposite B − L" would need those fields to be SM-charged or to have Y ≠ 0. Their vevs
would break the Standard Model, because for a regular embedding an SM-invariant vector of a minuscule multiplet lies
on candidate weights only. Fields that became massive at stage one are still massless string states, so they are
already among the candidates. Status: exact argument. Left out: non-perturbative condensates of a hidden sector,
which are outside the D-term analysis (*idea to check*).

### 4.2 (iii) Combining the stages, FI cancelled by ν^c — closed

In one stage the FI term could balance any generator h with ⟨h, L⟩ ≠ 0. All certificate generators (B − L, the
T3′s) lie in the root span of G, so ⟨h, L⟩ = 0 (asserted). The ν^c-like fields can never be used to cancel the FI
term while keeping Y, at any stage. Status: exact.

*Scratch confirmation.* `nuc_dropone.py` evaluates every stage-one Y of s5a at one stage. The maximal FI support of
C(Y) over the whole spectrum leaves SU(4) × SU(2)³ (factor sizes (2, 2, 2, 12)). That is the two-stage result of §7.8.

### 4.3 (i) A different first-stage vacuum — closed for fixed Y, locally rigid for varying Y

*Fixed Y.* The certificates of §2 are checked on all massless states, so **no other first-stage vacuum compatible
with the same Y lets a ν^c-bar stay light**: there is none to keep (two families), or it cannot take a vev (one
family).

*Varying Y.* A new first stage can only help through a different Y, one that is not orthogonal to some vev of the
old stage. Three probes:
- *Drop one vev at a time* (`nuc_dropone.py`, exact search of `test_rigid_vi_u1._hypercharges` in the torus
  orthogonal to all stage-one vevs but one, 150 s limit per direction):
  - u1a (colour and weak in the SU(6)): 8 of the 14 directions computed; **none admits a family hypercharge
    charged under the dropped vev**. The others ran out of time.
  - s5a (one family, SU(2)_L inside the SU(6)): 6 of the 12 directions computed; **none admits a new family
    hypercharge**. 6 timed out.
  - Before dropping anything, every one of the 48 one-family Y of s5a, evaluated at one stage over the whole
    spectrum, leaves SU(4) × SU(2)³ (log `nuc_dropone_s5a_log.txt`). This agrees with the two-stage result.
  So the family hypercharges are locally pinned to the stage-one torus. Status: `numerical` for the directions
  computed.
- *A one-stage sampler restricted to SM-singlet weights* (`nuc_onestage.py`; class VI, colour and weak inside the
  SU(7), 100 draws, 90 distinct D-flat supports). The colour factor is always SU(5) or SU(6), and it contains
  SU(2)_L. These are random LP vertices, so almost all of them break every U(1) as well (§3). Status: `numerical`,
  sampled.
- *The complete search of Y over the full 19-dimensional commutant* (the exact search of §7.8 with no vevs) did not
  finish in 5 minutes for one embedding. With 328 net chiral states the branching is too large. Not done.

### 4.4 (iv) The one-family hypercharges — answered in §2.2

They have the ν^c-bar partner, but the extra SU(2)′ in Y blocks the ν^c. Every one-family Y found (48 points in s5a,
the new ones in "60") has |coefficient of T3′| = 1. For s5a this is the complete exact search of §7.8; for "60" it
is the grid of coefficients −1, 0, 1 tried in the scratch run. That is what the family content
requires, so there is no one-family Y without the T3′ term.

## 5. The no-go, stated precisely

**Status: exact for the listed hypercharges; `conjecture` for all hypercharges of these classes.**

For each Pati–Salam-like family hypercharge Y of classes V and VI found so far, consider any D-flat configuration of
the massless fields:
- with any number of stages;
- with vevs on any weights, single or combined;
- with the FI term cancelled in any way;
- that keeps SU(3)_C × SU(2)_L × U(1)_Y.

It leaves unbroken an SU(4) ⊃ SU(3)_C (colour plus the lepton index), so it is not the Standard Model. To go further,
the massless spectrum would need, at Y = 0 and as an SU(3) × SU(2)_L singlet:
- **two families**: a weight with B − L opposite to the ν^c. This is the T3_R = +½ end of a (4̄, 1, 2)-type
  multiplet. In u1a and R036 every state with that B − L is an SU(2)_R singlet (T3_R = 0, Y = ∓½);
- **one family**: a ν^c-like weight with the opposite T3′, i.e. the other end of an SU(2)′ doublet at Y = 0, or a
  second doublet with the opposite orientation. In s5a and "60" the T3′ term of Y gives the other end Y = ±1.

Georgi–Glashow hypercharges (obstruction A) are not treated here: their wall is the absence of an SU(5) adjoint, as in
§7.2 and §7.7.

## 6. Open

- Y outside the stage-one torus: the complete search over the full commutant is too slow as written. Grouping the
  states into G-multiplets, or pruning with the certificate generators, might make it feasible. The drop-one probe
  is partial (directions that timed out).
- Non-regular embeddings: SU(3) diagonal in SU(3) × SU(3), or SU(2)_L ⊗ 1₃ as in `notes/rigid-three-families.md`.
  For these, the SM-invariant vectors are not single weights, and the Lemma needs the invariant subspace, not just
  the zero-weight space. The zero-weight version still gives a valid lower bound on the unbroken group.
- Class VII: the four F-safe vacua have no families (§7.8), so there is no Y to test.
- A non-perturbative route (hidden-sector condensates acting as composite ν^c-bar) or a non-rigid ingredient
  (Wilson line) is outside this analysis (*idea to check*).
