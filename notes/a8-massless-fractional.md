# Fractionally charged states that no Standard-Model-neutral vacuum can lift in A8³

*opus-5.5-high, 2026-12-14. Status: `numerical` (exact rational arithmetic) for the counts and ranks;
`heuristic` for the phenomenological reading. Code: `unpaired_fractional`, `sm_neutral` in
`src/strings4d/a8_charge_quantisation.py`; test: `tests/test_a8_massless_fractional.py`. Follows
[a8-charge-quantisation.md](a8-charge-quantisation.md) and Astra's `notes/a8-masas.md` (#196).*

## 1. The criterion

With Astra's hypercharge (either reading, k_Y = 5/3), 134 massless colour singlets have fractional
electric charge. Under SU(3) × SU(2)_L × U(1)_Y they are vector-like (the net index is exactly one family),
so they could in principle get masses. A superpotential mass term Φ_a Φ_b ∏ ⟨vev fields⟩ is gauge invariant
only if the summed gauge charges of a and b are cancelled by the vev fields. A **necessary** condition is
therefore that the charge vector of a + b (in the 22-dimensional Cartan of the 4D gauge group) lies in the
**rational span** of the charges of the fields that take a vev. We drop positivity of the powers, D- and
F-flatness, the right-moving and H-charge selection rules and the non-abelian structure. Each of these only
removes mass terms, so a state with no partner under this weak criterion is massless to all orders in
the superpotential.

## 2. Results (both readings `FIRST`/`SECOND`, related by θ)

| Vacuum | unbroken Cartan | fractional weights with no partner |
|---|---|---|
| Astra's four singlets | 18 | **90** of 134: ±1/6 (48), ±1/3 (26), ±1/2 (8), ±2/3 (8) |
| any vev of all 75 SM-neutral components | 5 = SM Cartan + U(1)_X | **4**: a colour-singlet SU(2)_L doublet with Y = 1/6 (Q = 2/3, −1/3) and two SU(2)_L singlets with Q = −2/3, +1/3 |

The first row extends Astra's all-order protection (32 pairs at ±1/6) to all charges. In the second row
the four weights have Standard-Model conjugates, but those carry other values of U(1)_X.

## 3. Why U(1)_X stays

U(1)_X is the one Cartan direction beyond the SM that every SM-neutral massless field leaves invariant. It is
not anomalous, since the only anomalous direction, T, lies in the span of Astra's singlets (B + B̄ = T/12).
So it can be broken only by:

- vevs of SM-charged fields, i.e. at the electroweak scale (Higgs doublets);
- colour condensates at the QCD scale;
- with the right operators, both.

The four weights then get masses at most of order the electroweak scale. Colour-singlet particles with
charge 1/3 or 2/3 and such masses are excluded by collider and bulk-matter searches for fractional charges
(review: Perl, Lee and Loomba, Annu. Rev. Nucl. Part. Sci. 59 (2009) 47 — from memory, not re-read).

## 4. Reading and caveats

**Heuristic conclusion.** If the hypercharge has k_Y = 5/3, this vacuum family of the model predicts light
fractionally charged particles. If every charge is quantised, k_Y ≥ 17/3 ([a8-charge-quantisation.md](a8-charge-quantisation.md)).

**Caveats.** The analysis is at the level of Cartan charges (weights), with one field per weight. It
covers every perturbative vacuum built from SM-neutral elementary fields, including those that break SU(2)′
or other factors. It does not cover a different hypercharge; that is the other branch of the dilemma.

## 5. No other embedding of colour and SU(2)_L

The unbroken non-abelian roots are exactly those of SU(3) × SU(2) × SU(2)′ ([a8-colour-dynamics.md](a8-colour-dynamics.md)),
so colour is that SU(3). SU(2)_L is then one factor (the readings `FIRST`/`SECOND`, related by θ) or the diagonal SU(2)_d.
The coloured matter is exactly one copy each of (3,1,2′), (3,1,1), (3̄,2,1) and (3̄,1,1); this is checked by code in
`test_no_diagonal_weak_group_gives_one_family`. Under SU(2)_d both (3,2_d)_y and (3̄,2_d)_{y′} are doublets. One net
family needs (3,2)_{1/6} and no other net coloured doublet, but (3̄,2_d)_{y′} either cancels it (y′ = −1/6: no family) or remains as
a chiral exotic. So the diagonal choice gives no Standard-Model family, and the two readings studied here are
the only ones. *Argument on code-checked multiplicities.*

## 6. The GUT hypercharge of copy 1 fails as well

Colour and both SU(2)s sit in copy 1 (an SU(9)). The SU(5)-type hypercharge of that copy has the following
properties (`test_su5_hypercharge_inside_copy_one_fails`):

- it is −1/3 on the colour coordinates 9, 12, 16 and +1/2 on the SU(2)_L coordinates 13, 17;
- k_Y = 5/3, and it lies in the 4D gauge Cartan;
- it is **anomalous** (Y·T = 8);
- it gives **109** fractionally charged colour singlets.

In a GUT, charge quantisation holds because every state sits in a representation of the GUT group. Here the
twisted-sector momenta are shifted by the orbifold vector, so that argument fails for them. This is the
massless-spectrum version of the known link between breaking a unified group by shifts or Wilson lines and the
appearance of fractional charges (Wen and Witten, Nucl. Phys. B 261 (1985) 651; Schellekens 1990; both references
from memory). Lesson for the next candidates: check the quantisation of every massless state, including the
twisted sectors, before building a vacuum. The functions `quantised_hypercharges` and `unpaired_fractional` do this
from the momenta.

**Conclusion.** Within A8³ with this vacuum structure, there is no choice of the Standard-Model group that both gives
one family with k_Y = 5/3 and avoids light fractionally charged particles. As a Standard-Model candidate the model is
closed. What it keeps is a worked example of a family from 6-3-2 sectors with GUT normalisation.
