# build-rule3: one rule of order three for the light Higgs, the new quarks and the masses

Status: in progress. Part by hand; no string looked at yet.

## Part by hand

W has number r (1 or 2), theta has s with 2s = r. A pair that only the superpartners weigh has numbers that sum to 0. Contents: d, u triplet pairs, Q quark doublet pairs, D doublet pairs beyond the Higgs.

(a) **Sum rule** [symbolic, `sum`]. With the nine masses allowed in W and the Higgs pair protected (its numbers sum to 0), in units of r and modulo three:
- colour: d + u + 2Q = -A
- weak: D = 1 - A, if the three lepton doublets carry the same number; -A or 2 - A if they do not
- A = 0 for a hidden SO(8), SU(3), E6 or E7 whose matter weighs in W; 1 for SU(4); 2 for SU(5) and SO(10).
Large mixing of the three neutrinos asks equal numbers. The difference of the two lines does not depend on A: **b2 - b3 of the light matter is 2 modulo three.** The usual content has 4, so an order-three rule cannot protect the Higgs of the plain supersymmetric Standard Model. It holds for every order that is a multiple of three.

(b) **Forces** [numerical, one loop, `gap`, `shop`]. b2 - b3 = 3 meets within 0.5. For 2 the best miss is 1.0 to 1.6, for 4 it is 0.7 to 1.1, for 5 about 1.9.

(c) **Both**: none of 2520 contents in nine settings, where chance would give up to 17 in one of them. It is not bad luck: both conditions look at the same number.

(d) **Proton** [symbolic, `decay`]. With equal families and Hu, Hd of number 0, the rule alone forbids u d d, Q L d, L L e, L Hu, Q Q Q L and u u d e. With Hu of number r it allows u d d and Q Q Q L; with 2r, u u d e. When families have different numbers this is lost, and a matter parity is needed: order six = three x two.

(e) **What has to go**: the nine masses directly in W.

## With the bridge and the parity (condition of build-bridge)

- **Parity** [symbolic]: three families have 12 odd triplets and 12 odd doublets, and new pairs come in twos. The part modulo two is always satisfied, so the sum rule modulo six is the one modulo three.
- **Even triplets at m** [symbolic, `bridge`]: with Hu of number 0, Q Q D and Q L D' are allowed or forbidden together. An even triplet that does the first always does the second. They must be odd.
- **Bridge**: a family field joined through a new pair at m and a neutral of number b has its number shifted by r - b. A neutral of number r shifts nothing, 0 shifts +1, 2r shifts -1. The rule becomes d + u + 2Q = k_c and D = 1 + k_l with A = 0, where k_c adds the shifts of the quarks (Q counts twice) and k_l those of the lepton doublets.
- **Shopping list** [numerical, `bridge`]: contents below 0.5 with real slopes, no octet or weak triplet. The simplest: 2 Q, 4 d, 1 D with k_c = 2, k_l = 0. That is one quark of charge -1/3 or 2/3 that takes its mass through the bridge by a neutral of number 2r, and nothing else.
