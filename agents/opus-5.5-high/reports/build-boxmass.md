# build-boxmass: masses in the strings where the families are the planes

## A. By hand, written before looking at any string

Fields. The even boxes of the turn h (planes 1/6, 1/6, 2/6) are the string of h² (three equal turns of 1/3, superpartners), of which h³ keeps either the boson or the fermion. In that parent there are only two kinds of left-handed field: **U** (box 0, a three-vector in the planes: fermion (1/2, -1/2, -1/2) and its turns, scalar (1, 0, 0)) and **T** (box 4, fermion (-1/6)³, scalar (1/3)³). Box 2 holds no left-handed field of its own: its scalars are the conjugates of those of box 4. So "one neutral of box 2" is conj(N_T), the other hand.

**A1. Tree level [heuristic].** Products at tree level are holomorphic, and two counts close: number of T = 0 mod 3 (boxes), number of U = 0 mod 3 (turn of the right side alone). Q, u, e are U; d, L are T.
- Q u H_u with H_u a U: three U, closes at first order.
- Q d H_d cannot be first order, and **one** neutral of box 2 does not close it. Least: H_d a U: Q H_d N_U · d N_T N_T, size x y²; H_d a T: Q N_U N_U · d H_d N_T, size x² y.
- e L H_d: word by word the same. So the operation ties bottom and tau to the same order, but that order is x y² or x² y, not y.

**A2. One loop [heuristic].** Without superpartners in the odd boxes, products of both hands appear with 0.0023 times the states. Q d conj(H_u) conj(N_T) closes: U: 1 - 1, T: 1 - 1. This is the box sum of the brief, with a loop in front: 0.0023 n y. But U is a three-vector, and a U and a conj(U) alone close only in the **same plane**: H_u is in plane 3, so only Q3 gets it, and likewise e3.

**A3. Family symmetry [symbolic once checked].** Turning the right side alone by any turn that respects its lattice E6 and commutes with h is a symmetry to all orders of the loop expansion. I expect 72 of them: 3 (the turn h² itself) times the 24 of the smallest complex reflection group of two planes, which contains the eight of the quaternions. Planes 1 and 2 are one **doublet that cannot be split**; plane 3 is alone. The three fixed places of box 4 must part into 2 + 1.
- Q_a u_b H_3 (a, b = 1, 2): only the antisymmetric product: top = charm **exactly** while no doublet is on. With a neutral doublet N of planes 1, 2 on, the two differ by a relative |x|², never by a power.
- Q3 u3 H_3 does not transform as a product must: it needs at least N_a N'_b antisymmetric and a third U: x³ at tree level.

**A4. Twins.** Q1 and Q2 have the same charges and are one doublet. An extra pair of Q or u takes weight from one of them only if the pair's coupling contains a neutral doublet that is on, and only if such pairs exist. Without Q or u pairs the charm cannot fall: a second operation is the way.

**A5. Mixing.** At tree level with H_d in plane 3: Q_a N_b antisymmetric: one of the twins gets the bottom: good. At one loop: Q3, the family **without** up mass at first order: the bottom is then partner of the up quark. The two routes ask for opposite things; the data (V_tb = 1) need x y² > 0.0023 n y.

**A6. Light Higgs.** Where D = F = 0, H_u and conj(H_d) do not mix at tree level. So x y² is further multiplied by the amount of H_d in the light Higgs, made by the loop.

**A7. Neutrinos.** L is T, H_u is U: L H_u nu N...: x y² with nu a U, x² y with nu a T; the same order as the bottom. With 0.0143 × 0.39 = 0.0056 and m = 0.05 eV: M_N = (0.0056 × 174 GeV)² / 0.05 eV = 2·10¹⁰ GeV.

**What would prove this wrong:** a left-handed field in box 2; fewer or more than 72 turns; states of box 4 that do not come as 2 + 1; a product Q d H_d closed by charges with fewer than three T or three U; Q1 or Q2 in the loop product with conj(H_u).
