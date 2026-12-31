# core-anti2: the antiparticle, derived again from zero

*Written on 31 December 2026, before opening the proof of L10 or any earlier report on it. Read so far: section 0, section 1 and the statement of L10 in core-final (head fcc843cf). A search for headings also showed the first words of a few other lines, none of them a step of that proof.*

## A. The blind proof

**Statement.** Let E be the massless strings x with a given real momentum k (k² = 0, k⁰ > 0) that take part in some joining, with turns ρ of Spin(D − 2) and charges r. Then there are massless strings with the same real momentum k, positive energy, turns ρ̄ and charges r̄, with multiplicities. D ≥ 4.

**Setting.** A, A′, B, B′ are strings of the list. Take the collision A + B′ → B + A′ and the channel in which P = p_A − p_B = p_A′ − p_B′ passes from the *left pair* (A, B) to the *right pair* (A′, B′). Write l for the momenta and indices of the left pair, r for those of the right pair. P is what the exchanged string carries from left to right. The momenta of the four outside legs may be complex; P is kept real.

1. **The pole at P = +k.** By row 2 the residue is a sum over strings of the list with positive energy: the x of momentum k, emitted on the left and absorbed on the right,
   Res(r, l) = Σₓ gₓ(r) fₓ(l), with fₓ(l) = vertex(A → B x), gₓ(r) = vertex(x B′ → A′).
   The sum is over an orthonormal basis of the x at the *real* momentum k.
2. **Nothing is lost in the product.** By definition of E the functions fₓ, x ∈ E, are linearly independent. By (R) gₓ(r) is the complex conjugate of fₓ at the conjugate momenta, so the gₓ are independent too. A sum Σ gₓ(r) fₓ(l) of independent functions times independent functions has rank exactly dim E. In particular the functions of l that appear in Res are exactly the span F of the fₓ. *No norm is computed and no sign is used: only independence.*
3. **Turn the whole collision over.** Let Λ = exp(iπK), K the boost along the flight. It lies in complex Spin, is joined to 1, sends k to −k, and commutes with Spin(D − 2), which turns only transverse directions. The collision is one function, covariant under complex Spin (rows 2, 9). So it also has a pole at the turned point, where P = −k, and the residue there is Res turned by Λ on the outside legs only. Its functions of l are Λ·F: same dimension.
4. **Read that second pole.** Row 2 holds there as well. Now −k has negative energy, so no string of the list carries P from left to right. The strings that make the pole have momentum +k and go from right to left:
   Res = Σ_y h_y(l) j_y(r), with h_y(l) = vertex(A y → B), j_y(r) = vertex(B′ → A′ y).
   Therefore Λ·F ⊂ span of the h_y. As F ≠ 0, some y exists. The pole is at the same P² = 0: same mass.
5. **Turns.** Let g ∈ Spin(D − 2) act on functions of l. Invariance of the vertices gives g·h_y = h_{gy}: y goes *in*, the function is linear in y, and the span of the h_y is a quotient of the space of the y. And g·fₓ = f_{gx}, but x comes *out*, the function is antilinear in x, so F ≅ Ē, the conjugate representation. Λ commutes with g, so Λ·F ≅ F. The group is compact, hence Ē sits inside the space of the y.
6. **Charges.** The charge of a string is the matrix T_a that multiplies the soft pole e·p/q·p of the force when it is attached to that string: a constant, the same at every momentum. Independence from the unphysical part of e says that in each joining the sum of T_a over what goes in equals that over what comes out. So T_a acts on functions of l through A and B only, with the same matrices at both poles, and step 5 repeats word by word: the y have the matrices −T_aᵀ, that is, r̄. ∎

**Handedness.** The two spinors of Spin(D − 2) are conjugate to each other when D − 2 = 2, 6, 10, ... and each to itself (up to equivalence) when D − 2 = 4, 8, ... So with ρ = one hand:
- D = 4, 8, 12, ...: the antiparticle has the opposite charge and the opposite hand;
- D = 6, 10, 14, ...: the opposite charge and the *same* hand.
- Odd D: only one spinor, no hand.

**Numbers.** With B a graviton and A = x, the vertex begins with (e·p)² times the identity: every string of our world is in E. So n(ρ, r) ≤ n(ρ̄, r̄), and applying it twice, n(ρ, r) ≤ n(ρ̄, r̄) ≤ n(ρ, r) with finite numbers (row 4): equal.

**A point of care, D = 4 with all four outside legs massless.** Then p_A = αk + v with v transverse, complex, v² = 0, and in two transverse directions these v form two lines, v ∝ (1, i) and (1, −i). If left and right use the same line, all of s, t, u vanish and the pole is not generic. Conjugate momenta always lie on opposite lines, so the pairing in step 2 uses exactly the generic points. One argues on each line apart; existence, turns and charges follow. The count needs the independent functions on *one* line, which the graviton gives: e·p is not zero on either line, for one of its two turns. For D ≥ 5, or if A is heavier than B, there is no such split.

**What is used.** Row 2 (one function, poles, factorisation on strings of the list with positive energy, covariance), row 9, row 4 (finite numbers), the soft form of row 7 only for the equality of numbers. Of row 5: a positive norm at *real* k only to have finite unitary turns; of (R) only this much: **"a string that can be emitted can also be absorbed"** (independent f implies independent g).

**The sentence on which everything rests.** Step 4 reads row 2 at a point where the exchanged momentum is real and the outside ones are not. The row says "at a generic complex pole ... particles of the list, with positive energy when the momenta are real". I read "the momenta" as those of the particle in question. If someone let the exchanged x keep its name at −k ("x with negative energy"), no antiparticle would follow; the row forbids just that.

*Part A ends here: committed before reading further.*
