# core-review32: referee notes, cold read

*Line opus-5.5-high (Opus 5.6), 31 December 2026. Text judged: core-final @ **4f1c4a22** (d4d6117f was read first; unchanged parts carry over). Written before opening any other report of the line, #857 or #130. By hand. Opened outside: the source of [1403.4742](https://arxiv.org/abs/1403.4742) (hypotheses 1 to 6, step 1). core_final_bgg.py was read, not run.*

**FATAL AS WRITTEN, FOR "4" ONLY: 4.3, step 5 kills the tree term α₀ B tr C³ with k₃α₀ = 0. That works for the one B with k₃ ≠ 0. For every other two-index field B^ν, k₃ = k₂ = 0, so α₀^ν B^ν tr C³ is gauge invariant and allowed; a one-loop rule δ₁B^ν ∝ tr(ε dW) then pays N tr C³ tr W² and leaves tr C³ tr C² alone. As 4f1c4a22 stands the answer is "4 or 8".** A closing line is proposed in 4.3 below; with it the answer is "4", under (A0) and (U). Theorems 1 and 2 (24 or 12; 26 and 10) have no fatal gap that I found.

## 1. Lemma by lemma

F = follows. F+ = follows with a missing line, given here. N = does not follow as written.

| Step | Verdict | Line missing or exact gap |
|---|---|---|
| Section 0, "already contained" | F+ | L₀ − a = L̄₀ − ā is used by L1 and L7 and stated only as notation. Line: *there is no marked point (12), so turning a string along itself changes nothing* |
| L1 | F+ | Uses row 3 (free X gives the algebra of αₙ) and row 1 (a ring); neither is cited |
| L2 A | F | The kernel of V and the closure of its image are invariant; without label an invariant part that is not zero is faithful; so both directions hold. To pass from a to b, take I on the graviton's own part of the joint string: relations(a) = relations(graviton) = relations(b) |
| L2 B | F+ | The calm state may be degenerate: define ω_ℓ as the stretch of one ω₁. Products: yes, the way back holds for them, but only because (S′) is now said for polynomials. C and D need it only for single fields; F needs it for T·K·K |
| L2 C | F | Redone: f and r²f both quadratic on (−1, 1) give f = A; A/r² integrable gives A = 0; at r = ±1, ωh − Kg = ω(1 − r²)h = 0. The source needs separate weights at 1 and 2 (step 1), and *finitely many fields of weight 2 only in its later steps, which are not used here* |
| L2 D, E, G | F | Weight 0: ∂O = 0, then O is central on a piece, so a number by (J) |
| L2 F | F+ | "Joining fields commute outside the cone with each other" is an extra condition on row 12, said only inside the proof. It must stand in row 12 |
| L3 | F+ | Degree in e: the term after (e·p)² must be **(e·p)²(q·W)**, not (e·p)(q·W). It is a change of basis only if W is antihermitian: that is (R) |
| L10 | F+ | Step 2 has the wrong leg real. The residue at A joins V(xW → A) and V(A → xW) *at the same p_A*. For a square, p_A must be real, and x and W complex, conjugate on the other side. With x real and k → k\*, p_A changes and no residue is met (case M_A = M_x). Repair: take A, A′ real, x and X\* complex; E at complex p is E at real p moved by complex Spin. The rest stands, being generic. Also: step 7 and L6 use it with X = graviton and any W, not only a force |
| L4 | F+ | List redone, section 2: complete. Missing lines: the index rule (each field is linear in e⊗e), which is what removes T, ∂²X; and noninteger w |
| L5 | F+ | Uses (R): G₋ = G₊†, and T′ hermitian. Not in its bracket. Steps 1 to 5 redone, including the coefficient of q in step 3 and "C real" in step 4 |
| L6 | F+ | List redone: complete. In step 4, S′ and every charged current with K₀ = −K̄₀ fall by the trick of step 3: K₀ is central, so [S₀, Kₙ] = [Sₙ, K₀] = 0. "Carries M²" is not enough by itself |
| L7 | F | All entries redone, with cross terms: L₋ₙ against U₋ₙ cancels, R and α² cross terms vanish because α₀ = 0. (2 − c/12 − k − κ)n³ = (2a − c/12)n |
| L8 | F+ | S₀ + S̄₀ is found on heavy strings and used on the massless graviton. Line: *J minus the X part commutes with all α, so it acts on the remainder alone and is the same operator in both (L1)* |
| Theorem 1 | F+ | Bracket must name (P), (W), (S′), (J), (R) |
| Theorem 2 | F | S₀ + S̄₀ turns the left currents, S̄₀ commutes with them, so S closes so(d) alone; k = 1 has content d/2 also for d = 2, 3 |
| 4.1 | F+ | Uses F1 (the quark is a spinor), not cited |
| 4.2 | F | 8k/(k+3) ≤ 3 gives k = 1; 6, 4, 4̄ neutral; no octet in 12 + 12. One side per force follows |
| 4.3.1, 4.3.2 | F | 1/12 = C(5,2)/5!. tr C⁵ = (5/6) tr C² tr C³ vanishes with the self-conjugate content |
| 4.3.3 | F+ | Section 3 |
| 4.3.4 | F | Given (A0) |
| 4.3.5 | **N** | Two holes: the B^ν above (serious), and vectors when S₀ holds the symbol (harmless: a seven-form made of F's needs one D, and DF = 0) |
| 4.3.6 | N | Falls with step 5; stands with the line of section 3 |

## 2. The fields of total weight ≤ 3, redone from nothing

Rules: (i) linear in the polarisation: rank 2 (e⊗e) for the graviton, rank 1 and one octet label for a colour force; coefficients do not know p. (ii) h, b ≥ 0, h − b integer. (iii) K of weights (0, 0) is a number: no index, no label. (iv) K of weights (h, b) between strings of equal mass shows K_{r,s} only if X oscillators r on the left and s on the right pay for it. [Lₙ, K_{m,s}] = ((h − 1)n − m)K_{n+m,s}.

**Graviton.** (K^{…} carries whatever indices complete e⊗e.)

| w | Fields | Fate |
|---|---|---|
| < 2 | K; ∂X K, ∂̄X K with h, b > 0 | K₀₀ = 0, h ≠ 1, b ≠ 1: K = 0 |
| 1 | C (1,0), C̄ (0,1) | unseen at ε⁻¹; dies at ε⁰ through p·αₙC₋ₙ/n |
| 2 | ∂X^e∂̄X^e | **N** |
| 2 | ∂X^e∂X^e and mirror | α^eα^e without z: 0 |
| 2 | ∂X K, ∂̄X K, K of (1,0), (½,½), (0,1) | same side: 0. (½,½): 0. Opposite side: K₀ = −K̄₀, unseen, charged: 0 by the trick of L6.3 |
| 2 | K of (2,0), (3/2,½), (½,3/2), (0,2) | 0 by Lₘ |
| 2 | Φ (1,1), ∂C, ∂̄C̄ and mixed derivatives | unseen; do not return (L6.4, redone: hmnK = 0) |
| 3 | three X | odd number of indices: none |
| 3 | ∂X^a∂̄X^b K, K (1,0) | b = e only: S^{ae}, U, and a symmetric part that falls by L6.3. **They stay** |
| 3 | the same, K (½,½) | 0 by E1 and E2 |
| 3 | ∂X∂X K, ∂̄X∂̄X K | 0, or modes never seen at this order |
| 3 | ∂²X ∂X, ∂²X ∂̄X, ∂²X K | derivatives: zero mode 0; the seen modes of K vanish |
| 3 | ∂̄X^e R, R (2,0), and mirror | **stays**, no α. Other K of total weight 2: 0 or unseen |
| 3 | K of total weight 3 | no z: 0 |

T and T̄ of the whole string (with X) are also constant on every physical state. They have rank 0, so rule (i) excludes them. *The list of L4 and L6 is complete.* "Unseen" survivors of weight 3 are harmless: order ε² is never used.

**Colour force of type L, D = 8.** On the side of 24, S = 0, so the left remainder carries no space index; each index of K costs weight on the right: 6 costs ½, two antisymmetric indices cost 1, more for symmetric ones.

| w | Fields | Fate |
|---|---|---|
| < 2 | K^{e,b}, ∂X^e K^b, ∂̄X^e K^b, all with h, b̄ > 0 | 0, as above |
| 2 | ∂̄X^e J^b, ∂X^e J̄^b | **the force** |
| 2 | ∂X^c K^{ce,b} | right adjoint costs 1, nothing left for the octet: none |
| 2 | K^{e,b}: (3/2,½), (½,3/2), (0,2) | 0; (1,1) = Φ^{e,b} may stay unseen |
| 3 | ∂X∂X K, ∂X∂̄X K, K = K^{c,b} (½,½) | the right part sends 6 to 1 or 15, never 6 to 6 |
| 3 | ∂X^c J^b S̄^{ce}, more generally ∂X^c K^{ce,b} (1,1), (½,3/2) | **exists on paper.** On \|v⟩ it gives *left v, right e*, not right g |
| 3 | ∂̄X^c J^b S̄^{ce}, ∂²X^e K^b, ∂X^e K^b, ∂̄X^e K^b, K^{e,b} | no left v |

**Does any field leave index v on the left and g on the right? No.** General reason: v is tied to the right state, so the left v needs one ∂X^c tied to a remainder field with an index; g and z = e·p can come only from p, two more X (e·v = e·g = 0, coefficients do not know p). Three X and a coloured rest weigh more than 3. In 𝒢 one p may come from Lₙ, but as p·α₋ₙ it *is* the left index, and p·αₙ on v is p·v = 0. 𝒢(Φ^{e,b}) gives left p and a right state in 1 or 15. The author's sentence is right, but its list should name ∂X^cJ^bS̄^{ce}: it is the only near miss.

**Type R** (vector 6 on the 24 side). The entry comes from ∂X^e∂̄X^cF̄^{c,b}; the opposite one (α^v removed, α^g made, z) needs ∂X^c∂X^k∂X^eF̄^c, weight 4, or a weight-2 field with α^v₁, z and F̄^c, weight 3: none.

## 3. Section 4.3, my cold judgement of 4f1c4a22

1. **k₃ ≠ 0: follows, with one line.** One entry (g, v) from 𝒢, the other zero, so |antisymmetric| = |symmetric| for each μ. Structures of higher order in momenta do not disturb: the only one, (e₁·p₂)(e₂·p₁)ζ(p, p), vanishes since v·p = 0. *Line to add:* "force + force → h^μ" and "h^μ + force → force" are one covariant vertex by crossing, L10 with (R).
2. **Only one B joins two equal forces: follows.** N_μ is linear in μ, a number in our world.
3. **"So the others cannot pay": does not follow.** Not joining *two* forces says nothing of α₀^ν B^ν tr C³, which joins *three*. See the first line of these notes.
4. **A line that closes it.** *A B^ν with N_ν = 0 is not in our world.* In our world the short h^ν acts as N_ν = 0, also on the long graviton h (row 7 puts h in our world): so the vertex h^ν h h^ν is zero. The vertex of three gravitons of lowest order is symmetric in the three, so the short h does not pull the tower of ν. B^ν is in that tower, with the same operator. Then one soft h in the collision of B^ν with three gluons asks N(p₁ + p₂ + p₃)𝒜 + 0·p₄𝒜 = 0, that is p₄𝒜 = 0: **𝒜 = 0, so α₀^ν = 0.** The same kills any lone B^ν among strings of our world. *Mine, by hand, unread; it leans on L4 at M = 0 through the towers of L1.*

## 4. The list

- **Never used:** F4 (the text says so). "Finitely many below each mass" *is* used (L10, L5).
- **Used and not cited where used:** row 1 and row 3 in L1; F1 in 4.1; (R) in L3 and L5; row 12 for level matching.
- **Used and not in the list:** joining fields commute with each other (L2 F).
- **Row 2 is used beyond its words.** It speaks "up to the string energy". L1 raises by "any large N", L7 needs "all large n", L3 to L6 work on heavy strings. So the tree form (only poles, factorised, covariant) is used at any mass: row 2 is *extrapolated*, like 3 and 9. The count is then 8 imposed + 3 extrapolated.
- **Stronger than needed:** L7 needs only two values of n; k₂ ≠ 0 is never needed, only k₃ ≠ 0; (S′) on products only for T·K·K; row 2 "approximates all collisions of our world": the proof uses the form of the first term, not its accuracy.
- **Two that rub:** row 4 allows a classical label, (J) says a piece has none. Compatible only if (J) is read *after* the label is fixed. Say so.
- **No contradiction found** between rows; U and F3 agree, as a net content does not change when the weak force breaks.
- **Heterotic string, D = 10:** sides 24 (8 + 16) and 12 (8 + 4); a = 1, 1/2; k = 0, 1; both equations hold and both ceilings are met. Its joining has ∂̄X·ψ at the point, which row 12 allows. Without F2 and F3 the list **allows 10 and does not deduce it**: it leaves 4 to 10.
- **Type II, D = 10:** 12 + 12, both (1/2, 1), 8 + 4 on each side: Theorem 1 and the ceiling hold. Row 8 fails there (no gluons), and 4.2 does not touch it.
