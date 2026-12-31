# core-review34: lectura en frío del texto entero (core-final @ 4a434eb2)

## A. Notas en frío (2026-12-31 05:40 Madrid)

Escritas y subidas **antes** de abrir las secciones 6 a 12 de core-final, los comentarios de #130 y #857, core-review32, core-anti2 y las partes 303 a 332. Leído: secciones 0 a 5. Mismo modelo que el autor. A mano, sin programas.

**Veredicto en frío: CIERRA CON 11 Y 8, con cuatro correcciones de texto. Ninguna pide una suposición nueva.**

### The four corrections

**C1. L10, step 5: wrong sign of the momentum of y.** At the central value −q the left half gives out −q in all, so p(y) + (−q) = 0 and y has momentum **+q**. The text says "momentum −q entering". With q⁰ > 0 that would be negative energy; and 4.1 needs "flying the same way", which is true only with +q. *Exact words:* "with y of mass M and momentum **q (the same flight as x)**, entering the left half". (In L5, step 2, there is no Λ, and −q is right there.)

**C2. L10, steps 6 and 7, and 4.3, step 4: a heavy-string property used on massless legs.** "A soft gluon or W couples to a leg as T_a e·p/q·p, T_a constant" and "ΣT†T = C₂·1" are L3, proved only for M ≠ 0; they are used on W legs and on massless quarks. L3 is not in the bracket of L10 either. It follows for D ≥ 5, by this line. *Exact words, at the end of L3:* "**The constant term is the same for M = 0 and D ≥ 5.** Use p^⊥/p, of dimension D − 2 ≥ 3, in place of p^⊥: it holds q, n and at least one u. The turns p∧v, v across p, q, n and p\*, fix p and q and do nothing to the two strings; they bring e to (e·p)p\*. So V = (e·p)ʲ Ĝ(q), and EV = 0 as before: m ≥ 0, and the term m = 0 commutes with Spin(D − 2)." For D = 4 the space p^⊥/p has dimension 2, there is no u, and the line says nothing. *It is not needed there:* 4.1 uses steps 6 and 7 for D = 5, 6, 7, 9, 10, and 4.3 for D = 8. L5 uses only steps 2 to 5, in every D. So steps 6 and 7 must say D ≥ 5.

**C3. 4.3, step 3: a statement of our world used on every field.** "A massless boson is a scalar or a 6 on each side" uses (a, c), proved only for strings of our world. Step 4 repairs it for B′, not for other fields. *Exact words, in step 4:* "The same holds for any massless field, of any kind, that our graviton does not pull with N, also if it does not pull it at all (N′ = 0): no lowest-order collision has one of them with gluons and W. So it has no rule linear in C or W, and no term with the symbol in S₀. Step 3 is needed only for fields of our world."

**C4. L5, step 5: β = 0 needs two strings of the same mass and the same space.** With two kinds only d₂β₁ + d₁β₂ = 0 follows. *Exact words:* "take the two strings in the same space, all strings of mass M".

### Dependency to be written, not a new assumption
"Before weak breaking" is used in L10, step 6, and in 4.1, not only in 4.3. F2 says it, so the chain has it. But the table of section 5 says that (U) touches "only no 8": it must add "the reading before weak breaking is also in F2, and 4.1 uses it". A string whose W is heavy at lowest order is outside 4.1 too.

### Lemma by lemma
| Piece | Verdict | Remark |
|---|---|---|
| Rows contain | FOLLOWS | |
| L1 | FOLLOWS | |
| L2 A to G | FOLLOWS | bracket lacks row 3 (free X makes the remainder). C redone: the commutator of h is δ‴(t − rσ), so f‴ = 0 and (r²f)‴ = 0 inside; f = A; A/r² not finite, A = 0. With H exactly the integral of T, E already gives a = c/24: agrees with L7 |
| L3 | FOLLOWS for M ≠ 0 | C2 for M = 0 |
| L10, 1 to 5 | FOLLOWS WITH C1 | the norm is used only at real momentum |
| L10, 6 and 7 | FOLLOWS WITH C2 | |
| L4 | FOLLOWS | levels fixed, then ε → 0, then levels raised: as (O) says |
| L5 | FOLLOWS WITH C4 | sign redone below |
| L6 | FOLLOWS | 𝒢(∂C) redone |
| L7, L8 | FOLLOW | redone below |
| Theorem 2 | FOLLOWS | |
| 4.1 | FOLLOWS WITH C1, C2 | |
| 4.2 | FOLLOWS | |
| 4.3 | FOLLOWS WITH C2, C3 | entry (g, v) redone in another way below |

### Signs and factors, redone
- *L5.* A(q, e) = N[(e·p)² + i(e·p) q∧e·Σ]. At (−q\*, e\*) the second sign is −. The adjoint turns i into −i: +i(e·p) q∧e·Σ†. The two signs cancel.
- *L7.* Q² on α²₋ₙφ gives v² = −L₋ₙφ + Σ_{0<m<n} (n/m) α²₋ₘα²₋₍ₙ₋ₘ₎φ + inU₋ₙφ. Q is antihermitian, so ⟨Q¹Q²⟩ = −(v¹, v²) = −[2nh + (c/12)(n³ − n) − n²(n − 1)] − κn³. The crossed terms of L and U cancel. −⟨Q²Q¹⟩ = Σ n² = n²(n − 1), and S gives −kn³. Sum = −2n(h + n − a). So (c/12 + k + κ − 2)n³ = (c/12 − 2a)n: **c = 24a, 2a + k + κ = 2.**
- *L8.* |x| ≥ 1: a ≥ 1, so k = κ = 0, **(1, 24)**. x = 0: s² ≤ k(2 − k − κ) ≤ 1, so k = 1, κ = 0, **(1/2, 12)**.
- *4.3, step 3.* In covariant form, two forces of type L and a field with indices (l, r): (l·p)[(e·v)(r·p) + (v·r)(e·p) + (r·e)(v·p)], up to signs. With l reading g and r = v: uz. With l = v and r reading g: v·p = 0, so zero. It agrees.
- *1/12:* 10/5! = 1/(3! 2!).

### Graph
rows, R → L10 (2 to 5). Rows → L1; rows, W, S′, J, O → L2; 2, 9 → L3. L1, L2, L3, P, O → L4. L3, L4, L10 (2 to 5) → L5. L1 to L5, O → L6 → L7 → L8 = Theorem 1: **24 and 12**. Theorem 1 → D ≤ 26; + F1 → D ≤ 10. L10 (all; with L3 by C2) + F1, F2 → "4, 8, 12, …". Theorem 1, L3, L4 + F1, F3 → 4.2. That, L10 step 7, U, A0, F2, F3 → "no 8". **No circle:** L10 uses neither L4 nor anything later. The table "what falls" agrees, but for (U), as said above.
