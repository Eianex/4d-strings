# core-anti2: DEDUCIDA (11 filas). La antipartícula sale de las filas que ya están, sin ninguna frase nueva

> **Nota del 31 de diciembre de 2026, integración 100.** Registrado como R16340 a R16344. La antipartícula queda deducida y la ley cuenta 11 condiciones. **Una frase se retira:** «Numbers» usa el gravitón, y que la antipartícula sienta nuestro gravitón no está justificado (Astra). Los números iguales salen ahora de la propia fuerza (R16290). Programa repetido, mismos números.

*Decisión de 4D que cambia: "D = 4, 8, 12, ..." se queda como resultado y no pasa a ser una fila más.*

- **Eslabón de la ley:** el Lema 10 de core-final, "toda partícula con carga tiene una antipartícula de carga opuesta y mano opuesta (en D = 4, 8, 12, ...)".
- **Impuesto:** filas 2, 4, 5 con (R), y 9. Para las cargas, además, la fila 8 (los gluones y los W son estados), que el lema usa sin citarla. *Ya está en la lista: no suma.*
- **Deducido:** el enunciado entero en todo D ≥ 4, con giros, cargas y número.
- **Qué lo cierra:** una prueba sin positividad a momento complejo. Hay dos: la corta de la parte A y la estricta de la parte C.

*Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R16340 a R16344, propuestas. Un solo autor, a mano, árbol. Mismo modelo que el autor de core-final: es una segunda derivación, no un árbitro externo. La parte A se escribió y se subió (commit 70022b58, 04:12 UTC) antes de leer la prueba de L10. Programa exacto, de un segundo: [core_anti2.py](../scripts/core_anti2.py).*

## Media página para el propietario

1. **Una partícula viaja de izquierda a derecha.** A la izquierda, algo la suelta; a la derecha, algo la recoge. La fórmula del choque se hace infinita justo cuando la viajera es real. Ese infinito es su huella.
2. **Si algo la puede soltar, algo la puede recoger.** Eso dice la frase (R): separarse es unirse visto al revés. Por eso la huella no puede ser cero.
3. **Giramos el choque entero.** La relatividad deja aplicar a la fórmula un giro que invierte a la vez el tiempo y la dirección de vuelo. La fórmula es la misma, así que la huella sigue ahí. Pero ahora la viajera tendría energía negativa.
4. **No hay partículas de energía negativa.** La única lectura posible es que otra partícula, de energía positiva, viaja en sentido contrario: de derecha a izquierda.
5. **Qué partícula es.** Lo que antes *salía* de la izquierda ahora *entra*. Quitar una carga +2/3 es lo mismo que añadir una carga −2/3. Así que la nueva tiene la carga opuesta y la misma masa.
6. **Y su mano.** El giro del paso 3 no toca las direcciones laterales, que son las que definen la mano. En D = 4 hay dos laterales, y cambiar "sale" por "entra" cambia la mano: el quark izquierdo tiene un antiquark derecho. Con cuatro laterales más vuelve a pasar: 4, 4 + 4 = 8, 8 + 4 = 12. En medio, en 6 y 10, la mano no cambia.

Como la fuerza débil distingue al quark de su antiquark cuando giran igual, 6 y 10 no valen. Quedan 4, 8, 12 y siguientes. *Confianza: argumento a mano, hecho dos veces por separado; los signos de la mano, comprobados con un programa. Se apoya en que (R) sea cierta.*

## A. The blind proof

*Text as committed blind; its one correction is at the start of part B.*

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

## B. Comparison with L10 of core-final

*Read after the push. The brief named the sixth pass (fcc843cf). While I worked a seventh appeared (a36c8b3f), with Astra's repair of steps 4 to 6; I compare with that one. I did not reopen core-anti, core-review31 or the full text of core-review32.*

**One correction to part A.** Step 2 says that no norm is used. It should say: *no norm at complex momentum*. A definite norm at the real k is used once. Let S be the strings that some joining produces, and K those that no splitting sees. (R) says K is orthogonal to S. Only if the norm is definite do S and K share nothing; otherwise emission after absorption can vanish (program, last block: 1 − 1 = 0). Row 5 gives it. *The conclusion does not change.*

| Seventh pass | Here | Verdict |
|---|---|---|
| 1. Ten outer legs, five and five, so that both signs of q⁰ have *all* legs real | A: four legs, only the exchanged one real | The long one is safer: see below |
| 2. Each block is a norm at a real A, then at a real X*; then the branches are fitted | A, C: "what is emitted is what can be absorbed": S ⊕ K | **Ours is shorter**, with one norm, at a real momentum, and no gluing |
| 3. Rank dim E | the same | same |
| 4. The central residue carried by Λ, with no inner pole | the same, found blind (A, step 3) | same. *The version of fcc843cf, continuing minors, was indeed the weak one* |
| 5. Factorise at −q, then take the pole A′ | A, step 4, without A′ | same; the pole is needed only to say *which force* feels y |
| 6. Compare representations | the same, found blind (A, step 5) | same |
| 7. Equal numbers with the graviton | the same | same |

**Do steps 4 to 6 use anything outside the rows? One thing is not cited: that the charges are conserved.** Step 4 says that Λ "commutes with the charges" and step 6 lets SU(3) × SU(2) act on the outer legs. That needs each collision to be invariant under those charges. No row in the bracket says it. It follows from rows 2, 8 and 9 (A, step 6: a massless soft gluon or W whose unphysical part must drop out; the usual argument of Weinberg, *cited from memory*). So the bracket needs 8 and the text one sentence. **No new row.**

**The two readings of row 2.** Part A reads it with k real and the outer legs complex. The words "at a generic complex pole ... particles of the list, with positive energy when the momenta are real" allow this if "the momenta" are those of the particle exchanged. A strict reader may ask for *all* legs real. With three massless legs that never happens on both sides of q⁰, and this is why the seventh pass needs five legs per half. Part C is the strict version. It also shows that the reading of part A is not an extra: it is what remains after taking the outer poles.

## C. The strict version: words for the author

*For Lemma 10, steps 2 to 6. Steps 1 and 7 stay. The bracket becomes [2, 4, 5 with (R), 7, 8, 9; D ≥ 4].*

> 2. *What is emitted is what can be absorbed.* Fix a string species at a real momentum. Let S be the span of the states that joinings produce, and K the states that no splitting sees. By (R) K = S^⊥. The norm there is definite (5), so the fibre is S ⊕ K: **a splitting that is not zero is not zero on S.** Complex Spin carries S, K and all vertices together, so this holds at every complex momentum. *The norm is used nowhere else.* In D = 4 with null legs, (R) exchanges the two branches: a splitting on one branch is not zero on what the joinings of the *other* branch produce. So neighbours alternate, and the nested residues below are isolated.
> 3. *Each half separates E.* Let x ∈ E, x ≠ 0. Some splitting A′ → W₃x is not zero, with W₃ = W. By 2 some joining X\*W₄ → A′ produces a state it sees. By 2 again some X₁W₁ → A does the same for A → X\*W₂. So the left half F_x(ℓ) is not zero, even after projecting on the pole A′ with leg W; and a state outside E gives zero there. F_x is antilinear in x, so F is one to one on E. The right half G_x(r), not projected, is too: by (R) the same vertices, read backwards. Hence the central residue R(ℓ, r) = Σ_x F_x(ℓ)G_x(r), projected on the left only, has rank dim E, finite by 4.
> 4. *Turn the collision over.* (As in the seventh pass.) R(Λℓ, Λr) = R(ℓ, r).
> 5. *Factorise there first, take the pole after.* (As in the seventh pass.)
> 6. *Turns and charges.* (As in the seventh pass, after this sentence.) *Charges are conserved: a soft gluon or W couples to a leg as T_a e·p/q·p at leading order, T_a a constant matrix; the unphysical part e → e + q must drop out, so ΣT_a over all legs annihilates the collision [2, 8, 9].*

What is gained: the two glued norms, the transport of E(p) and K(p\*) and the fitting of the branches become one line of linear algebra. *The seventh pass is not wrong; I found no error in it.*

**Only this much of (R) is used:** *what no joining produces, no splitting sees, and conversely.* The equality of the numbers, part by part, uses no more.

## D. Controls

| Control | What the proof says | Right reason? |
|---|---|---|
| Free charged string that joins nothing | E = 0, so R = 0: nothing is claimed | Yes. In our world it cannot happen: gravity pulls every string (row 4), so E = 𝒳 |
| D = 4, one left fermion of charge r and only its own antiparticle | gives (−r, right) and nothing more; repeated, it gives back (r, left) | Yes. It never asks for (r, right) or (−r, left): the model passes and is not enlarged |
| D = 6 and 10 | each half-spinor is its own conjugate: (−r, same hand) | Yes. If r is its own conjugate too, y may be x itself; no second particle is required. *This is exactly what F2 excludes* |
| D = 8 and 12 | opposite hand, as in 4 | Yes: L10 alone does not choose 4 |
| Every joining and splitting multiplied by i | R changes sign, the rank does not: **the antiparticle still follows** | *This control does not fail, and should not.* (R) is broken only by a sign that the proof never reads. The model is bad for another reason: gravity repels |
| Yang-Lee interior with another positive norm (core-onecut 3.6) | step 2 is not available, since K = S^⊥ is lost; the conclusion is not refuted | Yes: it stops at (R) and nowhere else. *It has no charges, so it is no counterexample* |
| A string that is absorbed and never emitted | R = 0, rank 0 | Yes: it is what (R) forbids. **Without (R) the statement is not deduced** |
| Norm not definite at real k | S and K can overlap, rank 1 → 0 | Yes: row 5 |

Program: k-slash on one hand for D = 4, 6, 8, 10, 12; Λ = iΓ⁰Γᶻ turns N(k) into N(−k), commutes with the transverse turns and keeps the rank; the weights of y are minus those of x; the hands come out opposite, same, opposite, same, opposite. D = 4 with four null outer legs: s = 0 on equal branches, 4 on opposite ones.

## E. Estado y límites

- **R16340** *(simbólico, a mano, un autor)*: the antiparticle lemma, second derivation, written blind to the first: a residue of rank dim E is carried from k to −k by one element of complex Spin and read there as strings going the other way.
- **R16341** *(simbólico, a mano)*: with (R) and a norm definite at real momentum, what joinings produce and what no splitting sees are complementary; this replaces the glued norms in step 2 of L10.
- **R16342** *(simbólico; el argumento de Weinberg, de memoria)*: L10 uses the conservation of SU(3) × SU(2) charges without citing it; it follows from rows 2, 8 and 9, so the count stays at 11 rows.
- **R16343** *(simbólico)*: the lemma needs less than (R): only that emission and absorption have the same blind states. All joinings times i keep the lemma; a one-way string breaks it.
- **R16344** *(exacto, por programa)*: weights and hands for D = 4 to 12 and the branches of four null legs.
- **Dependencias:** R16189 (enunciado) y R16286 a R16288 (comparación). Nada del registro se ha editado.
- **Límites:** solo al orden más bajo, como la fila 2. No es una prueba general de CPT. (R) sigue impuesta: si cae, vuelve la fila 12. La fila 2 se usa a cualquier masa, extrapolada. No decide entre 4, 8 y 12.
- **Siguiente paso:** el autor de core-final decide si toma la parte C; la fila 8 y la frase de las cargas hacen falta en cualquier caso. Después, que Astra lea esa redacción: ningún otro modelo ha leído las partes A y C.
