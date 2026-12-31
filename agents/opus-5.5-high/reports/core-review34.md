**CIERRA CON 11 Y 8, en core-final @ 6cf0ca1e, con cuatro correcciones de texto (C1 a C4) que no añaden ninguna suposición.** Un signo; una propiedad de cuerdas pesadas usada en cuerdas sin masa, con su línea para D ≥ 5; una frase de «nuestro mundo» usada en todos los campos; y un «de la misma masa». *A mano, una pasada, un lector del mismo modelo que el autor. No es una certificación, y no dice que las ocho suposiciones sean ciertas.*

- **Eslabón de la ley:** todos, 26 → 10 → 4. **Decisión en 4D que cambia:** la cuenta «11 y 8» puede escribirse sin «un paso por confirmar», *diciendo que quien lo confirma es del mismo modelo.*
- **Impuesto:** 11 filas, F1 a F3, ocho suposiciones con nombre.
- **Deducido:** sitio 24 o 12 en cada lado, topes 26 y 10, la antipartícula (sus cargas, con patas sin masa, solo para D ≥ 5) y D = 4 frente a 8.
- **Seguir o cerrar:** seguir. Se reabre si falla la regla blanda, la línea de C2, o la lista de campos del Lema 6, que aquí no he rehecho entera.

# core-review34: lectura en frío del texto entero

## Para el propietario

1. **La cadena va por pasos.** Las condiciones dan cómo tira la gravedad. De ahí salen dos cuentas. De las dos cuentas salen el 24 y el 12, y de ellos los topes, 26 y 10.
2. **He rehecho las dos cuentas a mano**, con todos sus signos. Salen igual: coste 1 con sitio 24, y coste 1/2 con sitio 12.
3. **Luego se quitan dimensiones.** El antiquark quita 5, 6, 7, 9 y 10. La cuenta sin pagar quita el 8. Queda el 4.
4. **No hay círculos.** Ningún paso usa algo que se demuestre después a partir de él.
5. **He encontrado cuatro descuidos.** Uno es un signo: el antiquark del texto volaba con energía negativa. Otro es más serio: el texto demuestra cómo una fuerza muy suave toca a una partícula *pesada*, y lo usa con quarks *sin masa*. *Se arregla con una línea, y la escribo.*
6. **Lo que no vi yo.** Astra encontró que un paso usaba un valor que las condiciones no dan. En mi lectura en frío lo di por bueno. El arreglo nuevo lo he leído y me parece correcto.

*Confianza: a mano. Selecciona el 4; no explica por qué el mundo es así.*

---

*Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R16420 a R16425, propuestas. Las notas en frío (parte A) se subieron en b899b3df, sobre 4a434eb2, antes de abrir la historia. La parte B se escribió después. No reclamo novedad.*

## B. Después de abrir la historia, y sobre 6cf0ca1e

### B1. The four corrections, on the newest text
None had been raised in what I opened, and all four still apply to 6cf0ca1e.

| | Where | State at 6cf0ca1e |
|---|---|---|
| C1 | L10, step 5 | the sign is still there: y has momentum **+q** |
| C2 | L10, steps 6 and 7; so 4.1 and 4.3, step 1 | still open. The new soft rule takes its residues from L3, that is, from M ≠ 0, and step 6 uses it on massless legs. *4.3, step 4, is now covered:* it takes the massless vertices from (A0). 4.1 cannot, for (A0) is only for D = 8 |
| C3 | 4.3, step 3, first line | still open |
| C4 | L5, step 5 | still open, and more visible: step 4 now says that the two masses may differ |

**C2 leaves one limit.** For D = 4 the added line does not work, so the *charges* of the antiparticle, when some leg is massless, are not deduced there by it. They rest on the usual soft form. The selection of 4 does not use this: it needs L10, steps 6 and 7, only in the dimensions that it excludes. The header of L10 should say so: *"steps 6 and 7: D ≥ 5; for D = 4 the soft form on massless legs is taken as usual, and the law does not use it."*

### B2. The changes from 4a434eb2 to 6cf0ca1e
- **The soft rule: FOLLOWS for heavy legs; for massless legs, WITH C2.** Redone by hand.
  1. With e fixed, the null q orthogonal to e form a cone over a quadric in D − 2 dimensions: normal for D ≥ 5, two planes for D = 4.
  2. Near q = 0 only p_i·q = 0 is a pole, by the reworded row 2 and the finite list of masses. The point q = 0 has codimension D − 2 ≥ 2. So what is left after the subtraction extends there. *It is deduced.*
  3. At q = λe, 𝓜 = 0, for e = (q − μf)/λ and the part along q is not felt. The sum of S is −λe²/(2λ) = 0. So C(e) = 0.
  4. Changing e to e + μℓ at q = tℓ: the scalar parts give Σe·p = −q·e = 0 and Σℓ·p = −tℓ² = 0; the turn gives (iNμ/2)(ℓ∧e)·Σ(J + T′)𝒜. The J part is zero (9).
- **L5, step 3: FOLLOWS.** It is rule (2).
- **L5, step 4: FOLLOWS.** *Spins j ≥ 3:* the four powers (e·pᵢ)^(j−1) are independent on null e: for j = 3 a relation would have to equal a multiple of η, but forms in three vectors have rank ≤ 3 < D. Then G_bG_a† = 0, and b = a gives G_a = 0 by the norm. The order of limits (residue, t small, η large, continuity) is stated and right.
- **L5, step 2** (already in 4a434eb2): FOLLOWS. *So crossing with gravity is not a ninth assumption.*

### B3. Row 2: the same condition, or more?
**The same, said exactly. It is not to be counted again.** A pole of a function of several complex momenta is not a point; it fills a set with one dimension less. The old row already said that at a generic point of it the residue is a product of vertices between physical particles. The particle exchanged there is on its mass shell, so P² = −m² on that set, with m in the list. That is the new sentence.

*The only gap was in one word.* "At **a** generic complex pole" could be read as "at most poles", with exceptional ones left free. Read that way, the new sentence does ask for more. Exact words that close it: *"At a generic point of **every** pole the residue factorises…"* The new sentence is then a consequence. The soft rule needs it, as the report itself says.

### B4. What the cold reading found again, and what it missed
| Found by others before | In my cold notes |
|---|---|
| L5, step 3, used a value at q = 0 (Astra) | **missed**: I marked it as following |
| L5, step 4, spins j ≥ 3 needed an argument (author, twelfth pass) | **missed**: accepted as written |
| Charges conserved, used without its source (core-anti2) | the text had it; I found the next hole, M = 0 (C2) |
| The list of fields, D = 5 included | not redone in full; I followed the eliminations and 𝒢(∂C) |
| (O), named by Astra and core-review32 | already in the text: not an independent finding |

*The two misses matter:* one reader of the same model overlooks things that Astra sees. The cold verdict on 4a434eb2, "four corrections", should have been five.

### B5. Limits
1. By hand, no program run; the formula of 𝒢 and L2 F were followed, not derived again. I opened none of the cited sources.
2. The truth of the eight assumptions is not examined.
3. The coordinator told me which sections were being repaired before I read; not what was wrong.
4. C2's line, C3 and C4 are mine and unread.

## C. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R16420 | Cold reading of the whole of core-final @ 4a434eb2, then of 6cf0ca1e: the chain from the list to D = 4 closes with 11 rows and eight named assumptions, given four corrections of wording or missing lines; no circle | heuristic, by hand, one reader of the author's model |
| R16421 | In Lemma 10, step 5, the conjugate string has momentum +q, the same flight as x, not −q | symbolic, by hand |
| R16422 | The leading soft coupling is (e·p)^j times a spin-blind matrix also on massless strings, for D ≥ 5, by the argument of Lemma 3 on p^⊥/p; for D = 4 the argument does not apply | symbolic, by hand, unread |
| R16423 | No massless field of any kind that the gluons' graviton does not pull equally has a lowest-order collision, alone, with gluons and W; this covers fields outside our world, for which the two sides are not shown | symbolic, by hand, unread; extends R16193 |
| R16424 | The rewording of row 2, every pole is physical, is the old condition read at a generic point of every pole; the count does not change | bookkeeping, by reading |
| R16425 | The soft rule (R16296, R16297), Lemma 5 steps 3 and 4, and the crossing step 2 follow, by a second reader of the same model | symbolic, by hand |

**Dependencias:** R16420 de R16180, R16199 y R16421 a R16425; R16422 de R16294; R16423 de R16193 y R16196; R16425 de R16292, R16296 y R16297. Libres: R16426 a R16439. **Mapa:** ninguna cuerda cambia de estado; ley, tronco: *vivo*.

**Siguiente paso:** poner C1 a C4 y «every pole» en la fila 2. Después, que Astra lea la línea de C2 y la regla blanda: *son lo más nuevo, y de C2 cuelga que caigan 5, 6, 7, 9 y 10.*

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
