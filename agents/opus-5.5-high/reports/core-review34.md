**CIERRA CON 11 Y 8, en core-final @ 73ce3a25, con cuatro correcciones de texto (C1 a C4) que no añaden ninguna suposición.** Un signo; una propiedad de cuerdas pesadas usada en cuerdas sin masa, con su línea para D ≥ 5; una frase de «nuestro mundo» usada en todos los campos; y un «de la misma masa». *A mano, una pasada, un lector del mismo modelo que el autor. No es una certificación, y no dice que las ocho suposiciones sean ciertas.*

> **Nota del 31 de diciembre de 2026, integración 101.** Registrado como R16420 a R16426. Sus cuatro correcciones están en 461cbfb6. **R16426, la cuenta de 28, queda sustituida:** la condición de Astra saca a la vista una frase más, y son 29 (R16480). Programa repetido: pasa.

- **Eslabón de la ley:** todos, 26 → 10 → 4. **Decisión en 4D que cambia:** la cuenta «11 y 8» puede escribirse sin «un paso por confirmar», *diciendo que quien lo confirma es del mismo modelo.*
- **Impuesto:** 11 filas, F1 a F3, ocho suposiciones con nombre.
- **Deducido:** sitio 24 o 12 en cada lado, topes 26 y 10, la antipartícula (sus cargas, si hay patas sin masa, solo para D ≥ 5) y D = 4 frente a 8.
- **Seguir o cerrar:** seguir. Se reabre si falla la regla blanda, la línea de C2, o la lista de campos del Lema 6, que aquí no he rehecho entera.

# core-review34: lectura en frío del texto entero

## Para el propietario

1. **La cadena va por pasos.** Las condiciones dan cómo tira la gravedad. De ahí salen dos cuentas. De las dos cuentas salen el 24 y el 12, y de ellos los topes, 26 y 10.
2. **He rehecho las dos cuentas a mano**, con todos sus signos. Salen igual: coste 1 con sitio 24, y coste 1/2 con sitio 12.
3. **Luego se quitan dimensiones.** El antiquark quita 5, 6, 7, 9 y 10. La cuenta sin pagar quita el 8. Queda el 4.
4. **No hay círculos.** Ningún paso usa algo que se demuestre después a partir de él.
5. **He encontrado cuatro descuidos.** Uno es un signo: el antiquark del texto volaba con energía negativa. Otro es más serio: el texto demuestra cómo una fuerza muy suave toca a una partícula *pesada*, y lo usa con quarks *sin masa*. *Se arregla con una línea, y la escribo.* Astra lo vio también, por su cuenta.
6. **Lo que no vi yo.** Astra encontró que un paso usaba un valor que las condiciones no dan. En mi lectura en frío lo di por bueno. El arreglo nuevo lo he leído y me parece correcto.

*Confianza: a mano. Selecciona el 4; no explica por qué el mundo es así.*

---

*Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R16420 a R16426, propuestas. Las notas en frío (parte A) se subieron en b899b3df, sobre 4a434eb2, antes de abrir la historia. La parte B se escribió después. Programa exacto, de segundos, un control: [core_review34_massless.py](../scripts/core_review34_massless.py). No reclamo novedad.*

## B. Después de abrir la historia, y sobre 73ce3a25

*Leídos los dos cambios, 6cf0ca1e y 73ce3a25.*

### B1. The four corrections, on the newest text

| | Where | State at 73ce3a25 |
|---|---|---|
| C1 | L10, step 5 | the sign is still there: y has momentum **+q**. Raised by nobody in what I opened |
| C2 | L10, steps 6 and 7; so 4.1 and 4.3, step 1 | **Astra found the same hole apart.** The author fills it by taking the coupling as data. *My line makes that unnecessary where the law uses it:* B2. For 4.3, step 4, (A0) is enough |
| C3 | 4.3, step 3, first line | still open; raised by nobody in what I opened |
| C4 | L5, step 5 | still open. Step 4 now says "both strings of the same mass, with every kind"; step 5 must say it too |

### B2. Is the coupling T_a of massless legs in row 8, or is it a 29th sentence?
**Not in row 8 as written. Taken as data, it is one sentence more: 29. But it need not be data. With the line below the count stays at 28.**

1. *Row 8 says:* "gluons, W and quarks are states of that string". That is what exists, not how it couples. For gravity the text did not accept "it is a graviton" as enough: it named (P). The same rule must hold here.
2. *Two things are inside "T_a e·p times the collision".* The **form**: constant term (e·p)·T_a, T_a blind to spin, nothing singular at q = 0. And that T_a is **not zero**, with the values of the charge.
3. *The form is deduced for D ≥ 5.* **Exact words, after the proof of L3:**

> *Massless legs, D ≥ 5.* Let p² = 0, p·q = 0, p and q not parallel. Take p\* and n null, p·p\* = q·n = 1, the other products zero, and v across the four. The states at p and at p + q are compared by exp(q∧p\*). The turns that fix p act on the strings through Spin(D − 2), on p^⊥/p, which holds q, n and at least one v; p∧v does nothing. *First e = (e·p)p\*.* Then H = q∧n and E = q∧v fix p, p\* and e, and respect the comparison. H gives t^H, and EV = 0. So V is made of highest weights, m ≥ 0: a polynomial in t, whose term m = 0 commutes with Spin(D − 2). *Any other e* with the same e·p ≠ 0 comes from this one by turns p∧v. They change the comparison only by turns q∧v, of first order in t. **So the constant term is (e·p)ʲG for every e, G blind to spin, and the soft rule (1) holds for massless legs too.**

4. *My cold wording of this line was too strong.* It said V = (e·p)ʲĜ(q) for every e. That is true only for e along p\*; the rest is the ordinary spin term. The constant term, all that is used, is the same. *Control:* the known vertex of three gluons, D = 5, 6 and 8, exact: constant term (e·p)·1, exact for e along p\*, first order not zero otherwise.
5. *That T_a is not zero is F2 and F3, not row 8.* "Colour is SU(3)", "weak is SU(2)" and "the weak force feels some quark" speak of measured charges, and a charge is this first coupling. A force that couples only through its curvature has no group. *Exact words for F3:* "a charge is the constant matrix T_a of L3".
6. *D = 4.* There p^⊥/p has two dimensions and no v: the line fails. **The law does not use it:** 4.1 needs steps 6 and 7 for D = 5, 6, 7, 9, 10, and 4.3 for D = 8; L5 uses only steps 2 to 5. *Words for L10:* "steps 6 and 7: D ≥ 5. For D = 4, with massless legs, the usual soft form is taken; the law does not use it." Who wants the charges of the antiparticle also in D = 4 as part of the law pays the 29th sentence.

### B3. Row 2: the same condition, or more?
**Two parts, two answers. The count of rows and of assumptions does not change, 11 and 8.**

- *Where the poles are: the same, said exactly.* If at a generic point of every pole the residue is a product of vertices between physical particles, the exchanged one is on its mass shell, so P² = −m². *Better words:* "at a generic point of **every** pole", for "at a generic complex pole" could leave exceptions out.
- *That they are simple: strictly, more than the old words.* Astra is right: 1/f + 1/f² has the residue of 1/f. But the old row already spoke of "the residue" as all that a pole leaves, and every edition used it so. *I would not count it apart, if the row says "the whole singular part factorises". It must be declared, as section 8 does.* Without it the soft rule falls, and with it 24, 12, 26, 10 and "no 8".

### B4. The other changes from 4a434eb2 to 73ce3a25, redone by hand
- **The soft rule: FOLLOWS for M ≠ 0;** for massless legs and D ≥ 5, with B2.
  1. Fix e. The q live in a space of dimension D − 2, normal for D ≥ 5; two planes for D = 4. The point q = 0 has codimension D − 2 ≥ 2, so what is left after taking off the poles extends there. *It is deduced.*
  2. At q = λe, 𝓜 = 0, for e = (q − μf)/λ and the part along q is not felt. The sum of S there is −λe²/(2λ) = 0. So C(e) = 0.
  3. Change e to e + μℓ at q = tℓ. The scalar parts give Σe·p = −q·e = 0 and Σℓ·p = −tℓ² = 0. The turn gives (iNμ/2)(ℓ∧e)·Σ(J + T′)𝒜, and J drops by 9.
- **L5, step 2: FOLLOWS.** *Crossing with gravity is not a ninth assumption.* **Step 3: FOLLOWS,** it is rule (2).
- **L5, step 4: FOLLOWS.** *Spins j ≥ 3:* only the fourth power holds x₁^(r−1)x₂, so G₄𝒜 = 0, and then the others. The two traces give Σ_a |tr G_bG_a†|² = 0. The order of limits is right.
- **4.3, step 4: FOLLOWS** from (A0).

### B5. What the cold reading found again, and what it missed
| Found by others | In my cold notes |
|---|---|
| L5, step 3, used a value at q = 0 (Astra) | **missed**: I marked it as following |
| Spins j ≥ 3 in L5, step 4 (author, Astra) | **missed**: accepted as written |
| Poles must be simple (Astra) | **missed** |
| L3 used on massless legs (Astra) | **found, C2**, before opening anything; one sentence of my repair was too strong |
| The list of fields, D = 5 included | not redone in full; I followed the eliminations and 𝒢(∂C) |
| (O) | already in the text: not an independent finding |

*The three misses matter:* the verdict of the cold notes on 4a434eb2, "four corrections", was too kind. L5, step 3, had a real gap there. It is closed in 73ce3a25.

### B6. Limits
1. By hand; one small program, a control on one known vertex. The formula of 𝒢 and L2 F were followed, not derived again. I opened none of the cited sources.
2. The truth of the eight assumptions is not examined.
3. The coordinator told me which sections were being repaired before I read; not what was wrong. While I wrote part B the coordinator asked about row 2 and about T_a.
4. The line of B2, C3 and C4 are mine and unread.

## C. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R16420 | Cold reading of the whole of core-final @ 4a434eb2, then of its changes up to 73ce3a25: the chain from the list to D = 4 closes with 11 rows and eight named assumptions, given four corrections of wording or missing lines; no circle | heuristic, by hand, one reader of the author's model |
| R16421 | In Lemma 10, step 5, the conjugate string has momentum +q, the same flight as x, not −q | symbolic, by hand |
| R16422 | On massless strings in D ≥ 5 the constant term of a soft massless coupling is (e·p)^j times a spin-blind matrix, by the argument of Lemma 3 on p^⊥/p; so the soft rule (1) and the conservation of charges hold there without taking the coupling as data; for D = 4 the argument does not apply | symbolic, by hand, unread; control on one vertex in core_review34_massless.py; amends R16299 |
| R16423 | No massless field of any kind that the gluons' graviton does not pull equally has a lowest-order collision, alone, with gluons and W; this covers fields outside our world, for which the two sides are not shown | symbolic, by hand, unread; extends R16193 |
| R16424 | In row 2, that every pole is physical is the old condition; that poles are simple is strictly more than the old words, and is not counted apart if the row says that the whole singular part factorises | bookkeeping, by reading |
| R16425 | The soft rule for M ≠ 0 and Lemma 5, steps 2 to 4, follow, by a second reader of the author's model | symbolic, by hand |
| R16426 | Row 8 as written does not contain the minimal coupling of massless legs; taken as data it is a 29th sentence; with R16422 and the charges of F2 and F3 it is not needed, and the count stays at 28 | bookkeeping, by reading; conditional on R16422 |

**Dependencias:** R16420 de R16180, R16199 y R16421 a R16426; R16422 de R16294 y R16296; R16423 de R16193, R16196 y R16293; R16424 de R16298; R16425 de R16292, R16296 y R16297; R16426 de R16422 y R16299. Libres: R16427 a R16439. **Mapa:** ninguna cuerda cambia de estado; ley, tronco: *vivo*.

**Siguiente paso:** poner C1, C3, C4, la línea de B2 y «every pole». Después, que Astra lea la línea de B2: *de ella cuelga que la cuenta sea 28 y no 29.*

## A. Notas en frío (2026-12-31 05:40 Madrid)

Escritas y subidas **antes** de abrir las secciones 6 a 12 de core-final, los comentarios de #130 y #857, core-review32, core-anti2 y las partes 303 a 332. Leído: secciones 0 a 5. Mismo modelo que el autor. A mano, sin programas.

*Corregido después: L5, paso 3, no seguía en esta versión, y la línea de C2 está mejor escrita en B2.*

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
