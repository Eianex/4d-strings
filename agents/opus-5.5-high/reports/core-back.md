**SÍ, DONDE LA PRUEBA CITA (R): «separarse es unirse al revés» SALE DE «la probabilidad se conserva en los choques reales» (R0).** *A mano, un autor, sin lector; el álgebra y los contraejemplos, comprobados por programa.* La cuenta no baja: 11 filas, 8 suposiciones, 29 frases. Cambia una frase grande por otra más pequeña. **Dos avisos.** (1) Hay que decir en voz alta algo que la fila 2 ya usa callada: *lo que puede unirse, se nota en algún choque*. (2) El Lema 2, parte F, parece usar (R) sin citarla, y ese uso no lo cubro.

> **Nota del 31 de diciembre de 2026, integración 102.** Registrado como R16610 a R16616. **Cambiar (R) por (R0) es una PROPUESTA** (R16610, R16611): el autor de core-final la ha leído y se sostiene (R16486); Astra, no. Sus dos avisos están atendidos en core-final @ 6215f48f: la frase callada se cuenta, (T), y son 30 (R16484); y el lema 2 cita ya (R) (R16483). Programa repetido: mismos números.

- **Eslabón de la ley:** la suposición (R). De ella cuelgan L5 y L10: 24, 12, 26, 10, «no 8» y la antipartícula. **Decisión en 4D que cambia:** qué frase se pide en el camino al 4.
- **Impuesto:** (R0); filas 2, 4, 5 (solo normas positivas) y 9 de core-final @ 461cbfb6; y la lectura (T) de la fila 2. Para saber qué cuerdas se ven, además (P) y el Lema 4, que no usa (R).
- **Deducido:** (R), exacta y a momento complejo, para toda unión de tres cuerdas que participen en choques reales. También (R0) desde S†S = 1, orden a orden.
- **Seguir o cerrar:** sigue, a una lectura del lema de la sección 2. Si aguanta, core-final cambia (R) por (R0). *Se cierra la búsqueda de algo aún menor:* quitar cualquier parte de (R0) tiene un contraejemplo.

# core-back: ¿basta con que la probabilidad se conserve?

*Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R16610 a R16616, propuestas. Lee core-final @ 461cbfb6, core-anti2, core-onecut 3.6, core-review32 y 34, core-road2. Programa: [core_back.py](../scripts/core_back.py), un minuto, fracciones exactas. Sin pretensión de novedad.*

## Media página para el propietario

**Paso 1. Qué se pedía.** Una cuerda larga puede tragarse una corta, o soltarla. La prueba pedía que el número que mide «soltar» sea el mismo que mide «tragar», visto al revés. El problema: cuando la corta no pesa y la larga pesa igual antes y después, *eso nunca ocurre suelto en el mundo real*. No hay velocidades que lo permitan. Se pedía algo que nadie puede mirar directamente.

**Paso 2. Qué se pide ahora.** Algo que sí ocurre: choques de verdad, con dos cuerdas o más que entran y dos o más que salen. Si nada se pierde, un choque y su contrario van con el mismo número.

**Paso 3. Cómo se llega de uno a otro.** Escondemos la unión que no se puede mirar en el centro de un choque grande:
1. un choque real fabrica la primera cuerda;
2. otro fabrica la segunda;
3. las dos se unen en el centro;
4. un tercer choque recoge lo que sale.

El choque grande es real, y su contrario también. Los tres choques de fuera también son reales. *Si el total cuadra con su contrario, y las tres partes de fuera cuadran, el centro tiene que cuadrar.*

**Paso 4. Por qué no basta con choques de dos en dos.** Multiplica cada «tragar» por 3/2 y cada «soltar» por 2/3. En un choque de dos que entran y dos que salen hay uno de cada, y 3/2 × 2/3 = 1: no se nota. Con dos que entran y tres que salen hay uno más de «soltar», y se nota. **Hace falta mirar choques que cambian el número de cuerdas.**

**Paso 5. Lo que queda por pedir.** Una cuerda que solo tragara, y a la que ningún choque viera, escaparía. Pedimos que no las haya: *lo que puede unirse, se nota.*

**Lo medido y lo que no.** Que la probabilidad se conserva es de lo más firme que hay, a las energías que alcanzamos. Aquí se usa también para cuerdas muy pesadas, que nadie ha visto: *eso es extrapolar*, igual que en las condiciones 2 y 9.

**Confianza:** *argumento a mano, sin lector*; los ejemplos que fallan, *comprobados por programa*.

---

## 1. Dónde se usa (R)

| Uso en core-final | Qué cuerdas | Momentos | ¿Cubierto? |
|---|---|---|---|
| L5, paso 2: emisión = adjunta de absorción | dos pesadas de igual masa y un gravitón | q nulo complejo, p·q = 0: *nunca reales* | **sí** |
| L5, paso 4: residuo Σ G_a† ⊗ G_a, para valores grandes y para j ≥ 3 | lo mismo, y toda masa cero de giro j | lo mismo | **sí** |
| L5, paso 5: T′ hermítica | pesadas de igual masa | sale del paso 2 | **sí** |
| L10, paso 2: lo no producido es lo no visto | x, W, A de masas cualesquiera; W sin masa | fibra real, uniones complejas | **sí**, y directo |
| L10, paso 3: la mitad derecha, leída al revés | lo mismo | complejos | **sí** |
| 4.1; 4.3, paso 1 | a través de L10 | | **sí** |
| L7, L8, Teoremas 1 y 2, 4.2 | a través de L5 | | **sí** |
| L4; 4.3, pasos 3 y 4 | *no la usan:* L4 no la cita; 4.3 cruza con (A0) | | – |
| core-road2, línea 1 (R16460) | como L5, paso 4 | | **sí** |
| **L2, F: ⟨KK⟩ con medida positiva** | campo de una cuerda corta | *en la superficie, no en vuelo* | **no; callado** |

**El uso callado.** L2 F escribe ⟨KK⟩ = ∫dμ(h) x₋^(−2h) x₊^(−2b) y usa que K conmuta fuera del cono. Para que dμ sea positiva, uno de los dos tiene que ser K†. (O) dice que los campos de *unión* conmutan entre sí. K† es el campo de la *separación* solo si (R) vale también en la superficie, fuera de vuelo. Mi lema habla de cuerdas en vuelo. *No sé si el autor quería decir otra cosa.* Arreglo barato, no gratis: añadir a (O) «*y lo mismo para la separación, cuyos campos son los adjuntos*».

## 2. The lemma, to paste

> **(R0)** *At real momenta and lowest order probability is conserved: for every collision with at least two strings in and two out, the amplitude of the reversed collision is the complex conjugate.*
>
> **(T), how row 2 is read.** *What can join is seen: if S → S′b is a real collision, not zero, and b joins or leaves by a vertex that is not zero, ab → c, then the collision aS → cS′ is not zero.*

*Words.* A **real collision** is connected, with ≥ 2 strings in and ≥ 2 out; for any masses it has an open set of real momenta. 𝒳(P) is the finite space of *all* strings of one mass at momentum P (4). For an amplitude f(β ← α) let f†(α ← β) be its conjugate at conjugate momenta, taken as a map between these spaces. No polarisation basis is chosen, so there is no branch to choose. f† is again analytic, and covariant under complex Spin.

> **Lemma R [2, 4, 5 (norms), 9, (R0)].** *Call a string of 𝒳 active if some real collisions produce it. Then 𝒳 = active ⊕ inert, orthogonal; inert strings neither enter nor leave any real collision. For active a, b, c, every vertex V(ab → c) and its reverse V′(c → ab) obey **V′ = V†**, at all complex momenta.*
>
> *Proof.*
> 1. *(R0) at complex momenta.* The momenta of a collision with n ≥ 4 legs, D ≥ 4, form an irreducible set, and the real ones are an open real set of full dimension in it. Both f(α ← β) and f†(α ← β) are single-valued there, with only poles (2). They agree on the real set, so they agree everywhere.
> 2. *Active and inert.* What real collisions produce spans P ⊂ 𝒳; what they see is the complement of their common kernel. By (R0) that kernel is P^⊥. The norm is definite (5), so 𝒳 = P ⊕ P^⊥. Complex Spin carries this to every momentum.
> 3. *The big collision.* Take real collisions F_a: α_a → a β_a, F_b: α_b → b β_b, G_c: c α_c → β_c. In
>
>    > α_a α_b α_c → β_a β_b β_c
>
>    go to the poles of a, b, c. *Each line alone separates two real collisions:* for a, F_a and a α_b α_c → β_b β_c; for b the same; for c, α_a α_b → β_a β_b c and G_c. So each pole has an open set of real data where a true particle flies in the direction of its arrow, and there row 2 factorises it on that particle. The pole set is irreducible, so this holds on all of it. At a generic common point the three poles are simple and independent. The amplitude times the three denominators is regular off codimension 2, so regular, and the order of the residues does not matter. The triple residue is therefore linear in F_a, F_b and G_c:
>
>    > Res = κ³ · G_c V(ab → c) (F_a ⊗ F_b).
>
>    *Only the last vertex has no real momenta, and it is never asked to have them.* No other denominator vanishes there, because the legs of each blob move freely with its line fixed.
> 4. *The reverse.* At the same real momenta the reversed collision has the same lines, with the same positive energies, flying the other way: Res′ = κ³ (F_a′ ⊗ F_b′) V′(c → ab) G_c′. By step 1, Res′ = Res†, F′ = F†, G′ = G†. One line between two real collisions gives κ real. So
>
>    > (F_a† ⊗ F_b†) [V′ − V†] G_c† = 0
>
>    for all F_a, F_b, G_c. By step 2 these span the active strings. ∎
>
> **Which strings are active.** By (T), *a string with a non-zero vertex whose partner is active is active too.* Our quark is seen in collisions, and our graviton pulls it ((P), row 4). Let S → S′ + quark be a real collision. By (T), h + S → S′ + quark is not zero: so h is active. Let S → S′h be one that produces it, by (R0). If u is any string with N ≠ 0, L4 gives u + h → u, N times the identity at leading order. By (T), u + S → u + S′ is not zero: u is active. *So all strings of our world are active, copies and polarisations included.* The same with W or a gluon, active because they are seen, for the strings of L10. L4 uses neither (R) nor L5, so there is no circle.

*Fermions.* The tree is an operator on the space of many particles, and the adjoint reverses the order of everything at once. The residue and its adjoint carry the same sign.
*D = 4, three null legs.* The vertex has two branches, and conjugation exchanges them. V′ = V† compares V′ on one with V on the other, as in L10, step 2. The three neighbours are blobs with four legs, so no spinor is shared.

**De dónde sale (R0).** S = 1 + iT y S†S = 1 dan T − T† = iT†T. Un choque conexo de n cuerdas mide, a orden más bajo, g^(n−2). A la derecha, cortar *una* línea da ese mismo orden, pero solo justo encima de un polo. Cortar dos o más da g^n o menos. Luego, *fuera de los polos*, T = T†. Es (R0). *A mano.* No es invertir el tiempo: compara un choque con su contrario conjugado, y la ley sigue admitiendo un mundo donde el tiempo invertido no sea simetría.

## 3. Los peligros del encargo

| Peligro | Qué pasa |
|---|---|
| Usar la antipartícula antes de L10 | **No se usa.** En el choque y en su contrario, a los mismos momentos reales, viaja *la misma* partícula de energía positiva, en sentidos opuestos |
| Ramas de las polarizaciones | no hay: se comparan aplicaciones entre espacios, no números en una base |
| Masas iguales | 𝒳 lleva todas las copias; no aparece ninguna matriz c |
| Un factor c por cada cuerda | aparece si solo se miran cuatro patas, como sugería el encargo. Con la cuerda *también como pata de fuera*, c = 1 |
| Vértice nulo en un canal | no molesta: los choques de fuera son los que se quieran |
| Cuerda sin masa intercambiada | igual que las otras; solo se piden choques reales que la produzcan |
| ¿Llega un choque a *todos* los vértices? | con cuatro patas, no se puede certificar. Con nueve, a todos los de cuerdas activas |
| ¿Hace falta c > 0, i → i? | no. **Y aviso:** (R0) no fija el signo del intercambio. Un mundo donde todo se repele la cumple. La ley no lee ese signo |

## 4. Intentos de romperlo (R16613)

Escalares con acoplos constantes, en core_back.py. Uniones y separaciones se dan *por separado*, con flechas y sin antipartícula. Choques al azar en los que falla (R0), entre los que no son cero:

| Mundo | 2 → 2 | 2 → 3 | 3 → 3 | Qué enseña |
|---|---:|---:|---:|---|
| (R) vale | 0/6 | 0/6 | 0/6 | control |
| (R) vale, intercambios de signo contrario | 0/6 | 0/6 | 0/6 | el signo no se ve |
| todo por i | 0/6 | **6/6** | 0/6 | cae el primer ejemplo de core-onecut 3.6 |
| uniones × 3/2, separaciones × 2/3 | 0/6 | **6/6** | 0/6 | *n → n no basta, por muchos que se miren* |
| una especie de norma negativa | **3/6** | **1/6** | **2/6** | se ve si puede ir fuera |
| la misma, solo por dentro | 0/6 | 0/6 | 0/6 | no se ve |
| las pesadas con otra norma positiva | **6/6** | **6/6** | **6/6** | cae el segundo ejemplo, tipo Yang y Lee |
| la misma, solo ligeras fuera | 0/6 | 0/6 | 0/6 | **(R0) solo con lo ligero no basta** |
| una cuerda que solo traga, y no va fuera | 0/6 | 0/6 | 0/6 | *es la unión que ningún choque ve* |
| la misma, fuera, con (T) | **1/4** | **1/1** | **1/4** | (T) la descubre |

Cerca de un mundo con (R), con dos especies, hay 12 maneras independientes de estropearla. Los choques 2 → 2 ven 11; la que falta es la escala de la cuarta fila. Con 2 → 3 se ven las 12.

**Las tres partes de (R0) + (T) hacen falta:** cambiar el número de cuerdas; patas pesadas; y ninguna unión invisible.

**¿Es (T) una frase nueva?** *Creo que no, pero hay que decirla.* core-final la usa ya: L5, paso 4, toma el residuo en q² = 0 entre dos cuerdas pesadas *cualesquiera* y dice que no es cero. L10 y 4.3, paso 4, hacen lo mismo. La fila 2 dice que el residuo se parte en vértices entre partículas de la lista; (T) dice que entran *todos* los que hay, también donde ningún vuelo real fija el sentido. Es como «simple»: la misma fila, dicha entera. **Quien la cuente aparte tiene 30, con (R) o con (R0).**

## 5. Qué está medido y qué no

- **Medido:** que la probabilidad total se conserva, a las energías alcanzadas. *Conocimiento general; no abro fuente para una cifra.*
- **Deducido de ahí:** (R0), si la serie en la fuerza vale término a término.
- **Extrapolado:** (1) a cuerdas pesadas como patas de fuera. *A orden más bajo no se desintegran; más allá no son patas de verdad.* (2) A choques de tres que entran y dos que salen: pocas veces se miden directamente. (3) Los de prueba tienen hasta nueve patas.
- **Ayuda:** por la fila 2 basta con *un* conjunto abierto de momentos reales en cada choque, no todas las energías.
- **¿Y con solo patas ligeras?** Se llega a (R) salvo una matriz c hermítica por cada nivel pesado (*a mano; el programa muestra el caso*). Equivale a no saber la norma de lo pesado. No sirve en L7, que usa la norma de las vibraciones.

## 6. La cuenta

| | Antes | Ahora |
|---|---|---|
| Fila 5, segunda frase | (R): unir y separar son adjuntos, a momentos conjugados | (R0): la probabilidad se conserva en choques reales, a orden más bajo |
| Dónde se pide | donde nada puede ocurrir de verdad | donde los choques ocurren |
| Suposiciones con nombre | 8 | 8 |
| Frases | 29 | 29 |

**Qué lee ahora L10, paso 2.** Es el paso 2 del Lema R, con «activa» por «producida por uniones», y después V′ = V†. Los pasos 3 a 7 no cambian.

## 7. Estado y límites

| ID | Título propuesto | Estado |
|---|---|---|
| R16610 | Conservation of probability at lowest order in real collisions (R0), with rows 2, 4, 5 and 9, gives that every splitting is the adjoint of its joining, at complex momenta too, for all strings that take part in real collisions; no antiparticle, crossing or basis is used | heuristic, by hand; one author, unread |
| R16611 | Every string that our graviton pulls takes part in real collisions, if a non-zero joining is always seen in some collision (T); so (R0) can replace (R) in Lemmas 5 and 10 of core-final and in all that follows from them; the count stays 11 rows, 8 named assumptions, 29 sentences | heuristic, by hand; conditional on (T), (P), Lemma 4 |
| R16612 | (R0) follows from S†S = 1 order by order: a connected tree with n legs is hermitian away from its poles | heuristic, by hand; standard |
| R16613 | Collisions that keep the number of strings do not give (R): joinings times 3/2 and splittings times 2/3 pass all of them; 2 → 3 collisions see it. Neither do collisions with light outer legs only | symbolic: counting by hand, exact examples for scalars in core_back.py |
| R16614 | (R0) does not fix the sign of the exchange: a world where all exchanges have the opposite sign passes | symbolic, core_back.py |
| R16615 | A joining that no real collision sees passes (R0) and breaks (R): (T) is needed, and core-final uses it silently in Lemma 5, step 4 | symbolic, by reading; example in core_back.py |
| R16616 | Lemma 2, part F, of core-final seems to use that the adjoint of a joining field is again a local field of the family, (R) on the surface and off flight; Lemma R does not cover it | open question, by reading |

**Dependencias.** R16611 de R16610, R16615 y el Lema 4 (con (O)). R16610 corrige la lectura de R16305: sus dos ejemplos pasan todos los cortes, pero no (R0).

**Límites.**
1. Un autor, a mano. El programa solo comprueba álgebra de escalares: ni giros, ni masas en vuelo, ni las ramas de D = 4.
2. *Lo más débil:* que el residuo triple se lea con las flechas certificadas línea a línea (paso 3), y (T).
3. (R0) sigue siendo una suposición. Solo a orden más bajo.
4. No toca (O) ni las salidas del 8. No he cambiado core-final ni core-law.

**Fuente abierta.** [hep-th/9901145](https://arxiv.org/abs/hep-th/9901145), Miramontes, ecuación 7: M(ij → kl; s) = [M(kl → ij; s\*)]\*, *analiticidad hermítica*, para choques de dos en dos en dos dimensiones; dice que no pide invertir el tiempo. Es el paso 1 del lema en ese caso. *No cubre los vértices de tres patas ni más patas.*

**Mapa.** Ninguna cuerda cambia de estado. Ley: *vivo*.

**Siguiente paso exacto.** Que otro modelo lea el Lema R, paso 3: *¿puede el último vértice, sin momentos reales, leerse con otra flecha que no sea la de las tres líneas certificadas?* Y que el autor de core-final conteste a R16616: ¿quién es el segundo K en L2 F?
