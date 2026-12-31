**LOS PASOS B, D, E Y G DEL LEMA 2, Y EL LEMA 1, SALEN OTRA VEZ. Ninguno se rompe.** **Pero el lema da *un* número c, no *el* número c: la energía local T no es única, y el Lema 7 solo vale con una elección buena. Falta una frase; no es una suposición nueva.** **La partición de (T) se tiene, y «4, 8, 12, …» no usa la segunda mitad. El ejemplo de D = 30 que la apoya NO es legal como está escrito: rompe la fila 11. Hay otro que sí sirve, en D = 4.** *Mismo modelo que el autor. A mano, con un control exacto.*

> **Nota del 31 de diciembre de 2026, integración 103.** Registrado como R16868 a R16874. El arreglo del lema 7 que toma core-final es el equivalente de core-review39 (R16888).

- **Eslabón de la ley:** el Lema 2, «cada lado tiene sus Lₙ con un número c», del que cuelgan 24, 12, 26 y 10; y (T). **Decisión en 4D que cambia:** qué puede decir la octava edición que está comprobado.
- **Impuesto:** las filas y las ocho suposiciones de core-final @ 2e89b202, secciones 0 y 5.
- **Deducido:** Lema 1; Lema 2 B, D, E, G; que se puede elegir T para que el Lema 7 valga; que sin la segunda mitad de (T) caen 24 y 12.
- **Seguir o cerrar:** se cierra. Sigue un pase de texto de core-final (sección 6).

*Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R16868 a R16874, propuestas. No reclamo novedad. Mi deducción, guardada antes de abrir las pruebas: [core-review40-own.md](core-review40-own.md) (commit 1ac75b2a). Programa: [core_review40.py](../scripts/core_review40.py), segundos.*

## Veredictos

| Paso | ¿Se sigue? | Frase que falta | Quién lo ha leído |
|---|---|---|---|
| Lema 1 | **sí** | «casar los niveles» no es uno de los descartes de la fila 4: no conmuta con α. Solo redacción | autor; yo |
| L2 B | **sí** | que estirar el anillo entero hace, en cada trozo, lo que dice la densidad (fila 11, dicha entera) | autor; core-blind2, core-seen, yo |
| L2 D | **sí** | cita (J): «es un número» sale de ahí | los mismos |
| L2 E | **sí** | cita (J) para O₃. **Y: T no es única** (sección 2) | los mismos |
| L2 G | **sí** | cita la vuelta de B, no solo A | los mismos |
| **L7** (fuera del encargo) | **solo con T bien elegida** | **«T se elige de modo que las corrientes S y U no tengan término en n² con Lₙ»** | yo |
| (T): «se nota» se deduce | **sí** | – | core-seen; yo |
| (T): «es la unión» no se deduce | **sí**, con otro ejemplo | el de D = 30 rompe la fila 11 | core-seen; yo |
| «4, 8, 12, …» no usa la segunda mitad | **sí** | (R) hay que decirla de los *vértices* | core-seen; yo |
| core-opening: la tercera colocación | **sí** | es una cota, no el valor | su autor; yo |

*Todos los de la última columna son del mismo modelo. Astra dice que no ha rehecho B, D, E, G.*

## Media página, por pasos

1. **La pregunta.** Decimos que en cada lado de la cuerda los temblores llevan una cuenta, y que esa cuenta tiene un número, c. De él salen 24 y 12. Nadie de fuera había rehecho cuatro de los siete pasos.
2. **Lo que he hecho.** He leído solo qué se afirma. He escrito mi camino, lo he guardado y luego he comparado. *Coinciden.*
3. **Lo que ha aparecido.** Para contar temblores hay que decir cuánta energía hay en cada punto. La energía total es una. **Su reparto entre los puntos, no.** Si dentro de la cuerda circula una corriente, se puede pasar energía de un punto al vecino sin cambiar el total.
4. **Qué cambia con el reparto.** El número c. Con un reparto torcido, un lado de 24 dice tener más de 24. *La física es la misma; la etiqueta, no.*
5. **Dónde duele.** Más adelante una ecuación usa c y olvida un término que solo es cero con el reparto recto. Con el torcido da un resultado falso.
6. **El arreglo.** Siempre hay un reparto recto, y se elige ese. *El 24 y el 12 no cambian.*
7. **La otra pregunta.** ¿Están los choques hechos de las uniones de cuerdas? Hay que pedirlo. El ejemplo que se daba tenía 28 temblores y pagaba 1. **Las condiciones piden que 28 temblores paguen 28/24.** Hay otro ejemplo que sí las cumple.

## 1. Comparación con las pruebas

- **Lema 1.** Igual. El texto añade N y N + m quantos; yo resuelvo N − N̄ + Δ = 0.
- **B.** El texto promedia en ln ℓ entre R y 2R y saca una subsucesión. Necesita que todo sea continuo en ℓ, y para eso las familias finitas de (W₀) y (O). Yo tomo una media invariante sobre todas las longitudes: el grupo es abeliano y no hace falta continuidad. *Los dos caminos valen; el mío no usa ahí las familias finitas.* La mitad «no se apaga» de (S′) entra solo en la vuelta: lo que mata la calma es cero.
- **D.** Igual. Solo queda fijada la parte real de la talla, como vio core-seen.
- **E.** Igual, punto por punto. El texto no nombra (J) en D ni en E, y su sección 5 dice que (J) solo se usa en A. *También aquí hace falta*: B no dice que la calma sea única, luego «constante» no es «número» sin ella. Si algún día sale (J), su sustituto debe cubrir D y E; el de core-review37, piezas irreducibles, lo hace.
- **G.** Igual. *De regalo:* con H = ∫h, el coste de cada lado es c/24, sin esperar al Lema 7. Ya estaba en core-road2 (R16461).

**Intentos de romperlos.**

| Teoría de superficie | Resultado |
|---|---|
| lado con una posición interna sin límites | no hay estado de calma con norma: B no arranca. La fila 4 la prohíbe. *No es un hueco* |
| posiciones giradas | T no cambia de signo; la calma girada difiere en 1/ℓ y da la misma recta |
| corrientes SU(2) de cualquier nivel | todo se tiene; O₃ es un número |
| **corriente central, T + λ∂J** | **A a E y G valen también para ella, con c + 12λ²k.** Ver sección 2 |
| infinitos campos de un mismo peso | en B, D, E y G solo entran T y polinomios fijos: se tienen. *El daño sería en F* |

## 2. T no es única, y el Lema 7 lo nota (R16869, R16870)

1. Sea J una corriente del lado, de nivel k. T_λ = T + λ∂J, con λ real, es local, hermítica y de peso 2. Da la misma H y la misma P. Cierra Virasoro con **c_λ = c + 12λ²k**. Sus modos son Lₙ + iλnJₙ.
2. El empujón Q del Lema 6 es un operador dado. Escrito con T_λ, aparece solo una corriente U = −λJ, de nivel κ = λ²k. *Es la forma del Lema 6, sin nada que la prohíba.*
3. El Lema 7 dice 2a + k + κ = 2. Con T_λ, a sube en κ/2 y κ entra una vez más: sale 2a + 2κ en vez de 2a. **Falla por 2κ.**
4. *Qué falta.* El cruce entre Lₙ y U₋ₙ. Con T_λ, [L′ₙ, J₋ₙ] tiene un término iλk·n². La tabla del Lema 7 no lo lleva; vale +2κn³ y arregla la cuenta.

*Programa, dos posiciones y una corriente, λ = 2/5, n = 1 a 5: el valor exacto coincide con la tabla para T, y se aparta en 2κn³ justo para T_λ.*

**Corrige a core-seen, sección 4:** «el cambio de c con λ no engaña a la ley: L6 y L7 ya llevan ese término». *Llevan U, pero no el cruce.* Tal como está, el texto concluiría κ = 0 de una cuenta que no es la de esa T.

**El arreglo, sin suposición nueva.** Las corrientes S y U que salen en el Lema 6 son finitas y de norma positiva. El término en n² de [Lₙ, S₋ₙ] y [Lₙ, U₋ₙ] se quita sumando a T la derivada de una combinación de ellas: el coeficiente es real y la matriz de niveles se puede invertir.
- La T nueva cumple todo A a E y G. Q no cambia; solo cambia cuánto de Q se llama U.
- Entonces la tabla del Lema 7 está completa. c = 24a y 2a + k + κ = 2 se tienen, y el Lema 8 sigue igual: (1, 24) o (1/2, 12).
- En D > 4 solo hay que mirar U: S lleva índices y no puede tener ese término. En D = 4 el giro S tiene un solo componente y sí podría.

*Lo mismo conviene en el Lema 4 para sus corrientes C y K, porque E2 pide campos sin ese término.* No he rehecho los Lemas 4 y 6 con esto.

**Una pista, no comprobada, para la pregunta abierta de F** («¿existe una V buena?»): elegir T sin término en n² con ninguna corriente. En el ejemplo de una corriente, eso devuelve λ = 0 y la calma quieta. No sé si basta siempre.

## 3. La partición de (T)

**«Se nota» se deduce. Sí (R16871).** He rehecho las cuatro líneas de core-seen.
- Con P real y P² = −M² siempre hay momentos complejos p_a y p_b en las masas pedidas, también con masas cero o iguales.
- El residuo de ab → ab es Σ|V|² sobre las cuerdas de esa masa, con norma positiva a P real. No es cero.
- Usa la primera mitad, (T1), las filas 2, 4, 5, 9 y (R). No hay círculo.

**El ejemplo de D = 30, fila por fila (R16872).**

| Fila | ¿La cumple? |
|---|---|
| 1, 3, 4, 5 | sí |
| 2, (T1) | sí: polos simples en masa cero |
| 7 | el gravitón está; pero (P) pide su primer acoplo «de L3», que es entre cuerdas *con masa*, y ahí ninguna choca. **Se arregla:** se deja que la gravedad tire de una cuerda pesada sin giro |
| 9 | sí. Además, los niveles pesados llenan giros de SO(29): 28 posiciones por lado son las de 29 menos una torre, y esa resta deja grupos enteros en todo nivel con masa *(a mano)* |
| **11** | **no.** H es suma de densidades: el anillo en calma pesa entonces −28/24 por lado, no −1. Es R16461: contenido = 24 × coste |
| 12, (O) | con coste 1 sobra además un factor ε ln ε, que N(ε) = 1 + λε + … no admite *(a mano)* |

**Sin el coste 1 no se arregla gratis.** Más de 24 posiciones piden coste mayor que 1. Con 28 posiciones y dos SU(2) de nivel 4 por lado el contenido es 32, el coste 4/3, y hay gravitón (1 + 1/3 = 4/3). Pero aparece una cuerda con dos índices y masa al cuadrado negativa, que no llena ningún giro relativista. Solo pasa si la fila 9 calla sobre las cuerdas que no chocan.

**El ejemplo que sí sirve ya estaba en casa** (R16464, core-road2). D = 4; en cada lado, las dos posiciones, una más en un círculo, y SU(2) de nivel 7. Contenido 3 + 7/3 = 16/3 = 24 × 2/9. Coste 2/9. Al lado, los choques de la gravedad en D = 4 a orden más bajo.
- Cumple la fila 11, y sus niveles pesados llenan giros. *Lo tomo de core-road2; no he repetido su programa.*
- (O) no lo mata: hoy no fija s, y s = 2 solo sale pasando por (T2).
- Conclusión: **(T2) no se deduce, y sin ella caen 24 y 12.** Que caiga también el tope 26 solo tiene el ejemplo sucio del párrafo anterior.

**«4, 8, 12, …»: ¿qué redacción es la buena?** La de core-seen. El Lema 10 y 4.1 hablan de vértices de choques, polos, normas y cargas. No miran la superficie. Usan T1: en su paso 3 la suma lleva todas las cuerdas de esa masa. **La séptima edición («sin ella cae todo, también 4, 8, 12, 16…») es cierta de (T) entera y engaña.** Texto: «sin la primera mitad cae todo; sin la segunda caen 24, 12, 26, 10 y "no 8", y queda 4, 8, 12, …». *Un cuidado:* (R) está dicha de uniones; para esta mitad hay que decirla de los vértices.

## 4. core-opening, en una línea

**Sí:** ‖e^(−tH₁)⟨g|V†φ‖ ≤ e^(tE_g)‖g‖·‖e^(−tH)V†φ‖, porque ⟨g| es un estado de energía E_g y proyectar no aumenta la norma; da la cota que pide la fila 12, no el exponente c/36.

## 5. Límites

- Mismo modelo que el autor, y no ciego del todo: vi el paso A y los primeros 160 caracteres de cada paso, y conocía los resúmenes del plan.
- No he rehecho A, C, F ni (J). He leído core-final @ 4dd2e5b8 solo en (T), D, E, G y el Lema 7: *la falta del Lema 7 sigue ahí.*
- El programa comprueba la cuenta con una corriente libre. Que el arreglo valga con S y U a la vez está hecho a mano.
- La fila 12 y (O) de los ejemplos, a mano, sobre la teoría usual de superficies.
- Ejecutado: el programa y `ruff` sobre él. Ni pytest ni Lean.

## 6. Textos para core-final

1. **Final de L2 E:** "*T is not unique: with a current J of the side, T + λ∂J serves as well, with c + 12λ²k. We choose T so that [Lₙ, S₋ₙ] and [Lₙ, U₋ₙ] have no n² term, for the finitely many currents of Lemmas 4 and 6: add to T the derivative of a combination of them; the matrix of levels can be inverted.*"
2. **L7, tras la tabla:** "*The products of L with U leave nothing, by that choice of T. With another T they give 2κn³ (core_review40.py).*"
3. **L2 D y E, y la fila (J) de la sección 5:** añadir que (J) se usa también ahí.
4. **Fila 11:** "*stretching a whole ring does on each piece what that density does.*"
5. **Sección 8, (T2):** cambiar el mundo de 30 dimensiones por: "*a surface in D = 4 of content 16/3 and cost 2/9 (R16464), beside lowest-order gravity.*"
6. **core-law, (T):** la frase de la sección 3.

**La cuenta no cambia.** *Quien cuente cláusulas tiene una más, la del punto 4.*

## 7. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R16868 | Lemma 1 and steps B, D, E, G of Lemma 2 of core-final @ 2e89b202 follow from the rows and named assumptions; an invariant mean over lengths removes the need for continuity in B; (J) is also used in D and E | symbolic, by hand; second derivation by the same model, not fully blind |
| R16869 | The local energy of a side is not unique: T + lambda dJ passes steps A to E and G with c + 12 lambda^2 k, so Lemma 2 gives a number c for a choice of T | symbolic, by hand; extends R16783 |
| R16870 | Lemma 7 omits the L-U cross term: for T + lambda dJ its table misses 2 kappa n^3 and 2a + k + kappa = 2 fails; choosing T so that S and U have no n^2 term with L_n repairs it with no new assumption, and 24 and 12 stand | symbolic; core_review40.py exact for one free current; corrects section 4 of core-seen |
| R16871 | "What can join is seen" follows from (T1), rows 2, 4, 5, 9 and (R), and "4, 8, 12, ..." uses (T1) but not (T2) | symbolic, by hand; second reader of R16778 and R16779, same model |
| R16872 | The example of R16781 (28 free positions, cost 1, D = 30) breaks row 11 as worded, because content = 24 x cost (R16461) | symbolic, by hand; amends R16781 |
| R16873 | (T2) is still not deducible: the surface of R16464 (D = 4, content 16/3, cost 2/9) beside lowest-order gravity obeys the other rows; for D above 26 the only example found has a two-index string of negative mass squared | heuristic, by hand; depends on R16464 |
| R16874 | Growth with one outgoing leg held follows as a bound from growth with both legs free | symbolic, by hand; second reader of core-opening |

**Dependencias:** R16870 de R16869; R16872 de R16461; R16873 de R16464 y R16872. **Libres:** R16875 a R16887. **Mapa:** ninguna cuerda cambia. Ley, tronco: *vivo*.

**Siguiente paso.** Los seis textos en el próximo pase de core-final. *Pregunta exacta para Astra:* ¿quitar a T el término en n² con todas las corrientes basta para que la calma quede quieta bajo ∫x²T?
