**Lean comprueba aquí la ARITMÉTICA y la LÓGICA de la ley. No prueba física: cada frase física entra como hipótesis escrita. Decisión en 4D que cambia: la cadena 24 y 12 → 26 y 10 → no 8 → 4 ya no tiene saltos entre sus hipótesis; lo que quede por discutir está *en* ellas.**

- **Eslabón de la ley:** la cadena entera.
- **Impuesto:** once hipótesis con nombre (sección 2).
- **Deducido:** D = 4, con esas once y nada más.
- **Seguir o cerrar:** el teorema compila. Se cierra. Si la ley cambia de premisas, se cambia la hipótesis y se vuelve a compilar.

# core-lean1: el esqueleto de la ley, comprobado por una máquina

> **Nota del 31 de diciembre de 2026, integración 97.** El archivo de Lean sigue ya la cuarta edición: trece hipótesis, seis de ellas pasos a mano ([core-lean2](core-lean2.md)). R15340, R15346, R15348 y R15383 quedan sustituidas.

> **Nota del 31 de diciembre de 2026, integración 95.** Registrado como R15340 a R15348, con el estado «formal» solo para los teoremas citados por su nombre. Compilado otra vez en local, un archivo; GitHub no ejecuta Lean por sí solo. **Correcciones de [core-review20](core-review20.md):** una hipótesis pedía de más y se ha rebajado (R15383); hay además tres frases dentro de los tipos (R15387); el signo de la sección 3.2 ya está escrito: los niveles *se restan* (R15380), así que 4 > 3 hace falta; y «una vibración cuesta 1 y gira 1» es consecuencia, no condición (R15384). `HBalance` se queda como está: la da el dato «todos los quarks pesan» (R15405).

## Una página para el propietario

**La pregunta.** Tres veces apareció en la ley una frase que nadie había escrito. ¿Queda alguna? Un programa como Lean no acepta saltos: si falta una frase, la prueba no cierra.

**Respuesta.** *La cadena cierra,* con once frases. Al escribirla han salido **tres cosas que no estaban dichas** en la lista corta.

**Lo que la máquina ha comprobado.**

1. **24 y 12.** Con las dos primeras vibraciones basta: coste 1 y sitio 24, o coste 1/2 y sitio 12.
2. **26 y 10.** 24 ÷ 1 + 2 = 26. Después, 12 ÷ (1 + 1/2) + 2 = 10.
3. **No 8.** Quedan 12 − 6 × 3/2 = 3, y el color pide 8 ÷ 2 = 4. *Vale para cualquier número, no para una lista.*
4. **4.** La mano del quark deja 4, 8, 12… El tope quita del 12 en adelante, y el paso 3 quita el 8.

**Lo que faltaba por decir.**

- *El lado de 24 necesita una frase más:* «una vibración de la posición cuesta 1 y gira 1». Sin ella, la lista corta solo deja lados de 12.
- *La tabla de manos deja pasar D = 0.* Hay que decir que existe al menos una dimensión.
- *Para qué sirve el «4 > 3».* Solo para impedir que el color de un lado se reste del color del otro. Si pudieran restarse, D = 8 volvería.

**¿Sobra alguna frase?** *Ninguna de las once.* Quito una cada vez, y siempre hay unos números que cumplen las otras diez con D distinto de 4.

**Lo que NO ha comprobado.** Que esas once frases sean ciertas. *Ni que exista una cuerda así, ni por qué hay cuatro dimensiones.* Una máquina que dice «sí» a la lógica no dice nada del mundo.

**Confianza:** *la lógica, comprobada en Lean, en local, un archivo. Las frases, como estaban: a mano, con hipótesis.*

---

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R15340 a R15348, solo propuestas. Archivo: [CoreLaw.lean](../../../lean/FourDStrings/CoreLaw.lean). Base: core-partner sección 1, core-review18 (35dbbd70), core-law4 (84fc42ce), core-lasttwo sección 5 (39cd1ba3), core-d8join y core-review17. *No había core-review19 en el repositorio al escribir esto.*

## 1. El teorema final

`law_four`: si un mundo cumple las once hipótesis de la sección 2, entonces D = 4.

- Sin `sorry`, sin `native_decide`, sin axiomas nuevos. `#print axioms` da `propext`, `Classical.choice` y `Quot.sound`, *los tres habituales de Mathlib*.
- `consistent`: las once se cumplen a la vez con los números 24 + 12 y D = 4. *No se contradicen; no es una cuerda construida.*

| Paso | Teorema | Qué dice |
|---|---|---|
| Cierre | `closure_solved`, `closes_all` | n = 1 y n = 2 dan c = 24a y 2a + k + κ = 2; los demás n no piden nada nuevo |
| | `one_vibration_not_enough` | con n = 1 solo, el contenido queda libre |
| Giro propio | `own_spin_bound` | s² ≤ 4a(1 − a) ≤ 1 |
| Lados | `sides` | cada lado es (1, 24) o (1/2, 12) |
| Raros | `rare_sides_fail` | 18 y 6, con el nivel que pide su gravitón, no cierran en n = 1 ni en n = 2 |
| Topes | `ceiling_26`, `ceiling_10`, `le_ten` | con giro 1/2, D ≤ 10 |
| Color | `adjoint_room`, `no_octet_12` | sitio ≥ portadores ÷ 2 para todo nivel real |
| 12 + 12 | `no_half_half` | 3/16 > 1/8 |
| Suma | `trace_five`, `coefficients`, `weakSum_pos`, `unpaid` | 1/12 y 1/144; para *cualquier* lista de quarks y antiquarks |
| Mano | `volSq_table`, `hand_mod_four` | D es múltiplo de 4 |

## 2. Las once hipótesis, en palabras

*Condición* = número en core-law4 después de core-lasttwo: 12 en total. Allí la 11 es «se unen en un punto» y la 12 «las cuentas cierran».

| | Hipótesis en Lean | En palabras | Condición | Quién la justifica |
|---|---|---|---|---|
| 1 | `0 < D` | hay al menos una dimensión | 3 | *no estaba escrita* |
| 2 | `Anti` | en D impar no hay zurdos rápidos; en 2, 6, 10… el antiquark tiene la mano de su quark, y la W lo siente igual | 3 y 6 | core-review14; teorema conocido |
| 3 | `HandFact` | la W siente a un quark zurdo rápido y a ningún antiquark zurdo rápido | F2 | observado en 4D |
| 4 | `HNorms` | los niveles k y κ no son negativos | 5 | core-review18, 2.3 |
| 5 | `HCloses` | los empujones locales cierran en las vibraciones 1 y 2 | 9, 10 y 11, con 3 y 4 | core-partner 1.2; core-review18; core-lasttwo |
| 6 | `HGraviton` | una cuerda sin masa gira 2; N vibraciones giran como mucho N, y el giro propio s pesa al menos s²/2k | 1, 5 y 7 | core-partner 1.2, paso 10 |
| 7 | `HRoom` | posiciones y giro propio caben en cada lado | 3, 4 y 5 | core-law4, sección 3 |
| 8 | `HQuark` | alguna cuerda gira 1/2; las posiciones giran en unidades enteras | F1 y 8 | observado; core-law4, 3 |
| 9 | `HGluons` | *solo D = 8:* si parte de los gluones vive en un lado, allí hay un octeto que cabe; o bien llevan medio giro en los dos lados, y entonces tres portadores caben en lo que sobra | 5, 8 y 11; color SU(3) | core-review17, 2 y 4; lema de álgebra R14666 |
| 10 | `HPays` | *solo D = 8:* un solo campo paga las dos sumas en proporción a los niveles | 12, con 1 y 4 | core-d8join, 3 |
| 11 | `HBalance` | *solo D = 8:* tantos quarks como antiquarks zurdos, y solo 3 y 3̄ | F3 | observado en 4D |

Las hipótesis 4 a 8 se piden solo con D ≥ 4. *Es lo que hace honrado el caso pequeño:* D = 1 y 3 caen por impares, y D = 2 porque el antiquark tiene la misma mano. **La cuerda no entra ahí.** D = 0 cae solo por la hipótesis 1.

## 3. Lo que ha salido al escribirla

1. **Falta una frase en la versión corta del paso 1 (R15342).** Con «s² ≤ 2ka, y el gravitón suma 2» no sale la lista entera: sale solo (1/2, 12), porque en el lado de 24 no hay giro propio. Hace falta el giro de las posiciones. *core-partner la tiene en su paso 10, media línea: «Con una α en un lado, a = 1 ahí».* No es un fallo de la ley; debe ir en la lista.
2. **«4 > 3» trabaja menos de lo que parece (R15347).** Lo que usa la suma es que el nivel total del color no sea cero. En Lean lo escribo como *diferencia* entre lados, que es el caso peor. Entonces el 4 > 3 solo sirve para impedir que se cancelen. `need_gluons` da los números: 1 − 1 = 0, y la suma se paga. **Ese signo entre lados no lo he encontrado escrito** en los informes que he leído ni con una búsqueda en los de D = 8. Si los dos lados sumaran, el paso del 4 > 3 *sobraría*. Tal como está, la prueba vale en los dos casos.
3. **Un paso corto que conviene escribir en core-review17.** De «no hay gluones en el lado de 12» se pasa a «allí no hay color». Podría quedar una corriente de color que los gluones no sienten: a nivel 1 ocupa 2, y cabe en 3. *No hace daño,* porque lo que paga la suma es el nivel con que viven los gluones. Por eso `gL` y `gR` se definen así.
4. **El mismo k en tres sitios.** El nivel del cierre, el del peso s²/2k y el del sitio k·dim/(k + h) son un solo número. Eso usa que el giro propio es el grupo de giros *entero* a lo ancho. Está en la condición 10 («girar a lo ancho es una simetría»), pero no se decía que trabajase en el tope 10.
5. **F2 trabaja dos veces con la misma lista:** en la mano y en la suma. En Lean es una sola hipótesis.

## 4. Condiciones de la ley que no entran con un número propio

| Condición | Qué pasa |
|---|---|
| 2, interactúa poco | **no aparece.** Solo sirve para justificar las demás a mano |
| «orientada», en la 1 | **no aparece** |
| F4, quarks y W ligeros | **no aparece.** Es el permiso para leer F2 y F3 en D = 8 |
| 9 y 10, tirón igual y observador rápido | *no aparecen por separado:* solo a través de una ecuación, `HCloses` |
| 11, se unen en un punto | a través de `HCloses` y de `HGluons` |
| 1, «cerrada» | solo como «hay dos lados que se suman» |

**No quiere decir que sobren.** Quiere decir que quien quiera atacar la 2, la 9, la 10 o la 11 tiene que atacar *cómo se llega a esa ecuación*. Lean no lo ve.

## 5. Ninguna hipótesis sobra

Cada ejemplo cumple las otras diez. *Son números, no cuerdas.*

| Quito | D que vuelve | Teorema |
|---|---:|---|
| 1, al menos una dimensión | 0 | `need_one_time` |
| 2, antipartículas | 2 | `need_anti` |
| 3, la mano | 10 | `need_hand` |
| 4, normas positivas | 12 | `need_norms` |
| 5, el cierre | 12 | `need_closure` |
| 6, el gravitón | 12 | `need_graviton` |
| 7, que quepa | 12 | `need_room` |
| 8, giro 1/2 | 24 | `need_quark` |
| 9, los gluones | 8 | `need_gluons` |
| 10, las sumas | 8 | `need_sums` |
| 11, color equilibrado | 8 | `need_balance` |

## 6. Lo que Lean no comprueba

- Que la gravedad y la unión en un punto den `HCloses`. *Es la parte más nueva y la que tiene menos lectores.*
- El teorema de las antipartículas. Lean comprueba el signo −(−1)^(D(D−1)/2) y su tabla; que ese signo decida la mano es matemática conocida que entra como hipótesis.
- El lema de álgebra de Astra (R14666), dentro de `HGluons`.
- Que haya un solo campo que paga, y que pague en producto.
- Las fórmulas k·dim/(k + h) y h/(k + h), que uso como definiciones.
- Que exista una cuerda con estos números.

## 7. Cómo se comprobó, y límites

- Lean 4.37.0-rc2 con el Mathlib ya compilado de la máquina, solo lectura. Un archivo, 5 segundos, 1,8 GB, sin errores ni avisos. **Comprobado en local, un archivo.** No he compilado el proyecto entero; GitHub no ejecuta Lean solo.
- Un autor. *Lo que hay que leer no es la prueba, sino si cada hipótesis dice lo que el informe quería decir.*
- No reclamo novedad: la aritmética es de los informes citados.
- Ni pytest ni compilación completa.

## 8. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R15340 | The arithmetic and logic of the law 24, 12 -> 26, 10 -> not 8 -> 4 close from eleven explicit hypotheses; proves no physics | formal: `CoreLaw.law_four` |
| R15341 | Closure on the first two vibrations, nonnegative levels and a graviton of total turn 2 leave only sides (1, 24) and (1/2, 12) | formal: `CoreLaw.sides`, `closure_solved`, `closes_all` |
| R15342 | With own spin only (s^2 <= 2ka) the side of 24 is lost; "a vibration of the positions costs 1 and turns by 1" is a needed hypothesis | formal: `CoreLaw.own_spin_only_gives_12` |
| R15343 | Ceilings: D <= 26 on a side of 24, D <= 10 on a side of 12, and a string of spin 1/2 needs a side of 12 | formal: `CoreLaw.ceiling_26`, `ceiling_10`, `le_ten` |
| R15344 | An adjoint of weight at most 1/2 needs k >= h and content at least dim/2 for every real level; the octet does not fit on a side of 12 in D = 8 | formal: `CoreLaw.adjoint_room`, `no_octet_12` |
| R15345 | The sign -(-1)^(D(D-1)/2) is +1 in even D exactly for D = 2 mod 4, and with the hand of the quarks D is a multiple of 4; D = 0 must be excluded by hand | formal: `CoreLaw.volSq_table`, `hand_mod_four` |
| R15346 | The eleven hypotheses hold together for one set of numbers, and none is implied by the other ten | formal: `CoreLaw.consistent`, `need_one_time` to `need_balance` |
| R15347 | In the D = 8 step the bound 4 > 3 only forbids that the colour levels of the two sides cancel; without it the numbers pass | formal for the numbers: `CoreLaw.need_gluons`; the relative sign of the two sides is heuristic |
| R15348 | Weak coupling, "oriented" and light quarks and W leave no number of their own in the chain; equal pull, one fast observer and pointlike joining enter step 1 only through one equation | symbolic, by reading the hypotheses |

**Dependencias:** R15340 de R15341, R15343, R15344 y R15345; R15341 de ninguna; las hipótesis se justifican en R15082, R15180 a R15187, R15240, R15241, R15161, R15163, R15126 y R14963. Libre: R15349 a R15359.

**Enmiendas propuestas:** core-law4, sección 1: añadir a la 7 «una vibración de la posición cuesta 1 y gira 1», y a la 3 «al menos una dimensión». R15161: nota «ver R15347».

**Mapa:** ninguna cuerda cambia de estado. Ley, tronco: *vivo*.

## 9. Siguiente paso

Escribir y comprobar a mano el *signo* con que el campo de dos índices siente el color de cada lado (punto 3.2). Decide si el paso «4 > 3» hace falta o sobra.
