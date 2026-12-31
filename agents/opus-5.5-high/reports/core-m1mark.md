- **Eslabón de la ley:** paso 3, la marca del tres. **Decisión en 4D que cambia:** M1 puede servir de ejemplo del paso 3, pero su marca no se usa para restringir masas ni protón.
- **Impuesto:** la cuerda M1 (551D40AD725A) y su lista guardada de 272 campos y 959 choques.
- **Deducido:** toda partícula con mano de M1 lleva algún resto de tres; ninguna fuerza lo lleva. Hacen falta al menos dos cuentas a la vez. Las cuentas son fases de las fuerzas de más.
- **Seguir o cerrar:** la pregunta **se cierra**. En P1 y P2 los valores borran las cinco cuentas.

# core-m1mark: ¿lleva M1 la marca del tercer paso?

> **Nota del 31 de diciembre de 2026, integración 91.** Las 82 lecturas de `core_filter70.py`, repetidas con los dos arreglos: 0 diferencias (R14620). «Guardan el protón 6, no 21» estaba mal dicho: la regla la tienen 21.

> **Nota del 30 de diciembre de 2026, integración 89.** Registrado como R14360 a R14368. `core_m1mark.py` repetido, misma salida; las lecturas de `core_filter70.py`, no.

## Una página para el propietario

**Veredicto: solo en parte.** La materia de M1 sí distingue materia de antimateria contando de tres en tres. Pero no con *una* cuenta, ni con una regla nueva, y hoy no queda nada de ella.

**Paso a paso.**

1. **La marca que buscábamos.** M1 gira tres planos. La media vuelta mueve dos; el tercero lo deja quieto. En ese plano cada campo tiene un resto: 0, 1 o 2. En cada choque los restos suman 0, 3 o 6.
2. **¿Se cumple?** Sí: en los 959 choques guardados, sin un fallo. Las fuerzas llevan 0. La antipartícula lleva el contrario: 1 y 2.
3. **¿La lleva toda la materia?** No. De 31 quarks y leptones con mano, 11 llevan 0.

| | Q | u | d | L | e |
|---|---|---|---|---|---|
| Copias con mano | 4 | 3 | 10 | 9 | 5 |
| Con resto 0 en el plano 3 | 1 | 1 | 3 | 4 | 2 |

4. **Hay más cuentas.** M1 tiene cinco cuentas de tres: la del plano, dos que dicen en qué clase nace el campo y dos que dicen cómo responde a los dos giros.
5. **Con las cinco, ninguna se escapa.** Los 264 estados con mano llevan algún resto distinto de 0. Con una sola cuenta siempre se escapa alguno. *Con dos bien elegidas, ninguno.*

**¿Es una regla nueva?** No. Las cinco cuentas se leen en las cargas de las fuerzas *de más*, las que no son el color, la débil ni Y. No salen del color. Lo que ellas prohíben ya lo prohibían esas fuerzas.

**¿Qué hace por las masas y el protón?** Poco. Con todos los valores apagados, las cinco cuentas solas dejan pasar 2 de las 72 masas posibles de los up. No protegen al protón: dejan un choque u u d e y cinco u d d.

**¿Y en nuestro mundo?** En P1 y P2 los 37 valores encendidos borran las cinco. Solo queda la paridad de materia, que es de dos en dos.

| | |
|---|---|
| **Impuesto** | M1, sus dos operaciones, su lista |
| **Observado** | el quark no es el espejo de su antiquark |
| **Deducido** | todo lo que tiene mano lleva un resto de tres; está fuera del color, la débil e Y |
| **Contraejemplo** | «una cuenta basta»: L 5.0, L 82.0, d 81.0 y e 8.0 llevan 0 en las nueve versiones de la cuenta del plano |

**Qué significa para la ley.** M1 *ilustra* el paso 3: su materia con mano se distingue por treses. No lo *explica*, y no da una prueba para un experimento.

*Comprobado por código, con enteros exactos, sobre la lista guardada. Un autor, sin revisar.*

---

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. IDs R14360 a R14368, propuestos. Nivel árbol. Programa: [core_m1mark.py](../scripts/core_m1mark.py), 20 segundos; salida: [core_m1mark.txt](../data/core_m1mark.txt).

## 1. La hipótesis de R14165: se cumple

M1 se divide por dos operaciones (`core-m1law`):

- A, orden 6: giro derecho (1, 1, −2)/6; intercambia dos parejas de planos a la izquierda, con fases.
- B, orden 3: giro derecho (1, −1, 0)/3; solo fases a la izquierda.

B no gira el plano 3. La media vuelta A³ tampoco: −2 × 3/6 = −1 vuelta. Ninguna lleva desplazamiento derecho en la definición. *Control en la lista:* en las clases sin tercio de A el momento derecho del plano 3 es cero en todos los campos.

## 2. Las cinco cuentas (R14360, R14361)

| Cuenta | Qué lee |
|---|---|
| p3 | clase del momento derecho en el plano 3 |
| a, b | clase A^a B^b del campo, módulo 3 |
| tA | J1 + J2 + J3: fase del estado derecho bajo el tercio de A |
| tB | J1 − J2: fase bajo B |

J_k es el giro del plano k, como en `core-rules23`. Cada término de W suma 1 en cada J, así que tA y tB suman 0. Son 3⁵ = 243 restos posibles; en la lista salen 46.

**Tabla completa.** Orden de las cifras: p3, a, b, tA, tB. El asterisco marca los campos sin número neto en su carga completa.

| Campo | Restos |
|---|---|
| Q | 34.0 01121 · 117.0 11211 · 126.0 12010 · 41.0 21100 |
| u | 36.0 01121 · 98.0 11000 · 42.0 21100 |
| d | 81.0 00012 · 21.0* 00100 · 22.0 00220 · 74.0 02200 · 96.0 11012 · 30.0 y 30.1 11111 · 127.0 12010 · 102.0 21000 · 55.0 21200 · 66.0 22110 |
| L y Higgs down | 5.0 y 82.0 00012 · 15.0 00111 · 53.0 01222 · 39.0 y 39.1 11100 · 128.0 12010 · 103.0 21000 · 43.0 21100 |
| e | 8.0 00012 · 38.0 01121 · 99.0 11000 · 45.0 y 114.0 21100 |
| Q espejo | 49.0 21212 |
| d espejo | 77.0 00020 · 29.0* 00200 · 105.0 01010 · 97.0 01022 · 46.0 01110 · 108.0 11112 · 50.0 21212 · 75.0 22210 |
| Higgs up y L espejo | 78.0 00020 · 14.0 00111 · 106.0 01010 · 37.0 01121 · 125.0 02000 · 51.0 21212 |
| e espejo | 11.0 00010 · 71.0 12222 |
| Octeto y triplete débil | 00111 los dos |

*«Con mano» quiere decir aquí: número neto distinto de cero en la carga completa, fuerzas de más incluidas. Por eso cuentan también los espejos y casi todos los neutros. Las cuatro Q y los diez d incluyen los que luego se unen a un espejo.*

**Recuentos.** Con mano: 264 componentes. Sin ningún resto: 0. Con p3 = 0: 128. De los 8 sin mano, 2 no llevan ninguno. *Esto responde, para M1, a lo que R14140 y R14165 dejaban abierto: la carga existe, se suma como las horas y es de tres.*

**¿Depende de cómo se escriba? (R14362)**

- p3 no es única. Se le puede sumar una clase: p3 + x·a + y·b, nueve versiones. Los ceros entre los 31 van de 9 a 17.
- Entre las 121 cuentas posibles, la mejor es p3 + tA: se le escapan dos d (66.0 y 74.0). Ninguna los cubre todos.
- Lo que no depende de la elección es el resto de cinco cifras y si es cero o no.
- «Materia 1, antimateria 2» no vale en M1: las cuatro Q llevan p3 = 0, 1, 1 y 2.

## 3. ¿Es nuevo? No (R14363)

| ¿Se puede escribir con… | p3 | a, b, tA, tB |
|---|---|---|
| centro del color, centro de la débil e Y? | no | no |
| lo mismo y todas las cargas de los grupos ocultos? | no | no |
| las cargas de fuera de color, débil e Y? | **sí** | **sí** |

Es exacto en los 272 campos. No es la clase de R13280: aquella cambia W, y estas no.

**Prueba a mano para p3, a cualquier masa.** *Vale para toda cuerda con la izquierda girada por una operación cuyo orden no sea múltiplo de tres.*

1. La clase del plano 3 a la derecha va pegada a una clase d de la izquierda.
2. El intercambio ν deja quieta la clase derecha; luego ν d y d difieren en un vector de la red.
3. Tomo u = 2(d + ν d). Es invariante, y su clase es 2 × 2 = 4 veces la de d; de tres en tres, la misma. *Con orden n se suman las n imágenes y se multiplica por el inverso de n módulo 3; por eso n no puede ser múltiplo de tres.*
4. u · p, con p la carga del estado, da p3 en la parte sin girar. En las clases giradas añade un múltiplo de a y de b.
5. u es invariante: es una dirección de las fuerzas que quedan. La cuenta es una fase suya. Las fuerzas llevan 0. ∎

*Comprobado con ocho vectores u y los 272 campos.* Con la izquierda quieta ya se sabía (R14100); el intercambio, de orden dos, no lo estropea.

## 4. Qué permite, qué prohíbe y qué queda (R14364, R14365)

**Con todos los valores apagados.** Los campos d y L incluyen los que se irán con un espejo.

| Término | Combinaciones | Pasan las cinco cuentas | Pasan también las cargas | Y las reglas de los planos |
|---|---:|---:|---:|---:|
| Q u H | 72 | 2 | 1 | 1 |
| Q d L | 396 | 9 | 5 | 4 |
| L e L | 225 | 5 | 0 | 0 |
| u d d | 198 | 5 | 4 | 3 |
| Q Q Q L | 180 | 0 | 0 | 0 |
| u u d e | 330 | 1 | 1 | 1 |

*Combinaciones de campos permitidas, no coeficientes.* Ninguna cuenta prohíbe algo que las cargas dejaran pasar: es una comprobación del §3.

**En los puntos guardados.** P1, P2, sus seis versiones a siete campos y los tres de `core-m1ten`: los campos encendidos generan los 243 restos. No queda ninguna cuenta de tres. La parte finita que dejan es de orden dos: la paridad de materia. Las masas ligeras y el protón no reciben ninguna regla de esta marca.

## 5. El reloj de cuatro (R14366)

No viene de la media vuelta: mueve dos planos, un espinor avanza ±1/4 ± 1/4 = 0 o 1/2 de vuelta, y queda un signo, nunca un cuarto.

## 6. `core_filter70.py`, corregido (R14367, R14368)

**Había dos defectos, no uno.**

1. `lists` y `search` unían un doblete débil de carga ±1/2 consigo mismo. Su tabla de masas es antisimétrica: un número impar deja uno sin masa.
2. `lost` miraba solo las cargas y olvidaba el reloj. Unía un doblete de hora 1 con uno de hora 0. *Con solo el primer arreglo, `lost` seguía diciendo que todos pesaban.*

**Cuerdas, de 70, que pasan cada filtro.** Entre paréntesis, lo publicado cuando cambia.

| Protección | Existe | D = 0, sin fuerza de más | Parejas inofensivas | Toda pareja puede pesar |
|---|---|---|---|---|
| Paridad de materia | 50 | 32 | 1 | 1 |
| Paridad bariónica | **0** (39) | **0** (24) | **0** (18) | **0** (17) |
| Paridad leptónica | **0** (34) | **0** (11) | **0** (7) | **0** (7) |
| Trialidad bariónica | 31 | 2 | 2 | **0** (1) |
| Trialidad bariónica y leptónica | 24 | 4 | 4 | **2** (3) |
| Materia y leptónica juntas | **0** (30) | **0** (1) | **0** (1) | **0** (1) |
| Materia y trialidad bariónica | 25 | 0 | 0 | 0 |
| Materia y trialidad leptónica | 20 | 0 | 0 | 0 |
| Leptónica y trialidad bariónica | **0** (19) | 0 | 0 | 0 |
| Bariónica y trialidad leptónica | **0** (19) | 0 | 0 | 0 |

*Las casillas que el defecto no toca salen iguales a las publicadas. Es el control.* «Existe» incluye aquí que las parejas se puedan casar hora a hora, como en el programa original.

- **R11902:** por alguna protección quedan **6** cuerdas, no 21: las lecturas 23, 45, 49, 60, 62 y 78. Con toda pareja pesada, tres: 23, 45 y 49.
- **R11903:** de tres cuerdas quedan **cero**. Las lecturas 3, 34 y 59 pierden su paridad. Las tres que aún llegan a ese filtro (23, 45, 49) ya constaban sin punto común de D y F. *Aquello fue una búsqueda, no una demostración; no la he repetido. La corrección solo quita casos.*
- **M59:** con paridad bariónica exacta pesan 14 de 16 dobletes de carga ±1/2 y dos no, a cualquier orden. Igual en la 3 y la 34 (6 de 8) y en M58 con paridad leptónica (10 de 12). El error 0,21 de R11904 ya contaba esos dos sin masa. M59 sigue **en reserva**, ahora sin protección completa del protón.
- **M56:** no cambia. Su paridad de materia pasa el filtro corregido.
- **Precisión a `core-protonthree`:** decía que el fallo no toca a las trialidades. El primero no; el segundo sí: la 62 ya estaba fuera, la 49 pierde la trialidad bariónica y la 78 la doble.

**Límites.** Para las masas se miran como mucho 12 juegos de campos por cuerda y protección, como en el original. `fall` y `pairs_at` ya no unen un doblete consigo mismo, pero no excluyen ciclos impares; no he repetido sus tablas. Tras encenderse el Higgs esos dobletes podrían pesar algo.

## 7. Límites

- Todo sale de la lista guardada; no he recalculado el espectro ni los choques.
- «Toda materia con mano lleva resto» es un recuento en M1, no un teorema para izquierdas giradas.
- «Fuera de nuestras fuerzas» está comprobado en los campos sin masa. La prueba del §3 vale a cualquier masa, pero solo dice que es una fase de las fuerzas.
- No he buscado otros puntos donde sobreviva alguna cuenta.

## 8. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R14360 | M1 meets the hypothesis of R14165; the count modulo 3 of its third right plane adds to zero in the 959 stored couplings, is zero on the forces and is not zero on 20 of its 31 handed Q, u, d, L, e | numerical, exact integers |
| R14361 | In M1 five counts modulo 3 are read from the right side; each of the 264 handed components has at least one that is not zero | numerical, exact integers; stored list |
| R14362 | In M1 no single count modulo 3 marks every handed quark and lepton (the best of 121 misses two d); two counts together do | numerical, exact integers |
| R14363 | With a left turn of order prime to three, a count modulo 3 of a right plane that the turn leaves still is a phase of the surviving forces; in M1 all five lie in the charges outside colour, weak force and Y and are not functions of the centres and Y | symbolic, written proof for the first part; exact integers on 272 fields for the second |
| R14364 | With every value off the five counts of M1 forbid nothing that its charges allow; one Q u H, three u d d and one u u d e pass the selection rules | symbolic, exact; allowed terms, not coefficients |
| R14365 | At P1, P2 and nine other stored points of M1 the values generate all 243 remainders; only a phase of order two is left | numerical, exact integers |
| R14366 | The half turn of M1 moves two planes and gives a sign, not a clock of four | symbolic |
| R14367 | CORRECTION to R11902: a real weak doublet has no mass with itself, so baryon parity and lepton parity give every extra particle a mass in none of the 70 strings; harmless pairs without an extra force by some protection in 6 strings, not 21 | numerical; unaffected rows reproduce |
| R14368 | CORRECTION to R11903: none of the 70 strings passes all the filters; readings 3, 34 and 59 keep two weak doublets of charge 1/2 without mass at any order | numerical; the common zero of D and cubic F for readings 23, 45 and 49 was not searched again |

R14369 a R14379 quedan libres. **Notas al registro:** R11902 y R11903, `corrected`; R11904, nota de los dos dobletes; R14140 y R14165, «en M1 sí, R14361».

**Mapa.** M1: candidata, sin cambio. M59: en reserva, sin protección completa del protón. M56: candidata, sin cambio.

## 9. Comprobaciones y siguiente paso

- Corrido: `core_m1mark.py` entero, dos veces, misma salida. `core_filter70.py build` y `again` en las 82 lecturas; tras el segundo arreglo, solo en las siete donde `lost` interviene (23, 45, 49, 60, 62, 78 y 81). `ruff` en los dos archivos. Ni pytest ni Lean. Recuentos: [core_m1mark_filter70.json](../data/core_m1mark_filter70.json).
- **Siguiente paso, uno:** ninguno sobre la marca de M1. El sitio vuelve a la prueba que más decida sobre el candidato, a elección del coordinador.
