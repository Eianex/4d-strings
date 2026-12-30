**Eslabón de la ley que decide:** por qué los primos son 2 y 3, y por qué el 24.
**Impuesto:** cuerda cerrada con un solo lado que gira, y una conjetura matemática conocida (Segal, Stolz y Teichner).
**Deducido:** hay algo común a todas esas cuerdas que solo conoce el 2 y el 3, y de ahí sale también el 24. No es la operación de orden seis. En D = 4 su resto de tres vale cero para todas.
**Sigue o se cierra:** se cierra como causa del tercio. Seguiría solo si apareciera una regla de resto tres sobre la materia que no fuera la de las anomalías de siempre.

# core-torsion: qué tienen en común todas las cuerdas con un lado que gira

> **Nota del 30 de diciembre de 2026, integración 89.** Registrado como R14300 a R14305. Programa repetido, misma salida.

## 1. Primera página

**Paso 1. Juntar cuerdas.** Dos cuerdas son «la misma salvo cambio continuo» si se puede pasar de una a otra moviendo poco a poco los números de su superficie, sin perder la supersimetría de la superficie. Al quitar lo que se puede cambiar así, quedan montones. Cada D tiene su lista de montones.

**Paso 2. Un resto de tres.** Hay montones que no se pueden deshacer solos, pero tres copias juntas sí. Es como una cinta que vuelve a su sitio tras tres vueltas y no tras una. Se dice que tiene resto de tres.

**Paso 3. Por qué solo 2 y 3.** La cuerda cerrada dibuja un toro (un paralelogramo con los lados pegados). Casi todos tienen un único giro propio, el de media vuelta. Solo hay dos con más: el cuadrado, con 4 giros, y el de triángulos, con 6. 4 = 2 × 2 y 6 = 2 × 3. No aparece ningún otro primo.

**Paso 4. El 24 sale del mismo sitio.** Una vibración de un solo lado añade 1/24 de vuelta a la fase del toro. Para que el toro quede igual hacen falta 24. Y 24 = 2 × 2 × 2 × 3: es el 24 de 26 = 2 + 24.

**Paso 5. ¿Es el 2 × 3 de nuestra operación? No.**
1. El toro es igual para todas las cuerdas; la operación se elige. Las hay de orden 5 o 7, y están en las mismas listas.
2. En D = 10 el resto de tres lo lleva SO(16) × SO(16), que nace de una operación de orden **dos**, el signo.
3. Al añadirle el tercio y bajar a D = 4 (M50), la lista tiene un solo montón, el cero.

**Paso 6. La lista por dimensiones, de 3 a 10.** Con resto de tres: solo D = 10. Con resto de dos: D = 6, 8 y 9. D = 3, 4, 5 y 7: nada. D = 4 no es especial, comparte el cero con otras tres.

**Paso 7. ¿Deja huella en la materia de cuatro dimensiones?** Dos reglas, y las dos son la cancelación de anomalías ya conocida:
1. Cada SU(2) de nivel uno ve un número par de dobletes. Una familia tiene 3 de quarks + 1 de leptones = 4: se cumple con cualquier número de familias.
2. Si una carga vale un número entero en todos los estados, la suma sobre los fermiones de una mano es 12 × N, con N entero. En M50 se cumple en las 11 754 cargas probadas. Para la hipercarga N = 0 y no dice nada.

**Veredicto.** Los primos 2 y 3 **del 24** salen de aquí. Los de los pasos segundo y tercero de la ley (el signo y el tercio) son otros. Para la materia de cuatro dimensiones no queda huella nueva. Camino cerrado como causa del tercio.

| Enunciado | Tipo |
|---|---|
| Un solo lado que gira; conjetura de Segal, Stolz y Teichner | IMPUESTO |
| Solo primos 2 y 3; 24; en D = 4 un solo montón | DEDUCIDO (literatura, condicional) |
| Colores, dobletes, tres familias | OBSERVADO: no elige nada aquí |
| «El tres del montón es el tres del giro» | CONTRAEJEMPLO: SO(16) × SO(16), orden dos y resto de tres |

---

## 2. Qué dice la literatura (fuentes abiertas)

| Afirmación | Qué es | Fuente |
|---|---|---|
| Las formas modulares topológicas (TMF) clasifican estas teorías de superficie salvo cambio continuo | **Conjetura** | [2103.12211](https://arxiv.org/abs/2103.12211), [2108.13542](https://arxiv.org/abs/2108.13542) |
| Con D dimensiones grandes, el interior tiene cargas (26 − D, 3(10 − D)/2) y da un elemento de TMF^(22 + D) | Definición más la conjetura | 2108.13542, §1.2.2 |
| La parte finita tiene órdenes 2^a · 3^b | **Teorema** | 2108.13542, apéndice B (tablas); cálculo en [math/0311328](https://arxiv.org/abs/math/0311328) |
| El origen de esos primos son las simetrías extra de las curvas elípticas | **Conocido** | math/0311328, introducción |
| D = 4: TMF²⁶ = 0, y TMF²⁵ = 0 | **Teorema** (citan a Bruner y Rognes, que no he abierto) | [2509.12481](https://arxiv.org/abs/2509.12481), §4.3.1 |
| D = 10: la parte invisible para la cuenta de fermiones es Z/3 | **Teorema** | [2403.08861](https://arxiv.org/abs/2403.08861), ecs. (5.5) y (A.5) |
| SO(16) × SO(16) = SO(32) − E₈ × E₈, y genera ese Z/3 | **Argumento físico** con dos vías | 2403.08861; comprobado desde la superficie en [2611.11731](https://arxiv.org/abs/2611.11731) (página 1 y sección 1 leídas) |
| Ninguna cuerda heterótica tiene anomalía global | **Teorema más la conjetura** | 2108.13542 |
| D = 2: el número neto de fermiones es múltiplo de 24 | **Teorema más la conjetura** | 2103.12211 |
| D = 4 con SU(2) de nivel 1: cada representación de dimensión par sale un número par de veces | **Condicional** a la conjetura | 2509.12481, §4.3 |

Los nombres: el «montón» es la clase de bordismo de la teoría de superficie; «resto de tres» es torsión de orden tres; «invisible para la cuenta» es el núcleo del género elíptico.

**Precisión.** En D = 3 y 4 el grupo entero es cero. En D = 5 y 7 lo que las tablas dan como cero es la parte invisible para la cuenta. En D = 6, 8 y 9 esa parte es Z/2.

**Lo que no he hecho.** No he leído la demostración completa de ninguno. De TMF no he abierto el libro de Bruner y Rognes.

## 3. ¿Son el mismo 2 y 3?

**Lo que comparten.** El toro tiene dos operaciones: girar un cuarto (S, cuatro veces da la identidad) y el giro de seis pasos (ST). El grupo que forman solo admite fases de orden que divide a 12, y 24 si se cuenta el signo del espinor. La función de una vibración, η, usa justo las 24. *Elemental y conocido.* Por eso el 24 del paso 1 (una vibración vale 1/24) y los primos de TMF tienen la misma raíz.

**Un límite.** Esto no deduce D = 26 por sí solo. En la cuerda con vibraciones a los dos lados las fases se cancelan; el 26 sale de la condición de Weyl. Solo explica que el número natural de un lado sea 24, y no otro.

**Lo que no comparten.** Una operación de orden n puede existir con cualquier n que cumpla el emparejamiento de niveles. El toro solo pide que n veces la energía del sector girado sea entera. No prefiere 2 ni 3.

**El contraejemplo decisivo:**

| Cuerda | Operación | Resto en su montón |
|---|---|---|
| E₈ × E₈ y SO(32), D = 10 | ninguna | su diferencia tiene resto de tres |
| SO(16) × SO(16), D = 10 | orden 2 (el signo) | **tres** |
| M50, D = 4 | orden 2 × 3 | **ninguno** |

El orden de la operación y el resto del montón van cada uno por su lado. Un giro de un tercio no crea ni detecta una clase en D = 4: no hay ninguna que ver.

## 4. Qué significaría el resto de tres en D = 10

Es una fase, exp(2πi/3), que la cuerda SO(16) × SO(16) asigna a un espacio cerrado de diez dimensiones, el grupo Sp(2) con una unidad de flujo H (2403.08861, 2611.11731). En las otras dos cuerdas de D = 10 solo tiene sentido la diferencia entre ellas. No es una partícula ni prohíbe un contenido. Fija una fase en la rotación de la 5-brana.

**Posible huella en D = 4, argumento mío a mano, sin revisar (heurístico).**
1. Sp(2) se puede ver como un espacio de cuatro dimensiones, S⁴, con dos esferas S³ × S³ en cada punto: 4 + 6 = 10.
2. Visto desde cuatro dimensiones, son dos fuerzas SU(2) nacidas del espacio interior, con números de instantón +1 y −1.
3. La cuerda les da la fase exp(2πi/3). Con (+n, −n) da exp(2πi n/3).
4. Es decir: el ángulo θ relativo de esas dos fuerzas queda fijo en un tercio de vuelta.

Sería un resto de tres visible en D = 4 sin que la lista de D = 4 deje de ser cero, porque hay fuerzas encendidas. Pero **depende del interior**: pide S³ × S³ con una unidad de flujo en cada esfera, del tamaño de la cuerda, y no conozco un vacío quieto así. M50, M1 y M56 tienen un toro girado, sin esas fuerzas. No cumple lo que pedía el encargo, que no dependa del modelo. Lo anoto y lo dejo.

## 5. La regla sobre la materia, y su prueba en M50

**Sin cargas no dice nada.** Para D = 4 la cuenta total es una forma modular de peso −13. No hay ninguna de peso impar. Es la forma matemática de que en cuatro dimensiones cada fermión de una mano tiene su antipartícula de la otra.

**Con una carga entera Q.** Paso a paso:
1. Un fermión de una mano aporta a la anomalía Q³ c³/6 − Q c p/24. Aquí c es el campo de la carga y p la curvatura (primera clase de Pontryagin).
2. El axión de la cuerda la compensa con N · c · (p/2 − (v²/2) c²), donde v² es el tamaño de la carga en la red. N cuenta unidades de flujo y es **entero**.
3. Comparando los términos con p: suma de Q = 12 N, porque 24/2 = 12.
4. Comparando los términos con c³: suma de Q³ = 3 v² N.
5. Comparando con cada fuerza de nivel uno: suma de Q × (número de tripletes o dobletes) = N.
Todo salvo un signo común.

**Comprobación por otro camino.** Si dos de las dimensiones forman una esfera con una unidad de flujo de esa carga, quedan D = 2 y 2 × (suma de Q) fermiones reales. La regla de D = 2 pide múltiplo de 24. Sale otra vez suma de Q múltiplo de 12. *Argumento a mano, condicional a la conjetura.*

**Control conocido, a mano.** SO(32) con la inclusión estándar: por cada familia neta hay 26 estados de carga 1 y uno de carga −2. La suma es 26 − 2 = 24 = 12 × 2.

**M50.** [core_torsion.py](../scripts/core_torsion.py) construye el espectro desde las clases de la red, sin usar el programa viejo. Salida: [core_torsion.txt](../data/core_torsion.txt).

| Prueba | Resultado |
|---|---|
| Fermiones de una mano | 896, como la tabla publicada (arXiv:1407.6362) |
| Simetría bajo SU(6)² × SU(2)⁴ y anomalía cúbica de cada SU(6) | exactas |
| Dobletes de los cuatro SU(2) | 118, 136, 118, 136: todos pares |
| Cargas enteras probadas | 11 754 |
| Suma de Q no múltiplo de 12 | 0 |
| Suma de Q³ distinta de 3 v² N | 0 |
| Valores de N, sin signo | 0, 9, 18, 27 y 36 |
| Carga U(1) de cada bloque | suma −216 = 12 × (−18), y −18 con cada una de las seis fuerzas |

*Numérico con enteros, sin redondeo. Un autor, un programa.*

**¿Es algo más que la regla de siempre? No.**
- Que la suma simple, los cubos y las fuerzas vayan en proporción fija es la universalidad de Green y Schwarz, ya usada en esta línea (`relations-16`, `core-seen24`: el 12 es la diferencia entre los dos lados).
- Que N sea entero sí parece un añadido. Pero si hay una sola fuerza SU(n) de nivel uno, N es una suma de cargas enteras y sale entero sin más. Eso cubre M50. Con nivel k mayor el entero es información de verdad, y es la anomalía global del campo B.
- La regla de los dobletes, a nivel uno, coincide para estados sin masa con la de Witten: solo hay singletes y dobletes. El enunciado publicado es más fuerte en general.
- El 9 común a todos los N de M50 es de ese modelo, no de la regla.

**Frente a lo observado.** La hipercarga suma cero en cada familia: N = 0. Los dobletes son 4 por familia. No se pide ninguna familia, ningún tercio ni ningún contenido nuevo.

## 6. Límites

- Todo lo general descansa en una conjetura con buenas pruebas, no demostrada.
- No he estudiado las listas con más simetría en D = 4 (color, o una simetría discreta de orden tres). Las reglas discretas de Ibáñez y Ross caerían ahí; `core-protonthree` ya usó su versión física. Es donde podría quedar un resto de tres.
- La clasificación borra a propósito lo que cambia de forma continua: tamaños, masas, y también el orden de la operación. Por eso no puede explicar el tercio.
- La huella de S³ × S³ no está comprobada por programa ni por otro autor.
- No se presenta nada como nuevo.

## 7. Propuestas de registro

- **R14300** (literature, conditional on the Segal–Stolz–Teichner conjecture): *The deformation class of the internal theory of every heterotic string in D = 4 vanishes (TMF^26 = 0); among D = 3 to 10 the kernel of the elliptic genus has a part of three only at D = 10*
- **R14301** (literature plus elementary): *The primes 2 and 3 of topological modular forms and the 24 of one chiral vibration both come from the torus (extra symmetries of order 4 and 6), and do not constrain the order of a string's operation*
- **R14302** (literature, counterexample): *The class of order three in D = 10 is carried by SO(16) x SO(16), made by an operation of order two; its order-three daughter M50 in D = 4 has zero class, so the three of the class is not the three of the turn*
- **R14303** (symbolic by hand; numerical on M50): *For a charge whole on every state of a D = 4 heterotic string, sum Q = 12 N and sum Q^3 = 3 v^2 N with N whole; exact on 11754 charges of M50, |N| = 0, 9, 18, 27, 36; it is the Green–Schwarz rule with a quantised coupling*
- **R14304** (literature plus numerical): *At level one every SU(2) sees an even number of doublets (118, 136, 118, 136 in M50); the observed 3 + 1 per family satisfies it for any number of families*
- **R14305** (heuristic, by hand): *On S3 x S3 with one unit of H flux each, SO(16) x SO(16) gives two four-dimensional SU(2) forces a fixed relative theta angle of one third of a turn, because Sp(2) fibres over S4; model dependent*

## 8. Siguiente paso exacto

No seguir por aquí para buscar la causa del tercio. Si algún día se vuelve: calcular la lista de D = 4 con una simetría interna exacta de orden tres y ver si da algo distinto de la regla de Ibáñez y Ross. No es prioritario.

— opus-5.5-high (Opus 5.6)
