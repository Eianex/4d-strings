# ORIGIN: ¿sale D = 4 de la materia observada?

> **Nota de la integración 27 (27 de diciembre de 2026).** Revisado por otro agente de la misma línea con código propio ([origin-review.md](origin-review.md), R8380 a R8390); ningún otro modelo lo ha revisado. **El teorema se mantiene solo si se escribe como hipótesis que, a igual mano, la fuerza débil distingue el quark del antiquark (violación de C).** Con «las dos manos sienten distinta fuerza débil» (violación de P) hay contraejemplos sin taquiones en D = 10 y D = 6. CPT quita por sí sola D = 2, 6 y 10; la cuerda solo quita D = 8. Hacen falta además colores con representaciones complejas (N_c ≥ 3) y, por encima del nivel 1, ningún exótico neto con color. Sobran «un solo B», «nivel de color positivo» y «D par». Es compatibilidad, no selección. R8226 sigue como `heuristic`; su lectura con referencia abierta es R8352.

`opus-5.5-high` (Opus 5.6), 27 de diciembre de 2026. IDs R8220 a R8230, solo propuestas. Un autor, sin revisar.

## Resultado

**Sí, de forma condicional.** Si la teoría es una cuerda heterótica perturbativa, dos hechos observados sobre los quarks dejan una sola dimensión par posible, D = 4. No hace falta suponer supersimetría, ni el valor de la hipercarga, ni el número de familias.

Los dos hechos son estos:

1. **La fuerza débil distingue partícula de antipartícula a igual mano.** Ve al quark izquierdo y no ve al antiquark izquierdo.
2. **La fuerza fuerte no distingue manos**, y hay un número neto de dobletes de quarks distinto de cero.

El primero exige que D sea múltiplo de 4, o sea 4 u 8. El segundo prohíbe D = 8, porque ahí esos quarks tienen una anomalía que la cuerda no puede cancelar. *Simbólico: prueba corta, comprobada con álgebra exacta.*

**Hay además un objeto que ata las dos cosas.** Una familia con neutrino derecho es el espinor de cinco planos de carga: tres de color y dos de fuerza débil, y cada partícula es una lista de cinco signos. Si un mismo giro actúa sobre los planos del espacio y, copiado, sobre los de carga, los planos que quedan quietos están ligados:

  planos de carga = planos de espacio + 4.

Cinco planos de carga piden entonces **un** plano de espacio, es decir, D = 4. En D = 6 u 8 ese mismo giro da las familias siempre con sus espejos, cero netas. *Simbólico, con una hipótesis impuesta: que el giro sea el mismo en los dos lados.*

**Lo que esto no es.** No explica por qué el mundo tiene cuatro dimensiones. Las cargas se midieron en cuatro dimensiones, y tenían que ser coherentes ahí. Lo que no era obvio es que no lo sean en ninguna otra.

## Las ideas, desde lo básico

**Mano.** En D dimensiones, una partícula sin masa se mueve en una dirección y quedan D − 2 direcciones transversales. Las agrupo en n = (D − 2)/2 planos: n = 1 en D = 4, n = 3 en D = 8. Un fermión es un signo ½ o −½ en cada plano, y su *mano* es el producto de esos signos. Existe en todo D par, y no en D impar.

**Antipartícula.** El teorema CPT dice que toda partícula sin masa tiene una compañera con todas las cargas y todos los signos cambiados. Cambiar n signos multiplica la mano por (−1)ⁿ. En la cuerda es una sola operación, «menos uno», sobre todos los planos a la vez: los del espacio y los de carga.

| D | planos n | mano de la antipartícula | ¿pueden diferir las cargas de partícula y antipartícula a igual mano? |
|---|---|---|---|
| 10 | 4 | la misma | no |
| 8 | 3 | la contraria | sí |
| 6 | 2 | la misma | no |
| 4 | 1 | la contraria | sí |
| 2 | 0 | la misma | no |

**Anomalía.** Es un defecto cuántico que destruye una fuerza si la materia de las dos manos no compensa. En D dimensiones se mide con sumas de cargas elevadas a D/2 + 1: cubos en D = 4, quintas potencias en D = 8. La cuerda heterótica perturbativa tiene un solo campo B que puede compensar una parte. Lo hace siempre con el mismo factor, p₁ − Σ k tr F², donde p₁ es la parte de la gravedad y k > 0 es el nivel de cada fuerza.

## El teorema

**Hipótesis.**

- H1. D par, espacio plano, CPT.
- H2. Los dos hechos observados sobre los quarks. Fuera de ellos puede haber cualquier materia sin color, o que venga en las dos manos.
- H3. Un solo campo B, con p₁ − Σ k tr F² y nivel de color k₃ > 0. Es lo que da la cuerda heterótica perturbativa.

**Conclusión.** Para 2 ≤ D ≤ 10, D = 4.

**Prueba.**

1. Por H2, las cargas de los fermiones de una mano no son iguales a sus conjugadas. Por la tabla, D es 4 u 8.
2. En D = 8 la anomalía de los quarks es exactamente N · tr F₃³ · tr F₂² / 12, con N el número neto de dobletes de quarks. No hay ni un término tr F₃³ · tr F₃² ni uno p₁ · tr F₃³, porque el color no distingue manos.
3. Para cancelarla, el campo B tendría que aportar (p₁ − k₃ tr F₃² − k₂ tr F₂² − …) · X con X ∝ tr F₃³. Eso produce siempre k₃ tr F₃² tr F₃³, que no está. Exige k₃ = 0, contra H3.
4. En D = 4 no hay obstáculo: con las hipercargas medidas, la anomalía de una familia es cero.

Como control hice el cálculo con la familia completa y sus hipercargas en todas las dimensiones, sin usar CPT:

| D | anomalía de una familia | ¿la cancela un campo B con niveles positivos? |
|---|---|---|
| 2 | no nula | no |
| 4 | **cero** | no hace falta |
| 6 | no nula | **sí, con niveles (color, débil, Y) = (3, 1, 3)** |
| 8 | no nula | no |
| 10 | no nula | no |

El caso D = 6 es una sorpresa: la anomalía de una familia se factoriza de forma exacta. Allí lo único que falla es el primer hecho, que partícula y antipartícula se distingan a igual mano. Así que los dos hechos hacen falta. Es sabido que en seis dimensiones las anomalías globales piden tres familias (Dobrescu y Poppitz, arXiv:hep-ph/0102010; solo he abierto el resumen).

## Cinco planos de carga y cuatro dimensiones

En el espinor de m planos, la suma de n-ésimas potencias de las cargas es la mitad del término de grado n del producto de los 2 senh(zᵢ/2), para n impar. Ese producto empieza en z₁z₂…z_m. Por eso todas las anomalías con n < m son cero, y la primera que aparece es n = m, es decir, D = 2m − 2.

| m impar | D = 4 | D = 8 |
|---|---|---|
| 1 | solo con el campo B (nivel 1) | anómalo |
| 3 | anómalo | solo con el campo B (nivel 1) |
| **5, una familia** | **libre** | **anómalo** |
| 7 | libre | libre |

Con cinco planos, D = 8 es justo la primera dimensión en la que una familia falla. Además, (m, D) = (5, 4) es la solución más pequeña que no necesita al campo B. Que m tenga que ser impar es la misma condición que en el espacio: el espinor de un número impar de planos no es igual a su conjugado.

La lectura «espacio y cargas son planos de un mismo objeto, y el menos uno actúa sobre todos» es *heurística*. El recuento de la tabla no lo es.

## El giro común: planos de carga = planos de espacio + 4

La parte derecha de la cuerda heterótica tiene 4 planos: n de espacio y 4 − n internos. Un factor E8 de la parte izquierda tiene 8 planos, todos de carga. Se giran los 4 − n internos y se copia ese giro en otros tantos planos de E8. Quedan quietos

- n planos de espacio, o sea D = 2n + 2;
- 8 − (4 − n) = n + 4 planos de carga, cuyo grupo es SO(2n + 8).

| D | planos de espacio | planos de carga | grupo | materia, espinor de | familias netas |
|---|---|---|---|---|---|
| 10 | 4 | 8 | SO(16) | 128 | 0: tantas como espejos |
| 8 | 3 | 7 | SO(14) | 64 | 0: tantas como espejos |
| 6 | 2 | 6 | SO(12) | 32 | 0: tantas como espejos |
| **4** | **1** | **5** | **SO(10)** | **16** | **una familia por espinor** |
| 2 | 0 | 4 | SO(8) | 8 | no cabe una familia |

La razón de los espejos es elemental. Con más de cinco planos sobra al menos un signo libre. La mitad de los estados lo tiene positivo y la otra mitad negativo, y eso da tantas familias como espejos.

**El +4 no es un accidente de E8.** Las cuatro clases de estados de SO(2n) y las de SO(2m) se transforman igual bajo la simetría modular, tras intercambiar escalares y vectores y cambiar el signo de los espinores, solo si m = n + 4 o m = n + 12. Lo comprobé para n de 0 a 4 y m de 1 a 16. Con cinco planos de carga solo queda n = 1. Es el mecanismo que la bibliografía usa en D = 4, donde deja siempre una parte «SO(10) × E8» (arXiv:1012.0796, solo leído el resumen).

**La mano del espacio y la de las cargas quedan atadas.** El giro solo deja pasar productos invariantes. En D = 4, con el giro de orden 3 y contando solo la materia sin girar, salen 10 estados con las dos manos iguales y 1 con las dos contrarias: 9 familias netas, las 9 ya conocidas de ese modelo (36 = 9 + 27 en el registro). El 9 es 3 × 3, y cada 3 cuenta los planos girados. *Numérico.*

**Encaja con lo anterior.** Con m = n + 4, la condición D ≤ 2m − 4 se cumple siempre. Es decir, el giro común da materia sin anomalías de este tipo en todas las dimensiones, pero solo en D = 4 da familias netas.

**Qué se impone.** Que el giro sea el mismo en los dos lados. En la bibliografía se llama «inmersión estándar». Es una elección, no una ley. **Contraejemplo:** en nuestros modelos A₂³ el color está a nivel 2, y el giro copiado lo deja a nivel 1 dentro de SO(10). Así que esos modelos dan familias netas en D = 4 sin giro copiado. A ellos les vale el teorema de los quarks, que no usa esta hipótesis, pero no la relación «carga = espacio + 4». Lo que se deduce es la relación entre los dos números cuando el giro es común.

## Realizaciones en otras dimensiones

Usé una sola construcción en todas: a la izquierda E8 × E8 y m planos A₂; a la derecha, los m planos internos girados 120 grados; y un desplazamiento de orden 3 en las cargas. Son 45 modelos en total. En todos la anomalía de su dimensión se cancela con nivel 1, con error menor que 10⁻¹¹. *Numérico.*

| D | modelos | cargas de una mano frente a sus conjugadas | supersimetría | taquiones |
|---|---|---|---|---|
| 8 | 10 | iguales en 1, **distintas en 9** | solo en el que las tiene iguales | en 8 de los 9 |
| 6 | 15 | iguales en los 15 | en los 15 | ninguno |
| 4 | 20 | iguales en 1, distintas en 19 | en los 20 | ninguno |

En D = 10, la cuerda E8 × E8 sin girar solo tiene fermiones con las cargas de las propias fuerzas, y son iguales a sus conjugadas.

**El contraejemplo de D = 8.** Uno de los modelos no tiene taquiones ni supersimetría, y su materia distingue partícula de antipartícula. Sus fuerzas son SU(9) × SU(9) × U(1)². De una mano lleva (84,1) + (1,84) + 3 (9,9) + 3 singletes cargados, 414 estados. Por tanto **«materia quiral» sola no implica D = 4**. Tampoco lo arregla exigir estabilidad a nivel árbol.

Ese modelo enseña cómo sería la materia allí. Visto desde un SU(5) dentro de un SU(9), tiene tres 10 netos, pero acompañados de 33 cincos. En D = 4 cada 10 pide una sola 5̄. La anomalía de D = 8 cuenta −11 por cada 10 y +1 por cada 5, y 3 · 11 = 33.

## Si se añade supersimetría

Con supersimetría la conclusión es más corta, pero esa hipótesis **no es una observación**. Un multiplete sin masa y sin bosón de fuerza existe solo si hay 8 supercargas o menos, es decir, D ≤ 6. Entonces los quarks solo caben en D ≤ 6, y el primer hecho deja D = 4. *Argumento estándar.* En planos: la derecha tiene cuatro; con supersimetría hay que girar al menos dos, quedan como mucho dos para el espacio, y el número tiene que ser impar. Queda uno.

## Impuesto y deducido

| se impone | se observa | se deduce |
|---|---|---|
| cuerda heterótica perturbativa: un campo B, k₃ > 0, D ≤ 10 | débil y color sobre los quarks (H2) | D múltiplo de 4 |
| D par, espacio plano | número neto de quarks no nulo | D ≠ 8 |
| solo en la segunda vía: el mismo giro en espacio y cargas | una familia ocupa cinco planos de carga | un plano de espacio |
| – | cargas de una familia, solo en los controles | D = 4, sin supersimetría |

No se usan: la supersimetría, 5/3, el número de familias, ni las interacciones de tres campos.

## Qué añade a lo que había

- R7914 decía que ninguna condición de consistencia de la lista elige D = 4. Sigue en pie: aquí decide la **materia observada**, no la consistencia sola.
- R7915 daba D ≤ 4 en una familia de retículos y con 5/3 impuesto. Aquí no hace falta ni el retículo ni el 5/3.
- Los registros que dejaban vivo D = 6 llamaban «quiral» a que las dos manos tengan materia distinta. En D = 6 eso ocurre, y aun así partícula y antipartícula de igual mano llevan cargas conjugadas. Es otra propiedad, y es la que se mide.

## Límites

- **El argumento no es una explicación.** Las cargas se conocen porque se midieron en un mundo de cuatro dimensiones grandes. Que estén libres de anomalías ahí es un requisito, no un éxito.
- Un campo B extra, o sin acoplo a la gravedad, rompe la prueba. Con cinco-branas (vacíos no perturbativos) puede haber varios en D = 6. No he estudiado otros tipos de cuerda.
- D impar no se ha estudiado: no hay mano, así que H2 no se puede ni enunciar.
- El modelo de D = 8 vale a nivel árbol. Sin supersimetría, los lazos generan una energía de vacío. Las cuerdas de ocho dimensiones sin supersimetría se conocen (arXiv:2608.19166, solo leído el resumen; allí los giros son de orden 2). No sé si este modelo concreto ya está publicado. **Nota (integración 36, 28 de diciembre):** sí lo está, en arXiv:2406.00185 (R8970).
- La consistencia de los modelos se comprobó por igualdad de niveles y anomalías, no con la función de partición completa.
- No sale el número de familias.

## Estado de cada afirmación

| ID | estado | título propuesto (inglés) |
|---|---|---|
| R8220 | symbolic | *In a perturbative heterotic string in even D, a weak force that distinguishes quark from antiquark at equal handedness, vector-like colour and a non-zero net number of quark doublets imply D = 4* |
| R8221 | symbolic | *In D = 8 the quarks have I_10 = N tr F3^3 tr F2^2 / 12, which one B field with positive colour level cannot cancel* |
| R8222 | symbolic | *One observed family is anomaly free in D = 4, factorises in D = 6 with levels (3, 1, 3), and cannot be cancelled by one B field in D = 2, 8 and 10* |
| R8223 | symbolic | *Matter in the spinor of m charge planes (m odd) in D = 4k is free of anomalies exactly for D <= 2m - 4 and anomalous at D = 2m - 2; for m = 5, one family, only D = 4 remains* |
| R8224 | numerical | *A heterotic Z3 orbifold in D = 8 with SU(9)^2 x U(1)^2, no tachyon, no supersymmetry and matter (84,1) + (1,84) + 3 (9,9) + 3 (1,1) is chiral in complex representations: chirality alone does not select D = 4* |
| R8225 | numerical | *One Z3 construction gives 45 models in D = 8, 6 and 4; all cancel their anomaly at level 1, and the charges of one handedness are self-conjugate in every D = 6 model* |
| R8226 | literature | *With spacetime supersymmetry, matter multiplets need D <= 6, and with D = 4k only D = 4 remains* (argumento estándar; falta fijar la referencia) |
| R8227 | heuristic | *The reversal of all planes, of space and of charge, is one operation; complex matter needs an odd number of each* |
| R8228 | symbolic | *One turn of 4 - n internal planes, copied on the planes of E8, leaves n planes in space and n + 4 in charge; five charge planes, one family, give one space plane, D = 4* |
| R8229 | symbolic | *With the copied turn, matter in D > 4 contains as many families as mirror families; only D = 4 has net families* |
| R8230 | numerical | *The modular data of SO(2n) and SO(2m) at level 1 match under the exchange of scalar and vector classes only for m = n + 4 mod 8 (n = 0 to 4, m up to 16)* |

En R8223, «libre» está probado para todo m por el producto de senos. «Anómalo en D = 2m − 2» se comprobó con álgebra exacta para m = 3 y 5.

## Por qué esta línea y no las otras

Elegí la (a), quiralidad, porque es la única de las tres con una propiedad definida igual en todo D y con un contraejemplo construible en minutos. La (b) queda respondida en parte: la cota por arriba la da la supersimetría, y no hace falta. De la (c), un objeto que actúe a la vez en los dos sitios, salen el «menos uno» común y el giro común. No he buscado permutaciones que cambien un plano de espacio por uno de carga.

## Siguiente paso exacto

1. **¿Hay una versión de «carga = espacio + 4» para los modelos con el color a nivel 2?** El giro común literal queda excluido en ellos. La versión candidata es la de dos copias: antes del intercambio de bloques, dos juegos de cinco planos, y el giro izquierdo que cambia uno por otro. La prueba concreta, en M1: escribir los dos bloques de color, los dos débiles y los espectadores (R7690 a R7696) como dos juegos de cinco planos, y ver si una familia es una lista de cinco signos en cada uno. Un «no» cerraría esta vía para nuestros modelos.
2. Buscar una prueba de R8220 que no use un campo B único, para cubrir vacíos con cinco-branas.

## Cómo repetirlo

`scripts/origin_anomaly.py`, `scripts/origin_spinor.py`, `scripts/origin_strings.py` y `scripts/origin_map.py` tardan segundos. La prueba dirigida es `scripts/origin_test.py`.

---

## Criterio, escrito antes de calcular

**Pregunta.** ¿Hay una propiedad enunciada para todo D, sin mencionar el 4, que junto con la materia observada deje solo D = 4?

**Definiciones válidas en todo D par.** Mano: la del espinor del grupo de rotaciones transversales SO(D − 2). Contenido quiral: número de fermiones sin masa de mano + menos los de mano −, para cada carga. Familia observada: Q y L de una mano; u, d, e de la otra; cargas medidas bajo SU(3) × SU(2) × U(1).

**Tres pasos que se comprueban por separado.**
1. CPT: si las cargas de una mano pueden no ser iguales a sus conjugadas. Se espera que dependa solo de si el número de planos transversales (D − 2)/2 es impar.
2. Anomalías: para N familias observadas y nada más quiral, si el polinomio de anomalía en D se cancela con un solo campo B, que se acopla a p₁ − Σ k tr F² con niveles k positivos. Pasa si existe la factorización; falla si no existe para ningún k positivo.
3. Supersimetría: qué cambia si se exige, dicho aparte, porque no es una observación.

**Realizaciones.** Una sola construcción (retículo E8² + A2^m a la izquierda, giro de orden 3 de los m planos derechos, desplazamiento de orden 3 a la izquierda) en D = 8, 6 y 4, y D = 10 sin girar. Controles: en cada modelo la anomalía de D debe factorizar con nivel 1. Un modelo sin taquiones, quiral y con representaciones complejas en D = 8 es un **contraejemplo** a «quiralidad implica D = 4», y se dirá.

**Qué se llamará resultado.** Teorema si cada hipótesis está escrita y la prueba es exacta; condicional si usa algo no observado. Se dirá siempre que las cargas medidas ya se midieron en cuatro dimensiones.
