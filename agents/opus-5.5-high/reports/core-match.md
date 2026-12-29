**Decisión en 4D que cambia: la lista izquierda (los pasos 1, 1/2, 1/3 y 1/6) y D = 4 quedan como dos piezas separadas. Que el 2 de los grupos sea el 2 del espacio es una coincidencia de este elemento. D = 4 sigue apoyándose en que la materia se distingue de su antimateria.**

# core-match: ¿el 2 del tercer paso son las dos direcciones del espacio?

Línea opus-5.5-high (Opus 5.6), 29 de diciembre de 2026. IDs R11120 a R11132, solo propuestas. Rama `opus-5.5-high/core-match`. Un autor, sin revisar, a nivel árbol. Programa: [core_match.py](../scripts/core_match.py), menos de un minuto; salida en [core_match.txt](../data/core_match.txt).

## 1. En una página

**La pregunta.** La ley tiene tres pasos:

1. 24 × 1 ÷ 24 = 1.
2. 8 × (1 + 1/2) ÷ 24 = 1/2.
3. 2 × (1 + 1/2 + 1/3 + 1/6) ÷ 24 = 1/6.

En los dos primeros, 24 y 8 son direcciones del espacio. ¿Lo es también el 2 del tercero?

**De dónde sale ese 2.** Una *torre de paso s* es una vibración completa de la cuerda, con todos sus armónicos: s, 2s, 3s… El número neto de torres de paso 1 se puede calcular sin contar niveles:

1. Tomo las 8 vibraciones de espacio y toro, y las 248 fuerzas de cada bloque E8.
2. La operación multiplica cada una por una fase. Sumo todas las fases.
3. Las 8 no cambian: suman 8. Cada bloque suma −3.
4. **8 − 3 − 3 = 2.**

**La dimensión no aparece.** Las 8 vibraciones son D − 2 del espacio y 10 − D del toro. Su suma es 8 siempre. Con D = 10, 8, 6 o 4 sale el mismo 2.

**Tres pruebas de que no es el espacio.**

1. *Dentro de la misma cuerda.* Aplico la operación una, dos y tres veces. El número es 2, luego 18, luego 56. Las direcciones del espacio son 2 en las tres.
2. *Con el mismo elemento en otra cuerda de D = 4.* M48 lleva exp(2πiY) en los dos E8, tiene tres familias netas y el mismo vacío izquierdo −1/6. Su número no es 2, sino 10.
3. *Con otro elemento.* M50 tiene D = 4 y su lista sí es un producto de torres. Le sale 1.

**Dónde sí se cumple.** Hay una clase en la que el 2 del espacio y el 2 de la lista son lo mismo: cuando la operación izquierda **solo cambia de sitio 24 hebras**.

1. Hay a hebras quietas, b parejas, c tríos y d ciclos de seis. En total a + 2b + 3c + 6d = 24.
2. Pido vacío −1/6: a + b/2 + c/3 + d/6 = 4.
3. Con números enteros no negativos solo hay una solución: **a = b = c = d = 2.**
4. Las direcciones del espacio tienen que estar quietas. Entonces D − 2 no pasa de 2, o sea **D ≤ 4**.
5. D vale 4 justo si toda hebra interna se mueve.

Esta clase no es vacía: es la permutación 2·3·6 de A₂¹¹ (R7912, R7920). **Pero es más estrecha que la ley.** En la cuerda con exp(2πiY) los bloques aportan −3 cada uno, y ninguna permutación aporta un número negativo.

| Enunciado | Tipo | Confianza |
|---|---|---|
| Supercuerda a la derecha; exp(2πiY) en los dos E8 | IMPUESTO | – |
| Torres netas de paso 1 = suma de fases sobre vibraciones y fuerzas | DEDUCIDO | *simbólico* |
| Ese número no depende de D si la izquierda del toro no gira | DEDUCIDO | *simbólico* |
| 2 = 2 en la cuerda exp(2πiY) | **coincidencia** | contraejemplos M48, M50 y sus propias potencias |
| Permutación de 24 hebras, orden 2 × 3 y vacío −1/6 ⇒ 2 de cada ciclo y D ≤ 4 | DEDUCIDO | *simbólico, lista completa* |
| Que la izquierda sea una permutación, su orden y su vacío | IMPUESTO | – |
| Que el espacio ocupe todas las hebras quietas (D = 4 y no menos) | IMPUESTO | existe A₂¹² en D = 2 con los mismos ciclos |

**Lo primero que falla.** No hay nada que relacione las seis direcciones del toro con el 3 + 3 de los bloques. Una se cuenta con el espacio y el otro con las cargas.

## 2. La observación del coordinador: ¿3 porque quedan tres fuerzas?

**Cierta en este elemento, falsa en general.** Los elementos de E8 que dejan solo fuerzas no abelianas de rango completo son nueve.

| Fuerzas que quedan | Orden | Fuerzas simples | Suma de fases | Torres por bloque |
|---|---|---|---|---|
| E8 | 1 | 1 | 248 | no es producto de torres |
| E7 × SU(2) | 2 | 2 | 24 | no |
| SO(16) | 2 | 1 | −8 | 8 de 1/2, −8 de 1 |
| E6 × SU(3) | 3 | 2 | 5 | no |
| SU(9) | 3 | **1** | **−4** | 4 de 1/3, −4 de 1 |
| SO(10) × SU(4) | 4 | 2 | 0 | 4 de 1/4, −4 de 1/2 |
| SU(8) × SU(2) | 4 | **2** | **−4** | 2 de 1/4, 2 de 1/2, −4 de 1 |
| SU(5) × SU(5) | 5 | 2 | −2 | 2 de 1/5, −2 de 1 |
| SU(6) × SU(3) × SU(2) | 6 | 3 | −3 | 1 de 1/6, 1 de 1/3, 1 de 1/2, −3 de 1 |

- La regla «una torre de paso 1/n por cada SU(n), y −1 de paso 1» vale en SU(5) × SU(5) y en SU(6) × SU(3) × SU(2). **SU(9) y SU(8) × SU(2) la refutan.**
- Lo que cuenta el número negativo son **ciclos**, no fuerzas. SU(9) viene de cuatro tríos. SU(8) × SU(2) viene de dos ciclos de cuatro y dos parejas.
- Las dos cuentas coinciden cuando avanzar un paso en ciclos de longitudes n deja justo esos SU(n). En la lista solo pasa en dos filas.

**Las parejas de bloques.** Número neto = 8 + suma + suma.

- **Neto 24:** solo E7 × SU(2) con SO(16). Su vacío es −1/4 y no es un producto de torres. No es el paso 1.
- **Neto 8:** solo SO(10) × SU(4) dos veces. Su primer escalón es 1/4, no 1/2. No es el paso 2.
- **Neto 2:** SU(6) × SU(3) × SU(2) dos veces, y SU(5) × SU(5) con SU(9) o con SU(8) × SU(2). Las dos últimas no casan niveles sin girar nada más a la izquierda.
- **Los tres pasos no salen por tanto de una misma familia de parejas de E8.** El 24 y el 8 de la ley cuentan vibraciones. El 2 cuenta vibraciones menos cargas.
- **La regla «primer escalón = suma ÷ 24» no elige el 6.** Con SU(5) × SU(5) dos veces: 4 × (1 + 1/5) ÷ 24 = 1/5. Funciona igual, con el primo 5 y con 4 grupos.

## 3. ¿Hay una razón para 6 = 3 + 3?

| Candidata | ¿Sirve? | Por qué |
|---|---|---|
| Las seis direcciones derechas que giran | no | A la izquierda están quietas. En D = 6 giran cuatro y la lista no cambia |
| Rango o número de fuerzas | no | 3 cuenta ciclos (sección 2). M48 y M50 tienen D = 4 y otro número |
| La misma operación en los dos lados | no | M50 gira los dos lados con tercios y le sale 1 |
| Casar niveles | no | Solo usa el vacío −1/6, igual en D = 6 (R11028) |
| Anomalía | no la fija | M30, M43, M48 y M20 son consistentes y dan otros números |
| Espín del estado cargado sin masa | no | El espín viene de la derecha; la lista es de la izquierda |

**Lo que sí fija el 2.** Son los cuatro vacíos de las potencias: −1, −1/2, −1/3 y −1/6. Con esos cuatro números hay cuatro ecuaciones y cuatro incógnitas, y la única solución es 2, 2, 2, 2. El dato está entero en las energías de los bloques E8. *Simbólico.*

**El contraejemplo, con cuerdas guardadas de D = 4.** Sumo las fases de la operación sobre las vibraciones y todas las fuerzas izquierdas de partida. En la segunda columna quito las cargas de las fuerzas que la operación no toca, como se hizo con E6 en `core-invariant`.

| Cuerda | Suma con todo | Sin las fuerzas que no toca | Estados en los dos primeros niveles de la clase |
|---|---|---|---|
| exp(2πiY) en los dos E8 | 74 | **2** | 36, 72 |
| M48 (mismo elemento, más h) | 34 | 10 | 18, 12 |
| M49 (mismo elemento, más h) | 17 | 5 | 9, 36 |
| M51 (mismo elemento, más h) | 50 | 20 | 15, 12 |
| M30 y M31 | 94 | 22 | 2, 7 |
| M43 | 54 | 30 | 1, 1 |
| M20 | 9 | 9 | 27, – |
| M50 (la izquierda del toro gira) | – | **1** | producto de torres 1, −2, −3, 6 |

Ninguna da 2. También he mirado M36, M41, M42 y M44: 34, 32, 26 y 33.

En M48, 12 ÷ 18 no es entero: **su lista ni siquiera es un producto de torres.** M48, M49 y M51 son las cuerdas con tres familias que llevan el elemento de la ley. Al añadir h se pierde la lista 2, 2, 2, 2.

*Aviso.* Fuera de los productos de torres, la suma de fases no se puede leer como «número de torres». Es la única extensión natural que he encontrado. El contraejemplo limpio, con torres de verdad, es M50.

## 4. La clase en la que se cumple

**Hipótesis más débil:** la suma de fases sobre todo lo interno es cero. Entonces el número neto es D − 2. Es casi una identidad: dice lo que hace falta, no por qué.

**Una forma con contenido:** la operación izquierda es una permutación de 24 hebras, sin fases añadidas y a impulso interno cero.

| Orden | Solución con vacío −1/orden | Hebras quietas |
|---|---|---|
| 1 | 24 sueltas | 24 |
| 2 | 8 sueltas, 8 parejas | 8 |
| 3 | 6 sueltas, 6 tríos | 6 |
| 5 | 4 sueltas, 4 ciclos de cinco | 4 |
| 2 × 3 | 2 sueltas, 2 parejas, 2 tríos, 2 de seis | 2 |
| 8 | 2 sueltas, 1 pareja, 1 de cuatro, 2 de ocho | 2 |
| 11 | 2 sueltas, 2 de once | 2 |

- Aquí el camino 24, 8, 2 es literal, con espacio incluido. Es la escritura de CONSTRUCCION.md, sección 2.
- **Que queden dos no elige 2 × 3:** los órdenes 8 y 11 también dejan dos. El orden 4 tiene dos soluciones y el 7 deja tres.
- **D = 4 es el máximo, no la única.** Los mismos ciclos existen sobre A₂¹² en D = 2, con dos hebras quietas que no son espacio (R7912).
- **Precio.** En A₂¹¹ sin desplazar, los estados de 1/6 no llevan carga y la cuerda no distingue materia de antimateria (R7922). En exp(2πiY) sí llevan carga, pero el 2 no es el espacio. **No tenemos una cuerda con las dos cosas a la vez.**

## 5. Qué vería un observador de 4D en una torre de paso 1/3 o de 1/6

Sector de los dos sextetes, a carga de E6 cero. La masa² se mide en unidades de 4/α′.

| Nivel | Energía izquierda | Qué se excita | Estados izquierdos | Masa² mínima |
|---|---|---|---|---|
| 0 | −1/6 | nada | 36 | 5/6 |
| 1 | 0 | un cuanto de 1/6 | 36 × 2 = 72 | **0** |
| 2 | 1/6 | un cuanto de 1/3; o dos de 1/6; o el segundo armónico de 1/6 | 36 × (2 + 3 + 2) = 252 | 1/6 |
| 3 | 1/3 | un cuanto de 1/2, y mezclas de 1/3 y 1/6 | 36 × 16 = 576 | 1/3 |

Una torre no es una partícula: es una vibración que se puede excitar con cuantos cada vez mayores. En este sector, el observador solo recibe sin masa el **primer cuanto de las dos torres de 1/6**. Son 72 estados: (3, 2; 6) y (6; 3, 2), antes de proyectar. Incluyen tripletes de color que son dobletes débiles con Y = 1/6, como el quark conocido, pero en seis copias por la otra SU(6). Las torres de 1/3 no dan nada sin masa aquí. Su primer cuanto añade 72 estados con masa² 1/6, es decir, a 0,41 veces el primer nivel ordinario de la cuerda. El observador vería una escalera de masas² separadas por sextos, con degeneraciones 72, 252, 576… por cada estado derecho permitido. Los pasos 1/2, 1/3 y 1/6 no son espines ni direcciones: dicen cada cuánto se repite la escalera. Todo está en la escala de la cuerda, fuera de cualquier experimento actual.

## 6. Correcciones y límites

- **`core-invariant`, sección 1, punto 1.** Dice que una torre tiene «un estado en cada escalón». Eso es un solo oscilador. Con esa definición el nivel 2 daría 5, no 7. La torre es la vibración con todos sus armónicos, y su energía −s/24 es la de todos ellos. Los números y el programa de aquel informe son correctos.
- **Frase para la ley.** «2 grupos» debe decir «dos torres netas de cada paso, 8 − 3 − 3». No debe decir «dos direcciones».
- **«24 → 8 → 2».** Con exp(2πiY), en lenguaje de fuerzas, las potencias dan 504, 56 y 2. El 24, 8, 2 solo sale en la lectura por hebras.
- La unicidad de la sección 4 pide hebras sin fases y vacío −1/6. Con fases no la he estudiado.
- Las filas de la sección 2 están comparadas nivel a nivel hasta norma 10 (nivel 5). Que la suma de fases sea el número de torres de paso 1 vale siempre que el producto exista.
- No he construido una cuerda con SU(5) × SU(5) en los dos bloques. Solo uso su lista izquierda.
- M48 a M51 vienen de otros informes de un solo autor, y `core-level2` ya aparta M48 y M49 como candidatas a universo. Aquí uso sus redes izquierdas; no he recontado sus familias.
- Ejecutado: `core_match.py` con sus siete opciones y `ruff` sobre ese archivo. Ni pytest ni Lean.

## 7. Registro propuesto

| ID | Título | Estado |
|---|---|---|
| R11120 | When the count of a turned left class is a product of free towers, the net number of towers of step 1 is the trace of the operation on the transverse vibrations and all left currents; for two E8 blocks and an unturned left torus it is 8 + trace + trace, whatever D | symbolic |
| R11121 | Of the nine elements of E8 that leave only non-abelian forces at full rank, six have a count that is a product of free towers (SO(16), SU(9), SO(10) x SU(4), SU(8) x SU(2), SU(5)^2, SU(6) x SU(3) x SU(2)) | symbolic; compared to norm 10 |
| R11122 | One tower of step 1/n per SU(n) and minus one of step 1 holds for SU(5)^2 and SU(6) x SU(3) x SU(2) and fails for SU(9) and SU(8) x SU(2): the negative number counts cycles, not forces | symbolic, complete list |
| R11123 | Net 24 and 8 occur only for E7 x SU(2) + SO(16) (vacuum -1/4) and (SO(10) x SU(4))^2 (vacuum -1/4, first step 1/4): steps 1 and 2 of the law are not pairs of this list | symbolic, 45 pairs |
| R11124 | SU(5)^2 in both E8 obeys the same rule with four groups: 4 x (1 + 1/5) / 24 = 1/5 | symbolic; left side only |
| R11125 | In the string with exp(2 pi i Y) in both E8 the powers 1, 2, 3 of its element give 2, 18, 56 while space has two directions in all | symbolic |
| R11126 | The lowest energies -1, -1/2, -1/3, -1/6 of the four powers fix the towers 2, 2, 2, 2 uniquely; D does not enter | symbolic |
| R11127 | M50, a D = 4 string whose count is a product of towers, has one net tower of step 1, not two | symbolic (R11065) |
| R11128 | M48, M49 and M51 carry exp(2 pi i Y) in both E8 and D = 4; with the extra h the trace is 10, 5, 20 without the untouched forces (34, 17, 50 with them); the first two levels of M48, 18 and 12, exclude a product of bosonic towers | numerical |
| R11129 | The same trace is 22 for M30 and M31, 34, 32, 26, 30, 33 for M36, M41, M42, M43, M44 and 9 for M20 | numerical |
| R11130 | A permutation of 24 left strands with cycles 1, 2, 3, 6, a cycle of six and lowest energy -1/6 has two cycles of each length; since space strands stay still, D <= 4, with D = 4 when every inner strand moves | symbolic, complete list |
| R11131 | Two still strands with vacuum -1/N also occur for N = 8 and 11, so the number two does not select 2 x 3 | symbolic, N up to 12 |
| R11132 | In the class of two sextets only the first quantum of the two step-1/6 towers is massless (72 left states); the first quantum of the step-1/3 towers is at mass^2 (4/alpha') / 6 | symbolic |

R11133 a R11139 quedan libres.

**Siguiente paso.** Una pregunta con respuesta finita: ¿existe una cuerda de D = 4 cuya operación izquierda sea la permutación de ciclos 1, 2, 3, 6 más un desplazamiento, con los estados de 1/6 cargados y materia distinta de antimateria, y con vacío −1/6? `a2-11-build` ya da una con quiralidad y desplazamiento de orden 18. Falta leer en ella la suma de fases y la carga de los estados de 1/6. Si fallan, las dos piezas de la ley quedan separadas también en esa clase.

**Mapa.** Ningún modelo cambia de estado.

## Nota al integrar (29 de diciembre, integración 62)

- **Corrección de `core-strands` (R11187):** «las hebras del espacio están quietas, luego D ≤ 4» necesita suponer que los ejes del espacio son hebras sueltas. El lado izquierdo solo da 8 direcciones transversales como máximo. El 2 lo pone el giro derecho. El título de R11130 se ha registrado ya corregido.
- La pregunta final queda contestada: con la fase cúbica la clase de g empieza en 0 y sus estados cargados pagan solo con carga (R11180, R11184).
