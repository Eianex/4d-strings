**Decisión en 4D que cambia: si M1 toma el sitio de M56, la ley no pierde su ejemplo. Las tres cuentas, 24 + 2 = 26, 8 + 2 = 10 y 8 − 6 + 2 = 4, salen igual en las dos. Hay que cambiar dos frases del relato, y M1 no explica el 4 mejor que M56.**

# core-m1law: la ley, contada con M1

> **Nota del 30 de diciembre de 2026, integración 80.** Registrado como R13120 a R13129; un autor. Repetido al integrar, con la misma salida. **CORRECCIÓN** (R13160, `core-steps1`): la vibración de 1/6 la usan 123 de los 272 campos, en cuatro clases, y no solo la clase de A. La pregunta del apartado 9 está respondida: la Q de esa clase es ligera en el punto de `core-fair1` (R13163).

**Veredicto: se sostiene con cambios.** En M1 no se puede decir «una sola operación» ni «el lado de las cargas no gira».

**Los tres pasos.**
1. *Solo vibraciones.* El lado de las cargas tiene 24. D = 24 + 2 = 26.
2. *Se añade el espín.* El otro lado tiene 8, con sus compañeras de espín 1/2. D = 8 + 2 = 10.
3. *Se giran tres planos, seis direcciones.* Quedan 8 − 6 = 2. D = 2 + 2 = 4.

**Qué hace M1 en el paso 3.** Usa dos operaciones:
- **A.** Gira los tres planos del lado del espín 1/6, 1/6 y 1/3 de vuelta. A la vez intercambia dos parejas de planos en el lado de las cargas.
- **B.** Gira dos de esos planos 1/3, en sentidos opuestos. En el lado de las cargas solo pone fases.

A sola ya gira los seis. **El 4 sale de A, con los mismos ángulos que en M56.** B no quita ninguna dirección más.

**El intercambio, por pasos.** Un plano de cargas da una fuerza del tipo del color. Dos planos intercambiados dejan solo su parte común.
1. Los planos 5 y 8 dan nuestro **color**.
2. Los planos 1 y 7 darían otra fuerza igual. Una fase de 1/3 la rompe y deja la **fuerza débil**.

**Las cuentas de energía.** Una dirección quieta cuesta −1/24. Una intercambiada, contada en la clase de A, devuelve +1/48.

| | M1 | M56 |
|---|---|---|
| Lado de las cargas, clase de A | 20 × (−1/24) + 4 × (1/48) = −3/4 | 24 × (−1/24) = −1 |
| Lado del espín, clase de A | −1/6 | −1/6 |
| Balance de la operación de orden 6 | 1 + 2 + 1 + 0 = **4** | 1 + 2 + 1 + 0 = **4** |
| Lo que gasta el espacio | 2 × 12 ÷ 24 = **1** | **1** |
| Quién usa la vibración de 1/6 | una Q, un d, dos dobletes y tres neutros | dobletes de Higgs y neutros; ningún quark |

**Lo que M1 cuenta mejor:** el origen común de color y fuerza débil, las cargas enteras, y un quark cuyo compañero sin espín usa el 1/6. **Lo que cuenta peor:** son dos operaciones, y su lista trae una Q espejo que hay que quitar.

**Lo que ninguna explica: por qué D = 4.** En las dos se eligieron a mano seis direcciones internas, tres planos girados y tres familias. La ley dice qué encaja con 4, no por qué.

**Lo primero que falla:** 4 = 1 + 3. El espacio gasta 1 y los otros 3 son «ceros» de la cuenta. Así que 24 ÷ 12 = 2 no es la razón del 4 en M1. Tampoco lo era en M56.

*Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. IDs R13120 a R13129, solo propuestas. Rama `opus-5.5-high/core-m1law`. Un autor, sin revisar, nivel árbol, punto simétrico. Programa: [core_m1law.py](../scripts/core_m1law.py), cinco órdenes, menos de un minuto; salida en [core_m1law.txt](../data/core_m1law.txt). M1 = 551D40AD725A.*

## 1. Impuesto, observado, deducido

| Enunciado | Tipo | Confianza |
|---|---|---|
| Cuerda cerrada y débil, supercuerda en un lado | IMPUESTO, igual en las dos | – |
| Seis direcciones internas, tres planos girados, espacio plano que dura | IMPUESTO, igual en las dos | – |
| Las operaciones y sus fases; tres familias como filtro de búsqueda | IMPUESTO, igual en las dos | – |
| Nivel 2 y k_Y ÷ k₂ = 5/3 en M1; nivel 1 y 5/3 en M56 | IMPUESTO al elegir los marcos | – |
| Los quarks zurdos sienten la débil y los antiquarks zurdos no; color equilibrado | OBSERVADO | – |
| 26, 10 y 8 − 6 + 2 = 4 en M1 | DEDUCIDO de lo impuesto | *simbólico* |
| Energías y balance de M1 | DEDUCIDO | *numérico; niveles exactos, coeficientes con error 10⁻⁵* |
| Los cuatro planos intercambiados son equivalentes antes de las fases | DEDUCIDO | *exacto, enteros* |
| Por qué D = 4, por qué 2 × 3, por qué tres familias | **sin explicar** en las dos | – |

**Contraejemplo que lo tumbaría:** una potencia de A que dejara quieto el mismo plano interno que la propia A. No la hay: A gira los tres.

## 2. Las clases de M1 (R13120, R13121, R13123)

«Empieza» es la menor energía antes de las reglas de selección. Cada clase se junta con su inversa. Los 272 campos guardados encajan: su carga está en la red de su clase, su energía izquierda es cero y ninguno usa vibraciones a la izquierda.

| Clase | Giro derecho | Derecha empieza | Izquierda empieza | Campos | Q | u | d | L | e |
|---|---|---|---|---:|---|---|---|---|---|
| sin girar | 0, 0, 0 | −1/2 | −1 | 21 | – | – | – | 1 | 1 − 1 |
| B | 1/3, 1/3, 0 | −1/6 | −2/3 | 43 | – | – | 2 − 1 | 1 − 1 | – |
| **A** | **1/6, 1/6, 1/3** | **−1/6** | −1/3 | 16 | **1** | – | 1 | 1 − 1 | – |
| AB | 1/2, 1/6, 1/3 | 0 | −1/6 | 47 | 2 | 2 | 2 − 1 | 3 − 1 | 2 |
| AB² | 1/6, 1/2, 1/3 | 0 | −1/3 | 21 | 0 − 1 | – | 1 − 1 | 1 − 1 | – |
| A² | 1/3, 1/3, 1/3 | 0 | −1/3 | 40 | – | 1 | 2 − 2 | 1 − 1 | 1 |
| A²B | 1/3, 0, 1/3 | −1/6 | −1/3 | 32 | 1 | – | 1 | – | – |
| A²B² | 0, 1/3, 1/3 | −1/6 | −1/3 | 32 | – | – | 1 − 2 | – | 1 − 1 |
| A³ | 1/2, 1/2, 0 | 0 | −1/6 | 18 | – | – | 1 − 1 | 1 − 1 | – |
| A³B | 1/6, 1/6, 0 | −1/3 | −1/6 | 2 | – | – | – | – | – |

*«2 − 1» quiere decir dos copias y un espejo. Suma: tres de cada.*

**Dónde está cada fracción.**

- **1/24 y 1/48 a la izquierda.** En las clases con A impar, 20 direcciones quietas y 4 intercambiadas. En las demás, las 24 quietas, como siempre en M56.
- **1/72 y 1/144 a la derecha.** Son la compañera y la posición de una dirección girada 1/6: −1/72 − 1/144 = −1/48. Girada 1/3 cambian de signo: +1/72 + 1/144. Es la misma tabla que en M56, porque el giro de A es el mismo.
- **1/72 y 1/144 como reparto.** Una dirección del espacio se cuenta en 6, 3, 2 y 1 maneras. Entre 6 × 24 da 1/24, 1/48, 1/72 y 1/144. También igual en las dos.
- **Ninguna vibración izquierda de paso 1/3 o 1/6.** En M1 los pasos son 1 y 1/2; en M56, solo 1. El 3 entra por fases y por el giro derecho.

**La primera vibración.** Por pasos: 1, después 1 ÷ 2 = 1/2, después 1/2 ÷ 3 = 1/6. El 1 y el 1/2 son de las clases sin girar. El 1/6 aparece en la clase de A: es la compañera del plano girado 1/3, y −1/6 + 1/6 = 0.

**Diferencia con M56.** Allí ningún quark nace en la clase de la operación entera (R11885). En M1 hay una Q y un d. *Tres avisos:*

1. El 1/6 lo paga el compañero sin espín. El quark, como todo fermión sin masa, parte de 0.
2. Hay cuatro Q y un espejo. No digo que la Q de A sea una de las tres ligeras.
3. En la red E6 el −1/6 derecho depende de cómo se escriba la cuerda (R11003). No lo he comprobado en la red de M1.

## 3. El balance (R13122)

La regla es de `core-share`: suma de profundidades = espacio + ceros. Se aplica a una operación que gire los tres planos. M1 tiene tres, sin contar inversas.

| Operación | Profundidad de g, g², g³ | Suma, con 6, 3 y 2 maneras | Ceros |
|---|---|---|---:|
| M1, A | 1/3, 1/3, 0 | 1 + 2 + 1 + 0 = **4** | 3 |
| M1, AB | 1/6, 1/3, 0 | 1 + 1 + 1 + 0 = **3** | 2 |
| M1, AB² | 1/3, 1/3, 0 | 1 + 2 + 1 + 0 = **4** | 3 |
| M56 | 1/3, 1/3, 0 | 1 + 2 + 1 + 0 = **4** | 3 |

- *Prueba que podía fallar:* los ceros tenían que salir enteros y no negativos. Salen.
- *Segunda comprobación:* en la clase de g, los coeficientes están en la misma proporción que los estados contados en la red. En A, 3 y 15; en AB², 1 y 7.
- El intercambio no cambia la regla. Sube la clase de A en 4 × (1/24 + 1/48) = 1/4, y las cargas lo compensan.
- **No calculado:** las maneras que mezclan A y B sin ser potencias de una sola operación. El balance de M1 entera no está hecho.

## 4. Los cuatro planos (R13124)

**A la derecha.** Tres planos girados y uno quieto, el espacio. Como redes, los tres internos son iguales; A los separa en dos iguales y uno. Igual que en M56.

**A la izquierda hay algo que en M56 no está.** A mueve exactamente cuatro planos: 1, 5, 7 y 8. El código que pega la red tiene 64 simetrías, todas compatibles con el intercambio. Actúan sobre los cuatro como las ocho simetrías de un cuadrado. Llevan cualquiera a cualquier otro, y **cambian la pareja del color por la pareja débil**. Color y débil nacen iguales; los separa una fase de 1/3.

**Qué dice del cuarto color de Astra (R8393).** Allí color y leptón son tres más uno dentro de un mismo bloque. En M1 no se ve: cada plano de cargas es un bloque aparte, y en la red izquierda ninguna fuerza lleva a la vez color y otra carga. El color es la mitad de cuatro planos iguales, no tres de cuatro. Tampoco son los cuatro planos del espacio: esos están a la derecha. **No junto las dos cosas.** El intercambio y la fase se eligieron al buscar la cuerda.

## 5. ¿Cumple M1 la frase de la ley? (R13125, R13126)

*La frase: cuerda cerrada y débil; color equilibrado y, con mano, solo en quarks y antiquarks; los quarks zurdos sienten la débil y ningún antiquark zurdo la siente.* Entonces D = 4, bajo H1 a H8 (R13080).

| | M1 | M56 |
|---|---|---|
| Componentes de quark menos antiquark, zurdos | 0 | 0 |
| Sextetes | ninguno, de ningún tipo | no caben |
| Octetes | uno, sin mano | no caben |
| Antiquarks zurdos que sienten la débil | **uno, espejo de la cuarta Q** | ninguno |
| ¿Cumple? | sí, tras quitar la pareja espejo (H8) | sí, sin quitar nada en este punto |

En el punto de `core-fair1` la pareja Q de M1 tiene masa, unos 3·10¹⁷ GeV. *Citado; está en revisión.*

**El precio de un sextete.** El 11/12 del encargo vale con color de nivel 2 y débil de nivel **1**. Con los niveles de M1:

1. Sextete solo: 2/3.
2. Con la débil de nivel 2: 2/3 + 3/16 = 41/48.
3. Con Y = 1/6: 41/48 + 1/120 = **69/80**.

Es más barato que 11/12, así que cabe mejor. M1 cumple la frase porque su lista no los tiene, no porque la ley los prohíba. En M56 los prohíbe el nivel 1.

## 6. Lo que M1 no cuenta, y M56 tampoco (R13127)

| Puesto a mano | M1 | M56 |
|---|---|---|
| Reparto 22 + 6 de las direcciones internas | sí | sí |
| Red derecha | tres planos iguales | E6 |
| Giro que mueve los tres planos | sí, A | sí |
| Número de operaciones | dos | **una** |
| El lado de las cargas gira | **sí, 4 de 24** | no |
| Tres familias | filtro | filtro |
| Dos direcciones grandes | impuesto; un trío puede abrir D = 6 | impuesto; un par puede abrir D = 5 |

**A favor de M56.** Cumple la versión B: una operación, cargas quietas, orden 2 × 3, y entonces solo cabe D = 4 (R11604). M1 incumple dos de esas frases. **A favor de M1.** Esas dos frases ya no están en el tronco (R11821, R12389), y M1 es el ejemplo de que no hacen falta. **Ninguna** cumple Cero, la frase de la versión A.

`551d-origin`, puntos 5 y 6, sigue siendo correcto. Le añado que **M56 tiene el mismo defecto**.

## 7. Correcciones y límites

- **Al encargo:** 11/12 es con débil de nivel 1; en M1 son 41/48, o 69/80 con hipercarga. `core-sentence` lo decía bien.
- **A `551d-origin`, punto 6:** «no es la estructura de 26 → 10 → 4» vale para los ciclos 1, 2, 3 y 6 a la izquierda. La cuenta del tronco sí está en M1.
- **A `core-check56`:** «en la clase del 1/6 no nace ningún quark» es de M56, no de la ley.
- **Propia:** la primera versión del programa olvidaba la parte de la carga en las direcciones intercambiadas y paró en su propia comprobación. Corregido antes de usar ningún número.
- El reparto de partículas de M56 por clases es cita de `core-check56`. Sus energías izquierdas están recalculadas con ese programa.
- Las simetrías del §4 son de la red izquierda sin fases. No son simetrías de M1.
- Esto no mide cuál de las dos describe mejor el mundo. Las dos fallan todavía en las tres fuerzas.
- **Ejecutado:** las cinco órdenes de `core_m1law.py` y `ruff` sobre ese archivo. Ni pytest ni Lean.

## 8. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R13120 | M1: the ten classes of its two operations with right turn, lowest right and left energies and massless content; all 272 stored fields lie in the lattice of their class with zero left energy and no left oscillator | numerical, exact levels |
| R13121 | In the classes of M1 with the exchange the left vibrations give 20 x (-1/24) + 4 x (1/48) = -3/4 against -1 in M56; the right energies of the operation of order six are term by term those of M56 | symbolic |
| R13122 | Balance of the operations of order six of M1 that turn three planes: A 1 + 2 + 1 + 0 = 4, AB 1 + 1 + 1 + 0 = 3, AB^2 1 + 2 + 1 + 0 = 4; M56 1 + 2 + 1 + 0 = 4; space 1, the rest whole zeros. Pairs mixing A and B are not computed | numerical, Fourier coefficients to 1e-5 |
| R13123 | In M1 one Q and one d lie in the class of the turn (1, 1, 2)/6 with right start -1/6, where M56 has no quark; whether that Q stays light, and whether the label depends on the writing, are open | numerical |
| R13124 | The 64 symmetries of the glue code of M1 all commute with the exchange and act on its four exchanged planes as the eight symmetries of a square, sending the colour pair to the weak pair; a phase of a third separates them | symbolic, exact; left lattice without phases |
| R13125 | M1 obeys the short sentence of the law: balanced colour, no sextet, one octet without hand, and one mirror antiquark doublet that must be paired off (H8); M56 has no such mirror | numerical, uses R13080, R11880 |
| R13126 | A sextet doublet costs 11/12 at levels 2 and 1, 41/48 at levels 2 and 2, and 69/80 with Y = 1/6 at (2, 2, 10/3) | symbolic |
| R13127 | D = 4 is put in by hand in M1 and in M56 alike: split 22 + 6, right lattice, three turned planes, three families as a search filter | verdict |
| R13128 | The law 24 + 2, 8 + 2, 8 - 6 + 2 can be told with M1 without 'one operation' and 'the charge side does not turn'; M1 breaks version B and, like M56, the condition Zero | verdict, uses R11604, R11821, R12389 |
| R13129 | In M1 24/12 = 2 is not the reason for the 4: the balance has whole zeros besides space, as in M56 | verdict |

R13130 a R13139 quedan libres.

**Mapa.** M1: **sin cambio de estado**; puede ser el ejemplo de la ley. M56: **candidata**, sin cambio; es el único de los dos con una sola operación.

## 9. Siguiente paso

Saber si la Q de la clase de A sigue siendo ligera en el punto de 37 valores de `core-fair1`. Basta con las masas ya guardadas: mirar qué combinación de las cuatro Q se une al espejo. Si la Q ligera tiene parte grande en la clase de A, el 1/6 de la ley toca a un quark nuestro. Si no, el 1/6 vuelve a ser solo del relato, como en M56.
