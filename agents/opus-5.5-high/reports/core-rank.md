**Decisión en 4D que cambia: la última condición impuesta de la ley no se puede sustituir por la estabilidad. En la clase de M50 la estabilidad elige justo lo contrario. Y las cuerdas que solo giran a la derecha (M30, M51, exp(2πiY)) quedan fuera del techo en el tercer paso, con número exacto.**

# core-rank: ¿qué giros llegan al techo, y lo puede exigir la estabilidad?

Línea opus-5.5-high (Opus 5.6), 29 de diciembre de 2026. IDs R11460 a R11472, solo propuestas. Rama `opus-5.5-high/core-rank`. Un autor, sin revisar, a nivel árbol. Programa: [core_rank.py](../scripts/core_rank.py), un par de minutos; salida en [core_rank.txt](../data/core_rank.txt). Parte de `core-least` (R11420 a R11431), `core-tension` y `core-nine`.

## 1. En una página

**De dónde venimos.** El techo dice cuántas direcciones de espacio caben:

1. Sin operación: 24 ÷ 1 = 24. D = 26.
2. Con el signo: 24 ÷ (1 + 2) = 8. D = 10.
3. Con el signo y el tercio: 24 ÷ [(1 + 2) × (1 + 3)] = 2. D = 4.

Vale si ninguna cuerda girada empieza bajo cero por el lado izquierdo, el de las cargas. Esa condición está impuesta. En el paso 2 tiene causa: si falla, la cuerda es inestable. **¿Y en el paso 3?**

**Cuándo hay inestabilidad.** Un *taquión* es un estado de masa al cuadrado negativa. Necesita que los **dos** lados bajen de cero en la misma clase de cuerda girada. Así que basta mirar en cuántas clases baja el lado derecho.

| Paso | Clases giradas | El derecho baja en | ¿Estabilidad = nada bajo cero a la izquierda? |
|---|---|---|---|
| 2. El signo, D = 10 | 1 | **1** | **sí** |
| 3. (2, 2, 2)/6, la clase de M50 | 5 | 1, la del signo | no |
| 3. (7, 1, 2)/6, la clase de M52 | 5 | 2, las del giro completo | no, solo en esas dos |
| 3. Cualquier giro con supersimetría | 5 | 0 | no dice nada |

En el paso 2 la estabilidad vigila la única clase que hay. En el paso 3 deja clases sin vigilar. *He mirado todos los giros de tres planos hasta orden 24 con los primos 2 y 3: en ninguno baja el derecho en todas las clases.*

**La prueba fuerte: mirar todos los tamaños y todas las formas.** Una cuerda puede ser estable en un punto e inestable en otro. He exigido estabilidad en todos, incluidas las líneas de Wilson continuas (campos sin girar que pueden tomar cualquier valor sin gastar energía).

1. En la clase (2, 2, 2)/6 hay 18 cuerdas sin supersimetría que no tienen taquión a ningún tamaño del toro. Dos de ellas no tienen nada girado bajo cero. Una es M50.
2. Con las líneas de Wilson continuas, **11 de las 18 tienen un taquión en algún punto. M50 y su compañera están entre ellas.**
3. Las 7 que son estables en todas partes tienen **todas** algo girado bajo cero.

**Así que la implicación queda refutada, y al revés de lo esperado.** El ejemplo guardado más simple: tercio en tres planos de carga de un E8 y ninguno en el otro. Empieza en −1/3 por la izquierda, tiene 174 fuerzas y no tiene taquión en ningún punto.

**La otra mitad es buena para M52.** En la clase (7, 1, 2)/6 el resultado no depende del punto. **M52 no tiene taquión en ningún punto de sus campos sin girar.** M50 no puede decir lo mismo.

**Y las fuerzas.** El número de fuerzas es un número fijo, que depende del giro, más algo positivo por cada estado bajo cero. Si solo gira la derecha, las 22 cargas izquierdas quedan todas. Hacen falta al menos 22 fuerzas.

| Giro solo a la derecha | Número fijo | ¿Llega a 22? |
|---|---|---|
| orden 3, toro E6 | 34 | sí |
| orden 4, los tres toros | 18, 10 y 2 | no |
| orden 2 × 3, toro E6: M30, M51, exp(2πiY) | **18** | **no** |
| orden 2 × 3, los otros toros | 8, 6 y 0 | no |

**En el tercer paso, una cuerda que solo gira a la derecha no llega nunca al techo.** Es indiferente que tenga supersimetría.

| Enunciado | Tipo | Confianza |
|---|---|---|
| Supercuerda a la derecha; signo; tercio; una sola operación | IMPUESTO | – |
| Nada girado bajo cero a la izquierda | **sigue IMPUESTO** en el paso 3 | – |
| En el paso 2 eso es la estabilidad | DEDUCIDO | *simbólico* (R11421) |
| Estabilidad en todas partes ⇒ nada bajo cero | **falso** | siete contraejemplos |
| Nada bajo cero ⇒ estabilidad en todas partes | **falso** | contraejemplo: M50 |
| Giro solo a la derecha con 2 × 3: imposible en el techo | DEDUCIDO | *fracciones exactas; toros de la lista* |
| El vacío que vemos no es inestable | OBSERVADO, usado solo como filtro | – |

**Lo primero que falla.** «Estabilidad en todas partes» como única exigencia. Descarta a M50, la cuerda que mejor cumple la ley.

## 2. Tabla de giros

### 2.1. El toro gira en los dos lados

Cargas E8 × E8 desplazadas, rango 16. El número fijo es la media de las trazas de todas las potencias, menos las 2 direcciones de espacio. «¿Se alcanza?» viene de las listas completas ya guardadas.

| Giro | Número fijo | ¿Se alcanza? | Sin supersimetría | Con supersimetría |
|---|---|---|---|---|
| signo, D = 10 | 240 | sí | sí | – |
| (1, 1, 1)/3 | 172 | sí | – | sí |
| (1, 1, 2)/4 | 130 | sí | – | sí |
| (2, 2, 2)/4 | 124 | sí | sí | – |
| **(2, 2, 2)/6** | **84** | sí | **M50** | solo disfrazada (ver abajo) |
| **(1, 1, 2)/6** | **88** | sí | **(7, 1, 2)/6, M52** | sí |
| (1, 2, 3)/6 | 86 | sí | – | sí |
| (2, 3, 3)/6 | 84 | sí | sí | – |
| (1, 2, 4)/7 | 70,75 | no: no es entero | – | – |
| (1, 3, 2)/8 | 64 | sí | sí | sí |
| (1, 3, 4)/8 | 63,33 | no | – | – |
| (2, 2, 2)/8 | 61,33 | no | – | – |
| (2, 4, 4)/8 | 60,13 | no | – | – |
| (4, 4, 4)/8 | 60 | no: la que menos tiene, 62 | – | – |
| (1, 2, 4)/9 | 56 | sí | sí | – |
| (3, 3, 3)/9 | 53,85 | no | – | – |

Dos lecturas:

1. **Un número fijo que no es entero ya dice «imposible».** Coincide con las listas en todos los casos. La condición de llegar es que salga entero y alcanzable.
2. **Todos superan con holgura las 12 fuerzas conocidas** más las que exige el rango 16, que son 24.

*Disfraz:* el giro (8, 2, 2)/6 conserva la supersimetría, pero ahí el signo solo actúa a la izquierda. Eso cambia E8 × E8 por SO(32) y es una cuerda de orden 3. No cuenta como signo por tercio. Lo mismo ocurre con (2, 2, 4)/8, que es de orden 4.

**¿El techo excluye la supersimetría?** No. **¿La prefiere?** Tampoco. Entre los giros con 12 maneras de cerrar que lo alcanzan:

- con supersimetría: (1, 1, 2)/6, (1, 2, 3)/6 y (1, 3, 2)/8;
- sin ella: (2, 2, 2)/6, (7, 1, 2)/6, (2, 3, 3)/6, (9, 3, 2)/8 y (10, 2, 4)/9.

La razón: el techo solo mira el lado izquierdo. La vuelta entera de más, que rompe la supersimetría, solo se nota a la derecha. (1, 1, 2)/6 y (7, 1, 2)/6 admiten los mismos dos lados izquierdos. **Solo «el signo como paso propio» la excluye**, porque esa operación la rompe por sí misma.

### 2.2. Gira solo la derecha

Rango 22. El toro tiene que ser una red que admita el giro sin que la izquierda se entere (`core-complete`). Un color y una fuerza débil separados piden 22 + 6 + 2 = 30.

| Toro | Giro | Número fijo | ¿Posible? | ¿Caben color y débil separados? |
|---|---|---|---|---|
| E6 | (1, 1, 1)/3 | **34** | **sí, con ejemplo** | por número, sí; en el ejemplo, no |
| A2 + A2 + A2 | (1, 1, 1)/3 | 16 | no | – |
| D6 | (1, 1, 2)/4 | 18 | no | – |
| D4 + A1 + A1 | (1, 1, 2)/4 | 10 | no | – |
| A3 + A3 | (1, 1, 2)/4 | 2 | no | – |
| **E6** | **(1, 1, 2)/6, (7, 1, 2)/6, (2, 2, 2)/6** | **18** | **no** | – |
| A2 + A2 + A2 | (2, 2, 2)/6 | 8 | no | – |
| A5 + A1 | (1, 2, 3)/6 | 6 | no | – |
| D4 + A2 | (1, 2, 3)/6 | 0 | no | – |
| A6 | (1, 2, 4)/7 | 5 | no | – |
| D6; D5 + A1 | orden 8 | 8; 10/3 | no | – |
| E6 | orden 9; orden 12 | 10; 8 | no | – |

**El caso posible, a mano.** Se toma la red de 24 dimensiones hecha con doce hexágonos A2, y se quita uno. Quedan once. La operación aplica en nueve de ellos el desplazamiento más lejano posible, de longitud al cuadrado 2/9.

1. 9 × 2/9 = 2: la clase girada empieza justo en cero.
2. Los dos hexágonos sin tocar dejan 6 + 6 = 12 fuerzas. Más las 22 del rango, **34**.
3. Sale SU(3)² × U(1)¹⁸, con supersimetría y D = 4.

Es una comprobación independiente de la fórmula. No llega al techo de D: con orden 3 el techo es 24 ÷ (1 + 3) = 6.

**«Imposible» significa:** algún estado izquierdo está siempre bajo cero. Podría estar solo en la clase sin girar; el argumento no lo distingue. En las 441 cuerdas guardadas de este tipo también baja una clase girada (`core-least`).

## 3. Estabilidad en el paso 3

### 3.1. Dónde baja el lado derecho

| Giro sin supersimetría | Clases en que baja | Parejas de la lista | Sin taquión a ningún tamaño del toro | De ellas, nada bajo cero |
|---|---|---|---|---|
| (2, 2, 2)/4 | g² | 14 | 2 | 1 |
| (2, 2, 2)/6 | g³ | 64 | 18 (+5 disfrazadas) | 2 |
| (7, 1, 2)/6 | g y g⁵ | 58 | 11 | 2 |
| (2, 3, 3)/6 | g² y g⁴ | 61 | 6 | 1 |
| (9, 3, 2)/8 | g, g³, g⁵, g⁷ | 246 | 13 | 1 |
| (10, 2, 4)/9 | todas menos g³ y g⁶ | 448 | **2** | 1 |

*En (2, 2, 2)/6 hay cinco parejas más con el signo solo a la derecha. Son cuerdas supersimétricas de orden 3 disfrazadas, y no cuentan.*

- **En la clase del giro completo la estabilidad sí hace el trabajo.** Tomemos (7, 1, 2)/6. El derecho empieza en −1/6. Si el izquierdo baja a −1/6, −2/6, …, sus vibraciones de paso 1/6 dan siempre un estado en −1/6. Los dos lados coinciden: taquión. Es el mismo mecanismo del paso 2.
- **En las otras clases no.** g² y g³ conservan cada una una supersimetría, y ahí el derecho nunca baja de cero.
- Así, en (7, 1, 2)/6 la estabilidad reduce 58 a 11. Nueve de esas once tienen −1/3, −1/2 o −2/3 en g² o en g³, y entre 114 y 256 fuerzas.

**Por qué no hay un giro que lo vigile todo con el 2 y el 3.** Un tercio de vuelta en dos o tres planos conserva siempre alguna supersimetría. Para que la clase del tercio baje, solo puede girar un plano. Quedan dos planos para las potencias de 2, y al juntarlo todo el derecho sube por encima de cero. *Comprobado por código hasta orden 24, sin pedir que exista una red.*

### 3.2. Todos los puntos: tamaños, formas y líneas de Wilson continuas

**Clase (7, 1, 2)/6 y órdenes 8 y 9 de la tabla.** El derecho solo baja en clases donde giran los tres planos. Allí no queda ningún impulso derecho, y las energías de los dos lados no dependen de los tamaños ni de las líneas. **Sin taquión en un punto quiere decir sin taquión en todos.** Vale para M52. *Simbólico.*

**Clase (2, 2, 2)/6.** El derecho baja en la clase del signo, que sí ve el toro y las líneas.

1. Un estado de esa clase tiene una carga total p. Sus longitudes al cuadrado, izquierda menos derecha, dan 1.
2. Es taquión si la parte derecha es menor que 1.
3. Moviendo los campos se puede encoger la parte derecha, pero no la porción de p que el tercio deja quieta, que está siempre a la izquierda.
4. Cuenta corta: **hay taquión en algún punto si, y solo si, esa porción quieta puede ser menor que 2.** Solo con el toro vale 3 o más: nunca hay taquión.

Para cada E8 cuento cuántos de los 8 planos de carga giran un tercio. Con los campos cargados encendidos, ese giro se reescribe como ciclos de tres cargas, dos como mucho.

| Planos (E8, E8) | Fuerzas | Izquierda más baja (doble; tercio) | Porción quieta | ¿Taquión en algún punto? |
|---|---|---|---|---|
| **(6, 6), M50** | **84** | **0; 0** | 1 | **sí** |
| **(4, 5)** | **84** | **0; 0** | 1 | **sí** |
| (5, 7), (3, 6), (2, 4) | 90, 96, 114 | bajo cero | 1 | sí |
| (3, 3), (4, 8), (4, 8′), (2, 7), (1, 5), (0, 6) | 108 a 162 | bajo cero | 5/3 | sí |
| (7, 8), (7, 8′) | 114 | 0; −1/3 y −1/3; 0 | 7/3 | **no** |
| (1, 8), (1, 8′) | 156 | −1/6; −1/3 y −1/2; 0 | 3 | **no** |
| (1, 2) | 162 | −1/3; −1/3 | 7/3 | **no** |
| (0, 3) | 174 | 0; −1/3 | 7/3 | **no** |
| (0, 0) | 240 | 1/3; −2/3 | 3 | **no** |

*8 y 8′ son dos elementos distintos con los ocho planos girados.*

**Un punto concreto en M50.** Carga vectorial en un E8, carga espinorial en el otro y un impulso del toro de longitud al cuadrado −2. Solo con el toro la parte derecha vale 13/6 y la energía es +0,58. Al encender los campos cargados baja: 1,39, 0,54, 0,09. Con 0,54 la energía de los dos lados es −0,23. **Es un taquión.** La operación permuta tres copias distintas del estado, así que una combinación sobrevive. *Numérico, con la forma cuadrática y la operación comprobadas.*

**Cómo se entiende.** Romper muchas fuerzas requiere girar muchas cargas. Las cargas que giran son campos que se pueden encender, y encenderlos lleva al taquión. Las cuerdas estables en todas partes son las que casi no giran cargas, y por eso guardan muchas fuerzas.

**Con líneas de Wilson de valores fijos** (las que dan tres familias en las hijas de M50) ya se sabía: hay taquión si el toro es pequeño (R11107).

### 3.3. ¿Es física la exigencia?

Pedir que no haya taquión en *ningún* punto es más de lo que pide la naturaleza. Basta con que nuestro vacío sea estable y no se deslice hacia uno inestable. M50 en su punto E6 tiene un mínimo local respecto al toro (R11109). No he calculado si los campos cargados empujan hacia la zona del taquión. Eso daría una vida finita, no una inconsistencia.

## 4. La ley en tres pasos, con lo que hoy se sostiene

| Paso | Impuesto | Observado | Deducido | Contraejemplo |
|---|---|---|---|---|
| 1. 24 ÷ 1 = 24 | cuerda bosónica | – | D = 26 | el taquión de esta cuerda existe siempre: la estabilidad ya la descartaría |
| 2. 24 ÷ (1 + 2) = 8 | supercuerda; el signo | electrones; vacío estable | **estable ⟺ nada girado bajo cero ⟺ 240 fuerzas** | E8 × E8, sin el signo como operación |
| 3. 24 ÷ [(1 + 2) × (1 + 3)] = 2 | el tercio; que gire también la izquierda; **nada girado bajo cero** | hay espacio | 84, 86 u 88 fuerzas | (0, 3): estable en todas partes, −1/3 a la izquierda, 174 fuerzas |

**No funciona contarla con una sola exigencia.** «Estable en todas partes» falla en el paso 1, es exacta en el paso 2 y en el paso 3 elige otras cuerdas.

**Qué gana la ley.** Una frontera exacta: en el tercer paso tiene que girar también el lado izquierdo del toro. Una explicación de por qué el paso 2 tenía causa y el 3 no. Y una ventaja concreta de M52 sobre M50.

**Qué sigue puesto a mano.** La supercuerda a la derecha, el signo, el tercio y «nada girado bajo cero». Para esta última, core-tension, core-least y este informe han probado energía, fuerzas mínimas y estabilidad. Ninguna la explica.

## 5. Correcciones y límites

- **A R11426 y R11427:** el 18 pasa de numérico con tres decimales a fracción exacta.
- **Al encargo:** «con rango 22, M30 nunca puede estar en el techo» es correcto, y vale también para los demás toros de la tabla. Pero la frase es «algún estado izquierdo bajo cero», no «alguna clase girada».
- **A `core-one` y `core-m50`:** «M50 no tiene taquión a ningún tamaño» sigue bien para el toro. Con líneas de Wilson continuas sí lo tiene.
- **A `core-share`, sección `least`:** los giros (1, 1, 1)/6, (1, 2, 2)/6 y parecidos no están en la tabla. Son de orden 12 sobre espinores y su lista guardada no les corresponde.
- «Todos los puntos» cubre los campos sin girar. **No** cubre los campos de los puntos fijos.
- Los números fijos de la sección 2.1 son sumas truncadas. Los enteros coinciden con las listas; los no enteros tienen error menor que 0,001. Los de la sección 2.2 son exactos.
- La fórmula de la sección 2.2 supone que la operación actúa a la izquierda con el mismo orden que a la derecha.
- La lista de toros de 2.2 son redes de raíces de rango 6 que conozco para cada giro. No demuestro que sea completa.
- Los giros de orden 12 no están en 2.1: tienen 24 maneras de cerrar, el techo baja a 24 ÷ 24 = 1 dirección, y en D = 4 hay dos. Imposible.
- No he mirado giros que muevan solo una parte de la izquierda, como M1, ni el intercambio de los dos E8.
- No he buscado si algo de esto está publicado, y no lo presento como nuevo.
- Ejecutado: `core_rank.py` entero y `ruff` sobre ese archivo. Ni pytest ni Lean. Ninguna lista nueva.

## 6. Registro propuesto

| ID | Título | Estado |
|---|---|---|
| R11460 | Fixed numbers of forces with the torus turned alike on both sides: 240 (sign, D = 10), 172, 130, 124, 84, 88, 86, 84, 64, 56 for the turns that reach them; not an integer for (1,2,4)/7, (1,3,4)/8, (2,2,2)/8, (2,4,4)/8, (3,3,3)/9, where the stored lists have no string at the number | numerical; agrees with all stored lists |
| R11461 | Fixed numbers when only the right side turns: 34 for (1,1,1)/3 on E6, below the rank 22 for the listed lattices of orders 4, 6, 7, 8, 9 and 12 | symbolic, exact fractions; list of root lattices not proved complete |
| R11462 | With only the right side turned and order 2 x 3 some left state is always below zero, with or without spacetime supersymmetry; exact form of R11426 and R11427 | symbolic, for the lattices of R11461 |
| R11463 | A2^12 without one A2, shift rho/3 on nine of the eleven left, turn (1,1,1)/3 on E6: nothing below zero on the left and 34 forces, SU(3)^2 x U(1)^18 | symbolic, checked numerically |
| R11464 | The ceiling neither excludes nor prefers spacetime supersymmetry: the whole turn that breaks it is not seen by the left side; only the sign as an operation of its own breaks it | symbolic; numerical lists |
| R11465 | A left state below zero can be a tachyon only in classes where the right side is below zero: 1 of 1 in step 2; g^3 for (2,2,2)/6; g and g^5 for (7,1,2)/6; none with supersymmetry | numerical, by exact fractions |
| R11466 | No turn of three planes with order a product of 2 and 3 has the right side below zero in every class | numerical to order 24; argument heuristic |
| R11467 | For (7,1,2)/6 tachyon free means that the class of the generator starts at zero or above; 11 of 58 pairs, only 2 with nothing below zero | numerical, complete list; mechanism symbolic |
| R11468 | For (7,1,2)/6, (9,3,2)/8 and (10,2,4)/9 absence of tachyons does not depend on any untwisted modulus, continuous Wilson lines included; so M52 has none anywhere on that space | symbolic, tree level |
| R11469 | For (2,2,2)/6 a tachyon appears somewhere on the untwisted moduli space exactly when the still part of the charge in the sign class can be shorter than 2 | symbolic |
| R11470 | Of the 18 non-supersymmetric (2,2,2)/6 strings free of tachyons at every torus size, 11 have one with continuous Wilson lines, M50 and the other string with nothing below zero included; the 7 stable everywhere all have a turned class below zero | numerical, complete list, with R11469 |
| R11471 | M50 with charged untwisted fields switched on has a tachyon: explicit point | numerical |
| R11472 | Stability everywhere does not replace 'nothing turned below zero' in step 3; the condition stays imposed | verdict |

R11473 a R11479 quedan libres.

**Mapa.** M50: **laboratorio**, con un aviso nuevo, taquión en parte de sus campos cargados. M52: **laboratorio**, estable a nivel árbol en todos sus campos sin girar. M30 y M51: sin cambio de estado; no llegan al techo.

**Siguiente paso.** Calcular, en M52, la masa a un lazo de los campos sin girar y sin masa, para saber si su punto simétrico es un mínimo o una silla. Es la única de las dos cuerdas del techo con tres familias que no tiene taquiones cerca. Eso decidiría si la ley deja al menos una cuerda de laboratorio estable de verdad.

## Nota al integrar (30 de diciembre, integración 66)

- **Corrección (`core-replace`, `core-depths`; R11609, R11622, R11623).** «Una cuerda que solo gira a la derecha no llega nunca al techo» **es falso como frase sobre la clase**. El estado bajo cero que pide la cuenta puede estar en la clase *sin* girar. Hay 12 cuerdas en E8 × E8 × E6 y 18 en N(E6⁴) − A2 con todo lo girado en cero o más. La cuenta 18 < 22 es correcta. Tampoco hace falta entonces que gire el lado izquierdo.
- M52 no tiene taquión a nivel árbol. A un lazo, su punto simétrico es una **silla** (`core-min`, R11508).
