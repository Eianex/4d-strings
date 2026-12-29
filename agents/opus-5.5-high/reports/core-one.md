**Decisión en 4D que cambia: qué lado izquierdo construye la línea. La cuenta 1, 1 + 2, (1 + 2) × (1 + 3) deja de ser solo una identidad: si se pide a los dos lados de la cuerda a la vez, solo quedan D = 26, 10 y 4. La cuerda que la cumple existe, no tiene supersimetría ni taquiones, y da tres familias netas con cargas enteras.**

# core-one: el UNO que da 24, 8 y 2

Línea opus-5.5-high (Opus 5.6), 29 de diciembre de 2026. IDs R11040 a R11052, solo propuestas. Rama `opus-5.5-high/core-one`. Un autor, sin revisar, a nivel árbol. Programa: [core_one.py](../scripts/core_one.py), medio minuto; salida en [core_one.txt](../data/core_one.txt). Parte de la cuenta de `core-three` (R11020 a R11022).

## 1. En una página

**Tres frases, y D sale.** La supercuerda va a la derecha en los pasos 2 y 3. Una sola operación actúa en los dos lados. Pido:

1. Tiene el mismo orden en los dos lados: se repite tras el mismo número de veces.
2. Deja quietas las mismas direcciones en los dos lados. Lo quieto es el espacio y nada más.
3. Ningún sector girado empieza por debajo de cero, en ninguno de los dos lados.

**Solo hay dos soluciones con supercuerda, D = 10 y D = 4.** Sin operación y con bosones en los dos lados queda D = 26.

| Paso | Operación | Lado izquierdo, 24 bosones | Lado derecho | Quietas | D |
|---|---|---|---|---|---|
| 1 | ninguna | 24 quietas | 24 quietas, sin compañeros | 24 ÷ 1 | 26 |
| 2 | un signo, orden 2 | 8 quietas y 16 con signo menos | 8 quietas; signo menos a los fermiones del espacio | 24 ÷ (1 + 2) = 8 | 10 |
| 3 | se añade un tercio de vuelta, orden 2 × 3 | 2 quietas, 4 de media vuelta, 6 de un tercio, 12 de un sexto | 2 quietas, 6 de un tercio, y el mismo signo | 24 ÷ [(1 + 2) × (1 + 3)] = 2 | 4 |

D = 8 y D = 6 no caben. No los he quitado a mano: no hay lado izquierdo que case con el derecho.

**De dónde salen 1/24, 1/48, 1/72 y 1/144.** Son la energía de *un bosón izquierdo* según cuánto gira. En el paso 3 los cuatro grupos pesan lo mismo:

1. 2 quietas × 1/24 = 1/12, por debajo de cero.
2. 4 de media vuelta × 1/48 = 1/12, por encima.
3. 6 de un tercio × 1/72 = 1/12, por encima.
4. 12 de un sexto × 1/144 = 1/12, por debajo.

La suma es cero. El 24 se reparte como 2 × (1 + 2 + 3 + 6) = 2 × (1 + 2) × (1 + 3). *Fracciones exactas.*

**Son cuerdas reales.**

- **Paso 2:** es la cuerda SO(16) × SO(16), conocida desde 1986. Sin supersimetría y sin taquión.
- **Paso 3:** la misma cuerda con el tercio de vuelta en los tres planos y en los dos E8. La he construido. No tiene taquión **para ningún tamaño del toro**.
- Sus fuerzas son SU(6) × SU(6) × SU(2)⁴ × U(1)². Todos los números netos de copias son múltiplos de 3, uno por plano interno.
- **Tres familias completas netas con cargas enteras**, con el color en un SU(6). La fuerza débil puede ir en el otro SU(6) o en un SU(2) del mismo bloque.

**Impuesto y deducido**

| Enunciado | Tipo | Confianza |
|---|---|---|
| Supercuerda a la derecha | IMPUESTO | – |
| Una sola operación, con el mismo orden en los dos lados | IMPUESTO | – |
| Las direcciones quietas son las mismas en los dos lados | **IMPUESTO, lo más fuerte** | – |
| Ningún sector girado por debajo de cero | IMPUESTO; significa «cada lado es estable por sí solo» | – |
| D = 10 con orden 2, o D = 4 con orden 2 × 3 | **DEDUCIDO** | *simbólico, lista completa* |
| Los tercios en los tres planos, y el 2 × 3 | **DEDUCIDO**, ya no se eligen | *simbólico* |
| El reparto 2, 4, 6, 12 y sus cuatro energías | DEDUCIDO | *simbólico* |
| Tres copias de cada campo | DEDUCIDO en esta cuerda | *numérico, dos programas* |
| Dónde están el color y la fuerza débil | ELEGIDO | – |

**Lo primero que falla.** La cuerda deja fuerzas demasiado grandes: SU(6) en vez de color solo. La normalización de la hipercarga con tres familias es 17/3, no 5/3. Y sin supersimetría hay una energía de vacío a un lazo que no he calculado.

**Y una tensión con la línea.** En esta solución el sector girado derecho empieza en cero. El giro (0, 1, 1, 2)/6 de M30 empieza en −1/6 y **no cumple la frase 3**. Los números 1/72 y 1/144 aparecen aquí como energías del lado izquierdo, y el estado sin masa paga 0, no 1/6. La condición del UNO y el cociente (1/6) ÷ (1/12) son dos lecturas distintas del paso 3.

## 2. La cuenta, deducida otra vez

**Qué es una manera de cerrar.** La cuerda que vuelve sobre sí misma en el tiempo dibuja un toro. Al dar la vuelta en el espacio los campos vuelven girados a veces, y al darla en el tiempo, b veces. Los pares (a, b) y (2a, 2b) usan la misma operación repetida, y con p primo cuentan como la misma manera.

1. Si no hay giro en el espacio, a = 0, queda 1 manera.
2. Si lo hay, se toma a = 1 y b puede valer 0, 1, …, p − 1. Son p maneras.
3. Total: 1 + p. Con p = 2 son 3, con p = 3 son 4.

**La regla.** Redibujar el toro mezcla esas maneras. El producto de sus sumas de estados solo cambia por un factor que depende de cuántas direcciones n están quietas. Una función así, sin ceros, tiene fijada su primera potencia: n × (1 + p) ÷ 24. Esa potencia es también la suma de las energías más bajas, cambiada de signo. La manera sin giro aporta 1 y las otras aportan la energía del sector girado, E:

    n × (1 + p) ÷ 24 = 1 − p × E

**Hipótesis usadas:** campos libres; operación que solo gira; ningún producto se anula (los que tienen modos cero en los dos sentidos se quitan); cada manera entra una vez.

**La condición tiene dos mitades.**

- *E no es negativa.* Entonces n es **como mucho** 24 ÷ (1 + p).
- *Hay un estado de masa cero.* Entonces n es **como mínimo** 24 ÷ (1 + p).

Matiza a `core-three`: «ningún sector girado por debajo de cero» solo da el techo. Con supersimetría a la derecha el suelo es gratis, porque el sector girado siempre tiene un estado de energía cero o menos. En la tabla de la página 1 el suelo no se pide: las frases 1 y 2 y el casado de niveles lo sustituyen.

## 3. ¿Qué principio físico hay detrás?

| Candidato | ¿Da la condición? | Por qué |
|---|---|---|
| Un solo estado de vacío | no | Tras proyectar, siempre hay uno solo. Media vuelta en 8 direcciones deja 16 quietas y una cuerda correcta |
| Sin taquiones físicos | no | M30 y M43 tienen −1/6 y la proyección lo elimina |
| Nada por debajo del sector del gravitón | no | El gravitón viene del sector sin giro, el único que *tiene* que empezar bajo cero |
| **Cada lado estable por sí solo** | **sí, el techo** | Un taquión necesita los dos lados bajo cero. Si uno nunca baja, no hay taquión sea cual sea el otro lado y las fases |
| **Reparto equitativo de los estados pesados** | **sí, el techo** | explicado abajo |

**El reparto equitativo.** La operación clasifica los estados por su fase: dos clases con un signo, tres con un tercio de vuelta. El exceso de una clase sobre otra crece con la masa como exp(4π × r × √nivel). El total tiene r = 1.

- El sector sin giro obliga a r = 1/p como poco.
- Un sector girado con energía E negativa da r = √|E|. En estos casos es mayor que 1/p.
- **«Nada girado por debajo de cero» equivale a que el exceso sea el menor posible.** Las clases se igualan tanto como el vacío permite.

Es la misma frase para los pasos 2 y 3. *La equivalencia es un argumento analítico para operaciones de orden primo sobre bosones; el programa muestra la tendencia hasta el nivel 1600, sin llegar al límite.*

**La más débil que sirve** es «cada lado estable por sí solo», y basta pedirla a la derecha para fijar D. **No es consistencia matemática:** hay cuerdas correctas que no la cumplen. **Ningún dato medido la favorece ni la contradice.** Habla de sectores que la proyección elimina o de masas inalcanzables.

## 4. Qué trabajo hace cada frase

| Se pide «nada bajo cero» | D que quedan |
|---|---|
| a los dos lados | 10 y 4, **una solución cada una** |
| solo a la derecha | 10 y 4; en D = 4 hay seis repartos |
| solo a la izquierda | 10, 8, 6 y 4 |
| a ninguno | 10, 8, 6 y 4, con cientos de repartos |

- La lista de la derecha es finita: los giros de una red de rango 2, 4 y 6. Solo cinco cumplen la frase 3: ninguno, dos medias vueltas, tres medias vueltas, tres tercios y (1, 1, 2)/4.
- **Por qué cae D = 6.** A la derecha solo vale la media vuelta de dos planos, de orden 2. Con orden 2 la izquierda deja 8 quietas, no 4. Los órdenes 4 y 5 dejan 4 a la izquierda, pero no tienen pareja a la derecha.
- **Por qué cae D = 8.** Un solo plano girado siempre empieza bajo cero.
- **Por qué cae el 3 solo.** Deja 6 a la izquierda y 2 a la derecha. **Por eso hace falta el 2:** es el signo.
- **El contraejemplo (0, 1, 1, 2)/4 de `core-three` cae también.** Es de orden 4 y la izquierda dejaría 4 quietas, no 2.
- Con dos o tres operaciones de orden 2 a la vez tampoco hay solución. Para D = 6 han de moverse 20 direcciones y caben 12. Para D = 4, 22 y caben 18. *Cuenta a mano.*

**El punto débil es la frase 2.** Un mismo elemento interno puede escribirse como giro o como desplazamiento, y entonces el número de quietas cambia. La frase dice, con precisión: *la operación puede escribirse como un giro puro que a la izquierda no deja quieta ninguna dirección de carga*. Las cuerdas supersimétricas corrientes E8 × E8 de D = 10 **no la cumplen**: a la izquierda quedan quietas las 16 de carga. Son cuerdas correctas. No sé por qué la naturaleza exigiría la frase 2.

## 5. Solo el lado izquierdo: qué palabras eligen 2 × 3

Los órdenes con vacío cero en todos los sectores son 1, 2, 3, 4, 5, 2 × 3, 8, 9 y 16.

| Palabras añadidas | Queda | ¿Basta? |
|---|---|---|
| cada primo una vez | 1, 2, 3, 5 y 2 × 3 | no |
| cada primo una vez y el menor número de quietas | 2 × 3 | sí, pero son dos elecciones |
| el menor número de quietas | 16, que deja una sola (D = 3) | **no: elige otro** |
| lo mismo, con quietas por planos | 2 × 3, 8 y 9 | no |
| el menor orden que deja 2 | 2 × 3 | sí, si se da el 2 |
| un elemento de E8 que deje solo fuerzas no abelianas, con color y fuerza débil separados | 2 × 3 | sí, pero es exp(2πiY), con vacío −1/6 |
| **casar con la supercuerda del otro lado** | **2 × 3** | **sí, sin dar el 2 ni los primos** |

Añado el orden 16 a la lista de `core-three` que recoge el encargo.

## 6. La versión con bosones es una cuerda de verdad

**El lado izquierdo.** Los tres E8 son: uno, las ocho direcciones transversales; los otros dos, las cargas. En el primero actúa el tercio de vuelta y deja quieto el plano del espacio. En los otros dos actúa el tercio con signo menos.

**El elemento sobre un E8.**

| | Menos el tercio de vuelta | exp(2πiY) |
|---|---|---|
| Energía que añade: potencias 1, 2, 3 | 1/3, 1/3, 1/2 | 5/12, 1/3, 1/4 |
| La parte de orden 2 deja | SO(16) | E7 × SU(2) |
| La parte de orden 3 deja | E6 × SU(3) | E6 × SU(3) |
| Las dos | SU(6) × SU(2) × SU(2) × U(1) | SU(6) × SU(3) × SU(2) |
| Vacío izquierdo con dos bloques: potencias 1, 2, 3 | **0, 0, 0** | −1/6, −1/3, −1/2 |
| Con tercios a la derecha y el signo | sin taquión | **taquión** de energía −1/2 (R11030) |

El color y la fuerza débil no quedan solos: el color cabe dentro de SU(6).

**Con dos lados derechos posibles.** Ambos los he calculado con el toro en el punto E6:

| Lado derecho | Supersimetría | Vacío derecho | Familias netas con cargas enteras |
|---|---|---|---|
| tercios en los tres planos, con el signo (la solución de la página 1) | no | 0 | **3** o 6 |
| (0, 1, 1, 2)/6, pedido en el encargo | sí | −1/6 | 1, 2, 4 o 5 |

- La lista recorre todas las colocaciones de color y fuerza débil, con la hipercarga más corta (17/3) y con la de SU(5) (5/3). La de 5/3 da 6 y 5 familias.
- «Netas» quiere decir que lo demás viene en parejas *frente a color, fuerza débil e hipercarga*. Las fuerzas grandes de esta cuerda impiden aún darles masa. Primero hay que romperlas.
- Los tres quarks dobletes de la solución con fuerza débil en SU(2) salen del sector sin giro, uno por plano interno.

**Por qué no hay taquión con ningún tamaño.** En un sector girado la izquierda empieza en cero o más, y el momento del toro solo suma. En el sector sin giro la derecha también empieza en cero. *Argumento completo a mano, y comprobado estado a estado.*

**Comprobaciones.** Dos programas independientes: el propio, con toro genérico, y el motor guardado, en el punto E6. El primero da 168 cargas con tres copias y 8 cargas con 27, las de los puntos fijos. El segundo da 240 con tres copias, y 240 = 168 + 8 × 9: en el punto E6 cada 27 se reparte en 9 cargas con 3 copias. Las anomalías cumplen la relación de Green–Schwarz con el coeficiente 1/4. En D = 10 salen las cuentas conocidas: 1984 estados bosónicos y 4096 fermiónicos.

## 7. La ley en cuatro pasos

| Paso | Impuesto | Deducido | Contraejemplo si se quita |
|---|---|---|---|
| 1. Cuerda cerrada, 24 vibraciones a cada lado | cuerda cerrada | D = 26 | – |
| 2. Un lado lleva compañeros, por el electrón | supercuerda a la derecha | 8 vibraciones a ese lado: 24 contra 8 no casan | – |
| 3. Los dos lados comparten una operación y las mismas direcciones quietas | mismo orden, mismo número de quietas | – | D = 8 y 6 (R11028 y parientes) |
| 4. Cada lado es estable por sí solo | nada girado bajo cero | **o un signo, 8 y D = 10; o signo y tercio, 2 y D = 4** | M30 no lo cumple y tiene D = 4 |

**Qué separa el 10 del 4.** La ley no elige entre los dos. Lo hace un dato: a igual orientación, la materia tiene cargas distintas de su antimateria, y en D = 10 no puede (R10729, R2451).

**¿Qué hace cada primo?** El 2 es *el mismo* a los dos lados: da el signo a los fermiones del espacio y a las 16 direcciones de carga. No es el que crea los fermiones; ese viene con la supercuerda. El 3 gira a la vez el espacio interno de los dos lados y las cargas.

## 8. Correcciones y límites

- **Corrige a `core-three`:** la condición no es solo una elección suelta. Pedida a los dos lados, (0, 1, 1, 2)/4 desaparece. «Nada girado bajo cero» da un techo, no una igualdad.
- Solo he tratado una operación, o varias de orden 2. Otros grupos (Z2 × Z6, no abelianos) quedan abiertos.
- La izquierda es un giro sin fases añadidas. Si la operación duplica su orden al actuar en los momentos, los casos de D = 6 y D = 4 siguen igual, comprobado a mano.
- La red entra: los giros respetan una red a cada lado.
- No he calculado la energía de vacío a un lazo ni el potencial de los escalares. Sin supersimetría, puede no haber un vacío estable. Los estados sin masa dan 928 bosónicos menos 1792 fermiónicos = −864, solo un indicio.
- La cuerda es un ejemplo de una clase ya estudiada: SO(16) × SO(16) sobre orbifolds (Blaszczyk, Groot Nibbelink, Loukas y Ramos-Sánchez, [arXiv:1407.6362](https://arxiv.org/abs/1407.6362); abierto solo el resumen). No he comprobado si este caso está publicado.
- La hipercarga con W² mayor que 4 no está mirada.
- El paso 1, la cuerda bosónica, tiene su propio taquión: la frase 3 solo habla de sectores girados.
- Que las dos direcciones quietas sean *grandes* no se deduce (R10863).
- Ejecutado: `core_one.py` con sus ocho opciones y `ruff` sobre ese archivo. Ni pytest ni Lean.

## 9. Registro propuesto

| ID | Título | Estado |
|---|---|---|
| R11040 | For one operation of prime order p on 24 bosons, still directions x (1 + p) / 24 = 1 - p E; E >= 0 gives only an upper bound 24/(1 + p), a massless turned state the lower one | symbolic |
| R11041 | Superstring on the right, one operation of the same order with the same still directions on both sides, and no turned sector below zero on either side: only D = 10 with order 2 and D = 4 with order 2 x 3, one solution each | symbolic, complete list of lattice turns |
| R11042 | Asked of the right side only, the same condition still leaves D = 10 and 4 (six left sides in D = 4); asked of the left side only, D = 10, 8, 6 and 4 | symbolic |
| R11043 | In the order 2 x 3 solution the 2, 4, 6, 12 directions turned by order 1, 2, 3, 6 weigh 1/12 each: 2/24, 4/48, 6/72, 12/144, with signs -, +, +, - | symbolic |
| R11044 | "No turned sector below zero" is equivalent, for prime order on bosons in whole steps of 1/p, to the least possible growth of the surplus of one phase over another among heavy states | heuristic, trend checked to level 1600 |
| R11045 | Orders of a whole-number turn of 24 bosons with every turned sector at zero: 1, 2, 3, 4, 5, 6, 8, 9, 16; order 16 leaves one still direction | symbolic |
| R11046 | Commuting operations of order 2 (two or three) cannot replace the order 2 x 3: at most 12 directions move in D = 6 and 18 in D = 4, against 20 and 22 needed | symbolic |
| R11047 | Minus the turn of thirds on E8 is the order-six element with energies 1/3, 1/3, 1/2; it leaves SU(6) x SU(2) x SU(2) x U(1) | symbolic |
| R11048 | The order-2 solution is the SO(16) x SO(16) string | literature, state count repeated |
| R11049 | The order 2 x 3 solution is realised by SO(16) x SO(16) on the torus with thirds in the three planes and in both E8: no supersymmetry, no tree-level tachyon at any torus size, SU(6)^2 x SU(2)^4 x U(1)^2, all net numbers multiples of three | numerical, two programs; tachyon statement symbolic |
| R11050 | That string has three net Standard Model families with whole charges and k_Y = 17/3 (colour in SU(6), weak force in the other SU(6) or in an SU(2) of the same block); with k_Y = 5/3 six | numerical |
| R11051 | The same left side with the right turn (1,1,2)/6 is a consistent supersymmetric string with left vacua 0, 0, 0 and right vacuum -1/6; net families with whole charges 1, 2, 4 or 5 | numerical |
| R11052 | A left side whose turned sectors never start below zero excludes turned tachyons for every right side and every choice of phases | symbolic |

R11053 a R11059 quedan libres.

**Para el mapa.** M50 propuesto, «signo y tercios»: **candidato**, tres familias netas con cargas enteras, sin supersimetría ni taquión; pendiente de romper SU(6) y de su energía de vacío. La variante con (1, 1, 2)/6: **en reserva**, no da tres.

**Siguiente paso.** Una sola pregunta: ¿puede una línea de Wilson de orden 3 en el toro romper SU(6) × SU(6) hasta el color y la fuerza débil sin bajar de cero ningún sector izquierdo y conservando las tres familias? El toro de tercios admite tres líneas. Después, la energía de vacío a un lazo de la cuerda.
