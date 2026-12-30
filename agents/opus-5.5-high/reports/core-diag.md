**Decisión en 4D que cambia: hay una salida para la hipercarga sin cargas fraccionarias y sin soltar ninguna de las cinco frases, pero pide que color y fuerza débil sean AMBOS la parte común de dos copias. Con la fuerza débil sola se arregla la hipercarga y se estropea el color. La cuerda que lo consigue (hija 171 de M50) queda en reserva: encender la parte débil cuesta energía.**

# core-diag: nuestra fuerza débil como parte común de varias

Línea opus-5.5-high (Opus 5.6), 29 de diciembre de 2026. IDs R11580 a R11594, solo propuestas. Rama `opus-5.5-high/core-diag`. Un autor, un programa, sin revisar, a nivel árbol; las fuerzas, a un lazo. Programa: [core_diag.py](../scripts/core_diag.py). Salidas: [core_diag.txt](../data/core_diag.txt) y [core_diag.json](../data/core_diag.json).

## 1. En una página

**La idea.** Una cuerda puede tener varias fuerzas débiles iguales. Si un campo con carga de dos de ellas toma un valor en el vacío, las dos dejan de ser independientes y queda una sola: su *parte común*. Lo mismo vale para el color.

**Paso 1. Qué le pasa a la intensidad.** Las inversas se suman:

        1 / α (común) = 1 / α (copia 1) + 1 / α (copia 2) + …

Con n copias iguales, la fuerza común es n veces más débil. Se escribe k_2 = n para la débil y k_3 = m para el color.

**Paso 2. Qué le pasa a la hipercarga.** También baja, y eso no estaba en la idea de partida. Si todas las cargas de la cuerda son enteras, la hipercarga, los trozos de color y los trozos de débil forman juntos un vector de longitud² par:

1. Cada copia del color gasta 2/3 y cada copia de la débil gasta 1/2.
2. La hipercarga se queda con el resto. La longitud 2 está prohibida, porque sería una fuerza que mezcla color y débil. La primera permitida es 4.
3. Entonces k_Y = 2 × (4 − 2m/3 − n/2) = 8 − 4m/3 − n.

| Copias de color, m | Copias de débil, n | k_Y | k_Y ÷ k_2 | k_3 ÷ k_2 |
|---|---|---|---|---|
| 1 | 1 | 17/3 | 5,67 | 1 |
| 1 | 2 | 14/3 | 2,33 | 1/2 |
| 1 | 3 | 11/3 | **1,22** | 1/3 |
| 1 | 4 | 8/3 | 0,67 | 1/4 |
| 2 | 1 | 13/3 | 4,33 | 2 |
| **2** | **2** | **10/3** | **1,67** | **1** |
| *Piden los datos, solo partículas conocidas* | | | *1,2 a 1,3* | *1,0* |

La cuenta del encargo, 17/3 ÷ 4 = 1,42, no es la que sale: con cuatro copias k_Y también cambia y queda 0,67.

**Paso 3. Lo que decide es el color.** Con tres copias de la débil, la hipercarga cae justo donde piden los datos. Pero entonces el color sale tres veces más fuerte que la débil a la escala de la cuerda, y los datos los piden iguales. **Hay que repartir los dos, y por igual.**

**Paso 4. ¿Hay cuerdas así?** He mirado M50 y sus hijas guardadas de tres familias, 25 de una línea y 112 de dos. Todas cumplen las cinco frases de la ley, con Cero en cada punto fijo.

| Colores y débiles comunes (m, n) | Cuerdas con tres familias y con el campo que junta las copias | ¿Pueden dar las fuerzas medidas con su propia materia extra? | ¿Se enciende ese campo sin gastar energía? |
|---|---|---|---|
| (1, 2) | 67 | 5 | en 10 cuerdas sí; en esas 5, solo con ayuda del U(1) anómalo |
| (1, 3) | 14 | 4 | en esas 4, no |
| (1, 4) | 1, **M50 sin líneas** | sí, forzando mucho | sí |
| (2, 1) | 10 | 1, forzando | solo con ayuda del U(1) anómalo |
| **(2, 2)** | **1, la hija 171** | **sí, con comodidad** | **no** |

**El mejor caso** es la hija 171: SU(3)⁴ × SU(2) × U(1)⁷. Dos SU(3) del segundo E8 dan el color. El SU(2) y un trozo de otro SU(3), los dos del primer E8, dan la débil. Tiene tres familias, cargas enteras, k_Y ÷ k_2 = 5/3 y k_3 = k_2.

**Lo primero que falla.** El campo que junta las dos débiles no se puede encender gratis. Todos los campos neutros de la cuerda empujan hacia el mismo lado en una combinación de cargas, y ninguno compensa. Hace falta que un lazo le dé masa² negativa. No está calculado.

**Qué añade a la ley 26 → 10 → 4.** Nada a la cuenta. Dice que la frase Cero y una hipercarga razonable caben juntas también con cargas enteras, y a qué precio.

| | Qué |
|---|---|
| **Impuesto** | las cinco frases; las líneas de Wilson; qué factores son el color y la débil y cuál es la hipercarga (elegidos de una lista); **que los campos neutros se enciendan**; las masas de las parejas extra |
| **Observado y usado** | tres familias; cargas enteras de los estados sin color; las tres fuerzas medidas |
| **Deducido** | k_Y = 8 − 4m/3 − n (mínimo con factores separados); solo m = n deja k_3 = k_2; en estas 138 cuerdas solo una llega a (2, 2) con tres familias; en ella el campo de la débil no tiene dirección sin energía |
| **Contraejemplo que lo tumbaría** | otra elección de factores en estas cuerdas con m = n = 2, tres familias y todos los D a cero; o un campo neutro de la hija 171 con producto negativo con el vector de la sección 4 |

## 2. Las fuerzas

**Solo partículas conocidas.** Inversas de las tres fuerzas (hipercarga, débil, color), a un lazo:

| Escala | 1/α | k_Y ÷ k_2 pedido | k_3 ÷ k_2 pedido |
|---|---|---|---|
| 10¹⁷ GeV | 60,7 · 47,0 · 47,1 | 1,29 | 1,00 |
| 4 × 10¹⁷ GeV | 59,2 · 47,7 · 48,6 | 1,24 | 1,02 |
| 10¹⁸ GeV | 58,2 · 48,2 · 49,6 | 1,21 | 1,03 |

Ninguna terna de la tabla de la sección 1 cumple las dos columnas. Harían falta parejas extra de fermiones, un campo y su espejo.

**Con materia extra.** Cuento cuántas parejas harían falta si todas pesaran 1 TeV. Si pesan más, hacen falta más. g es la intensidad de la cuerda; por encima de 1,5 no me fío de la cuenta.

| (k_Y, k_2, k_3) | Parejas a 1 TeV | Cuáles | g |
|---|---|---|---|
| (10/3, 2, 2) | 3,4 | Q y d | 0,9 |
| (13/3, 1, 2) | 3,3 | Q | 1,0 |
| (14/3, 2, 1) | 8,4 | Q y d | 1,2 |
| (11/3, 3, 1) | 9,2 | Q, u y d | 1,2 a 1,5 |
| (8/3, 4, 1) | 9,7 a 10 | Q, u y d | 1,2 a 1,5 |
| (17/3, 1, 1) | 7,7 | Q y d | 1,3 |

**Respuesta a la pregunta añadida por el coordinador.** `core-hyper` encontró 7/6 con dos copias de todo, pero sin campo que junte los colores.

1. *¿La débil sola evita ese hueco?* **Sí.** El campo existe en 67 cuerdas con dos copias, en 14 con tres y en M50 con cuatro.
2. *¿Encajan entonces las fuerzas?* **Solo a la fuerza.** El color queda a nivel 1. A la escala de la cuerda valdría α₃ ≈ 0,11 a 0,18, cuando con las partículas conocidas vale 0,02. Para llegar ahí hacen falta de 8 a 10 parejas con color cerca de 1 TeV, y g de 1,2 o más.

**En la hija 171 encaja con holgura.** Usando solo Q y d hay dos números elegidos y salen las dos razones medidas. No es una predicción.

- La suma de ln(M/m) es 50 para las Q y 59 para las d. M es la escala de la cuerda, 4,7 × 10¹⁷ GeV.
- La cuerda tiene 4 parejas Q y 22 parejas d. Con masas iguales dentro de cada tipo, m(Q) ≈ 2 × 10¹² GeV y m(d) ≈ 3 × 10¹⁶ GeV.
- Las tres inversas a esa escala son 53,1, 31,8 y 31,8.
- Nada de esto obliga a tener partículas nuevas al alcance del LHC.

**Si las copias se juntan a una escala más baja,** cada una corre por su cuenta por encima. Entonces cuentan más bosones de fuerza y la inversa de la común sube más deprisa. No lo he usado: añade una escala elegida.

## 3. Las familias

**M50 con cuatro débiles, contada a mano.** Es la única cuerda de la lista sin líneas de Wilson. Color e hipercarga salen del primer E8 y las cuatro débiles del segundo.

1. Los dobletes Q están en el sector del signo, en el producto (16, 16) de los dos SO(16). Cada 16 se parte en 6 + 6̄ + 4.
2. Por cada plano se conserva (6, 4) + (4, 6) + (6̄, 6̄). El color está en el 6 del primer E8.
3. Del segundo E8, el 4 da 2 dobletes de la débil común y el 6̄ da 3.
4. Neto por plano: 3 − 2 = 1. **Tres planos, tres familias.** El otro término, (6, 6̄) + (6̄, 6), aporta 3 y 3 y no cuenta.

Con tres copias, sin la del 4, saldrían 3 por plano: nueve familias. El programa da 9 y 3.

**En la hija 171** las Q también salen solo del sector del signo, 7 − 4. Las d, L y e vienen de varios sectores.

| Fermiones (copias − espejos) | Q | u | d | L | e |
|---|---|---|---|---|---|
| Hija 171, (2, 2) | 7 − 4 | 4 − 1 | 25 − 22 | 20 − 17 | 12 − 9 |
| M50, (1, 4) | 12 − 9 | 8 − 5 | 15 − 12 | 82 − 79 | 10 − 7 |

La 171 tiene además una pareja de sextetos de color y 111 neutros.

**¿Tocan la hipercarga los campos que juntan?** No, por construcción: solo cuento los de hipercarga cero. En la 171 son 3 de la débil y 3 del color, uno por plano, del sector sin girar.

## 4. El mejor caso entero: la hija 171

**Cuál es.** Fila 171 de las de una línea en [core_m50.json](../data/core_m50.json). Tres veces la línea: (−2, −1, −1, 0, 0, 0, 1, −1); (−1, 0, 0, 0, 1, 1, 0, −1). Seis veces la hipercarga: (0, 0, −3, 3, 3, −3, 0, 0); (−1, −1, −1, −1, 1, 1, −3, −3). A mano: k_Y = 2 × (36 + 24) ÷ 36 = 10/3.

**Qué fuerzas quedan.** Con todos los campos neutros encendidos, SU(3) × SU(2) × U(1) y un U(1) más. Con solo los del sector sin girar, 17 bosones de fuerza.

**Las masas a primer orden,** con todos los neutros encendidos. *Cota superior: no es un vacío.* Los coeficientes son al azar pero respetan toda la simetría, comprobado con error 10⁻¹⁵.

| | Q | u | d | L | e |
|---|---|---|---|---|---|
| Parejas extra | 4 | 1 | 22 | 17 | 9 |
| Ganan masa | **4** | **1** | 10* | 11 | 3 |

\* La cuenta de las d incluye la pareja de sextetos, que tiene estados con la misma carga: 10 de 23.

Quedan sin masa a este orden 13 parejas de tipo d (o 12 y la de sextetos), 6 de tipo L y 6 de tipo e.

**Higgs y familias.** Hay 48 dobletes sin masa.

1. Con todos los dobletes encendidos, los tres quarks up tienen masa a primer orden.
2. Con un solo doblete, 6 de los 48 dan masa a dos up y los otros a ninguno. Nunca a uno ni a tres.
3. Es el dibujo de los tres planos, dos masas y un cero. No se parece a lo observado, una grande y dos pequeñas.

**Encender el campo de la débil cuesta energía.**

1. Todos los campos neutros de estas cuerdas son pares bajo el signo. A nivel árbol tienen entonces la misma energía que en la cuerda supersimétrica de tercios de la que salen: la suma de D² y F². *Argumento, no calculado término a término.*
2. Sin gasto, las cargas de los campos encendidos tienen que compensarse: D = 0.
3. En la 171 hay un vector de cargas con el que todos los campos neutros tienen producto cero o positivo. Con el de la débil es positivo. No hay compensación posible.
4. El mínimo que cuesta tener los dos campos en un valor v es V = 0,95 × (g²/4) × v⁴. El programa guarda el vector que lo demuestra.
5. En una cuerda supersimétrica el U(1) anómalo puede pagar esa cuenta. Aquí tampoco basta, con ningún signo. Para el color solo, sí bastaría.

Sin supersimetría eso no lo prohíbe. Un lazo da masas a los escalares. Si la de ese campo es negativa, |m| ≈ 0,7 × g × v, se enciende. **Supongo que ocurre; no lo sé.**

**El taquión de siempre.** La línea hace aparecer un taquión si el toro es pequeño, L² < 2 con el campo B más desfavorable. En los puntos fijos se cumple Cero.

## 5. El caso opuesto: M50 sin líneas

Merece un apunte porque hace casi todo lo demás.

1. **Sin líneas de Wilson.** Nada que elegir ahí, y sin taquión a ningún tamaño del toro.
2. Con los neutros encendidos quedan **exactamente las 12 fuerzas conocidas**.
3. **Todas las parejas con carga ganan masa a primer orden:** 9 Q, 5 u, 12 d, 79 L y 7 e. Quedan tres familias y dos neutros. *Cota superior.*
4. Los campos que juntan las cuatro débiles sí se compensan. Usando solo el sector sin girar, el programa se acerca a D = F = 0 con ellos encendidos, tres veces de tres. Residuo de unos 10⁻²¹, convergencia lenta y 26 fuerzas sin romper. **Es un indicio, no un vacío.**

Falla en dos cosas:

- **No tiene ningún doblete de Higgs** entre sus escalares sin masa. En el sector sin girar la razón es a mano: cada campo tiene carga de un solo E8, y la débil y la hipercarga están en E8 distintos.
- **El color.** Es la terna (8/3, 4, 1). Para encajar pide g ≈ 1,5 y parejas hasta 3 × 10⁸ GeV, con tres números elegidos.

## 6. Por qué falla, en un argumento

1. Los datos piden k_3 = k_2. Con copias de nivel 1 eso es tantas copias de color como de débil.
2. M50 y sus hijas tienen muchas débiles y pocos colores. En M50 misma se pueden juntar dos colores, y nunca salen tres familias.
3. En la única hija que sirve, la débil del segundo factor sale de romper un SU(3) oculto con un triplete. Ese triplete lleva una carga que ningún otro campo neutro compensa.

**Las cuerdas cuyo campo se enciende gratis son las que tienen el color demasiado fuerte.** Es lo observado en estas 138 cuerdas, no un teorema.

## 7. Correcciones, comprobaciones y límites

- **Encargo:** «17/3 ÷ 4 = 1,42» no vale. Al juntar débiles cambia también k_Y.
- **R11551 (`core-hyper`):** «ninguna lectura de nivel 2 tiene los dos campos que juntan» vale cuando cada débil es un factor SU(2) entero. Lo confirmo en ese caso: con factores enteros no hay (2, 2) de tres familias con los dos campos. Si una débil es un trozo de un SU(3) oculto, la 171 los tiene.
- **`core-chain`, sección 6:** a las dos salidas, cargas fraccionarias o subir de nivel cambiando la operación, se añade una tercera: subir de nivel encendiendo campos, sin cambiar la operación.
- **Comprobado:** la cuenta de familias, con todas las dimensiones sumando los 440 y 896 fermiones; suma de hipercargas cero; M50 a mano; la invariancia del término cúbico en cuatro raíces al azar.
- **Alcance:** M50, sus 25 y sus 112. Vectores de longitud² 4 y 6; con 6 no mejora nada. Todas las SU(3) y SU(2) hechas de raíces; hasta 4 colores y 5 débiles. No otras inclusiones.
- Campos que juntan de dos en dos. Un campo que junte tres copias a la vez no está contado.
- La búsqueda de m = 1 con dos copias usa solo factores enteros.
- Los términos con osciladores a la izquierda no están en las masas.
- Un lazo, sin umbrales de la cuerda, M_s = 5,27 × 10¹⁷ × g GeV. *Estimación.*
- No he abierto literatura nueva. La cuenta de k_Y es de la clase conocida que cita `core-hyper`. No presento nada como nuevo.
- Ejecutado: todos los modos de `core_diag.py`, menos de una hora en total, y `ruff` sobre ese archivo. Ni pytest ni Lean.

## 8. Registro propuesto

| ID | Título | Estado |
|---|---|---|
| R11580 | m colours and n weak forces of level one broken to their common parts, whole charges: k_Y = 4N - 4m/3 - n, N >= 2 when the factors are separate; at N = 2, k_Y/k_2 = 7/3, 11/9, 2/3 for one colour and 2, 3, 4 weak copies, 5/3 for two and two | symbolic |
| R11581 | One loop, known particles only: k_Y/k_2 = 1.21 to 1.29 and k_3/k_2 = 1.00 to 1.03 between 1e17 and 1e18 GeV, so raising k_2 alone spoils the strong force | numerical estimate |
| R11582 | Extra pairs at 1 TeV needed to fit: 3.4 for (10/3, 2, 2); 8.4, 9.2 and about 10 for (14/3, 2, 1), (11/3, 3, 1), (8/3, 4, 1), these with string coupling at least 1.2 | numerical estimate |
| R11583 | M50 and its 137 stored three-family daughters: readings with three net families, whole charges and a massless neutral scalar that joins the copies exist for one colour and two (67 strings), three (14) and four (M50) weak copies, two colours and one (10) and two (1) | numerical; complete within the stated embeddings |
| R11584 | Daughter 171 of M50 (one line, SU(3)^4 x SU(2)): two colours and two weak copies, three net families, whole charges, (k_Y, k_2, k_3) = (10/3, 2, 2), neutral scalars that join both | numerical |
| R11585 | SCOPE of R11551: it holds when each weak copy is a whole SU(2) factor; with one inside a hidden SU(3) the joining scalars of both kinds exist | correction, by R11584 |
| R11586 | Daughter 171 fits the measured forces at one loop with its own Q and d pairs, two chosen sums of logarithms, coupling 0.89, no new particle near 1 TeV required | numerical estimate |
| R11587 | Daughter 171: the scalar that joins the weak copies has no direction with D = 0, nor with the anomalous U(1) of either sign; least cost 0.95 (g^2/4) v^4 for both joining fields | numerical, with a separating vector |
| R11588 | Hence daughter 171 works only if a loop gives that scalar a negative squared mass; not computed | conjecture |
| R11589 | Daughter 171, all neutral fields on: SU(3) x SU(2) x U(1)^2, first-order masses for 4 of 4 Q pairs and 1 of 1 u pairs, 13 pairs of d type, 6 L and 6 e left; one Higgs doublet gives mass to two up quarks or none | numerical upper bound, no vacuum |
| R11590 | M50 without lines, one colour and four weak copies: three net families, one per plane as 3 - 2, k = (8/3, 4, 1) | symbolic count, checked by code |
| R11591 | The same reading, all neutral fields on: exactly 12 force bosons left and every charged pair heavy at first order | numerical upper bound, no vacuum |
| R11592 | The same reading has no massless Higgs doublet | numerical; by hand in the unturned sector |
| R11593 | The same reading: numerical zeros of D and cubic F in the unturned sector with the four weak copies joined, residual 1e-21, 26 forces left | numerical indication, not a vacuum |
| R11594 | In these 138 strings the joining fields can be on with D = 0 in ten strings with (1, 2) and in M50 with (1, 4), and never for (1, 3), (2, 1) or (2, 2) | numerical |

R11595 a R11599 quedan libres.

**Mapa.** Hija 171 de M50: **en reserva**, cumple Cero, tres familias, cargas enteras y 5/3; falla la energía del campo que junta las débiles. M50 con cuatro débiles: **laboratorio**, tres familias sin líneas; sin Higgs y con el color demasiado fuerte.

**Siguiente paso.** Un solo número: la masa² a un lazo del campo del sector sin girar que junta las dos débiles en la hija 171. Si es negativa, la cuerda pasa a candidata y toca buscar términos de cuatro campos para las 13 parejas de tipo d. Si es positiva, se aparta.

## Nota al integrar (30 de diciembre, integración 66)

- La hija 171 se llama **M55** en los textos. Queda **en reserva**.
- Se ha repetido solo `forces`: misma salida. Las búsquedas, las masas y los puntos con D = 0 no se han repetido. La prueba rehace la cuenta de k_Y y el 10/3 de M55.
- «Tres familias» es la cuenta neta. No hay vacío.

## Nota al integrar (30 de diciembre, integración 67)

- **CORRECCIÓN (`core-m55`, R11680 a R11685).** M55 está **apartada**. El segundo U(1) de R11589 es B′, bariónico en los quarks y sin anomalía, y ningún escalar neutro lo rompe. La masa a un lazo del campo que junta las débiles no se ha calculado y ya no decide.
