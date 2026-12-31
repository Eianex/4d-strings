**Qué se ha construido:** una **tercera operación de orden tres** sobre M65 y sobre su hermana de seis familias: un desplazamiento en la parte oculta junto con una traslación de los planos. De M65 salen cuerdas con tres familias, las dos uniones, el top de la regla y una fuerza oculta **SU(4) limpia**.
**Qué elección cambia:** la operación de orden dos queda descartada para esta clase, y la clase *no* se cierra: se abre con el 3. M65 tiene sucesora por *escala*, pero no por *carrera*: sigue habiendo una sola fuerza oculta limpia.
**Qué es nuevo y qué es comprobación:** nuevos en este repositorio, los dos descartes del 2, la lista completa de la tercera operación, y las cuerdas con SU(4) limpia. Comprobación: sin la tercera operación, el programa devuelve M65 (3, 12, 3 familias) y la hermana (6, 6, 6).
**Elegido y calculado:** elegidos, dejar intacto el primer E₈, donde vive el candado, y pedir las dos uniones. Calculados, el cierre, las familias, las cargas, la materia oculta y D = 0. *No* calculados, los términos F, las masas ni el bottom.

# build-half6: ¿falta el 2, o falta otro 3?

> **Nota (build-su4, 31 de diciembre).** «SU(4) limpia» quiere decir aquí limpia *por cargas*. Al contar las masas, sus sextetes necesitan 13 campos o más, y las dos cuerdas caen. Ver [build-su4](build-su4.md).

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R17489 a R17496 y R17507 a R17516, solo propuestas. Un autor, un programa, sin lector. Programa: [build_half6.py](../scripts/build_half6.py). Salida entera: [build_half6.txt](../data/build_half6.txt).

## 1. Dónde viven las seis familias

**Paso 1.** La cuerda tiene cinco clases de estados: los del plano y cuatro giradas, t, w, wt y wtt.

| Clase | M65 | Hermana SO(8) × SU(3) |
|---|---:|---:|
| plano | 3 | 3 |
| t | 3 | 3 |
| w, wt, wtt | −1, −1, −1 | −1, −1, **+2** |
| **Total** | **3** | **6** |

**Paso 2. La etiqueta de dos valores.** Las seis no son «dos mitades de tres». Las seis primeras viven en la copia 1: tres en el plano y tres en t. Las clases w suman 0 en la hermana y −3 en M65. *El 6 no es 2 × 3 repartido en dos copias iguales de un mismo sitio.* El plano y t son clases distintas del mismo giro de orden tres.

## 2. Camino A: una operación de orden dos

Hay dos tipos posibles, y miré los dos.

**Con giro: medio giro de dos planos.**

- Conserva la supersimetría. En la parte derecha hay 9 medios giros que conmutan con el primer giro, (1,1,1)/3.
- *Ninguno* conmuta con el segundo, (0,1,2)/3. Los 9 lo mandan a su inverso, porque intercambian dos planos.
- Por tanto, la parte izquierda también tiene que invertir el segundo desplazamiento. Miré las 54 formas del candado. La inversión que conserva la hipercarga existe **solo cuando color y fuerza débil no están separados**: en 18 de 54.
- La regla 3 − 1 − 1 = 1 pide justo lo contrario, que estén separados. **El medio giro y el top de la regla se excluyen.**

**Sin giro: un desplazamiento puro.**

- La parte derecha no admite traslación de orden dos: el primer giro solo deja fijas las de orden tres, porque det(1 − t) = 27 es impar. El 2 solo puede tocar la parte izquierda, así que cambia de red pero no añade puntos fijos.
- Lista completa: 1024 desplazamientos dejan enteras nuestras fuerzas y las dos ocultas. Cierran 512 (uno es no hacer nada). Con tres fases son 1536 casos.
- **Ninguno da tres familias.** El número neto de Q es par en los 1536: 6 → 6, 4, 2, 0… nunca 3.

*La paridad de Q es una cuenta completa, no un teorema.* Todos los casos pasan la prueba de anomalías del color. En 618 la hipercarga cae en la carga anómala, y no servirían aunque dieran tres.

**Respuesta: el 2 no lleva de 6 a 3.** Vale para la hermana SO(8) × SU(3) con el candado; no digo nada de otras cuerdas.

## 3. Camino B: una tercera operación de orden tres

**A mano.**

- Un giro nuevo no cabe: los giros diagonales de orden tres con supersimetría son los dos que ya hay y sus combinaciones.
- Una traslación sí cabe: det(1 − t) = 27 = 3 × 3 × 3. Va unida a un desplazamiento en la parte oculta.
- Si no toca el primer E₈, los campos del plano no la notan. Las tres familias del plano y los tres términos del top quedan iguales. **Respeta el top sin pedir nada.**
- Las tres familias de t y las de las clases w sí cambian. El total hay que contarlo.

**Elegí el camino B:** el A falla por el top o por la paridad, y este respeta el top de entrada.

**Qué cambia en la geometría.** Los tres planos pasan de estar pegados entre sí a ser independientes. En t, cada estado tenía 3 puntos fijos; ahora la tercera operación elige uno, y a cambio aparecen dos sectores nuevos.

**La lista es completa** para desplazamientos que no tocan el primer E₈ y dejan entera la segunda copia. Son 6075 por cuerda, que por simetría quedan en 342 (M65) y 261 (hermana). Cada uno lleva 27 fases. *En todos los casos se cancela el color al cubo, se cumple la anomalía universal y la hipercarga queda sana.*

| Tres familias y las dos uniones | Fuerza que queda en el E₈ oculto | Casos |
|---|---|---:|
| M65 | SU(2) × SU(2) × SU(2) | 4320 |
| M65 | SU(3) × SU(3) | 3840 |
| M65 | **SU(4)** | 1080 |
| M65 | SU(6) entera | 126 |
| Hermana | SU(2) × SU(2) × SU(2) | 2592 |
| Hermana | SU(4) | 864 |
| Hermana | **SU(3) × SU(4)** | 768 |

*La hermana baja de 6 a 3 con un 3, no con un 2.* Y aparece lo que faltaba en 72 594 cuerdas: tres familias con dos fuerzas ocultas *distintas*, SU(3) × SU(4).

## 4. ¿Son limpias esas fuerzas?

El índice mide cuánta materia lleva cada fuerza: 1 por cada fundamental. «Sin pareja» es la parte que no puede ganar masa mientras se conserven nuestras fuerzas y las ocultas del E₈.

| Cuerdas | Contenidos | Sin pareja | ¿Atada a nosotros? | Limpia |
|---|---:|---|---|---|
| Hermana, SU(3) × SU(4) | 16 | SU(4): 6 a 16; SU(3): 16 a 34 | SU(3), siempre | **no** |
| M65, SU(3) × SU(3) | 35 | 6 a 26 | al menos una de las dos, siempre | no |
| Hermana, SU(4) | 6 | 4 a 12 | sí, toda | no |
| **M65, SU(4)** | **4** | **0** | **nada** | **sí** |

**Las dos fuerzas distintas no sirven.** En las 16 comparten entre 18 y 24 estados quirales, cargados bajo las dos a la vez. Además, la SU(3) lleva materia quiral con nuestras cargas. No pueden condensar cada una por su lado.

**La SU(4) de M65 sí.** No tiene ninguna materia obligada a quedarse ligera y nada nuestro la lleva.

## 5. Las cuatro cuerdas con SU(4) limpia

Son dos parejas; dentro de cada una solo cambia la fase.

| | Corta | Larga |
|---|---|---|
| Q (y opuestas) | **4 (1)** | 7 (4) |
| u | 4 (1) | 7 (4) |
| d | 9 (6) | 18 (15) |
| L, con los Higgs | 10 (7) | 26 (23) |
| e | 6 (3) | 18 (15) |
| Índice de SU(4), todo con pareja | 12 | 24 |
| Cargas partidas | ninguna | ninguna |

k_Y/k₂ = 5/3 no cambia, porque nuestras fuerzas son las mismas.

**Paso 1. El top.** Hay tres términos Q u H de primer orden en el plano, uno por cada Higgs. La regla sigue: un Higgs, un solo quark pesado.

**Paso 2. D = 0.**

- *Corta:* de sus dos fases, una tiene D = 0 con las dos uniones encendidas y quedan solo nuestras fuerzas y SU(4). La otra **no tiene vacío**.
- *Larga:* las dos fases lo tienen.
- Aparece un U(1) anómalo. Su término obliga a encender campos, así que la cuerda *pide* moverse a ese vacío.

**Paso 3. La paridad del protón.** Hay paridades con tres familias impares que emparejan toda la materia de SU(4). En M65 sobraban cuatro unidades. **El precio es un U(1) de más.** No tiene anomalía, ve a nuestros quarks y leptones y, en la corta, no ve la materia oculta. Sería una fuerza parecida al fotón con partícula pesada, un Z′. *Queda como cuestión abierta, no como defecto*: hay que ver a qué escala se rompe. En la larga también hay paridades sin U(1) de más, pero sobran otra vez las cuatro unidades.

**Paso 4. La escala.** Dejé libres las masas de las parejas extra entre las supercompañeras y la cuerda. Pregunté qué x = 1/α permite que las tres fuerzas se junten.

| Supercompañeras | Corta: x máximo | Larga: x máximo |
|---|---|---|
| 10⁸ GeV | 23,5, con la Q extra en unos 3 × 10⁹ GeV | 23,5, con Q extra en unos 5 × 10¹⁵ GeV |
| 10⁹ GeV | no cabe | 24,5 |
| 10¹⁰ GeV | no cabe | 25,5 |

SU(4) permite un gravitino de 10⁸ GeV hasta x = 24,6. **Caben juntas**, algo que la SU(3) de M65 no permitía (pedía x < 18,9). *Es solo sitio:* las masas son libres aquí, no calculadas. La corta va muy justa.

**Paso 5. La carrera. Primer fallo.** Hay una sola fuerza oculta limpia. `build-race` pide dos para sujetar el dilatón. Aquí me paro: no miro el bottom.

**Lo que salté.** Los términos F no están comprobados. Las reglas exactas que usé en M65 no valen tal cual: la traslación cambia la condición de los planos en las clases giradas.

## 6. Qué permite decidir

- **El 2 queda fuera** para la hermana con el candado.
- **La clase de dos copias sigue abierta.** Las 72 594 cuerdas eran de *dos* operaciones de orden tres. Con tres hay más, y algunas mejores que M65.
- **La sucesora de M65 en reserva es esta familia con SU(4).** Arregla dos de sus tres fallos en lo que toca a cargas y a sitio: escala y materia sobrante. No arregla el dilatón.
- *Nombre:* propongo al coordinador la siguiente etiqueta M libre para la larga, que es la que tiene margen de escala. La corta es la que lleva menos partículas de más.

## 7. Límites

- Un autor y un programa. Las cuentas son exactas; no hay segunda comprobación independiente.
- La lista del camino B no incluye desplazamientos que toquen el primer E₈ ni que partan la segunda copia. SU(2) × SU(2) × SU(2) no la he mirado por dentro: son tres fuerzas iguales y de tamaño 2.
- D = 0, paridades y U(1) de más se miraron en *una* cuerda de cada uno de los cuatro contenidos. Cada contenido reúne 270 casos, que cuento como iguales por su contenido, no por una prueba de simetría.
- «Sin pareja» no mira si el término de masa existe, solo si las cargas lo permiten.
- El gravitino es un orden de magnitud y la petición de 10⁸ GeV la uso como me la han dado.
- *Nuevo* es nuevo en este repositorio; no he buscado bibliografía.

**Ejecutado:** `turns`, `half_turn`, `halves`, `shifts`, `base`, `third_m65`, `third_sister`, `two_forces` (4), `fields` (4), `photon` (3) y `room`. `ruff` limpio. Ni pytest ni Lean.

## 8. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R17489 | The nine supersymmetric half turns that commute with (1,1,1)/3 send (0,1,2)/3 to its inverse | symbolic, complete enumeration |
| R17490 | A symmetry of the first E8 that inverts the second shift and keeps our forces and hypercharge exists only for the 18 of 54 locks with colour and weak force together, so it excludes the one-top rule | symbolic, complete enumeration |
| R17491 | No translation of order two is fixed by the first turn, det(1 - t) = 27, so an untwisted operation of order two is a pure left shift | symbolic |
| R17492 | The 512 closed left shifts of order two on the SO(8) x SU(3) sister that keep all its forces never give three net families in 1536 cases; the net number of Q is always even | numerical, complete list; no short reason |
| R17493 | The six families of the sister are 3 in the plane class, 3 in t and 0 in the three w classes; M65 has -3 there | numerical, exact counts |
| R17494 | A third order-three operation, a hidden shift with a translation of the planes that leaves the first E8 alone, keeps the three first-order top terms and the three families of the plane class | symbolic counting |
| R17495 | It has 6075 closed shifts on M65 and 6075 on the sister, with 27 phases each; colour cubed and universality hold and the hypercharge is healthy in all | numerical, complete list of its class |
| R17496 | On the sister it gives three families with both joins and hidden SU(3) x SU(4), absent from the 72594 strings with two operations | numerical, complete list |
| R17507 | In those 16 contents the two forces share 18 to 24 chiral states and SU(3) carries chiral matter of ours, so there is no clean race | numerical, exact counts |
| R17508 | On M65 it gives three families with both joins and a clean hidden SU(4), in four contents | numerical, exact counts |
| R17509 | The short one has one extra pair of Q and u, six of d and three of e, whole charges and hidden index 12, all paired | numerical, exact counts |
| R17510 | In one string per content, three of the four have D = 0 with both joins and only our forces and SU(4) left; the fourth has none | numerical, linear programs |
| R17511 | With a proton parity that pairs all SU(4) matter one non-anomalous U(1) that sees our matter is left | numerical, linear programs |
| R17512 | With free masses of the extra pairs the three forces can meet at 1/alpha up to 23.5 (short) and 23.5 to 25.5 (long), compatible with a gravitino of 1e8 GeV from SU(4) | heuristic, one loop, masses not computed |
| R17513 | First failure of the four: only one clean hidden force | symbolic counting; depends on R17417 to R17425 |

R17514 a R17516 quedan libres.

**Mapa:** «dividir por 2 la hermana de seis familias», *cerrada*: el medio giro choca con el top y el desplazamiento da siempre un número par. «Tercera operación de orden tres», *abierta y mejor que M65*: tres familias, top por regla, SU(4) limpia; falla en el dilatón. Hermana con SU(3) × SU(4), *apartada*: fuerzas atadas entre sí. M65, *en reserva*.

## 9. Siguiente paso

Uno: **deducir la regla exacta de los acoplos con la traslación y buscar en la cuerda larga un punto con F = 0 y masas calculadas.** Diría si el sitio que hay para las fuerzas es real. En paralelo hace falta una decisión sobre el dilatón: con una sola SU(4) limpia, ¿puede sujetarlo el término del U(1) anómalo, que M65 no tenía? *Es una idea por comprobar.*
