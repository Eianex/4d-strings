**Decisión en 4D que cambia: ninguna de las cuatro cuerdas que tenemos (M1, M51, M56, M60) se queda en cuatro dimensiones por sí misma. «Dos direcciones grandes, seis no» no sirve hoy para elegir cuerda: sigue IMPUESTO en las cuatro. M1 y M51 dejan de contar como «las más rígidas»: las dos pueden abrir dos direcciones más, D = 6, con color, fuerza débil e hipercarga enteros.**

**Lo primero que falla es una cuenta nuestra. El programa que decía «las demás direcciones de M1 rompen nuestras fuerzas» calculaba mal la hipercarga. M1 tiene 131 campos neutros, no 43. Con la cuenta buena, M1 se abre, y el trío que lo hace ya está encendido en su vacío guardado.**

# core-hold: ¿se queda alguna cuerda nuestra en cuatro dimensiones por sí misma?

> **Nota del 30 de diciembre de 2026, integración 78.** La pregunta sobre M1 (R12611) está respondida: su trío, él solo, abre D = 6 (R12920 a R12929). En el punto de 35 valores no está demostrado.

> **Nota del 30 de diciembre de 2026, integración 76.** **CORRECCIÓN** (`core-point51`): los puntos de M51 conservan 13 fuerzas, no 12; sobra una B − L (R12563). P no está sujeto (R12562). `origin6_other_models.m1` ya está arreglado (R12568). «Sigue impuesto» en R12491 queda reescrito por R12680.

> **Nota del 30 de diciembre de 2026, integración 75.** Registrado como R12480 a R12491. Las seis órdenes repetidas al integrar dan la misma salida, y los 131 campos neutros de M1 salen otra vez con código aparte, en la prueba. **CORRECCIÓN:** «M1 se abre a D = 6» es probable, no demostrado: M1 gira también la izquierda (R12611).

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. CORE-90. IDs R12480 a R12491, solo propuestas. Rama `opus-5.5-high/core-hold`. Un autor, sin revisar, nivel árbol y supersimetría exacta. Programa: [core_hold.py](../scripts/core_hold.py), seis órdenes de menos de un minuto; salida en [core_hold.txt](../data/core_hold.txt). Sigue a `core-close` y `core-stop`.

## 1. Una página para el propietario

**La pregunta.** Una cuerda con dos direcciones grandes y seis pequeñas puede tener una salida: unos campos que, al encenderse juntos, agrandan alguna de las seis. En M56 y M60 la había. ¿Hay alguna cuerda sin salida? Si la hubiera, «cuatro dimensiones» sería una razón para elegirla.

**Cuándo hay salida, por pasos.**

1. **Cargas que suman cero.** Un par, p + (−p) = 0, o un trío, p₁ + p₂ + p₃ = 0. Los campos deben tener la misma mitad derecha y ninguna de nuestras cargas.
2. **Longitudes que encajan.** Abrir una dirección gasta una carga a la izquierda y una dirección a la derecha, y las dos longitudes han de ser iguales. Un trío contra un plano pide

        a² − a·b + b² = n · (c² − c·d + d²)

   Con n = 1 hay solución: a = 1, b = 0, c = 1, d = 0 da 1 = 1. Con n = 2 no la hay nunca: **un trío solo está acotado.** Con n = 2 y *dos* tríos sí: 1 + 1 = 2 · 1.
3. **Que nadie se oponga.** Los términos entre campos (F) no deben frenar al par o al trío.

**Qué tendría que faltar para que una cuerda se quede en cuatro:** que en ninguna clase haya cargas sin nosotros que sumen cero, o que solo haya una y con n = 2. No lo decide cuántos campos neutros hay, sino **el signo de sus cargas**. M1 tiene 131 neutros y solo 4 de sus 59 clases tienen un conjunto que suma cero.

**Lo que sale.**

| | **M1** | **M51** | **M56** | **M60** |
|---|---|---|---|---|
| Clases con carga cero y nuestras fuerzas enteras | 4 de 59 | 3 de 17 | 5 de 17 | los 3 planos y clases giradas |
| **Direcciones que abre una clase sola, en el punto simétrico** | **2: D = 6** | **2: D = 6** | 2: D = 6 | 2 por plano: D = 6 con uno, D = 8 con dos |
| Qué lo abre | un trío, n = 1 | dos tríos a la vez, n = 2 | dos tríos, o conjuntos de cinco | un trío, n = 1 |
| ¿Lo paran las cargas? | no | no | no | no |
| ¿Lo para F hasta cuatro campos? | no | no | no | no |
| ¿Lo para la regla que protege al protón? | **no**: el trío está encendido y la regla sigue | no hay tal regla en su punto | a D = 6 sí; **a D = 5 no** | no |
| ¿Está ya encendido en un punto guardado? | **sí**, el trío entero | un trío sí; el segundo, no | sí, el par 289 + 297 | sí, un trío |

*Las columnas M56 y M60 vienen de `core-close` y `core-stop`; no las he rehecho.*

**M1, el caso más claro.** El trío 186 + 187 + 189 está encendido en su vacío de 35 valores. He seguido su crecimiento con todas las ecuaciones resueltas a cada paso. Sus tres tamaños pasan de (0,007; 4,0; 0,07) a (1,5; 9,0; 4,2) sin que nada lo pare. Más allá la cuenta deja de ser fiable, porque los términos largos, que no conocemos, pesan tanto como los conocidos.

**M51, el caso más cerrado.** En su punto con nombre, el par está bloqueado y solo queda un trío de n = 2, que no abre. Pero basta mover el punto: hay otro, con las mismas 12 fuerzas y sin ningún término en contra hasta seis campos, donde los dos tríos están encendidos. *Su punto casi se queda; la cuerda, no.*

**Qué añade a la ley 26 → 10 → 4.** La ley cuenta las direcciones quietas: 2 + 24 ÷ [(1 + 2) × (1 + 3)] = 4. Eso no cambia. Se cierra una esperanza para las cuerdas que tenemos: que alguna sujetara sola las otras seis. *No digo que no pueda existir una que lo haga.*

| Enunciado | Tipo | Confianza |
|---|---|---|
| Las cuatro cuerdas, su giro y sus puntos | **IMPUESTO** | – |
| Color, fuerza débil e hipercarga enteros | **OBSERVADO** | – |
| Solo cuatro dimensiones grandes | **OBSERVADO** | – |
| Un trío abre dos direcciones de M1 | **DEDUCIDO** en el punto simétrico | *enteros exactos, con R8501* |
| Dos tríos abren dos direcciones de M51 | **DEDUCIDO** en el punto simétrico | *rango exacto, con R8501* |
| Hay puntos con el término anómalo pagado donde siguen encendidos | **DEDUCIDO** | *numérico* |
| Que ahí el final sea D = 6 | **PROBABLE** | *argumento físico* |
| Dos grandes y seis no | **IMPUESTO** en las cuatro | – |

## 2. La condición, con términos exactos

> Una cuerda con nuestras fuerzas enteras tiene una dirección que se mueve si alguna clase (campos con la misma mitad derecha) contiene campos neutros bajo color, débil e hipercarga cuyas cargas suman cero con pesos positivos. Esa dirección abre d dimensiones si las direcciones izquierdas que conmutan y el plano derecho tienen d vectores nulos racionales independientes. Se queda si F prohíbe encender el conjunto.

- **Lo primero es necesario** *(exacto, dentro de una clase)*. Si ninguna combinación positiva de cargas da cero, D = 0 obliga a apagar todos los campos de esa clase.
- **Lo segundo vale con índice 1** (R8500, R8501). Con índice mayor la prueba no decide.
- **La cuenta de rango.** Abrir d direcciones pide d cargas izquierdas y d derechas. El rango que queda en las cuerdas sin giro izquierdo no puede pasar de 26 − D.
- **Lo que decide la cuerda:** los signos de las cargas y el nivel n. *No lo deciden* el número de neutros, ni los campos sin girar (M1 y M51 no tienen ninguno que sirva), ni el rango sobrante: en las cuatro cabe.

## 3. M51 (R12480 a R12483)

*358 campos, 17 clases, todas de índice 1. Rango exacto. Nuestras fuerzas viven a nivel 2, en dos copias unidas.*

Ningún campo sin girar suma cero. Catorce clases no tienen ningún conjunto. Quedan tres:

| Clase | Neutros | c | Nivel n | Qué abre |
|---|---:|---:|---:|---|
| sector 2, 30 tríos como (148, 155, 169) | 31 | 1 | 2 | **nada: acotada** |
| sector 2, (229, 237, 263), (232, 235, 259) y diez tríos del 231 | 27 | 3 | 2 | **dos: D = 6** |
| sector 3, el par (344, 355) | 2 | 1 | 1 | **una: D = 5** |

- c es el número de direcciones que conmutan. Los diez tríos del 231 cuentan como una.
- En la primera clase, 3 de los 31 neutros llevan carga de cada copia por separado. Ninguno entra en los 30 tríos. *No he estudiado sus mezclas invariantes.*
- **Comprobación de sitio:** dos tríos gastan 4 de las 22 cargas. Quedan 18, y D = 6 ofrece 20: caben.

**En el punto P de `core-m51`.**

- *El par:* 344 y 355 tienen masa por términos de tres campos. **Cerrado ahí.**
- *Los tríos:* 229 y 235 están apagados. Solo queda encendido el trío del 231, y uno solo no abre (n = 2).
- *¿Se pueden encender 229 o 235 desde P?* No pesan hasta cuatro campos. Con seis, la regla permite términos como 1 · 25 · 44 · 229 · 231 · 232, que les darían masa. **No he calculado sus coeficientes.** Si no son cero, P se queda en cuatro dimensiones para todo lo mirado.

**La cuerda no se queda.** Hay otros puntos con D = 0, término anómalo incluido (error 4·10⁻³² o menor), y las mismas 12 fuerzas:

| Encendidos | Apagado además de lo de P | Términos en F, tres a seis campos |
|---|---|---:|
| 229, 237, 263 y un trío del 231 | 232 (y 235) | **0** |
| 232, 235, 259 y un trío del 231 | 237 (y 229) | **0** |

El segundo guarda la masa del up pesado a primer orden, porque 229 y 52 siguen en cero. *No he mirado el resto de masas. El fallo del Higgs y el del protón de M51 siguen donde estaban.*

## 4. M1 (R12484 a R12488)

*272 campos, 59 clases. M1 mueve los dos lados: a la izquierda intercambia dos pares de planos. El programa de `core-close` no le sirve; uso su lista guardada, que trae ya hecho el intercambio.*

**El error.** `origin6_other_models.m1` calculaba la hipercarga como q · y. Lo correcto es 6 · q · G · y, con G la matriz de productos de la red. Con la fórmula buena salen hipercargas enteras en sextos y tres familias; con la mala, no. Neutros: **131**, no 43.

| Sector | Neutros | c | Índice | Conjunto que suma cero | Qué abre |
|---|---:|---:|---:|---|---|
| (2, 1) | 6 | 1 | 1 | trío (140, 142, 143) | **dos: D = 6** |
| (4, 0) | 6 | 1 | 1 | trío (186, 187, 189) | **dos: D = 6** |
| (0, 1) | 5 | 3 | 1 | tríos con 35 y 39 | sin decidir: el intercambio los mueve |
| (3, 0) | 2 | 1 | 9 | par (180, 181) | la prueba no decide (R8503 a R8505) |

- **Las otras 55 clases no tienen ningún conjunto** *(exacto)*. Los campos sin girar, tampoco.
- **Son los dos rayos que ya conocía `origin-12`** (R9004), donde se construyó su final en D = 6. Lo nuevo es que no tocan ninguna de nuestras fuerzas.
- **Comprobación de sitio:** el rango de M1 es 18. El trío gasta 2 y deja 16. En D = 6 el máximo es 20, y el intercambio quita 4: 20 − 4 = 16. *Cabe justo.*
- **No se suman:** los dos tríos no son independientes. Juntos no dan D = 8 por esta vía.
- **Rutas que mezclan clases:** de las de cuatro campos que respeta el intercambio, tres son neutras. Según R8963 cada una abre una dirección. *Heurístico.*

**En el vacío guardado de 35 valores** (`m1-exact`):

1. El trío (186, 187, 189) está entero encendido. El otro tiene dos de tres.
2. Quedan 4 direcciones libres. El trío crece moviendo a la vez otros valores.
3. En la unidad de `core-stop`, X = 4π² · |v|²:

| Paso | X₁₈₆ | X₁₈₇ | X₁₈₉ | Términos largos ÷ exactos |
|---:|---:|---:|---:|---:|
| 0 | 0,007 | 4,0 | 0,07 | 0,13 |
| 20 | 0,15 | 5,2 | 0,79 | 0,45 |
| **40** | **1,5** | **9,0** | **4,2** | **0,91** |
| 70 | 3,7 | 17 | 21 | 6 |
| 100 | 43 | 90 | 116 | 970 |

4. **Fiable hasta el paso 40.** Después mandan los términos largos, cuyos coeficientes están sorteados. En los pasos 111 y 112 el programa ya no avanza; ahí el número no significa nada y no lo leo como freno.
5. **El protón no lo para.** La simetría de orden 6 de ese conjunto prohíbe QdL, LLe, udd y LH a todo orden (`m1-exact`). El trío está dentro del conjunto, así que crece sin romperla.

## 5. ¿Hay una razón general? (R12490)

*Argumento a mano, no teorema.* Con supersimetría exacta un campo solo se frena por D o por F. D no frena nunca un conjunto que suma cero. Si además todos sus campos están en una clase de índice 1, el conjunto es «corriente × coordenada», el tamaño de un toro escrito en otros ejes, y F tampoco lo frena en el punto simétrico, a ningún orden. Por tanto **toda cuerda con un conjunto neutro de ese tipo tiene al menos una dirección libre**, y solo el nivel n puede acotarla. Eso no obliga a que el conjunto exista. Dentro de una sola clase, R8506 da un ejemplo sin ninguno, en D = 8 y con taquiones. En las tres cuerdas de D = 4 cerradas por clase que miró `origin-10`, la salida apareció al mezclar clases (R8964). Y el término anómalo empuja en contra de quedarse: obliga a encender muchos neutros, y con ellos aparecen direcciones nuevas. No conozco un teorema que diga «siempre se abre alguna», ni he abierto una fuente que lo diga. **Una cuerda sin salida no está excluida; ninguna de estas cuatro lo es.**

## 6. Lo primero que falla y correcciones

**Lo primero que falla:** «con nuestras fuerzas enteras M1 no se abre».

- **A `origin-6`, punto 4 y sección de M1.** «Las demás direcciones de M1 rompen el Modelo Estándar» es **falso**. Lo causó la matriz G que faltaba. Los tríos (140, 142, 143) y (186, 187, 189) son neutros. No toco el programa: `origin6_test.py` fija el resultado viejo y hay que cambiar los dos a la vez.
- **A `origin-12`, límites.** Decía «no he comprobado que se puedan sumar al vacío de M1 con su término FI». Uno de los dos ya está encendido en él.
- **A `core-sizes`.** «M51 es la más rígida de las cuatro» y «una dimensión extra observada descartaría M51 salvo que la abran campos girados»: la abren.
- **A `core-m51`, R11144.** «Con seis campos y 229 = 52 = 0, F = 0 solo sale con 235 = 0» no es general. Con 237 apagado, 235 puede estar encendido y no queda ningún término hasta seis campos.
- **Propia.** Mi primera lectura de M1 usó esa tabla vieja y daba «M1 se queda». También vi un «tope» del trío de M1 que era del camino elegido, no de las ecuaciones.

## 7. Límites

- **Clase buscada:** campos sin masa de una sola clase, en el punto simétrico. En M1, además, las rutas de tres y cuatro campos de `origin-12`. En M51 no he mirado las que mezclan clases.
- Que el final sea D = 6 con muchos otros valores encendidos es un argumento físico. El final de M1 está construido en `origin-12` para la cuerda madre. El de M51, no.
- R8500 y R8501 son de esta línea y siguen sin revisar.
- M1: un solo juego de coeficientes sorteados para los términos de más de cuatro campos. De 682 términos, 41 son exactos.
- M51: en los puntos nuevos los términos hasta seis campos están ausentes por regla de selección. De siete en adelante no he mirado.
- Que pueda abrirse no quiere decir que se abra. Nada aquí mira la rotura de la supersimetría.
- **Ejecutado:** las seis órdenes de `core_hold.py` y `ruff` sobre ese archivo. Ni pytest ni Lean.

## 8. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R12480 | M51 with colour, weak force and hypercharge whole: three of the 17 classes have sets of zero charge, all twisted (two in sector 2, one in sector 3); the other fourteen have none | numerical, exact |
| R12481 | M51 can open two directions at the symmetric point: one class of sector 2 has three commuting neutral trios against a right plane of level 2, and two equal trios solve 1 + 1 = 2; a single trio is bounded | numerical, exact rank, uses R8501 |
| R12482 | M51 has two families of points with D = 0 (anomalous term included), only our twelve generators left, two orthogonal neutral trios on and no allowed term in any F to six fields: nothing found holds the string at D = 4; corrects the reach of R11144 | numerical; selection rule from five fields |
| R12483 | At the point P of core-m51 the pair (344, 355) is massive from three-field terms and only one bounded trio is on; fields 229 and 235 have allowed six-field mass terms, coefficients not computed: whether P itself is held is open | numerical, open |
| R12484 | The neutral fields of M1 are 131, not 43: origin6_other_models.m1 left out the Gram matrix in the hypercharge; the sentence of origin-6 that the other directions of M1 break the Standard Model is false | numerical, exact |
| R12485 | M1 with our forces whole: 4 of 59 classes have sets of zero charge; the trios (140, 142, 143) and (186, 187, 189) have index 1 and level 1 and each opens two directions (D = 6), with rank 16 = 20 - 4 left | numerical, exact, uses R8501 and R9004 |
| R12486 | The two plane-opening rays of R9004 and three of the four-field rays kept by the exchange of M1 are neutral under colour, weak force and hypercharge | numerical, exact; the end of the four-field rays is heuristic (R8963) |
| R12487 | At the stored vacuum of 35 values of M1 the trio (186, 187, 189) is wholly on; its three sizes X grow from (0.007, 4.0, 0.07) to (1.5, 9.0, 4.2) along the four free directions with D = F = 0, before the drawn long terms equal the exact ones | numerical, one draw of the coefficients beyond four fields |
| R12488 | The order 6 symmetry of that vacuum, which forbids QdL, LLe, udd and LH, does not stop the trio | symbolic, uses m1-exact |
| R12489 | None of M1, M51, M56 and M60 is held at D = 4 by charges, by F to four fields or by a proton parity: each opens at least one direction with our forces whole | verdict, uses R12360-R12373 |
| R12490 | A neutral zero-charge set inside one class of index 1 is flat to all orders at the symmetric point, so only its level can bound it; no theorem known here says that such a set must exist | heuristic, by hand |
| R12491 | 'Two directions large, six not' does not choose among the strings in hand and stays imposed | verdict |

R12492 a R12499 quedan libres.

**Mapa.** M1: **abierta**, sin cambio; nota nueva: un trío ya encendido puede abrir D = 6 con nuestras fuerzas enteras. M51: **en reserva**, sin cambio; nota nueva: abre D = 6; solo su punto P podría quedarse. M56: **candidata**, sin cambio. M60: **abierta**, sin cambio.

## 9. Siguiente paso

Una cuenta corta: *¿son cero los coeficientes de 1 · 25 · 44 · 229 · 231 · 232 y de 5 · 27 · 40 · 231 · 235 · 237 en M51?* Si no lo son, P es el primer punto nuestro donde todas las salidas conocidas están cerradas, y se ve qué lo consigue: el nivel 2 más un término de seis campos. El nivel 2 es lo único que en las cuatro cuerdas ha acotado algo. Antes o a la vez, corregir `origin6_other_models.m1` y su prueba.
