# build-freeweak: tres planos distintos y solo nuestras fuerzas

**Qué se ha construido.** La lista cerrada de cuerdas de una sola operación de orden doce, giro (1,7,4)/12, en la red que ya deja solo SU(3) × SU(2) de nuestro lado. Hay 80 cuerdas limpias con tres familias, que dan 8 espectros distintos. Ninguna tiene los dos defectos que buscábamos evitar: los tres planos son distintos y no sobra ninguna fuerza nuestra. `numerical`

**Qué cambia.** La red. Para seguir construyendo, la base que propongo es la cuerda 24: un solo top, que sale libre de los planos, y las tres fuerzas sin nada de más. Queda pendiente un punto que puede tumbarla: en el origen un Higgs cae algo antes que los campos neutros. La diferencia, 0.006, es menor que el error de la regla, 0.0085. `numerical`

**Qué es nuevo y qué es comprobación.** Nuevo: la lista, sus 8 cuerdas, el top único de la 24 y el orden de caída de 166 colocaciones de E8 × E8 × E6. Comprobación: las reglas a mano de la sección A, que se cumplen todas salvo un temor sobre el candado.

---

## Una página, por pasos

**1. El punto de partida.** Una cuerda de orden doce gira los tres planos pequeños a ritmos 1, 7 y 4 (en doceavos de vuelta). Como los tres ritmos son distintos, las tres familias no tienen por qué ser gemelas. En la red E8 × E8 × E6 esto ya funcionaba, pero la fuerza débil venía metida dentro de una fuerza mayor, o aparecía una copia «derecha» de ella que no vemos.

**2. Cambiar la red.** La red N(E6⁴) menos una SU(3) tiene bloques más pequeños. Nuestras fuerzas viven en un bloque E6, y solo hay 36 desplazamientos de ese bloque que dejan exactamente color y débil. Con esos 36 la lista es finita y se puede recorrer entera, sin sorteo.

**3. Poner condiciones, una detrás de otra.**

| condición | cuántas quedan |
|---|---|
| la cuerda cierra (clases y nivel) | 338 656 374 |
| sin taquión en los cajones 1, 5, 7, 11 | 98 186 |
| sin taquión en ninguno | 32 658 |
| sin gravitino | 9 402 |
| con candado para las cargas fraccionarias | 6 922 |
| tres familias completas | **80** |

Un taquión es un campo que indica que el punto de partida no es estable. El candado es una fuerza oculta que encierra las cargas eléctricas fraccionarias. Las 80 tienen candado. Entre las 9 402 sin taquión ni gravitino, tres familias salen en 1 de cada 118.

**4. Son 8 cuerdas, no 80.** Recorrer la operación con siete pasos en lugar de uno da la misma cuerda con los planos 1 y 2 cambiados de nombre. Quitando eso y el cambio de nombre de los bloques ocultos quedan 8 espectros distintos.

**5. La mejor: la 24.** El único producto de primer orden para los quarks de tipo «arriba» es

Q (plano 3) · u (plano 1) · Higgs (plano 2)

Una sola familia recibe así una masa grande: es el top. Los otros dos u no tienen masa a ese orden. Las tres fuerzas se pueden juntar en 1/α = 32.4, eligiendo dos masas de partículas extra. Que se junten no es una predicción.

**6. Lo que falta.** En el origen hay varios campos que quieren caer. Queremos que caiga primero un grupo neutro, porque si cae uno con color o carga se rompen nuestras fuerzas. En la 24 los neutros caen con -0.0106 y dos Higgs con -0.0169 (en g² M_s²). Nuestra regla para estas masas tiene un error de 0.0085. *No está decidido*. Lo mismo ocurre en 7 de las 8 cuerdas; en la otra (la 26) los neutros van detrás con seguridad.

**7. Qué se elige y qué sale.** Se eligen la red, el giro, las cuatro dimensiones grandes y las seis compactas, que el bloque sea E6, y se seleccionan tres familias, candado y ausencia de taquión. Salen sin pedirlas: que no haya fuerza derecha (una vez pedido solo color y débil), la hipercarga con k_Y = 5/3, que las 80 tengan candado y que el top de la 24 sea único.

---

## Cálculo

### 1. La lista cerrada `numerical`

Desplazamientos de orden doce: 1791 para E6 y 91 para SU(3), salvo simetrías de Weyl. De nuestro bloque, 36 dejan solo SU(3) × SU(2) y dan 1/2 a la raíz que une color y débil. No se reduce por recuento de fases; solo se quitan el intercambio de bloques ocultos y la conjugación.

- El filtro rápido se comparó con el espectro completo en 40 desplazamientos, 20 aceptados y 20 rechazados: coinciden los 40.
- De los 98 186 que pasan los cajones 1, 5, 7 y 11, 65 528 caen por un taquión en el cajón 3.
- De los 32 658 sin taquión, 23 256 tienen un gravitino y 9 402 ninguno.
- Familias iguales entre los 9 402: 0 en 5446, 1 en 504, 2 en 372, 3 en 80 y 4 en 8. El resto no tiene las cinco clases iguales.

**Condiciones del encargo, en las 80:** sitio, tres familias, sin taquión, candado, solo nuestras fuerzas y sin fuerza derecha: 80 de 80. Un solo quark pesado por Higgs: 56 de 80. Top único del cajón 0: 8 de 80 (una cuerda). Candado dentro de una sola fuerza: 0 de 80; aquí es SU(6) × SU(2) juntas.

### 2. Las ocho cuerdas `numerical`

«Parejas extra» son copias con su antipartícula. «Impares» son los escalares de los cajones impares (todos / con color / con débil). Las fuerzas se miran sin las parejas del candado: fallo cero quiere decir que pueden juntarse.

| n.º | cuerda | desplaz. | parejas extra | impares | fuerzas | productos Q u H |
|---|---|---|---|---|---|---|
| 1 | 0 | 8 | 2 Q, 7 d, 4 L | 96 / 0 / 32 | se juntan | ninguno |
| 2 | 30 | 16 | 2 Q, 8 d, 5 L | 96 / 0 / 32 | se juntan | uno, cajón 8 |
| 3 | **24** | 8 | 2 Q, 8 d, 5 L | 96 / 0 / 32 | se juntan | **uno, cajón 0** |
| 4 | 26 | 16 | 3 Q, 1 u, 5 d, 2 L, 1 e | 64 / 0 / 32 | se juntan, 1/α = 5.8 | cuatro Higgs, un quark cada uno |
| 5 | **34** | 16 | 1 Q, 6 d, 4 L | 64 / 0 / 0 | fallo 1.87 | dos Higgs, un quark cada uno |
| 6 | 6 | 8 | 1 Q, 5 d, 3 L | 128 / 0 / 32 | fallo 1.87 | un Higgs, dos quarks |
| 7 | 8 | 4 | 1 Q, 5 d, 3 L | 48 / 0 / 32 | fallo 1.87 | un Higgs, dos quarks |
| 8 | 5 | 4 | 1 Q, 5 d, 3 L | 64 / 48 / 0 | fallo 1.87 | un Higgs, dos quarks |

En la 34 las cargas fraccionarias no sienten ni el color ni la débil.

**Cuántas son distintas.** Los 80 desplazamientos dan 48 espectros con los nombres de los bloques, 16 sin ellos y 8 al pasar de t a t⁷. Que dos con el mismo espectro sean la misma cuerda es lo natural, pero aquí solo se ha comparado el espectro. Las 8 sí son distintas entre sí.

**El cambio color-débil no ocurre.** En las cuerdas 73 y 112, t⁷ da la misma cuerda con color y débil cambiados, y cada Higgs empata con un campo con color. Aquí el color es una SU(3) y la débil una SU(2) separadas dentro del bloque. Ninguna simetría de la cuerda lleva una a la otra: columna «swap», no en las 80. `symbolic`

### 3. Quién cae primero `numerical` con una regla aproximada

Se busca el grupo de campos con carga total cero, sin producto de primer orden entre ellos, de masa² media más baja. Unidades: g² M_s². Error de la regla en orden doce: 0.0085 típico y 0.039 el peor (build-exact73). «Neutro» significa neutro para *nuestras tres* fuerzas.

| cuerda | neutro | el mejor con carga, color o débil | diferencia | veredicto |
|---|---|---|---|---|
| 8 | -0.0084 | -0.0106 | 0.002 | sin decidir |
| 5 | -0.0113 | -0.0155 | 0.004 | sin decidir |
| 6 | -0.0141 | -0.0201 | 0.006 | sin decidir |
| 0 | -0.0107 | -0.0169 | 0.006 | sin decidir |
| 24 y 30 | -0.0106 | -0.0169 (dos Higgs del cajón 6) | 0.006 | sin decidir |
| 34 | -0.0130 | -0.0194 | 0.006 | sin decidir |
| 26 | -0.0073 | -0.0235 | 0.016 | detrás |

Según la regla, el neutro nunca es el primero. Pasan con seguridad 0 de 8; 7 quedan sin decidir y 1 no pasa.

**E8 × E8 × E6, con el mismo programa** (las 166 colocaciones con candado, de 99 cuerdas):

| | neutro delante | sin decidir | neutro detrás |
|---|---|---|---|
| sin fuerza derecha (35) | **0** | 1 | 34 |
| con fuerza derecha (131) | 15 | 100 | 16 |

- De los 15, 13 tienen un solo quark pesado por Higgs. Doce son el mismo caso: 48, 49, 61, 62, 69, 70, 71, 72, 82, 83, 90 y 91, con neutro -0.0357 y el mejor cargado -0.0258. Ningún grupo cae más que ese neutro; es una cota, no solo una búsqueda. La ventaja es como mucho 0.0099, porque puede haber un grupo cargado más bajo que el encontrado. Apenas supera el error.
- El decimotercero, 104:1, solo tiene búsqueda corta. Su compañero 104:0, con búsqueda larga, pasa a «sin decidir»: no hay que contar con él. Los otros dos son 1:0 y 6:0 (-0.0443 frente a -0.0185), sin un solo quark pesado por Higgs.
- La única sin decidir y sin fuerza derecha es 81:0 (-0.0084 frente a -0.0104). La 73 va detrás por 0.016 o más y la 112 por 0.034.

**Corrección hecha durante el cálculo.** Con la búsqueda corta (15 pasos) salían 28 colocaciones con el neutro delante. Con 200 pasos la mayoría dejó de estarlo. Además, la etiqueta heredada «neutro» excluía los campos con carga bajo la fuerza oculta del candado. Las tablas usan la cuenta corregida.

**Después de caer `heuristic`.** En las 8 cuerdas hay escalares impares con alguna dirección de caída a cuarto orden. A lo largo del grupo neutro más bajo de cada una, el término es negativo en la 24 (-0.33), la 34 (-0.25 a -0.38) y la 0 (-0.21), y cero en la 8. No se sigue más: es el encargo build-lifetime.

### 4. Las dos mejores: 24 y 34

**Masa² inicial de los escalares impares** (por la regla): 24, de +0.0007 a +0.0478; 34, de +0.0056 a +0.0471. Todas positivas, pero las más bajas están dentro del error. `numerical`

**Parejas extra de la 24, con todos los neutros encendidos y a primer orden** `numerical`: quedan exactamente 3 Q, 3 u y 3 e ligeros. De d se casan 4 y quedan 7; de L no se casa ninguna y quedan 8. Faltan por hacerse pesadas 4 parejas de d y 5 de L, a órdenes más altos.

**Bottom y tau en la 24, por cargas** `heuristic`:
- El mismo Higgs H_d del cajón 6 (masa² -0.0549) da a primer orden Q(plano 3)·d(cajón 6) y L(cajón 10)·e(cajón 8).
- Ese Q es el mismo del top, como piden los datos.
- Bottom y tau salen al mismo orden. Son menores que el top solo por la parte de H_d que haya en el Higgs ligero.
- El mismo H_d da más productos: tres de Q(8)·d(10) y dos de L·e. Así que strange y muon pueden salir al mismo orden. Es un problema abierto.

**Fuerzas** `numerical`: en la 24 se juntan en 1/α = 32.4 si se eligen dos masas, la de las parejas de d y la de las de Q (equivalen a 1.61 y 1.43 parejas contadas desde 1 TeV). En la 34 ninguna elección de esas masas las junta.

### 5. Qué pasó con lo escrito a mano

- Sin gemelos del cajón 0, y un producto o ninguno: se cumple en las 80.
- Nunca tres u ni tres Q en tres planos: se cumple.
- Top de tipo C con A o B (Q₃ u₂ o Q₃ u₁): es la cuerda 24.
- Temor de A7: que faltase el candado. Falló para bien, porque lo tienen las 80.
- Temor de A7 sobre el color: lo que va por delante del neutro en la 24 es un Higgs; el color está a una distancia parecida.

## Límites

- Una operación, un giro y una red. Se miró solo nuestro lado dentro de un bloque E6. El bloque SU(3) no puede contenerlo.
- Las masas del origen son de la regla aproximada. El peor error conocido, 0.039, es mayor que todas las diferencias de la tabla de las 8.
- «El mejor cargado» es lo encontrado con búsqueda cortada: puede haber otro más bajo. Eso solo empeora la posición del neutro.
- En E8 × E8 × E6, la búsqueda larga se hizo en 15 colocaciones escogidas y se aplicó a las que tienen las mismas masas. En 4 colocaciones (74 y 75) no se encontró ningún grupo cargado; cuentan como «sin decidir». No se pasaron las 16 cuerdas sin candado.
- Las masas de bottom y tau y las de las parejas son cuentas por cargas a primer orden. No se ha comprobado F = 0 ni se ha buscado un vacío.
- Que un producto exista a primer orden no da el valor de la masa.

## Títulos propuestos para el registro

- R18554 [`symbolic`]: en N(E6⁴) menos SU(3), el cajón 0 de un giro (1,7,4)/12 da como mucho un producto Q u H, y nunca tres Q ni tres u en tres planos.
- R18555 [`numerical`]: la lista cerrada de una operación de orden doce en esa red tiene 80 desplazamientos limpios con tres familias, todos con candado.
- R18556 [`numerical`]: esos 80 dan 8 espectros distintos al identificar t con t⁷ y los nombres de los bloques.
- R18557 [`numerical`]: las 80 dejan solo SU(3) × SU(2) × hipercarga de nuestro lado, sin fuerza derecha y con k_Y = 5/3.
- R18558 [`numerical`]: la cuerda 24 tiene un único producto de arriba a primer orden, Q₃ u₁ H₂, del cajón 0.
- R18559 [`symbolic`]: en las 80, t⁷ no puede cambiar color por débil.
- R18600 [`numerical`]: por la regla, el neutro no es el primero en ninguna de las 8; en 7 la diferencia es menor que el error.
- R18601 [`numerical`]: en E8 × E8 × E6, de 35 colocaciones con candado y sin fuerza derecha, en 34 el neutro va detrás por más del error y en 1 no está decidido.
- R18602 [`numerical`]: doce cuerdas de E8 × E8 × E6, todas con fuerza derecha y un solo quark pesado por Higgs, tienen el neutro primero según la regla, con una ventaja de 0.0099 como mucho.
- R18603 [`numerical`]: en la 24, con los neutros encendidos, quedan a primer orden 3 Q, 3 u, 3 e, 7 d y 8 L.
- R18604 [`heuristic`]: en la 24, bottom y tau salen del mismo H_d a primer orden, y el bottom comparte Q con el top.

R18605 a R18609 quedan libres.

## Siguiente paso exacto

Calcular las masas exactas a un bucle de la cuerda 24 para cuatro clases de campos: los dos Higgs del cajón 6, el Higgs del top, el campo con color más bajo y los neutros del grupo de -0.0106. Decide si la 24 cae hacia un lado neutro y sirve de base. Si no, repetirlo en la 8 y en la 34. V, sitio y columnas de sí o no: [build_freeweak_strings.txt](../data/build_freeweak_strings.txt). Resultados: [build_freeweak.txt](../data/build_freeweak.txt). Programa: [build_freeweak.py](../scripts/build_freeweak.py).

---

## A. A mano, escrito y subido antes de contar cuerdas

Una operación t de orden doce, giro (1,7,4)/12 con una vuelta entera de más, en la red N(E6⁴) menos una SU(3): bloques E6, E6, E6, SU(3), SU(3). Nuestras fuerzas, en un bloque E6.

**A1. Un bloque E6 trae dos dieces, no cuatro ni tres.** Las raíces de E6 bajo SU(6) × SU(2) son (35,1) + (1,3) + (20,2). El 20 de SU(6) es un 10 y un anti-10 de SU(5). Luego hay un doblete de dieces, *dos*. (build-threeplanes A10 decía tres: es una errata; no cambia su resultado.) Contado en las 72 raíces: Q 2, u 2, e 2, d 1, L 1. `symbolic`

**A2. Juntar E6 × E6 no ayuda.** En esta red todo vector de norma 2 está dentro de un bloque: los vectores que unen bloques tienen norma 4 o más. En el cajón 0 no hay ningún diez entre dos bloques. `symbolic`

**A3. Se cierra «una familia, un plano» en el cajón 0.** Los tipos útiles de diez son A (Q₁, u₂e₂), B (Q₂, u₁e₁), C (Q₃) y D (u₃e₃). Un Q por plano pide A, B y C. Un u y un e por plano piden A, B y D. Con dos dieces no cabe ninguna de las dos cosas. *En esta red, ninguna cuerda puede tener los tres u, ni los tres Q, en los tres planos.* `symbolic`

**A4. Lo que queda es un top por construcción.** Un producto del cajón 0 une dos dieces y planos distintos:

| los dos dieces | producto Q u H |
|---|---|
| A y D | Q₁ u₃ H₂ |
| B y D | Q₂ u₃ H₁ |
| C y A | Q₃ u₂ H₁ |
| C y B | Q₃ u₁ H₂ |
| A y B, C y D, o dos iguales | ninguno |

Del cajón 0 sale *un producto o ninguno*, nunca dos gemelos. Los demás productos tienen que usar cajones de la operación. `symbolic`

**A5. Seis dieces en la madre t².** El giro de la madre es (1,1,2)/6. Cada diez de la raíz da 2 zurdos (planos 1 y 2) o 1 (plano 3). Con dos dieces, el cajón 0 da como mucho 4. Hacen falta 6: *al menos dos vienen de los cajones 2 a 10*. Las familias no pueden nacer todas libres por los planos. `symbolic`

**A6. Solo SU(3) × SU(2).** V en nuestro bloque debe dejar enteras exactamente 6 + 2 raíces y dar 1/2 a la raíz x que une color y débil. Entonces no hay fuerza de la derecha: viviría en ese mismo bloque. Es una condición de *un solo bloque*, y permite una lista cerrada: primero las V de nuestro bloque, luego el resto.

**A7. Lo que espero.** Hay cuerdas limpias: la red ya trae el tres y el sorteo corto de build-threeplanes dio 4 de 913. Lo que puede faltar es el candado y que nada con color caiga en el origen.

**Qué lo desmentiría:** un producto doble del cajón 0; tres u en tres planos; seis dieces netos en el cajón 0 de una madre.
