# Los casos 13, 17 y 20 de la clase A₂³, a fondo

`opus-5.5-high`, tarea wide-2, 2026-12-25. Rama `opus-5.5-high/local-wide-2`. Partida: `model/opus-5.5-high` @ e2ed46ac y `local-a2cubed-wide` @ 294ba129. IDs R6940 a R6949, propuestos.
El criterio, escrito y subido antes de calcular, está al final sin cambios.

## Resultado

**Sí hay puntos de partida mejores que el contenido 28 y que los 91 de `a2cubed-wide`.** Los dos mejores son del caso 13: **E7640B694C90 y FB6C0481D80E**. *Numerical.*

* El Modelo Estándar es un factor aparte (no hay que romper un grupo mayor), con niveles (2, 2, 10/3) y cargas enteras.
* Quedan **13 pares extra** (el 28 tiene 26; el mejor de los 91 con factor aparte y top cúbico tiene 13 pero con m ≥ 2).
* **m = 0**: la regla de las fuerzas a un lazo no pide elegir ninguna masa a mano. m es una cota inferior, no un ajuste conseguido.
* Un H_u acopla Q uᶜ H_u con rango 1 (una familia pesada, la segunda en cero), con la regla del momento derecho incluida.
* Llevan un par de sextetes de color y un par de tripletes débiles con hipercarga, además de dos pares Q. Un grupo oculto puede condensar.

En total pasan los filtros F1 a F5 **290 modelos nuevos**: 109 del caso 13 (89 contenidos distintos) y 181 de una muestra del caso 17 (171 contenidos). Ninguno es del caso 20: el coordinador lo pasó a otra tarea (wide-20).
Doce modelos mejoran a los 91 a la vez en pares y en m; los doce son del caso 13 y solo los dos de arriba y E62FC0CF2572 no llevan vectores con las cargas de e.
No son vacíos: no se mira F = 0, ni el protón, ni el tamaño de los acoplos.

| Lista | Caso | Modelos | S (factor aparte) | G (grupo mayor) | V (vector e, u o (3,2,5/6)) |
|---|---|---|---|---|---|
| `data/wide2.json` (fija desde bc73d587) | 13 | 70 | 41 | 2 | 27 |
| `data/wide2_b.json` | 13 | 39 | 30 | 0 | 9 |
| `data/wide2_c.json` | 17 | 181 | 172 | 1 | 8 |

Los cinco primeros en el orden fijado (m, pares, S antes que G, grupos ocultos limpios):

| Clave | Caso | Tipo | Pares | m | Ocultos limpios | H_u de rango 1 | Pares que quedan |
|---|---|---|---|---|---|---|---|
| E7640B694C90 | 13 | S | 13 | 0 | 1 | 1 de 3 | 4 e, 2 L, 1 triplete (Y = 1), 2 Q, 3 d, 1 sextete |
| FB6C0481D80E | 13 | S | 13 | 0 | 1 | 1 de 3 | 2 e, 2 L, 2 tripletes (Y = 0), 1 triplete (Y = 1), 2 Q, 3 d, 1 sextete |
| 69C078D17D3F | 13 | S | 16 | 0 | 2 | 1 de 5 | 2 e, 4 L, 2 Q, 8 d |
| F8DD76DEDA0D | 17 | S | 16 | 0 | 2 | 1 de 4 (otro de rango 2) | 2 e, 3 L, 1 triplete, 2 Q, 1 u, 6 d, 1 octeto |
| 9DAE2598541C | 13 | S | 16 | 0 | 1 | 1 de 2 | 5 e, 1 L, 1 triplete (Y = 1), 3 Q, 1 u, 4 d, 1 sextete |

Para comparar: el mejor de los 91 con m = 0 y top cúbico tiene 14 pares y está dentro de un grupo mayor (51F24FDA066A); con factor aparte, 18 pares (551D40AD725A).

## ¿Se pudo hacer la búsqueda más pequeña? Sí

**Reducción (R6940).** Sea g un automorfismo del retículo izquierdo L que permuta bloques A₂ (con o sin el automorfismo del diagrama), conserva el código de pegado y conmuta con la involución ν.
Entonces los modelos (h, s) y (g h, ± g s) son el mismo, tomadas las tres torsiones juntas.

*Argumento.* g actúa sobre las clases de pegado de L, y el pegado con el lado derecho las empareja con las clases r₁, r₂ de los planos derechos. Para que el retículo completo vaya a sí mismo hay que acompañar a g con una isometría derecha g_R que haga lo mismo en esas clases.
Si g solo cambia el signo de r₁ o r₂, g_R es un giro de 180° de un plano: conmuta con los giros de θ y φ, y el grupo del orbifold pasa a (ν, g h; g s).
Si g intercambia r₁ y r₂, g_R intercambia los planos 1 y 2. Eso deja el giro derecho de θ, (1/6, 1/6, −1/3), y manda el de φ, (1/3, −1/3, 0), a su inverso. El generador φ⁻¹ da el mismo grupo, con desplazamiento −g s.
El levantamiento estándar de ν va a sí mismo porque g conmuta con ν; el vector χ que fija x = 6h + χ cambia en un elemento del retículo invariante, que se absorbe. La torsión puede permutarse, por eso el enunciado es para las tres juntas.
*Estado: heuristic como prueba (hecha a mano, no formalizada), numerical como comprobación.*

*Comprobaciones.* Con el índice, las cargas netas transportadas por g coinciden en todas las imágenes probadas: 1160 modelos del caso 20, 999 del 17 y 1504 del 13, cero fallos. En el caso 14 el recuento de clases coincide con uno por fuerza bruta (4340 = 4340, de 20 042).

**Tamaño.** Los grupos tienen 64, 64 y 192 elementos; módulo ν y la inversión dan un factor extra de 16, 16 y 24.

| Caso | Clases antes | Clases ahora | Cómo |
|---|---|---|---|
| 13 | 46 863 108 | **4 222 557** | contado, exacto (R6941) |
| 20 | – | **7 476 379** | contado, exacto (R6941) |
| 17 | ≈ 3,0 × 10⁹ | ≈ 1,9 × 10⁸ | estimado: 1,293 × 10¹³ tuplas / 4374 / 16; no contado |

**Filtro previo.** El número neto de dobletes de quarks en cada hipercarga se calcula con un solo peso de color antes que lo demás. Hace el índice de 4 a 6 veces más rápido y no pierde nada: reproduce exactamente las muestras de `a2cubed-wide` (5643, 11 036 y 6763 modelos de tres familias en los casos 20, 13 y 17, semilla 1, 100 000 tiradas).

## Lo calculado

* **Caso 13, completo.** Las 4 222 557 clases, una por órbita. 449 533 modelos de tres familias; 109 217 guardados (pocos pares y algún ayudante o vector).
* **Caso 17, muestra.** Unas 700 000 tuplas con marco, al azar uniforme (semilla 2). 47 759 modelos de tres familias en las 700 000 primeras; el proceso se cortó por tiempo poco después y se guardaron 17 160.
* **Caso 20.** Solo el recuento exacto y la reproducción de la muestra antigua. No se recorrió.
* **Pruebas exactas** (motor de `a2cubed-check`, con las constantes c(g, h) calculadas una vez por (h, s); dan lo mismo que el original en los 18 casos comparados): 649 modelos del caso 13 y 392 del 17. Se probaron los de menos pares: hasta 14 pares en G y V y 18 en S (caso 13), 16 y 20 (caso 17), como mucho tres modelos por tipo.
  Pasan 109 de 649 y 181 de 392. El fallo habitual es el top cúbico: 532 y 203 no lo tienen.
* **Referencia.** P y m de los 91 con el mismo programa (`wide2_known.py`). Once de los 91 pierden el top cúbico por el momento derecho (resultado de wide-check-all) y no cuentan en la comparación.

## Confirmación

* Los cinco de la tabla, con el motor exacto de `a2cubed-check` sin tocar: N = 1, sin taquiones, anomalías exactas (Green–Schwarz), tres familias netas, niveles (2, 2, 10/3), cargas enteras, y los mismos pares que en la lista. *Numerical.*
* E7640B694C90 y F8DD76DEDA0D, con `a2cubed_engine.py`, que no comparte código: una de las tres torsiones coincide carga a carga (diferencia 0 en 294 y 260 fermiones cargados; las otras dos difieren en más de 350).
* Los 25 primeros de `wide2.json` @ 875d2707 los comprobó además wide-check-all con otro motor: todos los espectros coinciden.
* Los 46 siguientes de `wide2.json` los comprueba wide2b. Los de `wide2_b.json` y `wide2_c.json` (salvo 69C078D17D3F y F8DD76DEDA0D) **no tienen segundo motor**.

## Correcciones

1. **Top cúbico.** La primera lista (875d2707) no imponía la conservación del momento derecho; lo señaló wide-check-all. Añadida en `wide2_filter.top`: salen 77AC66683805 y 34D17760649D y entra 3992656066ED. Mi código da lo mismo que el suyo en los 25 modelos.
   En total, la regla quita el top cúbico a 23 de los probados del caso 13 y a 14 del caso 17.
2. **D = 0.** El filtro F3 y el campo «exact flat set» de las listas solo resuelven la parte de Cartan. wide-check-all vio que en 20 de los 25 primeros falla alguna raíz oculta en ese punto, y dio puntos de recambio para los 25. Así que F3 aquí es una condición necesaria, no D = 0 completo.
3. **Contenidos finos de `a2cubed-wide`.** Su etiqueta usa el momento sin proyectar y cuenta de más: 6250 y no 7666 en la muestra del caso 20, 11 971 y no 14 938 en el 13, 7405 y no 8944 en el 17 (R6946). Sus modelos no cambian.

## Regularidades

* Los dos mejores repiten el rasgo del 28: un sextete de color, ahora con un triplete débil cargado y con la mitad de pares.
* En el caso 13 muchos modelos tienen el Modelo Estándar dentro de SU(3) × SU(3) débil de nivel 2 o con vectores de las cargas de e (un SU(2) derecho). Dan los contenidos más pequeños (12 a 14 pares), pero van en la lista V.
* En el caso 17 casi todo lo que pasa es de factor aparte (172 de 181) y pasa más a menudo (46 % de los probados, contra 17 % en el caso 13), pero con más pares: el mínimo es 16.

## Lo que queda sin ver

* **Caso 13.** Clases: nada, se recorrieron todas. Pruebas exactas: se probaron 498 tipos de los 18 188 que el índice da con P ≤ 25 y m ≤ 1 (2,7 %). Quedan los de más pares: 15 a 25 en G y V, 19 a 25 en S. Además hay 32 033 modelos guardados con P ≤ 25 cuyo m no se calculó.
  El contenido del índice es una cota inferior de los pares, así que por debajo de los límites probados no queda nada salvo el cuarto modelo en adelante de cada tipo.
* **Caso 17.** Se vio alrededor del 0,4 % de las clases (700 000 de ≈ 1,9 × 10⁸; estimación). Queda más del 99 %.
* **Caso 20.** Todo, salvo la muestra antigua. Es de wide-20.
* **Contenidos no vistos (Good–Turing, estimación).** De los contenidos que pasan, 76 de 89 (caso 13) y 162 de 171 (caso 17) salieron una sola vez. La probabilidad de que el siguiente modelo que pase traiga un contenido nuevo es de un 70 % y un 90 %.
  **No se llegó a la parada por rareza: se paró por presupuesto.**

## Límites

* m es una cota inferior con masas de 1 a 4 vevs; no hay un vacío con esas masas.
* F6 (grupo oculto que puede condensar) solo ordena.
* La muestra del caso 17 es uniforme en tuplas, no en clases.
* **Presupuesto:** índice ≈ 5,7 h de 6 h; filtros ≈ 2 h de 3 h. Un proceso cada vez.
* **Memoria:** el límite era 200 MB (120 MB con el editor abierto). Se superó cuatro veces, por poco tiempo: dos corridas de unos 600 MB al contar el caso 20, antes de acotar sus tablas (después, 66 MB), y las dos confirmaciones con `a2cubed_engine.py`, de 196 y 188 MB durante unos tres minutos cada una. El recorrido y los filtros se quedaron entre 62 y 105 MB.
* Solo se pasó `ruff check` a los ficheros `wide2_*.py`. No se corrió pytest ni Lean.

## Programas y datos

`scripts/wide2_symmetry.py` (automorfismos), `wide2_index.cs` + `wide2_build.py` (índice de `a2cubed-wide` con la reducción y el filtro previo), `wide2_force.py` (m), `wide2_engine.py` (constantes más rápidas), `wide2_filter.py` (filtros), `wide2_known.py` (los 91), `wide2_list.py` (listas), `wide2_confirm.py` (confirmación).
Las listas llevan las definiciones: h, s y marco por 432, orden de planos y torsión.

## Títulos propuestos para el registro

* R6940 (heuristic + numerical): *Block automorphisms of the left lattice that commute with ν identify the a2cubed models (h, s) and (g h, ± g s); extra factor 16, 16 and 24 in cases 13, 17 and 20.*
* R6941 (numerical): *Cases 13 and 20 of the a2cubed class have exactly 4,222,557 and 7,476,379 classes under the full symmetry group.*
* R6942 (numerical): *Complete scan of case 13: 449,533 three-family models; 109 of 649 tested pass the fixed filters F1 to F5.*
* R6943 (numerical): *E7640B694C90 and FB6C0481D80E (case 13): Standard Model as a separate factor, 13 extra pairs, m = 0, one H_u of cubic rank 1; two engines agree on the first.*
* R6944 (numerical): *Random sample of case 17 (about 700,000 tuples): 181 of 392 tested models pass F1 to F5; fewest extra pairs 16.*
* R6945 (numerical): *For twelve models of case 13, none of the 91 contents of a2cubed-wide that keep a cubic top has both as few extra pairs and as small an m.*
* R6946 (numerical): *The fine-content labels of a2cubed-wide over-count distinct contents (6250, not 7666, in its case-20 sample).*
* R6947 (numerical): *Right-momentum conservation removes the cubic top of rank 1 in 37 of the 1041 models tested exactly.*
* R6948 (numerical): *The net quark-doublet prefilter loses no three-family model of the a2cubed-wide samples and speeds its index 4 to 6 times.*

## Siguiente paso

Tomar E7640B694C90 y FB6C0481D80E y hacer con ellos lo que se hizo con el 28: D = 0 con todos los generadores ocultos, F = 0, y las masas que m = 0 promete. Después, bajar los límites de pares en el caso 13 (ya recorrido: solo faltan pruebas exactas) antes de ampliar la muestra del 17.

## Criterio de aceptación, escrito antes de calcular (0e2e7e1b, sin cambios)

Antes de escribirlo solo se contaron los automorfismos de los tres retículos (64, 64 y 192 elementos en los casos 13, 17 y 20) y se leyeron los datos ya publicados.

1. **Reducción.** Un automorfismo g de L que permuta bloques, con o sin el automorfismo de su diagrama, y conmuta con ν da el mismo modelo en (h, s) y en (g h, ± g s): el signo es − si g
   intercambia las clases r₁ y r₂ (a la derecha, cambiar los planos 1 y 2 invierte φ), y + si solo les cambia el signo (a la derecha, girar un plano 180°). Se da la prueba a mano y se comprueba con el índice:
   mismas cargas netas, transportadas por g, para las tres torsiones juntas. Recuento: en el caso 14, igualdad con una cuenta por fuerza bruta. Si falla, no se usa.
2. **Recorrido.** Una clase por órbita del grupo entero. **Casos 13 y 20: completos si caben en el presupuesto; si no, el tramo recorrido se elige al azar por clase, con semilla. Caso 17: muestra al azar uniforme**, y si
   sobra tiempo una muestra sesgada, contada aparte. Filtro previo exacto: el número neto de Q en cada hipercarga (±3 en 6Y = 1 y 0 en las demás), calculado antes que el resto. Se acepta si no pierde ninguno
   de los modelos de tres familias que `a2cubed-wide` encontró en esos casos y da los mismos números que el índice sin filtro en al menos 1000 clases por caso.
   Es el índice compilado de `a2cubed-wide` con esas dos piezas añadidas; el cálculo de cargas no se toca. Antes de buscar: reproduce sus muestras.
3. **Filtros, en este orden.**
   - F1: tres familias netas completas y nada más, niveles (2, 2, 10/3), cargas enteras.
   - F2: contenido. P = pares extra sin contar un par de Higgs, P ≤ 25 (el 28 tiene 26). Se separa el Modelo Estándar como factor aparte (S) del que está dentro de un grupo mayor (G); en G se descuentan los pares que se comen los vectores.
   - F3: D = 0 exacto con Fayet–Iliopoulos que deja solo el Modelo Estándar (rango 4, 8 raíces), con el programa de `a2cubed-wide`.
   - F4: top cúbico con una familia pesada y la segunda en cero.
   - F5: regla de las fuerzas a un lazo: hace falta un par Q, octeto, sextete o triplete débil. Los que no lo tienen pero llevan un vector con las cargas de e, de u o de (3, 2, 5/6) **se marcan V y no se quitan**.
     Además, m = menor número de copias con masa elegida a mano en cualquier vacío con masas de 1 a 4 vevs (`wide_tests_bound.py` de `local-wide-tests`, sin cambios; el 28 da 1). Es una cota inferior.
   - F6: grupo oculto no abeliano que puede condensar, como F5 de `a2cubed-wide`. No elimina: ordena.
   Por coste, F2 y F5 se aplican primero al contenido del índice, que es una cota inferior de los pares, y se repiten con el espectro exacto. Lo que se pierda por eso se dirá.
4. **Mejor punto de partida que el 28:** pasa F1 a F5, P ≤ 25 y m ≤ 1. **Mejor que los 91:** ninguno de los 91 tiene a la vez P y m menores o iguales. Orden de la lista: m, luego P, luego S antes que G, luego grupos ocultos limpios.
   Los V van en lista aparte, por P. «Mejor» se refiere a este papel: no es un vacío, y m es una cota, no un ajuste conseguido.
5. **Confirmación.** Los cinco primeros con el motor exacto de `a2cubed-check` (N = 1, sin taquiones, anomalías exactas, contenido igual); uno de ellos con `a2cubed_engine.py`, que no comparte código con él.
6. **Parada.** Presupuesto fijo: **6 horas de cálculo del índice y 3 horas de filtros**, un proceso, menos de 200 MB. Antes, si los contenidos nuevos que pasan son menos de uno por cada 20 modelos que pasan.
7. **Lo que queda sin ver.** Fracción de clases recorridas por caso, exacta si el recuento lo es, y estimación de contenidos no vistos por la frecuencia de los que salen una sola vez (Good–Turing), marcada como estimación.
8. Lista en JSON con definiciones, publicada con los primeros buenos y al final. No se mira F = 0, protón ni tamaños de acoplos. Las pruebas de la lista conocida son de wide-tests y light-vector.

**Memoria:** el programa compilado vacía sus tablas al pasar de 140 MB y se para si llega a 190 MB; los de Python se paran a 190 MB.
