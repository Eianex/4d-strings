# W → −W: ¿un solo giro da las tres familias y la protección?

> **Nota (integración 52, 29 de diciembre de 2026).** **R8573, corregido:** con flujos enteros, a k_Y = 3 sale 27 μ = 54 t; si la simetría es de orden 2ᵃ, μ = 2t, y para t = 1/2 μ es neutro (R10183). **R8572** buscaba solo W → −W; la versión de orden 9 se probó después en 47 hipercargas, sin éxito (R10191, [target-symmetry.md](target-symmetry.md)).

`opus-5.5-high` (Opus 5.6), 27 de diciembre de 2026. IDs R8560 a R8574, solo propuestas. Continúa [origin-8.md](origin-8.md) y [relations-2.md](relations-2.md). Un autor, sin revisar.

## Resultado

1. **No, con las hipótesis de abajo.** En los giros simétricos de orden 3 con como mucho dos líneas de Wilson, la simetría W → −W no cumple lo que pide el teorema R8284 en ningún modelo con tres familias, top a primer orden y las fuerzas separadas. Es una lista completa, no un sorteo.
2. **Corrección de origin-8.** Sus cuatro modelos guardados tienen un SU(5) entero sin romper, y ningún campo neutro puede romperlo. No son el Modelo Estándar. Por la regla del punto 3, tampoco pueden serlo los otros cinco de los nueve.
3. **La media vuelta de los tres planos da 0, 6, 12 o 18 dobletes de quarks, nunca 3,** si no quedan bosones de tipo SU(5). Es una regla de paridad y no depende de la hipercarga.
4. **El top a primer orden sí es posible.** Sale en los 38 modelos distintos con tres familias exactas donde una línea rompe SU(5). Lo que falla ahí es la simetría.
5. **De dónde viene W → −W.** Con dos líneas, el plano que se queda sin línea ya tiene media vuelta exacta, siempre. Ese mismo plano es el que repite tres veces las familias giradas. Pero al triplicarlas también las separa: dos quedan de un signo y una del otro. **El mismo dato da las tres familias y estropea la protección.**

El paso 4 del encargo queda vacío: ningún modelo entra. No hay ceros, ni masas, ni fuerzas, ni protón que dar.

## 1. La clase entera, con cargas

**Un modelo es una lista de enteros módulo 3.** El giro lleva un desplazamiento V y dos líneas a y b. Dentro de E₈, lo que conmuta con el color y la fuerza débil es SU(6). Por eso V, a y b son tres filas de seis números módulo 3, cada una con suma 0:

| campo | carga |
|---|---|
| Q | x_i |
| antitripletes (u, d) | x_i + x_j |
| dobletes (L, Higgs) | x_i + x_j + x_k |
| sin color ni fuerza débil | x_i − x_j |

La hipercarga de tipo SU(5) señala uno de los seis índices, el último.

**El recuento.** En un E₈ hay 11 935 tríos (V, a, b) distintos. Sus tamaños suman 3²⁴, que es el total, así que no falta ninguno. Juntando los dos E₈ salen **807 modelos** salvo cambios de nombre. *Simbólico.*

**Las tres medias vueltas:**

| giro geométrico | qué pide a las cargas | cuándo existe |
|---|---|---|
| plano sin línea | nada | siempre, si las líneas van en los otros dos planos |
| un plano con línea | una permutación de los índices que cambia a → −a y deja b y V | a veces |
| los tres planos | una permutación que cambia a → −a y b → −b y deja V | a veces |

Las raíces ortogonales de origin-8 son el tercer caso: la permutación es un producto de reflexiones.

**¿Exacta y sin anomalía?** Es una rotación del espacio interno junto con un elemento de E₈ × E₈, así que es de tipo gauge. La fase del instantón sale igual en todos los grupos que la simetría deja quietos: 38 de 38 modelos en el plano sin línea, 213 de 213 con los tres planos y 1324 de 1324 con un plano (uno de cada siete modelos). Un solo axión la cancela. *Numérico, enteros exactos.*

**¿Sobrevive a los vevs?** Solo si cada vev es neutro bajo ella o bajo su combinación con una carga. Eso se pide en todo lo que sigue.

## 2. Por qué los tres planos no dan tres familias

- La permutación mueve los índices por parejas. Quedan quietos un número par de los seis.
- Un índice quieto tiene a = b = 0. Si además V = 0 en él, hay un bosón de tipo SU(5). Sin ese bosón, cada índice quieto da una familia de Q o una de Q̄.
- Los índices movidos y los puntos fijos movidos cuentan de dos en dos. En el origen, el número neto de Q es 0 en todos los casos.

La suma es par, y cada unidad vale 3: sale un múltiplo de 6. *Simbólico, salvo el 0 del origen, que es una comprobación completa de los 2545 casos.*

**Con SU(5) sin romper sí sale el 3.** Eso es lo que vio origin-8. Los doce bosones de SU(5) llevan solo cargas del Modelo Estándar. Un campo neutro no los toca, y nada los puede romper.

## 3. Los 38 modelos con tres familias

Hipercarga de tipo SU(5), k_Y = 5/3, exactamente tres familias netas y ninguna otra carga neta. Son 25 con las Q sin girar y 13 con las Q giradas. *Simbólico, lista completa de 116 949 combinaciones en cada forma normal.*

**El top a primer orden es automático.** Los pesos de Q, u y H_u suman cero, y las reglas de los planos se cumplen en los dos tipos.

**Ninguno cumple R8284.** Hay exactamente tres Q y ninguna pareja extra de Q. Así, las tres Q ligeras son esas tres:

| | Q sin girar: una por plano | Q giradas: una por punto del plano sin línea |
|---|---|---|
| media vuelta del plano sin línea | 2 + 1 | 2 + 1 |
| media vuelta de un plano con línea | 2 + 1 | iguales, pero no existe en ninguno de los 13 |
| media vuelta de los tres planos | iguales, pero no existe (punto 2) | no existe |

Con dos clases de Q, la simetría exacta pone ceros en la mezcla de quarks, que se mide sin ceros (R8283).

**Otro problema, independiente.** En todos, el color o la fuerza débil están dentro de un grupo mayor. En **29 de los 38, D = 0 impide romperlo**. Cada caso lleva un certificado con números enteros. Quedan 9 que sí pueden llegar al Modelo Estándar en esa prueba: 4 con Q giradas y 5 sin girar. Es una condición necesaria, no un vacío.

**¿Y una simetría de orden 3 en vez de 2?** Los giros de 120° de un plano son exactos y dan a W una clase de orden 3. En las Q giradas dejan las tres iguales. Pero:

- en 9 de los 13, D = 0 no deja romper el grupo mayor;
- en los otros 4, los quarks d tienen además un solo trío sin girar, que se separa 2 + 1 y nada lo compensa.

Tampoco ahí se cumple R8284.

## 4. Si la hipercarga no es de tipo SU(5)

Es la escapatoria natural: que la hipercarga lleve una parte del otro E₈. He dejado Y como incógnita.

**Con los tres planos** no cambia nada: el punto 2 no usa Y.

**Con un plano con línea** quedan 33 modelos donde las tres Q pueden tener la misma clase. En 29 existe alguna hipercarga con tres familias exactas. El más sencillo:

> **k_Y = 3 = 5/3 + 4/3.** El 4/3 es la parte que pone el otro E₈ para que todas las cargas eléctricas sean enteras. Grupo SU(3)² × E₆ más varios U(1), tres familias exactas, top a primer orden, y D = 0 deja romper hasta el Modelo Estándar.

Aun así se cierran los 33:

| motivo | modelos |
|---|---|
| no hay top a primer orden, con ninguna hipercarga | 15 |
| el Higgs pierde la protección (regla del 27) | 3 |
| D = 0 no rompe los bosones débiles de más | 3 |
| no existe ninguna hipercarga con tres familias | 2 |
| las clases no cuadran (regla del 2 + 1 o problema entero sin solución) | 10 |

**Regla del 27.** Si el color de más es solo la pareja d′, D que acompaña a cada familia, y toma su masa de W (de clase t), entonces 2Q + D = t, u + d + d′ = t y d′ + D = t. Con las masas de los quarks sale H_u + H_d = t. **La masa del Higgs cabe en W siempre**, sea cual sea la simetría. *Simbólico.*

**Regla del 2 + 1.** Un trío sin girar se reparte 2 + 1 y un trío girado queda junto. La cuenta solo cierra si otra cosa lo compensa: el par de Higgs ligero o una pareja absorbida por un bosón pesado. Si un tipo de campo tiene un solo trío suelto, no hay solución. *Simbólico.*

**Lo que tiene de bueno.** Un trío de dobletes sin girar pide *exactamente un* par de Higgs ligero con μ prohibida en W. Familias por puntos y Higgs por planos es un reparto coherente. En esta clase nunca encaja con los demás campos a la vez.

**Normalización.** En los casos calculados k_Y es al menos 17/9; con top y cargas enteras, al menos 3. Nunca 5/3. No he calculado las fuerzas.

## 5. R8284 con otra normalización

Con k_Y = 3 la relación μ = 4t cambia a 2μ = 4t. Para t de orden 2, con LLH_uH_u permitido, los cinco operadores del protón siguen prohibidos, pero μ puede ser 0 o t: el Higgs ya no queda protegido solo. *Simbólico, cuenta a mano; no la usa ningún otro punto.*

## Impuesto y deducido

| | |
|---|---|
| **Impuesto** | cuerda heterótica E₈ × E₈ perturbativa, D = 4, giro simétrico de orden 3, como mucho dos líneas, supersimetría, color y fuerza débil de nivel 1 en el mismo E₈, solo familias completas como materia neta |
| **Observado** | cargas de una familia, mezcla de quarks sin ceros |
| **Deducido** | tres familias y W → −W con una clase por tipo no caben juntas |
| **Medidas reproducidas** | ninguna |

## Límites

- **Color y fuerza débil en E₈ distintos:** no mirado.
- **Hipercarga general con la media vuelta del plano sin línea, sola:** no mirado. Hacen falta parejas extra de Q. Es el hueco que queda.
- **Tres líneas, o giros asimétricos:** fuera.
- En el punto 4, Y debe quedar quieta bajo la permutación elegida, y las clases se buscan en Z₈. Las listas de hipercargas son completas en los diez modelos que cierran por clases, salvo el 17: ahí la búsqueda general se cortó, pero la parte de color, que es la que decide, sí está completa. En familias de hipercargas con parámetros libres he usado la de menor k_Y.
- D = 0 se comprueba en las cargas, no en todos los generadores.
- Una simetría *aproximada* no queda excluida: el resultado habla de la exacta.
- **Error mío corregido por el camino:** la primera pasada tenía mal el signo de la materia girada. Lo delató la ley de sumas de carga, y todo lo de aquí está rehecho. La ley se cumple en los 38.
- No afirmo novedad. Que el plano sin línea tenga una simetría Δ(54) es conocido ([hep-ph/0611020](https://arxiv.org/abs/hep-ph/0611020), [1406.4660](https://arxiv.org/abs/1406.4660)). Los modelos de orden 3 con dos líneas están enumerados desde hace años: 175 con cierto grupo visible ([hep-th/0009104](https://arxiv.org/abs/hep-th/0009104)); en ellos lo habitual es que la hipercarga no tenga la normalización de SU(5) ([hep-th/0108244](https://arxiv.org/abs/hep-th/0108244)). He leído los resúmenes, no los artículos, y no he comparado las listas.

## Títulos propuestos

| ID | estado | título |
|---|---|---|
| R8560 | symbolic | *Symmetric Z3 orbifolds of E8 x E8 with at most two Wilson lines are isotropic flags modulo 3: 807 classes; the 11935 orbits of triples in one E8 add to 3^24* |
| R8561 | symbolic | *With lines in two planes the half turn of the third is always an exact symmetry with W -> -W; it splits both the triple of planes and the triple of its fixed points as 2 + 1* |
| R8562 | numerical | *The half turns with W -> -W give the same instanton phase for every group they leave alone: 38 of 38, 213 of 213 and 1324 of 1324 models checked* |
| R8563 | symbolic | *With the half turn of the three planes and no (3,2) gauge boson the net number of quark doublets is a multiple of 6, for any hypercharge (3862 models, complete)* |
| R8564 | symbolic | *The four stored models of R8549 keep an unbroken SU(5) that no neutral field can break; by R8563 no model of that class has three families and the Standard Model group* |
| R8565 | symbolic | *38 different order 3 models with at most two lines have SU(5) hypercharge broken by a line and exactly three net families; Q u Hu is allowed at degree 3 in all* |
| R8566 | symbolic | *In 29 of these 38 D = 0 cannot break the extra coloured or weak bosons: whole-number certificates* |
| R8567 | symbolic | *None of the 38 has a symmetry with W -> -W and one class for the three Q* |
| R8568 | symbolic | *Nor do the 120 degree rotations meet R8284 there: 9 of the 13 models with twisted Q fail D = 0, and in the other 4 the d quarks have a lone untwisted triple* |
| R8569 | symbolic | *If the only extra coloured matter is the pair of a 27 and it is massive from W, Hu + Hd has the class of W: mu is always allowed* |
| R8570 | symbolic | *Rule of two plus one: a kind of field with a single untwisted triple cannot have one class unless a light Higgs pair or a swallowed pair compensates it* |
| R8571 | numerical | *With a general hypercharge 29 of the 33 models left with a one-plane half turn have exactly three families for some Y; least k_Y found with whole charges and cubic top is 3 = 5/3 + 4/3* |
| R8572 | numerical | *All 33 are closed: 15 no cubic top, 3 by R8569, 3 by D = 0, 2 no hypercharge, 10 by classes* |
| R8573 | symbolic | *At k_Y = 3 the relation mu = 4t becomes 2 mu = 4t: the five proton operators stay forbidden for t of order 2 with LLHuHu, mu is not fixed* |

R8574 a R8579 quedan sin usar.

**Para integrar:** R8549 y R8550 deben llevar la nota de R8564. El enunciado de R8548 sigue siendo cierto.

## Siguiente paso exacto

1. **No seguir con W → −W exacta en esta clase.**
2. El hueco que queda es finito: media vuelta del plano sin línea, hipercarga general, y al menos tres parejas extra de Q. La regla del 2 + 1 lo filtra sin sorteos.
3. Con más valor: buscar un giro cuyo plano de familias **no** sea el que da la protección. Hace falta un orden con partes 2 y 3 separadas, como Z₆, donde la media vuelta sea de otro plano. Allí origin-8 vio que el múltiplo de 3 deja de estar forzado: hay que comprobar si una línea de orden 3 lo recupera.

## Cómo repetirlo

Prueba dirigida `scripts/wminus_test.py`: siete pruebas, un minuto, con `-o addopts=`. Pasan. No corrí nada más, salvo `ruff`.

| programa | qué hace |
|---|---|
| `wminus_flags.py` | los 807 modelos |
| `wminus_all.py`, `wminus_types.py`, `wminus_break.py` | los 38 y sus certificados |
| `wminus_free.py` | las medias vueltas sin elegir hipercarga |
| `wminus_hyper_all.py`, `wminus_close.py` | la hipercarga general y el cierre de los 33 |
| `wminus_class.py`, `wminus_rule.py` | clases, regla del 2 + 1 |
| `wminus_anomaly.py` | el axión |

Datos: `data/wminus_types.json`, `data/wminus_open.json`, `data/wminus_close.json`. La lista de hipercargas se rehace en dos minutos con `wminus_hyper_all.py`.
