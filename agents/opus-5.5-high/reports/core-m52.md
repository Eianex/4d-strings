**Decisión en 4D que cambia: M52 no pasa a candidata, ni ella ni sus hijas. En el techo de la ley la hipercarga nunca baja de 8/3, y al separar color y fuerza débil con una línea se pierden las tres familias. La línea principal sigue en M43.**

# core-m52: ¿puede una cuerda en el techo tener nuestras fuerzas?

Línea opus-5.5-high (Opus 5.6), 29 de diciembre de 2026. IDs R11440 a R11453, solo propuestas. Rama `opus-5.5-high/core-m52`. Un autor, sin revisar. Espectros a nivel árbol, energía a un lazo. Programa: [core_m52.py](../scripts/core_m52.py), media hora en total; salida en [core_m52.txt](../data/core_m52.txt). Parte de `core-nine`, `core-tension`, `core-share` y `core-m50`.

## 1. En una página

**Dónde estamos.** La ley da un techo a las direcciones del espacio:

1. 24 ÷ 1 = 24, o sea D = 26.
2. 24 ÷ (1 + 2) = 8, o sea D = 10.
3. 24 ÷ [(1 + 2) × (1 + 3)] = 2, o sea D = 4.

Se llega al techo si ninguna clase girada de la cuerda empieza bajo cero por la izquierda. M52 llega, y su giro es el de la ley, (0, 1, 1, 2)/6, con una vuelta entera de más que quita la supersimetría.

**Qué hace falta para que se parezca a nuestro universo.** Tres cosas a la vez:

1. Color y fuerza débil como fuerzas separadas.
2. Tres familias.
3. Una hipercarga de intensidad creíble. Se mide con k_Y: 5/3 es el valor de la unificación habitual. Sin supersimetría, `core-m50` estimó que haría falta cerca de 1,3.

M52 tiene la segunda. El color vive dentro de una fuerza mayor, SU(6), y k_Y es 17/3 con cargas enteras.

**La herramienta.** Una *línea de Wilson* es un cambio de fase de las cargas al dar la vuelta a un círculo del espacio interno. Rompe las fuerzas grandes. El toro de M52 admite **una sola, de orden 3**.

**El resultado, paso a paso.**

1. M52 tiene 441 clases de líneas. Solo **17** siguen en el techo.
2. Las 17 conservan lo bueno: sin taquión a ningún tamaño del toro, y la misma energía de vacío, +0,0132 M_s⁴.
3. En 10 de las 17 quedan un SU(3) y un SU(2) sueltos. Sus dobletes de quark netos son siempre 0, 1, 2, 5 o 6. **Nunca 3.**
4. Donde sí hay tres familias, el color sigue dentro de SU(6), y k_Y no baja de **8/3** con ninguna hipercarga.
5. Fuera del techo aparece lo contrario. Hay 41 líneas con tres familias y fuerzas separadas, cinco de ellas con k_Y = 5/3. **Las 41 tienen taquión.**

**En una frase:** *en las hijas de M52, estabilidad y tres familias con fuerzas separadas no han salido nunca juntas.*

| Enunciado | Tipo | Confianza |
|---|---|---|
| Supercuerda a la derecha; E₈ × E₈; giro (7, 1, 2)/6; el par de elementos de M52 | IMPUESTO | – |
| La línea de Wilson, y el sitio del color, la fuerza débil y la hipercarga | IMPUESTO: elegidos de listas | – |
| Tres familias; color y fuerza débil separados; intensidad de las fuerzas | OBSERVADO, usado como filtro | medido |
| El toro admite una línea, de orden 3 | DEDUCIDO | *simbólico* |
| Energía independiente del toro e igual en todas las cuerdas de la lista | DEDUCIDO | *a mano* |
| 17 líneas en el techo, ninguna con tres familias y fuerzas separadas | DEDUCIDO | *numérico, lista completa* |
| k_Y ≥ 8/3 en los sitios con tres familias | DEDUCIDO | *en un sitio a mano; en los demás, numérico* |

**Contraejemplo que lo tumbaría:** una cuerda en el techo con otro giro, o con más de una operación, y tres familias con k_Y cerca de 5/3. No está buscado aquí.

**Lo primero que falla.** La hipercarga. Los dos tipos de antiquark, u y d, solo se distinguen con cargas del *otro* E₈. Eso cuesta 1 más sobre 5/3.

## 2. M52, repasada

**Lo elegido.** El giro, el par de elementos (exp(2πiY) en un E₈, el de M50 en el otro) y la lectura: dónde está el color, dónde la fuerza débil y cuál es la hipercarga.

**Nada bajo cero.** Con fracciones exactas, las cinco clases giradas empiezan en 0 por la izquierda.

**Sin taquión a ningún tamaño.** A mano:

1. Un taquión necesita los dos lados bajo cero, y a la misma altura.
2. Las operaciones g², g³ y g⁴ conservan una supersimetría cada una. En esas clases la derecha no baja de 0.
3. En g y g⁵ la derecha baja a −1/6, pero la izquierda empieza en 0.
4. En g y g⁵ no queda ningún plano interno quieto. No hay momento interno, así que el tamaño no entra.

**La energía no depende del toro.** También a mano. Hay 6 × 6 = 36 maneras de cerrar el toro de la operación.

1. Solo ven el tamaño las que dejan algún plano interno quieto: las de {1, g³}, 2 × 2 = 4.
2. Esas conservan supersimetría y suman cero.
3. Las de {1, g², g⁴} también suman cero.
4. Quedan 36 − 4 − 9 + 1 = 24, y ninguna tiene un plano interno quieto.

**Las familias, contadas a mano.** Leo color dentro de SU(6) y fuerza débil del mismo E₈.

1. Al romper el primer E₈ aparecen (6̄, 3, 2) una vez, (15, 3) dos veces y (20, 2) una vez.
2. En la clase de g hay tres puntos fijos, cada uno con un (6̄; 2) que une los dos E₈.
3. El (20, 2) se empareja consigo mismo. Quedan tres dobletes de quark: **son las tres componentes de un SU(3) de la propia exp(2πiY).** De ahí sale el 3 en este sitio.
4. Las anomalías de los dos SU(6) y del SU(3) suman cero con esas cuentas. En particular 12 + 30 − 42 = 0, y el 42 sale de los 27 puntos fijos de g²: 12 + 15 × 2.

Coincide con `core-nine`: tres familias, cargas enteras con k_Y = 17/3, y seis o cuatro familias con 5/3.

**¿Está publicada?** El giro, sí. Font y Hernández ([hep-th/0202057](https://arxiv.org/abs/hep-th/0202057), tabla 1) lo escriben (1/6, 1/6, 2/3). Dicen que da un taquión por punto fijo en la cuerda de tipo II y dan un ejemplo heterótico sin taquión, con SO(16) × SO(10) × SU(2) × U(1)². No he encontrado ahí el par de elementos de M52. No presento nada como nuevo.

## 3. Qué líneas admite el toro

El giro del toro es (1, 1, 2)/6. Es del tipo llamado Z₆-I, no del Z₆-II que sugería el encargo. La regla:

1. Una línea tiene que valer lo mismo en una vuelta y en esa vuelta girada.
2. Las vueltas que quedan distintas son det(1 − g) = 1 × 1 × 3 = 3.
3. Hay entonces una línea, de orden 3, en el plano que gira un tercio. **De orden 2 no hay ninguna.** Vale para cualquier red con este giro.

En ese plano hay tres puntos fijos. Con la línea A, cada uno ve su propio elemento: V, V + A y V + 2A. La cuerda está en el techo si los tres lo están.

**La lista.** Hay 6561 líneas en cada E₈. Las simetrías que conservan M52 las reducen a 64 y 112 grupos. El ajuste de niveles deja 441 clases (coincide por casualidad con «las 441» de `core-families`). La clase girada más baja empieza en:

| Energía más baja | 0 | −1/6 | −1/3 | −1/2 | −2/3 |
|---|---|---|---|---|---|
| Clases | **17** | 103 | 281 | 38 | 2 |

**He añadido la otra madre.** Con este giro hay exactamente dos pares de elementos en el techo (R11327). El segundo deja SU(6) × SU(3) y SO(8) × SU(4). Tiene 14 líneas en el techo, y 6 son las mismas que las de M52. En total: **2 madres y 25 hijas.**

## 4. La energía con líneas

1. Las maneras de cerrar con un plano quieto siguen conservando supersimetría: la línea solo toca la izquierda. Suman cero. *La energía no depende del toro, con ninguna de las 441.*
2. La parte que queda es la media de los tres puntos fijos.
3. En el techo, la función de la izquierda tiene un solo polo y ningún cero. Eso la fija del todo (`core-share`, R11384). Es la misma en los tres puntos y en las dos madres.
4. Por tanto **la energía es +0,0132 M_s⁴ en las 27 cuerdas**, con el valor de `core-tension`.

*Comprobación:* bosones menos fermiones da 48 en todas.

Fuera del techo, si hay taquión, la energía a un lazo diverge.

## 5. Qué deja cada línea

«Sueltos» son los dobletes de quark netos con SU(3) y SU(2) como fuerzas separadas; un guion quiere decir que falta una de las dos.

| Hijas de M52 en el techo | Fermiones de Weyl | Sueltos | ¿Tres familias? |
|---|---|---|---|
| SU(2)⁸ (tres clases) | 324 | no hay color | no |
| SU(3)² × SU(2)³ | 356 | 0 | no |
| SU(4) × SU(2)⁴ | 388 | – | no: 0 o 1 |
| SU(3)³ × SU(2)⁵ (tres clases) | 324 y 360 | 0, 1 o 5 | no |
| SU(3)⁵ | 392 | – | no: 0, 1, 2, 5, 6 o 7 |
| SU(4) × SU(3)³ × SU(2) | 388 | 0 | no |
| SU(6) × SU(2)⁶ | 560 | – | no: 0, 1, 2, 4 o 5 |
| **SU(6) × SU(3) × SU(2)⁵, dos clases** | 432 | 0, 5 o 6 | **sí, con el color dentro de SU(6)** |
| SU(6) × SU(3) × SU(2)⁵, tercera | 360 | 0, 1, 2 o 5 | no |
| SU(6) × SU(3)³ | 392 | – | no: 0, 1, 2, 4, 6 u 8 |
| **SU(6) × SU(4) × SU(3) × SU(2)** | 496 | 6 | **sí, con el color dentro de SU(6)** |
| SU(6) × SU(3)³ × SU(2)³ | 560 | 0, 2 o 5 | no |

Las tres con familias son aquellas en las que el sitio de las tres familias de M52 queda intacto: la línea solo rompe el segundo E₈.

**Las tres mejores**, por menos materia de sobra. Todas con cargas enteras y k_Y = 17/3:

| Cuerda | k_Y más corto posible | Fermiones cargados de sobra | Dobletes de Higgs | Masa a primer orden |
|---|---|---|---|---|
| L13: SU(6) × SU(3) × SU(2)⁵ | 14/3 | 184 | 38 | up, down y electrón |
| L12: SU(6) × SU(3) × SU(2)⁵ | 14/3 | 208 | 38 | up, down y electrón |
| L16: SU(6) × SU(4) × SU(3) × SU(2) | 19/6 | 272 | 70 | up, down y electrón |
| *M52 sin línea* | *8/3* | *384* | *102* | *up, down y electrón* |

1. En las tres hijas Q son 5 menos 2 espejos, del sector sin girar. Los u son 6 menos 3.
2. Los términos de masa existen por cargas y momentos. No he calculado su tamaño ni la jerarquía.
3. «Sí» no quiere decir que se llegue al Modelo Estándar. Falta que un campo escalar rompa SU(6), y eso no está comprobado.
4. Con la k_Y más corta aparecen cargas eléctricas fraccionarias: de 48 a 232 fermiones según la cuerda.

**La otra madre no lo arregla.** Tiene una hija con tres dobletes netos y fuerzas separadas: SU(6) × SU(4) × SU(3) × SU(2). Pero sus tripletes de color no admiten **ninguna** hipercarga. Los otros dos sitios con tres dobletes están en la madre misma: uno tampoco admite ninguna, y el otro no tiene solución con k_Y hasta 17/3.

## 6. ¿Por qué no sale 5/3?

En el sitio principal de M52 se puede hacer a mano, para cualquier hipercarga.

1. Los tres dobletes de quark son un triplete de SU(3). Los tres deben tener la misma carga, 1/6. Entonces la hipercarga no puede tocar ese SU(3).
2. Sea x₁, x₂, x₃ la hipercarga de los tres trozos sin color del 6̄. Con el trozo de color a −1/6, suman 1/2.
3. Al contar antiquarks netos salen tres grupos. Seis de cada carga 1/6 − xᵢ. Menos seis de carga −1/3. Menos los seis que traen los puntos fijos de g, que llevan además cargas del otro E₈.
4. Tienen que quedar tres u y tres d. Solo cuadra con x = (1/2, 1/2, −1/2), y con tres de los puntos fijos sumando +1/2 y tres −1/2.
5. **Ese ±1/2 tiene que venir del segundo E₈.** El primer E₈ cuesta 5/3. El segundo cuesta, en M52, 1 más: 5/3 + 1 = **8/3**.

Con una línea, los seis estados apuntan en direcciones distintas del segundo E₈ y el coste sube: 19/6 y 14/3. Para cualquier hija que conserve el sitio hay además una cota a mano: cada estado tiene longitud² 2/3, así que el coste extra es al menos 2 × (1/2)² ÷ (2/3) = 3/4, y k_Y ≥ 29/12 ≈ 2,42.

**¿Lo prohíbe el techo?** Con este giro, sí en las listas. No como teorema general:

1. El techo fija la energía y la diferencia entre bosones y fermiones.
2. No fija las fuerzas: van de 16 a 72 raíces.
3. Lo que falla son las familias, una por una, en una lista corta.

**El control, fuera del techo.** He mirado las otras 424 líneas de M52, pidiendo color y fuerza débil separados:

| | Con taquión | Sin taquión |
|---|---|---|
| Con SU(3) y SU(2) sueltos | 265 | 10 |
| … y tres dobletes netos | 69 | 1 |
| … y tres familias (5/3, o 17/3 con cargas enteras) | **41** | **0** |
| … con k_Y = 5/3 | 5 | 0 |

La única sin taquión con tres dobletes no tiene hipercarga con k_Y hasta 17/3. Así que aquí el precio de las familias separadas es un taquión. No sé la razón; es lo observado en la lista.

*Una posibilidad que no cierro:* un taquión es un campo que cae a otro sitio. Las cinco cuerdas con 5/3 podrían acabar en un vacío estable distinto. No está calculado.

## 7. Tabla de la ley

| Paso | Impuesto | Observado | Deducido | Contraejemplo |
|---|---|---|---|---|
| 1 y 2. 24 ÷ 1 y 24 ÷ (1 + 2) | como en `core-share` | – | nada nuevo aquí | – |
| 3. 24 ÷ [(1 + 2) × (1 + 3)] = 2 | giro (7, 1, 2)/6; todas las clases en cero | – | sin taquión a ningún tamaño; energía única | – |
| Romper las fuerzas | una línea de orden 3 | color y fuerza débil separados | 25 hijas en el techo | – |
| Familias | sitio e hipercarga | tres | solo con el color dentro de SU(6) | ninguno en la lista |
| Intensidad | – | k_Y cerca de 1,3 (estimación) | k_Y ≥ 8/3 | otro giro, sin buscar |

**Qué gana la ley.** Llegar al techo tiene aquí una consecuencia física clara: estabilidad a nivel árbol y una energía que no depende de la línea ni del toro. **Qué pierde.** Con sus propios ángulos y sin supersimetría, el techo no deja sitio para nuestras fuerzas. Si se exige el techo, el mundo observado no sale de esta clase. Si no se exige, el techo deja de ser una ley y queda como una propiedad de algunas cuerdas.

## 8. Correcciones y límites

- **Al encargo:** el toro es Z₆-I. Solo admite orden 3.
- **A `core-nine`, matiz:** «falla k_Y = 17/3» supone cargas enteras. Sin pedirlas se llega a 8/3, no menos.
- **A `core-nine`:** decía no saber si el giro estaba publicado. Lo está, desde 2002.
- **«En el techo» se pide en los puntos fijos.** La clase de g³ enrollada en el círculo de la línea se mueve aparte. Antes de sumar el enrollamiento solo queda en cero o más en cuatro de las 17 (las tres de SU(2)⁸ y SU(6) × SU(2)⁶), y ninguna da tres familias. En L12 y L13 empieza en −1/6 y en L16 en −1/3. No trae taquión, porque a la derecha hay supersimetría. Pero, con la lectura más estricta, **las tres hijas con familias no llegan al techo**.
- La cuenta usa la red producto. La otra red de Z₆-I admite también una sola línea; no he contado su espectro.
- «Ninguna hipercarga» busca en todas las direcciones que respetan el color y la fuerza débil, hasta k_Y = 17/3. Los casos iguales por simetría se identifican con una tabla numérica de productos: es una lista numérica, no una demostración. En la madre segunda, el primer sitio está también hecho a mano.
- En el control de las 424, las hipercargas probadas son de tipo SU(5) con 5/3 y de 17/3 con cargas enteras, no todas.
- Solo fuerzas a nivel 1. No he mirado SU(2) o SU(3) diagonales.
- No he mirado vacíos, U(1) anómalo ni masas a un lazo. El dilatón se escapa, como en `core-nine`.
- El 0,0132 viene de `core-tension`; aquí no se ha vuelto a integrar.
- Ejecutado: `core_m52.py` con `recheck`, `scan M52`, `scan second`, `anyy`, `triplets`, `masses`, `below` y `rest`; anomalías a cero en todos los espectros contados. `ruff` sobre ese archivo. Ni pytest ni Lean.

**El sitio excluido a mano** (madre segunda, color SU(3), débil en SU(4)). Sean a₁…a₆ las cargas del 6 de SU(6), que suman cero. Hay que igualar dos veces las 15 sumas aᵢ + aⱼ con: las seis u − aᵢ, tres veces t₁, tres veces t₂, doce veces w, tres veces −1/3 y tres veces 2/3. El doce obliga a que al menos seis sumas valgan w. Solo hay seis repartos de los aᵢ que lo consiguen: 6; 5 + 1; 4 + 1 + 1; 3 + 3; 4 + 2; y 3 + 2 + 1. En ninguno cuadran a la vez −1/3, 2/3 y los grupos de tres. ∎ El programa lo confirma.

## 9. Registro propuesto

| ID | Título | Estado |
|---|---|---|
| R11440 | M52 rechecked: every turned left class starts at 0, no tachyon at any torus size, one-loop energy independent of the torus; the 24 contributing pairs leave no inner plane still | symbolic |
| R11441 | The three families of M52 (colour in SU(6), weak SU(2) of the same E8) are the triplet of an SU(3) left by exp(2 pi i Y); multiplets and anomalies counted by hand | symbolic, agrees with the program |
| R11442 | The turn of M52 is (1/6,1/6,2/3) of hep-th/0202057, table 1; its pair of E8 elements was not found there | literature |
| R11443 | A torus with turn (1,1,2)/6 admits one discrete Wilson line, of order 3, and none of order 2, because det(1 - g) = 3 | symbolic |
| R11444 | M52 has 441 classes of one line; 17 keep every turned class at zero or above; with the second pair of elements at the ceiling (14 lines, 6 in common) the class has 2 mothers and 25 daughters | numerical, complete list |
| R11445 | These 27 strings have no tree tachyon at any torus size, N_b - N_f = 48 and the same one-loop energy, +0.0132 M_s^4 | symbolic; value from R11329; N_b - N_f numerical |
| R11446 | No daughter of M52 at the ceiling has three net quark doublets with colour SU(3) and weak SU(2) as separate factors: the numbers are 0, 1, 2, 5, 6 | numerical, complete list |
| R11447 | In M52 with colour in SU(6) and weak force in the same E8 the smallest k_Y over all hypercharges with three families is 8/3; any daughter keeping that place has k_Y >= 29/12 | symbolic; 8/3 also numerical |
| R11448 | Smallest k_Y with three families at the ceiling: 8/3 in both places of M52, 19/6, 14/3 and 14/3 in its three daughters with families; with whole charges 17/3 | numerical, search over all directions |
| R11449 | The second mother and its daughters have three places with three net doublets; two admit no hypercharge at all and the third none with k_Y up to 17/3 | numerical; one place also by hand |
| R11450 | The three daughters of M52 with families have first-order mass terms for u, d and e, 38 to 70 Higgs doublets and 184 to 272 extra charged Weyl fermions in the whole-charge reading | numerical |
| R11451 | Control: of the 424 lines of M52 below the ceiling, 41 give three families with separate colour and weak force (k_Y 5/3 in five of them, or 17/3 with whole charges), and all 41 have a tree tachyon | numerical, complete list; hypercharges of two types only |
| R11452 | The ceiling with this turn fixes the energy and N_b - N_f but not the forces (16 to 72 roots); no general theorem against k_Y = 5/3 | verdict |
| R11453 | M52 and its daughters are not candidates for our forces | verdict, conditional on the lists above |

R11454 a R11459 quedan libres.

**Para el mapa.** M52: **laboratorio**, sin cambio de estado; ni ella ni sus 17 hijas en el techo dan nuestras fuerzas. Las cinco hijas con k_Y = 5/3 y taquión: **abiertas**, sin vacío buscado.

**Siguiente paso.** Una sola pregunta, a mano antes de contar: ¿por qué en las 41 líneas con tres familias y fuerzas separadas alguna clase de g baja de cero por la izquierda? Si la razón es que las familias en la clase de g necesitan ese hueco, techo y materia observada son incompatibles, y la condición «todo empieza en cero» debe salir de la ley.

## Nota al integrar (29 de diciembre, integración 65)

- Se ha repetido `recheck`: misma salida. No se han repetido `scan`, `anyy`, `triplets`, `masses`, `below` ni `rest`; la prueba rehace sus sumas y el recuento de dobletes a partir de la salida guardada.
- Alcance: techo y fuerzas separadas con tres familias se excluyen **en esta clase**: una operación, una línea, nivel 1 y toro producto.
