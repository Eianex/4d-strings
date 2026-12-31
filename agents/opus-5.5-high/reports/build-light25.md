# build-light25: una regla de orden tres deja ligeras las parejas que juntan las fuerzas

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs propuestos R18200 a R18208; libres R18209 a R18219.

**Qué se ha construido:** en la cuerda (8,5,4), un juego de catorce valores encendidos que conserva una regla exacta de orden tres. La regla deja sin masa a dos parejas Q, tres parejas de tipo d y la pareja de Higgs hasta la escala de las supercompañeras, y con ellas las fuerzas se juntan a 0,45–0,72.
**Qué predicción o elección cambia:** saldrían quarks nuevos hacia 10¹⁰ GeV, sin elegir cuáles ni a qué masa. Pero *la misma regla deja dos quarks de carga 2/3 sin masa*. No vive como nuestro universo, y (8,5,4) queda como herramienta.
**Qué es nuevo y qué es comprobación:** nuevos para nosotros son la lista de juegos que juntan las fuerzas, la regla de orden tres en estas cuerdas y el choque con las masas. Que una regla de este tipo proteja al Higgs ya se sabía (arXiv:1009.0905, arXiv:1012.4574; he abierto solo los resúmenes).

Un autor, sin lector. Un lazo. Sin pytest ni Lean; `ruff` sí. Órdenes en `scripts/build_light25.py`, salidas en `data/build_light25.txt`. **No propongo etiqueta M.**

## Para el propietario, por pasos

**1. El problema.** En (8,5,4) las tres fuerzas no llegan al mismo valor. Se quedan a 6,4 unidades de 1/α. La cuerda trae 25 parejas de más con color o fuerza débil. Una es el Higgs. Si algunas de las otras 24 pesaran poco, cambiarían la carrera.

**2. ¿Cuáles harían falta?** He probado todos los juegos posibles, a tres masas y ninguna más: donde actúa SU(8), en la escala m de las supercompañeras, y a medio camino. Son 432 contenidos por cada masa.

- donde actúa SU(8), 10¹⁴–10¹⁵ GeV: *ninguno* sirve
- a medio camino: *ninguno*
- en m, unos 10¹⁰ GeV: *tres*

**3. Los tres se parecen.** Todos llevan las dos parejas Q. Además:

- 3 de tipo d y 0 dobletes
- 4 de tipo d y 1 doblete
- 5 de tipo d y 2 dobletes

Cada paso añade un d y un doblete, que juntos casi no cambian el encuentro.

**4. ¿Por qué iban a ser ligeras justo ésas?** Hace falta una regla, no una elección. La cuerda la tiene. A cada campo se le da un número 0, 1 o 2. Una masa grande solo está permitida si los números de la pareja suman 2, contando de tres en tres. *Si suman 0, la pareja espera a las supercompañeras y pesa m.*

**5. La regla no se inventa.** Sale del giro de la cuerda. Lo que hacemos es encender solo campos de número 0, para no romperla. Vale a todo orden, no solo en los primeros términos.

**6. Sale el primer juego.** Hay un contenido, en tres copias, en que quedan ligeras exactamente las dos Q y los tres d. El Higgs también, *gratis*. Las otras 19 parejas de color y fuerza débil pesan. Con las masas que da la cuerda el fallo baja de 6,4 a 0,45–0,72.

**7. Y aquí se rompe.** Un quark pesa si su número, el de su compañero y el del Higgs suman 2. Los tres Q ligeros tienen número 2 y el Higgs 0. Luego el quark u tiene que tener 0. De los tres u, *solo uno* lo tiene. Los otros dos se quedan sin masa. (*Corregido en build-bridge: aquí decía que el permitido es el top. No lo es. Su acoplamiento pide más de siete valores; los dos de primer orden son de los quarks nuevos. Sin puente, tampoco hay top.*) Los quarks de tipo d tampoco llegan: les faltan muchos órdenes.

**8. No es mala suerte de un juego.** He mirado todas las reglas de orden tres de esta cuerda. En ninguna salen a la vez las nueve masas de quarks y leptones cargados. Siempre falta al menos una, por un factor 10⁷ o más. Y si se piden las dos Q ligeras, pasar a orden nueve no ayuda.

**9. ¿Pudo ser casualidad acertar el juego?** Sí. Uno de cada cien contenidos queda por debajo de 1, y la cuerda ofrece 154 resultados distintos. Se espera alguno por azar. No lo cuento como señal.

**10. La hermana.** Solo otra de las 108 tiene paridad exacta y un top por estructura, (13,5,5). Ningún juego suyo baja de 1. Se para aquí.

**11. Qué queda.** El mecanismo es bueno y se puede llevar a otra cuerda: *una regla de orden tres decide a la vez el Higgs ligero y los quarks extra*. Lo que hay que pedir a la cuerda está claro: que las tres familias lleven el mismo número.

## A. Los juegos que juntan las fuerzas

`numerical`, orden `sets`. Tres familias, los ochos netos en la escala de SU(8), freno de SO(8), masas del resto M·xⁿ con x = 0,37, el mínimo de D = 0. La pareja de Higgs va aparte. Se recorre 1/α de la cuerda entre 9 y 27 y el freno por 1/5, 1 y 5.

| Masa de las ligeras | Contenidos | Fallo < 0,5 | Fallo < 1 |
|---|---:|---:|---:|
| Escala de SU(8) | 432 | 0 | 0 |
| m | 432 | 3 | 4 |
| raíz de m·M | 432 | 0 | 0 |

| Tipo d | Dobletes | Q | Fallo | 1/α | m = masa de las ligeras |
|---:|---:|---:|---:|---:|---|
| 3 | 0 | 2 | 0,34 | 15,4 | 5·10⁹ GeV |
| 4 | 1 | 2 | 0,33 | 13,4 | 7·10⁹ GeV |
| 5 | 2 | 2 | 0,39 | 12,5 | 2·10¹⁰ GeV |

- *Por azar:* contando parejas una a una hay 2²⁴ elecciones, y 29 205 caen por debajo de 0,5. Es el 0,17 %.
- Si el resto pesa justo M en vez de M·xⁿ, queda un solo contenido por debajo de 0,5: (4, 1, 2), con 0,49.
- En (13,5,5), 512 contenidos por masa: ninguno baja de 1.

## B. La regla de orden tres

**1. De dónde sale.** Un término de la energía tiene que cumplir reglas lineales: cargas a cero, sectores, momento de cada plano entero, y dos condiciones de altura del momento derecho en D4 y A2. Con n + 3 campos hay que hacer H − 1 cambios de imagen por plano, y cada uno añade una raíz de altura fija. `symbolic`

**2. Qué grupo dan.** Los 37 neutros de (8,5,4), las parejas y la propia W generan siete números enteros y *un resto de orden tres*. W vale 1 en ese resto. Es lo que permite una regla bajo la cual W no es neutra. `symbolic`, con enteros exactos. Control: los 349 acoplamientos encontrados campo a campo cumplen las reglas.

**3. Por qué basta orden tres o potencia de tres.** 3W equivale a cero. Si una regla exacta distingue W de los valores encendidos, su parte de orden 3, 9, 27… también. He recorrido orden tres entero. Orden nueve, solo pidiendo las dos Q ligeras. Orden 27 no. `symbolic`

**4. Qué deja pesar.**

- la pareja suma como W: masa grande en el superpotencial
- la pareja suma 0: solo con las supercompañeras, masa del orden de m
- lo demás: ninguna de las dos

Que la segunda clase pese m es el argumento usual de los términos que nacen al romperse la supersimetría. Coeficiente uno. `heuristic`

**5. Consecuencia para F = 0.** W hecha solo con los campos encendidos es cero a todo orden. Quedan las ecuaciones de los campos apagados: 13 pueden no ser triviales, cuatro de ellas empiezan con dos valores, y D = 0 deja siete tamaños libres. *No están resueltas.*

## C. El juego que sale en (8,5,4)

`numerical`, órdenes `seek`, `live`, `left`, `index`. De 4374 reglas de orden tres salen 154 resultados con D = 0 y las siete U(1) rotas.

| Dato | Valor |
|---|---|
| Valores encendidos | 14, tres copias del mismo contenido |
| Ligeras en m por la regla | 2 Q, 3 de tipo d, 1 doblete (el Higgs) |
| Pesan en W | 8 de tipo d, 11 dobletes, las 16 sueltas con pareja |
| Regla que queda en nuestros campos | orden tres; anomalía igual, cero, para color, débil, SO(8) y SU(8) |
| Tamaño mínimo de los valores | x = 0,52 |

**Fallo con las potencias reales.** Una pareja d que pesa pero espera más de seis valores entra con siete. El freno lleva un factor x^(e/6) que no sé fijar aquí; doy el abanico.

| e | Fallo | 1/α | m |
|---:|---:|---:|---|
| 8 | 0,72 | 16,5 | 1,2·10¹⁰ GeV |
| 13 | 0,57 | 16,2 | 9·10⁹ GeV |
| 18 | 0,49 | 15,9 | 7·10⁹ GeV |
| 27 | 0,45 | 15,3 | 5·10⁹ GeV |

*El freno no está cerrado.* La regla deja también tres vectores de SO(8) sin masa grande: dos en m y uno sin ninguna. SO(8) deja de ser pura. Supongo que frena SU(8) con tamaño 6. Pero la regla prohíbe cualquier potencia de 28̄⁴ sola en W, así que ese tamaño hay que rehacerlo; con productos de 28̄⁴ y 28̄·8·8 apunta a 5. `heuristic`

## D. Por qué no vale: las masas

Números de la regla en ese juego, con W = 2 (`symbolic`, orden `left`):

| Campo | Números | Quedan ligeros |
|---|---|---|
| Q | 2, 2, 2, 1, 1 | 2, 2, 2 |
| u | 0, 1, 1 | 0, 1, 1 |
| d | seis 0, cuatro 1, cuatro 2 | 1, 1, 1 |
| e | 1, 2, 2 | 1, 2, 2 |
| Higgs | 0 y 0 | 0 y 0 |

- Q u H: 2 + u + 0 = 2 pide u = 0. Hay uno. *Dos quarks de carga 2/3 sin masa a todo orden.*
- Q d H: 2 + 1 + 0 = 0. Prohibido los tres. Solo queda un camino por mezcla con las parejas ligeras, y al producto de las tres masas le faltan unos 22 órdenes de magnitud.
- Leptones cargados: los tres pueden.
- Protón: Q L d y Q Q Q L, prohibidos entre ligeros. u d d con el u de número 0, *permitido*, y L L e también. No hay paridad de la materia en este juego. No sigo, porque ya ha caído.

**Todas las reglas de orden tres.** Orden `mass`: para cada juego de valores, la mejor asignación de masas, con el Higgs entre los que sobran. Mido cuántos órdenes de magnitud le faltan al producto de las tres masas de cada tipo.

| Resultado | Fallo de las fuerzas | up, down, leptón |
|---|---:|---|
| El de C | 0,45–0,72 | imposible; 22,5; 0 |
| La mejor en masas con las dos Q ligeras | 1,9 | 0; 7,5; 15 |
| La mejor de todas, solo el Higgs ligero | 6,4 | 0; 0; 7,5 |

7,5 órdenes es m dividido por M. En ningún juego falta cero en las tres columnas. La cuenta da por «imposible» también el juego en que una pareja extra se queda sin masa ninguna; build-bridge mira uno de ésos. Con las dos Q ligeras y orden nueve, 186 juegos: ninguno mejora la segunda fila. `numerical`

**Una cuenta que orienta.** Sean d, D y Q las parejas ligeras de cada tipo, sin el Higgs. Si la regla es de orden tres, protege al Higgs, deja pesar a todos los quarks y leptones cargados y permite la masa habitual de los tres neutrinos, la anomalía igual en color y fuerza débil pide

**d + 2Q − D = 2, contando de tres en tres.**

Los tres juegos de A dan 7, 7 y 7, que es 1. *Chocan.* Si la masa del Higgs estuviera permitida en W, el resto pedido sería 1 y encajarían, pero entonces habría que elegir el Higgs ligero a mano. `symbolic` con esas hipótesis; la de los neutrinos es fuerte. No la he usado para descartar nada: lo que descarta es la tabla.

## E. Qué falta para una etiqueta

| Condición | (8,5,4) con el juego de C |
|---|---|
| Tres familias, candado | sí; el candado, heredado de build-six2 y build-eight |
| Un top | **no** sin puente: el acoplamiento de primer orden es del quark nuevo (corregido en build-bridge) |
| Paridad | **no** |
| Juego ligero protegido | sí |
| Fuerzas a menos de 1 | sí, 0,45–0,72 |
| Masas de los demás quarks | **no** |

## Límites

- Las tres masas permitidas son las del encargo. No he probado otras.
- La regla se conserva si D = 0 se cumple y F = 0 tiene solución con esos valores. Lo segundo no está demostrado.
- «Todas las reglas» quiere decir orden tres, con los valores más grandes que cada una permite, con y sin las dos paridades. Encender menos valores quita acoplamientos.
- Dentro de «parejas ligeras» no distingo coeficientes: 0,2 o 5 delante de m moverían el fallo.
- De las 108, he tomado las dos de un solo top. Las de E6 tienen varios tops y no entran en el encargo. Tampoco las que agrandan SU(8) a SU(9) o SU(11).

## Títulos propuestos para el registro

- R18200 `numerical`: in (8,5,4) only light pairs at the scale m join the forces below 0.5; three contents of 432, all with both Q pairs and (d, doublets) = (3,0), (4,1), (5,2).
- R18201 `numerical`: no set of extra pairs of (8,5,4) at the scale of SU(8), or at the geometric mean of m and M, brings the miss below 1.
- R18202 `symbolic`: for the 37 singlets of (8,5,4) the superpotential has order three modulo the coupling rules, so an exact rule that charges it has order a power of three.
- R18203 `numerical`: fourteen values with D = 0 and no U(1) left keep an order-three rule under which exactly two Q pairs, three d pairs and the Higgs pair have no mass in the superpotential to all orders.
- R18204 `numerical`: with that rule and the real powers the forces miss by 0.45 to 0.72, for the range of the brake prefactor used.
- R18205 `symbolic`: the same rule leaves two quarks of charge 2/3 massless to all orders in the superpotential.
- R18206 `numerical`: no order-three rule of (8,5,4) with D = 0 allows all nine masses of quarks and charged leptons; order nine does not help with both Q pairs light.
- R18207 `symbolic`: a family-complete order-three rule that protects the Higgs pair and allows neutrino masses needs d + 2Q − D = 2 modulo three; the sets that join the forces have 1.
- R18208 `numerical`: no set of extra pairs of (13,5,5) brings the miss below 1.

## Siguiente paso exacto

Buscar la regla antes que la cuerda. En una madre con seis familias y hermanas (6 ÷ 2 = 3), pedir que los tres bloques lleven el *mismo* número de la regla de orden tres, y entonces mirar qué parejas quedan ligeras. En las dos madres de E6 los seis bloques son enteros y Q, u, d, e nacen juntos; ahí el número es común por construcción antes del corte. La pregunta de una tarde: ¿sigue siéndolo después del paso de orden dos? Si no, este giro no da a la vez Higgs protegido y masas, y se cambia de giro.
