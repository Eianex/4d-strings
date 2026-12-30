**Decisión en 4D que cambia: M51 sigue siendo el laboratorio, porque ninguna cuerda de la lista la mejora. Pero la regla «un cuanto por encima del suelo» deja de contar como prueba a favor o en contra de una cuerda: cuánto paga una partícula depende de cómo se escriba la misma cuerda. Lo que sí es de la cuerda es otra regla, demostrada aquí: cada partícula cargada sin masa vive en una sola de cuatro líneas, y solo se acoplan a primer orden las de la misma línea.**

# core-441: ¿una cuerda con tres familias y la regla de energía?

> **Nota del 30 de diciembre de 2026, integración 76.** R11247 y R11251 quedan **sin confirmar**: el corte de la cuenta de fuerzas, 10⁻⁷, es del tamaño del error de sus puntos (R12668). No quiere decir que sean falsas.

Línea opus-5.5-high (Opus 5.6), 29 de diciembre de 2026. IDs R11240 a R11252, solo propuestas. Rama `opus-5.5-high/core-441`. Un autor, sin revisar, nivel árbol, con supersimetría, en el punto E6. Programas: [core_441.py](../scripts/core_441.py) y [core_441_writings.py](../scripts/core_441_writings.py). Salidas: [core_441.txt](../data/core_441.txt) y [core_441_writings.txt](../data/core_441_writings.txt).

## 1. En una página

**La regla.** En cada clase de estados de la cuerda hay un suelo de energía. La regla pide que toda partícula sin masa esté **un solo cuanto de fuerza** por encima de ese suelo:

- suelo −1, cuanto 1;
- suelo −1/2, cuanto 1/2;
- suelo −1/3, cuanto 1/3;
- suelo −1/6, cuanto 1/6.

Con exp(2πiY) en los dos E8 la cumplían las 612 partículas netas. En M51, 124 de 326. ¿La cumple alguna cuerda con tres familias?

**Paso 1. La cuento en las 441.** Si se mide desde la cuerda anterior a dividir por g, 62 filas la cumplen entera. **Ninguna tiene tres familias.**

**Paso 2. Miro si la regla es de la cuerda.** No lo es. Una cuerda se puede obtener dividiendo **cuatro** cuerdas madre distintas con el mismo giro (0, 1, 1, 2)/6. La cuerda de los 612 da, según la madre:

        612 de 612,   612 de 612,   0 de 612,   0 de 612.

Los suelos son los mismos en las cuatro: −1, −1/6, −1/3, −1/2. Lo que cambia es a qué se llama «fuerza de partida». Las 441 filas son en realidad unas 88 cuerdas distintas, cada una escrita varias veces.

**Paso 3. Mido desde el principio, E8 × E8 × E6, con las dos operaciones g y h.** Entonces **cinco cuerdas con tres familias cumplen la regla entera**. Las cinco tienen las mismas fuerzas: E6 × SU(3)⁶ × SU(2)² × U(1)². Luego el «no» del paso 1 no era físico.

**Paso 4. ¿Son mejores que M51? No.** En las cinco se puede llegar a las fuerzas conocidas más un E6 oculto, sin coste. Pero tienen k_Y = 17/3 y **ningún quark up pesa a primer orden**.

**Paso 5. Por qué, y la regla que queda.** Que una partícula cargada no tenga masa (p² = 2) obliga a su etiqueta de orden 3 a caer en una de cuatro líneas. Tres partículas solo se acoplan a primer orden si están en la misma. En tres de esas cinco cuerdas, a nivel 1, el Q y el u están siempre en líneas distintas; en las otras dos, casi siempre.

**Consecuencia para la ley.** En la madre de su línea, cada partícula cargada es **una fuerza de esa madre que el giro rompe**. Paga 1. En otra madre la misma partícula paga 1/6, 1/3 o 1/2. El 1/6 no es una propiedad de la partícula.

| Enunciado | Tipo | Confianza |
|---|---|---|
| Supercuerda a la derecha, red E6 con giro (0, 1, 1, 2)/6, g y h a la izquierda | IMPUESTO | – |
| Qué madre se llama «de partida» | IMPUESTO, sin efecto físico | – |
| h, qué fuerzas son las nuestras | IMPUESTO | – |
| Tres familias; color y carga del quark | OBSERVADO | medido en 4D |
| Cada partícula cargada sin masa está en una de cuatro líneas; un acoplo de primer orden no sale de su línea | DEDUCIDO | *simbólico*; comprobado en 41 190 campos y 91 760 términos |
| Cada una es una fuerza rota de alguna madre | DEDUCIDO | *simbólico*; comprobado en las 88 |
| Ninguna cuerda de la lista cumple la regla con un solo generador y tres familias | DEDUCIDO, lista completa | *numérico* |
| Cinco la cumplen medida desde E8 × E8 × E6 | DEDUCIDO | *numérico* |

**Contraejemplo a la regla de energía como ley:** la propia cuerda de los 612, que da 612 o 0 según la escritura.
**Tumbaría la regla de las líneas:** un acoplo de primer orden entre dos líneas en una cuerda con este lado derecho.

**Lo primero que falla:** la regla de energía no se puede enunciar sin elegir una madre. Como ley tendría que decir cuál, y no hay razón para ninguna.

## 2. El enunciado exacto

Sea p la carga izquierda de una partícula sin masa. Cumple p² = 2.

1. **Clase.** g⁰, g¹, g², g³. Una clase y su opuesta van juntas.
2. **Suelo.** La energía q²/2 − 1 más baja entre todas las cargas izquierdas q de esa clase, antes de proyectar.
3. **Cuanto.** Se quita una fuerza r de la madre, con r² = 2. La energía baja de 0 a 1 − r·p. El cuanto es r·p − 1.
4. **Regla.** El suelo está por debajo de cero, y hay una fuerza r con r·p − 1 igual a la profundidad del suelo.

Una partícula en una clase de suelo 0 no la cumple: paga solo con carga. En la clase sin girar se cumple siempre.

Falta decir qué es «la madre». Hago dos versiones, fijadas antes de ver el resultado:

- **A.** La cuerda ya dividida por h, y solo las clases de g. Es la de `core-eight`.
- **B.** E8 × E8 × E6, y las 18 clases g^a h^b.

| Cuerda | A | B |
|---|---|---|
| exp(2πiY) en los dos E8 | 612 de 612 | 612 de 612 |
| M51 | 124 de 326 | 244 de 326 |

Los dos números de `core-eight` salen iguales con un programa que cuenta de otra forma. *Numérico.*

## 3. Una cuerda, cuatro madres

**De dónde salen.** Las cargas izquierdas de la cuerda se reparten en 108 clases, que son 4 × 27. El 4 viene de la parte de orden 2 y el 27 de la de orden 3. Para dividir por g hace falta elegir una línea de esas 27 en la que p² sea par. Hay **cuatro**. El lado derecho no distingue entre ellas: `core-check` encontró 48 cambios de etiqueta que conservan todos sus estados, a todos los niveles (R11003).

Con la parte de orden 2 hay otras dos opciones. La segunda corresponde al giro (1, 2, 3)/6, también conocida. En total, ocho madres.

**Comprobación aparte.** Busqué todas las madres E8 × E8 × E6 de la lista y reconstruí la cuerda desde ellas con un solo desplazamiento. En 44 de 46 casos sale la misma materia neta, incluidas madres que no estaban en la lista. En los otros dos (filas 10 y 80) no encontré el desplazamiento.

**Y está en la lista.** La fila 81 es la cuerda de los 612 construida desde E6³ × SU(3)²: misma materia neta, y 0 de 612.

**M51 en sus cuatro madres:**

| Madre | Suelos de g, g², g³ | Cumplen A |
|---|---|---|
| SU(9)² × SU(6) × U(1), dos veces | −1/2, −1/3, −1/2 | 124 |
| E6³ × SU(3)² | −1/2, −1/3, −1/2 | 154 |
| SU(12) × SO(14) × SU(3)² | **−1/6, −1/3, −1/2** | 141 |

**Corrección a `core-level2`.** Allí el primer fallo de M51 como laboratorio era no tener los suelos −1/6, −1/3, −1/2. En una de sus madres los tiene. Lo mismo pasa en 43 de las 88 cuerdas, y en 25 de las 40 con tres familias. Los suelos no sirven para descartar M51.

## 4. Las 441

Filas de la lista, según la fracción de partículas netas que cumplen la versión A en la madre guardada:

| Fracción | 0–0,2 | 0,2–0,4 | 0,4–0,6 | 0,6–0,8 | 0,8–1 | todas | sin materia neta |
|---|---|---|---|---|---|---|---|
| Filas | 21 | 56 | 127 | 130 | 41 | **62** | 4 |

Agrupadas por materia neta quedan al menos 88 cuerdas. Tres familias netas, sin nada más neto, salen en 40 de ellas con niveles 1 o 2.

| | De las 88 | De las 40 con tres familias |
|---|---|---|
| Cumplen A enteras en la mejor de sus cuatro madres | 7 | **0** |
| Cumplen B enteras en alguna fila | 19 | **5** |

- Las siete de A dan 6, 12, 18 o 24 familias, o ninguna.
- Las cinco de B son las filas 342, 344, 354, 355 y 366. En las tres últimas los cuantos son solo 1, 1/2, 1/3 y 1/6. En las otras dos hay además un 5/6.

**Por qué A falla siempre con tres familias.** Quitar una fuerza de la madre no cambia el tipo de carga fraccionaria («pegamento») de la partícula. Si el suelo de la clase tiene otro pegamento, no se llega. Para ganar el tres hay dos caminos en la lista:

1. **La madre es E8 × E8 × E6 y g toca también el E6.** Son seis cuerdas. En las seis el suelo de g² sube a 0: una parte de la materia paga solo con carga.
2. **La madre no es E8 × E8 × E6.** Entonces hay varios pegamentos. En 24 cuerdas aparece materia con uno distinto del del suelo; en las otras 10 vuelve a haber una clase con suelo 0.

*Numérico, las 40. El paso del pegamento es un argumento; que no haya un tercer camino es la lista.* La sospecha del encargo es cierta para A. No lo es para B: ahí las fuerzas que h rompió siguen contando como cuantos.

## 5. Las cinco cuerdas, con las comprobaciones de M51

h actúa como diag(1, 1, 1, ω, ω, ω), o su variante, en cada SU(6). En el E6 solo añade una fase de orden 3 que no rompe ninguna fuerza.

| | Las cinco | M51 |
|---|---|---|
| Regla B entera | sí | no, 244 de 326 |
| k_Y / k₂ = 5/3 (niveles 2, 2) | hay lecturas, pero **ningún campo ligero une las dos copias** | sí, y se unen |
| A nivel 1 | tres familias, k_Y = 17/3 | – |
| D = 0 del grupo completo y F = 0 a orden cúbico | sí, en las 55 lecturas distintas de nivel 1 | sí |
| Fuerzas que quedan | SU(3) × SU(2) × U(1) y E6 oculto en las mejores | solo las conocidas |
| Término de masa up a primer orden | **0** en las 55 | 1 |
| Término down | 3 lecturas de la fila 354 | 1 |

En cuatro de las cinco hay lecturas donde algún Q, u o d paga 1/6. Eso no señala a la familia pesada, porque no hay ninguna up.

**Conclusión:** cumplir la regla no trae mejor física. M51 se queda.

## 6. Lo que es de la cuerda: cuatro líneas

**Demostración.** Tres pasos.

1. p² módulo 2 solo depende de la clase de p. La parte de orden 3 vale 0, 2/3 o 4/3; la de orden 2 vale 0 o 1. Para una partícula sin masa p² = 2. Entonces las dos partes valen 0 por separado.
2. En la parte de orden 3 hay 27 clases. Las que valen 0 son la nula y ocho más: cuatro líneas de dos. **Cada partícula cargada sin masa está en una línea**, o tiene etiqueta nula.
3. En un acoplo de primer orden p₁ + p₂ + p₃ = 0. La suma de dos clases de líneas distintas nunca vale 0. **Luego las tres están en la misma línea.** ∎

La parte de orden 2 funciona igual, con dos opciones. Tomo la madre que corresponde a las dos partes. En ella p pertenece a la red de la madre y tiene p² = 2: **es una de sus fuerzas**, de las que el giro rompe.

**Qué dice en física:**

- La materia cargada de estas cuerdas y las fuerzas son la misma cosa vista desde una cuerda mayor.
- Una masa de primer orden es un trozo del choque entre tres fuerzas de esa cuerda mayor. Encaja con lo que ya se sabía: todos esos coeficientes son iguales salvo el signo.
- La masa del quark pesado de M51 se lee, según la madre, como 1/6 + 1/3 + 1/2 = 1 o como 1, 1/2 y 1/2. La primera es bonita y no es un hecho físico.
- Regla que se puede usar ya: **un Q y un u en líneas distintas no tienen masa a primer orden**, sea cual sea el Higgs. Evita calcular.

**Dónde están las familias.** En 3209 de las 3909 lecturas distintas con tres familias, los tres Q netos salen de una sola línea. En 110 son 2 + 1. En 69, 1 + 1 + 1. En el resto hay restas entre líneas. Este reparto no depende de la escritura.

*Simbólico para la regla. Numérico para las cuentas. No he buscado si esta regla está publicada para teorías con este lado derecho; es probable que lo esté en otro lenguaje.*

## 7. Las formas débiles de la regla

| Forma | Cuántas | ¿Natural? |
|---|---|---|
| Los tres campos de un término de masa cumplen la regla en alguna madre | **los 91 760 términos** | automático; no elige nada |
| Todos los Q, u, d cumplen A en alguna madre | 32 de las 40, en alguna lectura | ajustado: cuatro madres y muchas lecturas |
| Además e, L y Higgs | 6 de las 40 | ajustado |
| Todos los Q, u, d cumplen B | 39 de las 40, en alguna lectura | ajustado |

La primera sorprende hasta ver la sección 6: es una consecuencia de las líneas. Tres campos al azar de la misma cuerda la cumplen bastante menos (mediana 0,46 en las cuerdas con tres familias). Las otras se escogen después de mirar. No apoyan la ley.

## 8. Un resultado al lado: tres familias con una sola operación

Cinco cuerdas con tres familias se obtienen de E8 × E8 × E6 dividiendo **una sola vez**, sin h: filas 25, 37, 43, 116 y 229. La reconstrucción con un desplazamiento da la misma materia neta. En las filas 37 y 43, g es exp(2πiY) en un E8 y otros elementos en el segundo E8 y en el E6.

| Fila 43 | E8 | E8 | E6 |
|---|---|---|---|
| Fuerzas que deja g | SU(6) × SU(3) × SU(2) | E6 × SU(2) × U(1) | SU(3)³ |

- Suelos de g, g², g³: −1/6, 0, −1/2.
- Tiene lecturas de nivel 1 con D = 0, F = 0 cúbico, dos masas up y una down a primer orden. k_Y = 17/3 y quedan 15 fuerzas ocultas. He mirado seis lecturas (en la fila 120, que es la misma cuerda) y ahí paré; en cinco sale eso.

**Corrección a `core-families`:** «el tres no sale de g: pide otro elemento de orden 3» vale para g = exp(2πiY) en los dos E8 y para los cinco pares sin tocar el E6. Si g toca el E6, basta una operación. h deja de ser un dato aparte en esas cuerdas; lo que se elige es g.

## 9. Qué gana la ley 26 → 10 → 4

| Paso | Impuesto | Observado | Deducido | Contraejemplo |
|---|---|---|---|---|
| 1. 24 vibraciones, cuanto 1, D = 26 | cuerda bosónica | – | el 1 | – |
| 2. Un lado con fermiones, cuanto 1/2, D = 10 | espín de ese lado | electrones | el 1/2 | – |
| 3. Giro de orden 2 × 3 | red E6, giro (0, 1, 1, 2)/6, qué madre | – | suelo −1/6; el cuanto de cada partícula depende de la madre | la cuerda de los 612: 612 o 0 |
| 3'. Lo que queda sin elegir madre | el mismo lado derecho | – | cuatro líneas; toda partícula cargada es una fuerza rota | ninguno en 88 cuerdas |
| 4. Tres familias | h o g, y la lectura | tres | nada: el número sigue sin salir | – |

**Pierde** «la materia del tercer paso paga 1/6» como rasgo de las partículas. **Gana** una frase con causa y sin escritura: *en el tercer paso, la materia cargada es la parte de las fuerzas que el giro rompe, y la parte de orden 3 la reparte en cuatro líneas que no se mezclan a primer orden.* La frase es para este lado derecho; no explica el 4 de las dimensiones.

## 10. Correcciones y límites

- **`core-eight`, R11230.** Los 612 de 612 son ciertos en dos de las cuatro madres. En las otras dos, 0.
- **`core-eight`, R11231.** «Ningún quark de las familias de M51 paga 1/6» vale para la madre guardada. Medido desde E8 × E8 × E6 con g y h, hay quarks que pagan 1/6, y en uno de los términos de masa up pagan 1/6 el Higgs, 1/3 el Q y 1/2 el u.
- Que las cuatro madres son la misma teoría descansa en R11003: coinciden estados, masas y cargas, no he comparado las interacciones. La regla de las líneas no usa eso.
- «88 cuerdas» es un mínimo: agrupa por la materia neta sin masa. Dentro de cada grupo las madres coinciden en fuerzas, suelos y recuento (salvo el orden en que se escriben los factores).
- B depende también de la escritura. He mirado las filas guardadas de cada cuerda, no todas sus formas. El 19 y el 5 son mínimos.
- Tres familias: lecturas con W² = 4 y niveles 1 o 2. D = 0 y F = 0 en doble precisión; no doy masas.
- Los niveles (1, 2) y (2, 1) entran en las cuentas y no en las comprobaciones de D y F.
- Nada nuevo sobre protón, neutrinos ni parejas de más.
- Ejecutado: los dos programas y `ruff` sobre ellos. Ni pytest ni Lean.

## 11. Registro propuesto

| ID | Título | Estado |
|---|---|---|
| R11240 | Of the 441 strings of core-families, 62 have every net massless state one parent force above the floor of its class g^a; none of them has three net families | numerical, whole list |
| R11241 | A string with right lattice E6 and turn (0,1,1,2)/6 has four parents with that same turn, one for each isotropic line of its 27 order-3 classes; the 441 rows are at least 88 different strings | symbolic with R11003; numerical |
| R11242 | CORRECTION to R11230: the exp(2 pi i Y) string obeys the energy rule in 612, 612, 0 and 0 of its 612 net states in its four parents, with equal floors: the rule belongs to the writing | numerical |
| R11243 | M51 has a parent with floors -1, -1/6, -1/3, -1/2; so do 43 of the 88 strings | numerical |
| R11244 | Every massless charged field lies on one of the four isotropic lines (or has order-3 label zero), and the three fields of a cubic term lie on the same line | symbolic; checked on 41190 fields and 91760 terms |
| R11245 | Every massless charged field is a current of one of the eight parents that the turn breaks | symbolic; checked on the 88 strings |
| R11246 | Measured from E8 x E8 x E6 with the 18 classes g^a h^b, 19 strings obey the rule in every net state, five of them with three net families, all with group E6 x SU(3)^6 x SU(2)^2 x U(1)^2 | numerical |
| R11247 | Those five reach the Standard Model forces times a hidden E6 with D = 0 and cubic F = 0 only at k_Y = 17/3, have no cubic up mass, and at levels (2, 2, 10/3) no light field joins the two copies | numerical |
| R11248 | In the 40 strings with three families the best parent either has a class with floor zero or holds matter in another glue class than the floor | numerical; the glue step symbolic |
| R11249 | All 91760 cubic terms have their three fields obeying the rule in some parent: the weak form for the heavy family is automatic | numerical; follows in part from R11244 |
| R11250 | CORRECTION to R10821 as read in core-families: five strings with three net families come from E8 x E8 x E6 by one operation that also acts on E6, two of them with exp(2 pi i Y) in one E8 | numerical |
| R11251 | String 43 (one operation) has points with D = 0 and cubic F = 0 with two up and one down first-order masses, k_Y = 17/3 and 15 hidden forces | numerical, five of six readings |
| R11252 | In 3209 of 3909 readings with three families the net quark doublets come from one line; 2 + 1 in 110, 1 + 1 + 1 in 69 | numerical |

R11253 a R11259 quedan libres.

**Siguiente paso.** Aplicar la regla de las líneas a M51 y M30: en cada línea, qué Q, u, d, L y Higgs hay. Da de una vez qué masas pueden existir a primer orden y cuáles no, en cualquier escritura.

**Mapa.** M51: candidato, sin cambios; su fallo «suelos distintos de los de la ley» se retira. Fila 342 y sus cuatro hermanas: apartadas, sin up pesado y con k_Y = 17/3. Fila 43 (una sola operación): en reserva, k_Y = 17/3.

## Nota al integrar (29 de diciembre, integración 63)

- Sección 5 y mapa: M51 no sigue de candidata. `core-m51`, cerrado a la vez, la deja **en reserva** por el Higgs y el protón.
- «No he comparado las interacciones» (sección 10): `core-source` las compara para las tres escrituras de la cuerda de los 612 (R11302, R11303).
