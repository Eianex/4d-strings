**Decisión en 4D que cambia: (1 + 2) × (1 + 3) se queda como una cuenta de maneras de cerrar la cuerda. No es el número de fuerzas de origen de la materia. Lo que sí sirve para construir: en M30, el quark pesado y los dos ligeros son trozos de fuerzas de origen distintas, y eso prohíbe la masa a primer orden de los ligeros de tipo up en cualquier escritura.**

# core-lines: ¿las fuerzas de origen son lo que cuenta la ley?

Línea opus-5.5-high (Opus 5.6), 29 de diciembre de 2026. IDs R11340 a R11350, solo propuestas. Rama `opus-5.5-high/core-lines`. Un autor, sin revisar, nivel árbol, con supersimetría salvo donde se dice. Programa: [core_lines.py](../scripts/core_lines.py), menos de un minuto; salida en [core_lines.txt](../data/core_lines.txt). Parte de `core-441` y `core-source`.

## 1. En una página

**La sospecha.** La ley divide 24 entre las maneras de cerrar la cuerda: 1 + 2 = 3 con una operación de orden 2, y 1 + 3 = 4 con una de orden 3. Por otro lado aparecieron dos cuatros en la materia. ¿Es el mismo cuatro?

**Respuesta: no.** Por pasos.

1. **Los dos cuatros de la materia no son el mismo.** El de `core-441` cuenta cuatro opciones de la parte de orden 3. El de `core-source` es 2 × 2: dos de esas cuatro, por dos opciones de la parte de orden 2.
2. **Las madres y los cierres son dos listas independientes.** Cada madre tiene sus propias cuatro maneras de cerrar. Es una tabla de 4 filas por 4 columnas, no una lista de 4 leída dos veces.
3. **El número de filas depende del toro; el de columnas, no.** Con el mismo tercio de vuelta y otro toro, hay una sola madre sin girar, y las columnas siguen siendo cuatro.
4. **En el paso 2 las cuentas no casan.** Son tres cierres y dos madres. El tercer punto existe, pero no es una cuerda.
5. **En el orden 2 × 3** son 3 × 4 = 12 cierres y 2 × 4 = 8 madres.

| | Maneras de cerrar | Madres |
|---|---|---|
| Orden 2 | 1 + 2 = 3 | 2 |
| Orden 3, toro E6 | 1 + 3 = 4 | 4 |
| Orden 3, toro SU(3)³ | 1 + 3 = 4 | 1 sin giro |
| Orden 2 × 3, toro E6 | 3 × 4 = 12 | 2 × 4 = 8 |

**Lo que sí sale.** Una masa a primer orden necesita que Q, u y Higgs salgan de una misma madre. En M30 solo un Q lo cumple con un u: el pesado. Los dos ligeros salen de otra madre, que no tiene ningún u ni ningún Higgs de los up.

| Enunciado | Tipo | Confianza |
|---|---|---|
| Supercuerda a la derecha, giro, red izquierda y desplazamiento de cada cuerda | IMPUESTO | – |
| Las fuerzas de origen de `core-source` son 2 × 2 de las ocho madres | DEDUCIDO | *numérico, lista completa* |
| No hay correspondencia natural entre madres y cierres | DEDUCIDO | *simbólico* |
| El 4 de las madres pide el toro E6 | DEDUCIDO | *simbólico; numérico en dos toros* |
| Orden 2: dos madres y un tercer punto que no es una cuerda | DEDUCIDO | *simbólico* |
| En M30 ningún Q ligero tiene masa up a primer orden, en ninguna escritura | DEDUCIDO para M30 y su lectura | *numérico, lista completa* |
| Una familia pesada y dos ligeras | OBSERVADO | medido |
| Que siempre pase así | **falso** | la cuerda de exp(2πiY): todos los Q pesan |

**Contraejemplo a la sospecha:** la cuerda con el toro SU(3)³.

**Lo primero que falla:** el paso 2, ya en la primera cuenta: 3 contra 2.

## 2. ¿Los mismos cuatro?

Una madre se elige con dos datos independientes: una línea de la parte de orden 3 (hay cuatro) y una de la parte de orden 2 (hay dos). En la cuerda de exp(2πiY), con sus 692 campos:

| Línea de orden 3 | Línea de orden 2 | Madre | Campos que son trozos suyos | Términos de tres campos | Nombre en `core-source` |
|---|---|---|---|---|---|
| 1 | primera | E8 × E8 × E6 | 234 | 720 | A |
| 1 | segunda | E8 × E8 × E6 | 242 | 720 | B |
| 2 | segunda | E8 × E8 × E6 | 242 | 720 | C |
| 2 | primera | E8 × E8 × E6 | 234 | 720 | D |
| 3 y 4 | primera | E6³ × SU(3)² | 0 | 0 | – |
| 3 y 4 | segunda | E6³ × SU(3)² | 80, los mismos | 0 | – |

- A y B comparten 90 campos: los que no distinguen la parte de orden 2. C y D, otros 90.
- B y C comparten 80: los que no distinguen la parte de orden 3.
- Las líneas 3 y 4 no añaden ningún campo. **De las cuatro líneas de orden 3, solo dos llevan materia de orden 3.**
- **Hacen falta las cuatro.** Sin A o sin D, las otras siete dejan fuera 144 campos; sin B o sin C, 72. Eso cierra la duda de `core-source`, entre estas ocho madres.

Donde está cada campo de la lectura con quarks lo da la tabla de `core-source`, sección 5: «A y B» es la línea 1; «C y D», la línea 2; «B y C», sin etiqueta de orden 3.

## 3. Orden 3: por qué no hay correspondencia

**Las etiquetas.** Cada estado izquierdo lleva tres números módulo 3:

- y = la clase, es decir, cuántas veces se ha aplicado el giro al cerrar;
- x = la fase que le da el giro;
- z = la carga de E6 módulo 3.

Una partícula cargada sin masa cumple x·y + z² = 0. De las 13 líneas que hay en esas 27 etiquetas, cuatro lo cumplen. Es la cuenta de una cónica: p + 1 puntos.

**Sí hay un parecido de forma.** Elijo una madre. Entonces:

- una línea tiene y = 0: la materia sin girar;
- las otras tres tienen y distinto de 0, una por cada z = 0, 1, 2.

Es otro 1 + 3. Los cierres también son 1 + 3: giro solo en el tiempo, o giro en el espacio con 0, 1 o 2 en el tiempo.

**Por qué no es el mismo.**

1. Cambiar el orden en que se lee el toro de la hoja baraja los cuatro cierres entre sí. No toca ninguna madre: cada madre es una cuerda consistente por sí sola.
2. Cambiar los nombres de las 27 etiquetas baraja las cuatro madres entre sí, de las 24 maneras posibles. No toca ningún cierre. *Comprobado; el lado derecho admite esos cambios (R11003).*
3. Una correspondencia natural tendría que respetar 1. Los cuatro cierres irían entonces a la misma madre. Contradicción. ∎

**Dicho en física.** Para contar los campos de una madre hay que sumar sus cuatro cierres. Los cierres no son cuatro sitios donde vive la materia: son los cuatro sumandos del filtro que decide qué materia queda. En un sector girado, cada campo que sobrevive recibe un tercio de cada uno de sus tres cierres, venga de la madre que venga.

**Qué hipótesis dan el 4.**

1. *La operación.* Un cociente de orden 3 añade siempre las dos etiquetas x, y. Solo con ellas hay **dos** líneas: la cuerda de partida y la girada. Vale para cualquier primo.
2. *El toro.* La tercera etiqueta, z, la pone la red derecha. En E6 es una sola. Con tres etiquetas salen p + 1 = 4.
3. *Los tres planos.* Si los tres planos giran un tercio, el número de etiquetas que pone la red es impar: cada plano aporta un factor 3 al determinante y lo demás es un cuadrado. Por tanto, si todas las etiquetas son de orden 3, hay 4, 40 o 364 líneas. El 4 es el caso más corto. *Simbólico, a mano.*

**Una cuerda donde no son 4.** E8 × E8 en el toro SU(3)³, con un tercio de vuelta solo a la derecha. Comparo con el toro E6 y las mismas cargas:

| Toro derecho | Líneas | Con madre sin giro | Campos cargados sin masa | En las madres sin giro |
|---|---|---|---|---|
| E6, V = (1, 1, −2, 0⁵; 0)/3 | 4 | **4** | 972 | 243 en cada una |
| E6, V = (1⁶, 0²; 1⁶, 0²)/3 | 4 | **4** | 972 | 486, 486, 0, 0 |
| SU(3)³, V = (1, 1, −2, 0⁵; 0)/3 | 40 | **1** | 1134 | 243 |
| SU(3)³, V = (1⁶, 0²; 1⁶, 0²)/3 | 40 | **1** | 810 | 486 |

De las otras 39 líneas, 27 llevan a madres que siguen giradas en parte (guardan una supersimetría más) y 12 a madres con tanta supersimetría como la cuerda. *Numérico.* Los 972 coinciden con `core-check`.

**Consecuencia.** «Toda la materia es fuerza rota de una madre sin girar» vale en el toro E6. En SU(3)³ no: 891 de 1134 campos quedan fuera.

## 4. Orden 2 y orden 2 × 3

**El paso 2.** SO(16) tiene cuatro tipos de carga: o, v, s, c. Las fuerzas de SO(16) × SO(16) van con oo y ss. Las etiquetas de orden 2 distintas de cero son tres:

| Se añade | Energía | Sale |
|---|---|---|
| os y so | entera | E8 × E8 |
| vv y cc | entera | SO(32) |
| vc y cv | **semientera** | una red impar: no es una cuerda por sí sola |

El tercer punto existe y tiene sentido. Es la teoría antes de sumar los signos de los fermiones de la hoja. Al sumarlos, con tres maneras de cerrar, se obtiene la cuerda. No contiene materia sin masa: su único acompañante a la derecha es el taquión, y a la izquierda empieza en 3/2. *Simbólico; las dos cuerdas con nombre son conocidas.*

**¿Se puede decir «1 + 2 madres»?** Solo cambiando la regla. En el orden 2 habría que contar las tres etiquetas, también la mala. En el orden 3 habría que contar solo las buenas: 4 de 13. **No hay una regla única que dé 3 y 4.** Con la regla de las buenas salen 2 y 4.

**Por qué 2 y no 3.** La red E6 no tiene parte de orden 2 y no aporta la tercera etiqueta. Quedan las dos del cociente, y dos etiquetas dan dos líneas.

**El orden 2 × 3.** En la cuerda de exp(2πiY), 2 × 4 = 8 madres, como en R11245. Los 12 incluirían cuatro teorías de espín semientero. En M50, con el toro en el punto E6, las etiquetas son las mismas y la cuenta también da 8. *M50, simbólico: no he corrido su lista.* Ahí el número de filas depende del tamaño del toro, porque las etiquetas izquierdas salen de la red en ese punto. *Argumento, no calculado.*

## 5. Las masas: qué línea lleva cada campo

Llamo A, B, C, D a las líneas de orden 3 de cada cuerda. «0» es un campo sin etiqueta de orden 3: puede juntarse con cualquiera. Las letras de esta sección no son las de `core-source`.

**M30.** Sus ocho madres son E6³ × SU(3)² (dos), SU(12) × E6 × SO(8) × U(1) (una) y SO(14) × E6 × SU(9) × U(1) (cinco). Entre las cuatro líneas llevan toda la materia. Los campos del lado de las familias, con la paridad guardada:

| Campo | A | B | C | D | 0 |
|---|---|---|---|---|---|
| Q | **2, los ligeros** | – | – | **1, el pesado** | – |
| u | – | 2 | 2 | 2 | – |
| d | – | 5 | 1 | 1 | 2 |
| L | 4 | 4 | 5 | – | – |
| e | 5 | 3 | 2 | 4 | – |
| Higgs up (paridad par) | – | 3 | 3 | 2 | – |
| Higgs down (paridad par) | – | 1 | 5 | 2 | – |

Incluye las parejas de más: por eso hay 6 u, 9 d, 13 L y 14 e, y no tres. No pongo los espejos; están en la salida del programa.

**Qué masas pueden existir a primer orden, en cualquier escritura:**

1. *Tipo up.* Hay 18 parejas de Q y u. En 16, Q y u están en líneas distintas: **nunca**. Las otras dos son el Q pesado con sus dos u de la línea D, y las dos existen.
2. *Tipo down.* De 27 parejas, 20 nunca. En otras 4, el Q ligero sí puede juntarse con un d sin etiqueta, pero en la línea A no hay ningún Higgs down del lado par. Quedan 3, y dos existen. Sin la paridad, los dos Q sí tienen término con dobletes de la línea A.
3. *Leptón.* El tau pesado sale de la línea **C**, no de la D.

**Luego hay una causa, y es parcial.** El quark pesado y los ligeros salen de madres distintas. La madre de los ligeros no contiene ningún u ni ningún Higgs up, ni en un lado de la paridad ni en el otro. Por eso el tipo up tiene un solo quark pesado a primer orden, para cualquier dirección del Higgs. Lo que no sale es por qué los campos se reparten así: eso lo decide el desplazamiento, que es impuesto.

**M51.** Con los dos ceros guardados (229 y 52):

| Q sin espejo a primer orden | Línea | Masa up a primer orden |
|---|---|---|
| uno, número 22 | A | sí, con H 318 y un u sin etiqueta |
| dos con cargas iguales, 210 y 226 | D | no |

También aquí el pesado y los ligeros salen de madres distintas. Pero la causa es otra. En la línea D hay tres u y cuatro Higgs up, así que las líneas permiten esa masa. La prohíben las demás cargas.

**Contraste.** En la cuerda de exp(2πiY) hay tres Q en la línea 1, tres en la 2 y dos sin etiqueta, y los ocho pesan igual.

| | ¿Pesado y ligeros de madres distintas? | ¿Es esa la causa? |
|---|---|---|
| M30 | sí | sí, para el tipo up |
| M51 | sí | no |
| exp(2πiY) | hay dos madres con familias | no hay ligeros |

**Regla útil.** *Un Q pesa a primer orden solo si alguna línea contiene a la vez ese Q, un u y un Higgs up.* Es necesaria, no suficiente. Se lee antes de calcular nada.

**Al encender valores.** Los vacíos guardados S1a, S1b y S1c encienden campos en las cuatro líneas (6, 5, 5 y 3 o 4). La regla deja entonces de prohibir masas con cuatro o más campos. Solo ordena: primero el pesado, después los ligeros.

## 6. Qué gana la ley 26 → 10 → 4

| Paso | Impuesto | Observado | Deducido | Contraejemplo |
|---|---|---|---|---|
| 1. 24 ÷ 1 | cuerda bosónica | – | un cierre, ninguna materia rota | – |
| 2. 24 ÷ (1 + 2) | supercuerda, un signo | electrones | tres cierres; dos madres | 3 no es 2 |
| 3. 24 ÷ [(1 + 2) × (1 + 3)] | giro, toro E6 | quarks distintos de su antimateria | doce cierres; ocho madres | 12 no es 8; con SU(3)³, el factor 1 + 3 sigue y las madres sin giro son una |
| 4. Masas | desplazamiento, lectura | una familia pesada | en M30, los Q ligeros no pueden pesar a primer orden | exp(2πiY): todos pesan |

**Pierde** la lectura «el denominador cuenta fuerzas de origen». **Conserva** lo que ya tenía: el denominador cuenta cierres, y esa cuenta no depende del toro. **Gana** una separación clara: los cierres deciden cuánto espacio cabe (`core-zero`); las madres deciden qué partículas se acoplan.

## 7. Correcciones y límites

- **Hoja de prioridades, parte 37:** «las cuatro fuerzas de origen son el 1 + 3 del denominador» es falso.
- **`core-441`, R11244 y R11245:** las cuentas de 4 y 8 son del toro E6, como dice su enunciado. En otros toros la madre de una línea puede seguir girada.
- **`core-source`, R11306:** «no he probado que cuatro sea el mínimo» queda resuelto entre las ocho madres.
- «Madre sin giro» se reconoce por sus estados derechos sin masa: ocho bosones y ocho fermiones. No he comparado interacciones en el toro SU(3)³.
- Las dos cuerdas del toro SU(3)³ son controles. No propongo ninguna.
- Un solo turno de lectura en M30 y en M51, los guardados. En otra lectura cambia qué campo está en qué línea.
- La paridad de M30 es una entre varias. El resultado del tipo up no la usa.
- El álgebra de cónicas es estándar. No he buscado si esta cuenta de madres está publicada, y no la presento como nueva.
- Ejecutado: `core_lines.py all` y `ruff` sobre ese archivo. Ni pytest ni Lean.

## 8. Registro propuesto

| ID | Título | Estado |
|---|---|---|
| R11340 | The four parents of core-source are 2 x 2: two of the four order-3 lines times both order-2 lines; the other two order-3 lines hold no order-3 matter of the exp(2 pi i Y) string | numerical, complete list |
| R11341 | Among the eight parents of that string no one of the four can be left out: the other seven miss 144, 72, 72 or 144 fields | numerical |
| R11342 | No natural bijection between parents and ways to close: the modular group permutes the ways to close transitively and fixes every parent, the isometries of the labels do the opposite | symbolic |
| R11343 | An order-3 quotient alone gives two zero lines; the third label comes from the right lattice, and only a 3-part of order 27 gives p + 1 = 4 | symbolic |
| R11344 | If the three right planes turn by thirds the right discriminant has odd power of 3, so with elementary labels the number of zero lines is 4, 40, 364, ... | symbolic, by hand |
| R11345 | COUNTEREXAMPLE: the right-only third turn on the SU(3)^3 torus has 40 zero lines and one parent without turn, with the same four ways to close; 243 of 1134 and 486 of 810 charged fields are pieces of its force | numerical |
| R11346 | SO(16) x SO(16): of the three order-2 labels two give E8 x E8 and SO(32); the third gives an odd lattice, the theory before the sum over signs, without massless matter | symbolic |
| R11347 | Order 2 x 3 on the E6 torus: 12 ways to close and 8 parents | symbolic; numerical for exp(2 pi i Y) |
| R11348 | M30: the two light quark doublets lie on one order-3 line that holds no u and no up-type Higgs, the heavy one on another; 16 of the 18 family pairs Q u have no first-order mass in any writing | numerical, stored reading |
| R11349 | M51: the heavy quark doublet and the light pair lie on different lines, but the lines alone would allow the light masses | numerical, stored reading |
| R11350 | CORRECTION: the four parent forces are not the 1 + 3 of the law's denominator | symbolic; follows from R11340, R11342, R11345 |

R11351 a R11359 quedan libres.

**Siguiente paso.** Usar la regla como filtro previo en las cuerdas con tres familias ya guardadas: quedarse con las que tengan un solo Q en una línea con u y Higgs up, y el d y el Higgs down pesados en esa misma línea. No hace falta resolver ningún vacío para saberlo.

**Mapa.** M30: candidato, sin cambio de estado; gana una causa para «un solo quark up pesado». M51: en reserva, sin cambios. Cuerda de exp(2πiY) y M50: laboratorios, sin cambios.

## Nota al integrar (29 de diciembre, integración 64)

La causa del único up pesado de M30 está en `core-heavy` (R11400, R11401). Vale para M30, no para la ley (R11405). El filtro del «siguiente paso» falla si no se fija antes la paridad (R11408).
