**Decisión en 4D que cambia: el tercer paso se puede enunciar como «la operación reparte una fuerza de origen en fuerzas y materia», pero con una enmienda. Una sola fuerza de origen da un tercio de la materia. Para toda hacen falta cuatro, que son cuatro maneras de abrir la misma cuerda. No explica el número de familias ni por qué unas pesan más que otras.**

# core-source: gravedad, fuerzas y materia, ¿de la misma estructura?

Línea opus-5.5-high (Opus 5.6), 29 de diciembre de 2026. IDs R11300 a R11312, solo propuestas. Rama `opus-5.5-high/core-source`. Un autor, sin revisar, nivel árbol, supersimetría sin romper. Programa: [core_source.py](../scripts/core_source.py), menos de un minuto; salida en [core_source.txt](../data/core_source.txt).

## 1. En una página

**La pregunta.** Hay una cuerda con exp(2πiY) en los dos E8 y giro (0, 1, 1, 2)/6. Tiene gravedad, fuerzas y 692 campos de materia. ¿Sale todo de lo mismo?

**Cómo se arma una partícula.** Un estado de cuerda cerrada tiene dos mitades. La izquierda es una de 576 etiquetas: 2 son direcciones del espacio y 574 son fuerza. La derecha dice en qué plano vibra: el quieto o uno de los tres girados.

**Qué hace la operación.** Da a cada mitad una fase, en sextos de vuelta. Solo queda el estado cuyas dos fases se cancelan.

1. Izquierda = espacio, fase 0. Derecha = plano quieto, fase 0. Queda: **gravedad**.
2. Izquierda = fuerza de fase 0. Derecha = plano quieto. Queda: **fuerza**.
3. Izquierda = fuerza de fase 1 o 2. Derecha = plano girado con la fase contraria. Queda: **materia**.

Gravedad, fuerza y materia son la misma tabla leída por fases. La materia de este tipo es un trozo roto de la fuerza de origen.

**Hasta dónde llega.** Así salen 234 de los 692 campos. Los otros 458 nacen en las clases giradas. La misma cuerda se puede abrir de otras formas, y entonces cambia qué campos son «trozos rotos».

**Lo que he encontrado: hay cuatro aperturas, y entre las cuatro no sobra ningún campo.** Las llamo A, B, C y D. Cada una es una fuerza E8 × E8 entera, y todas contienen las mismas fuerzas finales.

| Fuerza de origen | Campos que son trozos suyos | Compartidos con la siguiente |
|---|---|---|
| A | 234 | 90 |
| B | 242 | 80 |
| C | 242 | 90 |
| D | 234 | – |
| **Suma** | **952** | **260** |

Y 952 − 260 = **692**. Todos.

**Las masas también.** Una masa nace de un término de tres campos: quark, antiquark y Higgs. Hay 2880 términos así. En cada uno, los tres campos son trozos de una misma fuerza de origen: 720 de A, 720 de B, 720 de C y 720 de D. **El término es el que une tres bosones de esa fuerza**, igual que tres gluones se unen entre sí. La masa a primer orden es la fuerza de origen vista desde dentro, y su intensidad es la de esa fuerza.

| Enunciado | Tipo | Confianza |
|---|---|---|
| Supercuerda a la derecha, E8 × E8 × E6, elemento exp(2πiY), giro de orden 6 | IMPUESTO | – |
| Tabla de fases: gravedad y fuerza en fase 0, materia en el resto | DEDUCIDO | *simbólico; conocido* |
| Las tres escrituras conocidas son la misma cuerda, interacciones incluidas | DEDUCIDO | *numérico en los generadores, más argumento a mano* |
| Los 692 campos, cada uno trozo de una fuerza de origen; cuatro cubren todos | DEDUCIDO | *numérico, lista completa* |
| Los 2880 términos son de la fuerza de origen | DEDUCIDO | *numérico; regla general a mano* |
| Quarks, leptones y Higgs con sus cargas | OBSERVADO, leído en la tabla | lectura elegida |
| Seis familias en esa lectura | **no es lo observado** | *numérico* |

**Lo primero que falla.** «Una fuerza se rompe y da toda la materia» es falso: ninguna lo da. Las cargas de dos campos cualesquiera de una misma fuerza de origen tienen producto entero, y aquí hay 137 412 parejas de campos que no.

**Lo segundo.** Todos los quarks Q tienen masa a primer orden, con la misma intensidad. En la naturaleza solo el top la tiene así.

## 2. El sector sin girar, estado a estado

Cada casilla cuenta estados bosónicos. Los fermiones son otros tantos, con las mismas fases.

| Mitad izquierda | Mitad derecha | Antes | Quedan | Qué son en 4D |
|---|---|---|---|---|
| espacio, 2 | plano quieto, 2 | 4 | **4** | gravitón (2), dilatón y axión (2) |
| espacio, 2 | planos girados, 6 | 12 | 0 | se pierden seis fuerzas neutras |
| toro y E6, 78 | plano quieto | 156 | **156** | fuerza oculta E6 |
| toro y E6, 78 | planos girados | 468 | 0 | se pierden, entre ellos los tamaños del toro |
| E8 × E8, 496 | plano quieto | 992 | **184** | fuerzas [SU(6) × SU(3) × SU(2)]² |
| E8 × E8, 496 | planos girados | 2976 | **468** | 234 campos de materia (cada uno, 2 estados) |

Suma: 4608 antes, 812 después. El Higgs está en la última fila, con los quarks: es la parte de la fuerza de origen que apunta a un plano interno.

**Cuadra con lo guardado.** Las fases de la fuerza E8 × E8, de 0 a 5, tienen 92, 72, 90, 80, 90 y 72 direcciones. A la derecha hay dos planos de fase 1 y uno de fase 2: 2 × 72 + 90 = 234. Las 80 de fase 3 no encuentran compañera.

**La gravedad no se reparte.** Su mitad izquierda tiene fase 0 y no deja trozos: no hay materia que sea un pedazo de gravitón. Comparte tabla con las fuerzas, no origen: es otra etiqueta izquierda. *Simbólico.*

## 3. La materia que nace en las clases giradas

**Con la regla de Astra (R2460).** En cada E8 hay 36 corrientes de fase 1/6, y generan todas las demás. Pregunto si cada campo está a una corriente rota del suelo de su clase.

| Clase | Suelo | Estados del suelo | Campos | Fase de la corriente que llega |
|---|---|---|---|---|
| 0 | −1 | 1 | 234 | 1 (144) o 2 (90) |
| 5 | −1/6 | 36 | 72 | 1 |
| 4 | −1/3 | 9 | 234 | 1 (144) o 2 (90) |
| 3 | −1/2 | 4 | 152 | 1 (72) o 3 (80) |

**Sí, los 692.** `core-eight` lo tenía para los 612 netos. La fase se da sin signo: las clases 4 y 5 son la 2 y la 1 vistas al revés.

- Con una sola corriente de fase 1/6 se llega a 432 campos. Los otros 260 necesitan una de fase 2 o 3. Por el cierre de Astra, esas son a su vez composiciones de corrientes de 1/6.
- La frase «suelo + una corriente rota de 1/6» vale entera en la clase 5 y parcialmente en las demás.
- **Lo viejo es la carga; lo nuevo es el suelo.** El suelo es el estado más bajo de una cuerda que cierra después de aplicar la operación. No existe en la cuerda de partida.

## 4. Cuatro fuerzas de origen para una sola cuerda

`core-check` vio que los giros (1, 1, 2)/6, (1, 2, 3)/6 y (1, 4, 5)/12 daban los mismos estados. Dejó sin comparar las interacciones. Aquí cierro ese punto.

**Paso 1, los estados.** Todos los estados forman una red de puntos, con 22 cargas izquierdas y 10 números derechos. He construido una transformación que lleva la red de cada escritura a la de (1, 1, 2)/6. Conserva longitudes, mano y carga supersimétrica. La comprobación es sobre un juego completo de generadores, así que vale a todos los niveles de masa.

**Paso 2, las interacciones.** Falta la pieza que une bosones y fermiones de la hoja, la supercorriente. No está fijada por la red. Argumento a mano:

1. Solo puede estar hecha de 41 estados, todos de la forma «raíz de E6 y un fermión».
2. Las reglas de la supersimetría obligan a que las raíces formen tres combinaciones conmutativas. Son las tres direcciones complejas de un toro que la operación gira (1, 1, 2)/6.
3. Todos los toros así son equivalentes. La razón: en el grupo de Weyl de E6, con 51 840 elementos, los 720 con esos ángulos forman una sola clase. *Comprobado.* Sus levantamientos también son equivalentes, porque el giro no deja nada quieto.
4. La transformación que los iguala solo toca la derecha y es una simetría de la teoría. Por tanto las supercorrientes coinciden. ∎

**Paso 3, contar.** La cuerda tiene además una simetría que cambia los dos SU(3) entre bloques, conjugándolos. Lleva la apertura A a la D y la B a la C. Lo que era «sin girar» pasa a «girado».

**La cadena.** Los 692 campos usan solo nueve estados derechos. Se agrupan en cuatro ternas, y cada terna son los tres planos de una fuerza de origen:

        A: a a (15)     (15) comparte con B
        B: (15) (20) b
        C: (20) (15)' b'
        D: (15)' a' a'

Aquí 15 y 20 son los tamaños bajo SU(6) de los trozos compartidos.

**No todas las fuerzas E8 × E8 posibles sirven.** Hay 16 que contienen las mismas fuerzas finales. Las cargas de los campos caben mejor en cuatro (242, 242, 234, 234), que son estas.

**Consecuencia para el 1/6.** Lo que paga un campo depende de la apertura:

| Coste del campo | 1 | 1/3 | 1/2 | 1/6 |
|---|---|---|---|---|
| Abierta por A | 234 | 234 | 152 | 72 |
| Abierta por B | 242 | 162 | 144 | 144 |

El suelo izquierdo −1/6 y su lista de torres siguen siendo de la cuerda (R11062). **Que un campo concreto pague 1/6 no lo es:** los 72 que lo pagan con A pagan 1 con C. Un sexto de una fuerza de origen es un entero de otra.

*Ya se conocía un caso.* [Kakushadze, Shiu y Tye](https://arxiv.org/abs/hep-th/9704113) describen un modelo E6 de tres familias con dos construcciones, en las que estados girados de una son sin girar en la otra, con el mismo superpotencial. El fenómeno no es nuestro. No he buscado si la cuenta de cuatro para esta cuerda está publicada.

## 5. Quarks, Higgs y masas

**La lectura.** Color y fuerza débil dentro de un bloque cada una, cargas enteras, k_Y = 17/3 y seis familias netas. Es la de menos campos de las guardadas. No hay otra materia con carga conocida.

| Campo | En A y B | Solo B | En B y C | Solo C | En C y D | Solo A | Solo D | Total |
|---|---|---|---|---|---|---|---|---|
| Q | 3 | – | 2 | – | 3 | – | – | 8 |
| u | 3 | – | 2 | – | 3 | – | – | 8 |
| e | 3 | – | 2 | – | 3 | – | – | 8 |
| d | – | – | – | – | – | 12 | 12 | 24 |
| L o Higgs de los down | – | – | – | – | – | 12 | 12 | 24 |
| Higgs de los up | 3 | 6 | – | 6 | 3 | – | – | 18 |

Quedan aparte los espejos: 2 de Q, 2 de u, 2 de e y 18 de d. Los 18 espejos de L son los Higgs de los up. Son 6 = 8 − 2 = 24 − 18.

**Qué términos de masa existen.**

| Término | Clases en la escritura (1, 1, 2)/6 | Fuerza de origen | Suma de costes con A |
|---|---|---|---|
| Q u H | 0, 3, 3 | B | 1 + 1/2 + 1/2 |
| Q u H | 3, 4, 5 | C | 1/2 + 1/3 + 1/6 = 1 |
| Q d H | 0, 0, 0 | A | 1 + 1 + 1 |
| Q d H | 4, 4, 4 | D | 1/3 + 1/3 + 1/3 = 1 |
| L e H | 0, 0, 0 y 4, 4, 4 | A y D | igual que Q d H |

- **1/6 + 1/3 + 1/2 existe** y da masa a quarks de tipo up. Los costes son los de las clases 1, 2 y 3; el programa las nombra 5, 4 y 3.
- **1/6 + 1/6 + 2/3 no existe** en esta cuerda.
- **Los ocho Q tienen masa a primer orden.** Tres reciben la de tipo up de B y la de tipo down de A. Otros tres, de C y D. Los dos restantes, solo la de tipo up.
- El mismo quark toma su masa up de una fuerza de origen y su masa down de otra. *Es de esta lectura.*

**Por qué un término de tres campos es siempre de una fuerza.** Regla general, para giros que solo tocan la derecha y campos sin vibraciones izquierdas:

1. Cada carga izquierda es una flecha de longitud² 2, y las tres suman cero. Entonces forman 120° entre sí. Son las tres flechas de un SU(3), como tres gluones.
2. Cada número derecho tiene longitud² 1 y los tres suman uno de longitud² 3. Si además cada uno lleva una unidad de la carga supersimétrica, son perpendiculares. Son tres planos.
3. Flechas de SU(3) por tres planos distintos es la fórmula del término de fuerza en más dimensiones.

*Simbólico, a mano; comprobado en los 2880 términos y en los 640 de M30.* Vale para la fórmula del término. Que haya una cuerda de origen completa detrás solo lo he probado en la de los 692.

## 6. Los tres pasos con las mismas palabras

1. **Paso 1, D = 26.** Ninguna operación. La mitad izquierda es una de 24 direcciones. Todo es gravedad y fuerza; no hay fermiones.
2. **Paso 2, D = 10, operación de orden 2.** Fases 0 y 1/2. Con E8 × E8 de origen, 496 = 240 + 256: quedan 240 de fuerza y 256 fermiones de materia. Otros 256 nacen girados. Abierta desde SO(32), es al revés: esos otros 256 son los trozos rotos. **Dos fuerzas de origen y 256 + 256 = 512, toda la materia.** Es la cuerda SO(16) × SO(16).
3. **Paso 3, D = 4, operación de orden 2 × 3.** Fases de 0 a 5 sextos. **Cuatro fuerzas de origen y 692 campos, toda la materia.**

**Una frase para los pasos 2 y 3:** *la operación da una fase a cada trozo de la fuerza; los de fase cero siguen siendo fuerza, los demás son materia; y cada campo de materia es un trozo de alguna de las fuerzas de origen de esa cuerda.*

**Dónde no encaja:**

- El paso 1 no reparte nada.
- La cuerda del paso 2 con supersimetría, E8 × E8, tampoco: sus fermiones son compañeros de la fuerza, no materia nueva. El reparto se ve en SO(16) × SO(16), sin supersimetría.
- **Dos y cuatro no son una ley.** Son el resultado de dos ejemplos. No sé cuántas tendrá otra cuerda.
- La frase no usa que queden dos direcciones de espacio. No deduce D = 4.

## 7. Qué se conoce y qué falta

| Idea | Fuente abierta |
|---|---|
| Romper una fuerza con una operación y quedarse con los trozos: ruptura por orbifold | estándar; la usan todas las siguientes |
| La masa del top como fuerza de origen, con intensidad igual a la de la fuerza | [Buchmüller, Hamaguchi, Lebedev y Ratz](https://arxiv.org/abs/hep-ph/0511035): término sin girar, «strength given by the gauge coupling»; [Hosteins, Kappl, Ratz y Schmidt-Hoberg](https://arxiv.org/abs/0905.3323): el Higgs como componente interna de la fuerza |
| Estados girados que son sin girar en otra construcción | [Kakushadze, Shiu y Tye](https://arxiv.org/abs/hep-th/9704113) |
| Giros a un solo lado escritos como redes de estados | [Beye](https://arxiv.org/abs/1410.4797) |
| SO(16) × SO(16) conectada con SO(32) | [Blum y Dienes](https://arxiv.org/abs/hep-th/9707148) |

**Lo que no explica el reparto:**

- El número de familias. Aquí seis, y el tres no aparece.
- Por qué unas familias pesan más. A primer orden todas pesan igual.
- Qué Higgs queda ligero, y por qué hay uno.
- Por qué la operación es esta y por qué el giro es de orden 6.
- Los espejos: 2 de Q, 2 de u, 2 de e, 18 de d.

**Correcciones.**

- **`core-check`, sección 4:** «no he comparado las interacciones». Ya está: coinciden, con el argumento de la sección 4.
- **`core-eight`, R11230:** es cierto, también para los 692. Pero qué campo paga 1, 1/3, 1/2 o 1/6 depende de la apertura. No es una etiqueta del campo. La misma cautela toca a R11231 en M30 y M51.
- **Encargo:** «la fracción de materia que es trozo de la fuerza» no es un número de la cuerda. Vale 234, 242 o 90 de 692 según la escritura, y 692 contando todas.

**Límites.**

- Nivel árbol y punto E6 del toro. El giro solo a la derecha obliga a ese punto.
- La red se comprueba con decimales y tolerancia de una millonésima. El argumento de la supercorriente es a mano, sin revisar.
- Las aperturas halladas son las de tres escrituras. Puede haber más. La cuenta de cuatro es «bastan cuatro»; no he probado que con tres de otro tipo no baste.
- Los términos comprobados son los de tres campos.
- La lectura de quarks es una de las 16 de nivel 1 con seis familias. En las demás el reparto cambia.
- No he repetido el cruce de corrientes con la derecha que lleva Astra en #130; al escribir esto lo tiene abierto.

**Comprobaciones.** `core_source.py all` y `ruff` sobre ese archivo. Ni pytest ni Lean.

## 8. Registro propuesto

| ID | Título | Estado |
|---|---|---|
| R11300 | Untwisted class of the exp(2 pi i Y) string: of 4608 massless bosonic states of the parent 812 survive: 4 of gravity, 340 of forces, 468 of matter (234 fields); the 80 currents of phase 1/2 have no right partner | symbolic |
| R11301 | All 692 massless fields lie one broken charged current above the floor of their class; a current of phase 1/6 suffices for 432, the other 260 need phase 1/3 or 1/2 | numerical, complete list |
| R11302 | The writings (1,1,2)/6, (1,2,3)/6 and (1,4,5)/12 have isometric lattices of states, with spin and supercharge, checked on generators | numerical |
| R11303 | They are the same string including interactions: the N = 2 supercurrent with that U(1) is unique up to right-moving inner symmetries | symbolic, by hand; uses R11302 and R11304 |
| R11304 | The elements of the Weyl group of E6 with angles (1,1,2)/6 are 720 and form one class | symbolic, complete list |
| R11305 | The exchange of the two SU(3) with conjugation is a symmetry of the string that maps the untwisted class to the class of the third turns | numerical |
| R11306 | Four parents E8 x E8, with 234, 242, 242 and 234 untwisted fields and overlaps 90, 80, 90, contain all 692 fields; no single parent does | numerical, complete list |
| R11307 | Each of the 2880 cubic terms lies in the untwisted class of one of the four parents, 720 in each | numerical, complete list |
| R11308 | For right-only turns written as shifts, the left charges of a cubic term without left oscillators are the roots of an SU(3) and its right charges are orthonormal | symbolic, by hand; checked on 2880 + 640 terms |
| R11309 | The quantum 1, 1/2, 1/3 or 1/6 that a field pays depends on the parent: the 72 fields that pay 1/6 in one pay 1 in another | numerical |
| R11310 | In the six-family reading at level one with fewest fields all 8 quark doublets have a first-order mass term: up terms from parents B and C, down terms from A and D | numerical, one reading |
| R11311 | SO(16) x SO(16): the 256 + 256 matter fermions are the broken pieces of E8 x E8 and of SO(32) | symbolic; the two parents are literature |
| R11312 | CORRECTION of scope: 'which matter is a broken piece of the parent force' and R11230 depend on the writing | numerical |

R11313 a R11319 quedan libres.

**Siguiente paso.** La misma cuenta en una cuerda con tres familias, M30 o M51: ¿cuántas fuerzas de origen hacen falta, y el quark pesado y los ligeros son trozos de fuerzas distintas? Si el pesado comparte fuerza de origen con el Higgs ligero y los otros no, el reparto diría algo sobre las masas.

**Mapa.** Cuerda de exp(2πiY) en los dos E8: sigue en reserva, como laboratorio. Los demás modelos no cambian.
