**Decisión en 4D que cambia: la condición impuesta «toda clase girada empieza en cero» ya se puede decir con partículas: *la operación deja las menos fuerzas posibles*. Está demostrado para el signo y para el signo con el tercio. Pero no sirve como ley de nuestro universo: no elige la dimensión, no tiene una causa física en el paso 3 y las cuerdas con quarks e hipercarga buenos (M30, M51, exp(2πiY)) no pueden cumplirla.**

# core-least: ¿lo mismo es empezar en cero que quedarse con las menos fuerzas?

Línea opus-5.5-high (Opus 5.6), 29 de diciembre de 2026. IDs R11420 a R11433, solo propuestas. Rama `opus-5.5-high/core-least`. Un autor, sin revisar, a nivel árbol. Programa: [core_least.py](../scripts/core_least.py), unos quince minutos (casi todo en `lattice`); salida en [core_least.txt](../data/core_least.txt). Parte de `core-share` (R11380 a R11393) y de la cota de Astra (R2462, R2463).

## 1. En una página

**La pregunta.** El lado izquierdo de la cuerda lleva las cargas y las fuerzas. Cuando se le aplica una operación, unas fuerzas sobreviven y otras no. Aparecen además cuerdas cerradas giradas, y cada clase empieza a una cierta energía. ¿Tiene que ver una cosa con la otra?

**Sí, con una suma exacta.** Cada estado izquierdo que empieza bajo cero añade fuerzas. Ninguno las quita.

1. **Sin operación.** Las fuerzas quedan fijadas por la dimensión. La cuerda bosónica en D = 26 tiene **0**: todo es espacio.
2. **Con el signo, en D = 10:** fuerzas = **240 + 8 × n**. Aquí n es el número de estados que empiezan en −1/2.
3. **Con el signo y el tercio, en D = 4:** fuerzas = **84 + 6 × (estados en −1/6) + 24 × (estados en −2/6) + 54 × (estados en −3/6) + …** Las otras clases giradas suman también, siempre en positivo.

*En el paso 3 cuento los estados de la clase doble en cada uno de los 27 puntos fijos. Los coeficientes son 6 × 1, 6 × 4, 6 × 9: seis veces un cuadrado. Vale hasta −4/6.*

**Entonces las tres frases son la misma:** nada girado empieza bajo cero; la operación deja las menos fuerzas posibles; en el balance no sobra nada (cero «ceros»).

**De dónde salen el 0, el 240 y el 84.** Hay 504 estados izquierdos en el nivel de las fuerzas: 496 de E8 × E8 y 8 del espacio. La *traza* de una operación es la suma de las fases que da a esos estados. Con nada bajo cero vale −8 para el signo, 9 para el tercio y 1 para los dos juntos.

1. Paso 1: 24 estados, menos 24 del espacio: 0.
2. Paso 2: (504 − 8) ÷ 2 = 248. Menos 8 del espacio: 240.
3. Paso 3: (504 − 8 + 2 × 9 + 2 × 1) ÷ 6 = 86. Menos 2 del espacio: 84.

**En el paso 2 la condición sí tiene sentido físico.** Allí un estado izquierdo en −1/2 se junta con uno derecho en −1/2 y forma un *taquión*: la cuerda es inestable. Las siete cuerdas heteróticas conocidas de D = 10 con el signo lo cumplen:

| Cuerda | Taquiones n | Fuerzas = 240 + 8 n |
|---|---|---|
| **SO(16) × SO(16)** | **0** | **240** |
| E8 a nivel 2 | 1 | 248 |
| U(16) | 2 | 256 |
| (E7 × SU(2))² | 4 | 272 |
| SO(24) × SO(8) | 8 | 304 |
| SO(16) × E8 | 16 | 368 |
| SO(32) | 32 | 496 |

**Lo primero que falla está en el paso 3.** Allí los estados bajo cero de la clase doble y de la del tercio no son taquiones: el lado derecho no baja de cero con ellos. Tener más de 84 fuerzas no hace inestable la cuerda. El sentido físico del paso 2 no pasa al 3.

**Y lo segundo: la frase no elige la dimensión.** Sirve para comparar cuerdas con la misma D, la misma operación y las mismas líneas de Wilson. Entre dimensiones distintas no: al enrollar una dirección se pueden romper más fuerzas, y 240 deja de ser el mínimo.

| Enunciado | Tipo | Confianza |
|---|---|---|
| Supercuerda a la derecha; el signo; el tercio en los tres planos | IMPUESTO | – |
| La operación deja las menos fuerzas posibles | **IMPUESTO**; equivale a «empezar en cero» | – |
| Un estado izquierdo bajo cero solo puede añadir fuerzas (pasos 2 y 3) | **DEDUCIDO** | ***simbólico***, y 705 + 64 clases sin un fallo |
| Paso 2: menos fuerzas = sin taquión | DEDUCIDO | *simbólico*; siete cuerdas conocidas |
| Giro solo a la derecha (M30, M51, exp(2πiY)): el mínimo de la suma es 18 y el rango pide 22, así que algo baja de cero siempre | DEDUCIDO | *numérico, tres decimales* |
| Nuestro mundo tiene al menos 12 fuerzas | OBSERVADO | medido |
| D = 4 | OBSERVADO; esta condición no lo da | – |

**Contraejemplo a «menos fuerzas da la dimensión»:** con el tercio repetido (orden 9), D = 4 y 56 fuerzas, menos que 84.

## 2. La demostración

**Lo que se necesita.** La operación tiene orden 1, 2, 3 o 2 × 3. Los recuentos izquierdos se transforman entre sí solo con fases (la hipótesis de Astra). El vacío sin girar es único. Hay s = D − 2 direcciones de espacio, con s mayor que cero.

**El argumento.**

1. El recuento con la operación insertada empieza así: F = 1/q + T + … El número T es la traza.
2. F tiene peso −s/2. Lo multiplico por una función H conocida, de peso 2 + s/2, sin polos. H vale 1 donde la cuerda no está girada y 0 en las demás puntas. Es una *serie de Eisenstein*.
3. El producto tiene peso 2. En una función así, los términos constantes de todas las puntas suman cero.
4. En la punta sin girar el término constante es T más el primer coeficiente de H. En las demás, H empieza en cero: los estados a energía cero o mayor no aportan nada. **Solo aportan los que están bajo cero.**
5. Queda T = (número fijo) + (suma sobre los estados bajo cero). ∎

**Los ceros no aparecen por separado.** F no tiene polos en el interior, tenga los ceros que tenga. La relación con el balance de `core-share` va por las profundidades: ceros = (suma de profundidades por maneras) − s × (maneras)/24.

**Las funciones y lo que suma cada estado.**

| Operación | H | T sin nada bajo cero | Cada estado bajo cero suma a T |
|---|---|---|---|
| ninguna, s = 24 | E₁₄ | 24 | – |
| signo, s = 8 | (64 E₆(2τ) − E₆(τ)) ÷ 63 | −8 | +16 |
| tercio, s = 2 | A = η(τ)⁹ ÷ η(3τ)³ | 9 | +81 en −1/3; +243 en −2/3 |
| los dos, s = 2 | (A(τ) + 8 A(2τ)) ÷ 9 | 1 | ver abajo |

**Los dos juntos.** Cada estado de la clase doble suma 18, 72, 162… Los de la clase del tercio suman +9 o −9 según su signo. Los de la clase del signo, también con dos signos. Una traza puede bajar. **El número de fuerzas no**, porque junta las cuatro trazas:

| Estado bajo cero | Fuerzas que añade |
|---|---|
| clase doble, en −1/6, −2/6, −3/6, −4/6, −5/6 | 6, 24, 54, 96, 144 |
| clase del tercio, en −1/3, signo + o − | 30 o 24 |
| clase del tercio, en −2/3, signo + o − | 66 o 96 |
| clase del signo, en −1/2, sin fase del tercio o con ella | 2 o 3 |

Todos son positivos. Por eso el mínimo, 84, se alcanza cuando no hay ninguno, y solo entonces.

*Hipótesis que no hacen falta:* que las cargas formen una red, que la cuerda no tenga taquión, o que el lado izquierdo gire como el derecho en los E8.

**Para cualquier red de cargas.** Si el lado izquierdo final es una red L de rango 24 − s, el mismo argumento vale con la serie de Eisenstein de su representación de Weil, para operaciones de cualquier orden. Los coeficientes de esa serie deberían ser todos del mismo signo, porque son productos de densidades locales. *Argumento conocido; no he abierto la fuente original.* En las cuerdas de abajo he calculado todos los coeficientes que intervienen y ninguno tiene el signo contrario.

## 3. La prueba en las listas guardadas

| Lista | Qué se comprueba | Resultado |
|---|---|---|
| 705 clases de `core-m50` (186 + 519) | fuerzas = 84 + suma, estado a estado | **705 de 705** |
| 64 parejas de orden 2 × 3 de `core-share`, con cualquier signo | lo mismo, con 46 que tienen estados en la clase del signo | **64 de 64** |
| Las 705 como una línea de Wilson | mínimo ⟺ nada bajo cero | 705 de 705 |
| 112 cuerdas de dos líneas con tres familias | fuerzas = (fuerzas de la cuerda sin tercio + 12) ÷ 3 | **112 de 112** |
| Siete cuerdas de D = 10 | 240 + 8 n | 7 de 7 |

Ejemplos: 114 = 84 + 6 + 24; 156 = 84 + 3 × 6 + 54; 240 = 84 + 3 × 30 + 66.

**Con líneas de Wilson** cada punto fijo tiene su propio elemento. La fórmula pasa a ser

        fuerzas = (P + 12) ÷ 3 + media, sobre los 27 puntos, de lo que añaden los estados bajo cero

P son las fuerzas que deja el signo con esas líneas, antes del tercio. Sin líneas, P = 240 y sale 252 ÷ 3 = 84. **El mínimo depende de las líneas elegidas.** De las 705 cuerdas de una línea, 53 llegan al suyo, con entre 32 y 62 fuerzas.

## 4. M30, M51 y exp(2πiY): no pueden

Estas cuerdas giran solo a la derecha, (0, 1, 1, 2)/6, en el toro de E6. A la izquierda queda una red de rango 22. La red de cargas de las cuatro tiene la misma aritmética (108 clases de carga), así que comparten el número fijo.

| Cuerda | Fuerzas | = número fijo | + clase sin girar | + clases giradas |
|---|---|---|---|---|
| exp(2πiY) | 170 | 18 | 90 | 62 |
| M30 y M31 | 118 | 18 | 26 | 74 |
| M51 | 92 | 18 | 20 | 54 |

*Numérico: las sumas dan el número de fuerzas con error menor que 0,01.* La clase sin girar aporta porque ahí hay cargas que van con un impulso interno derecho.

**La consecuencia.** El rango es 22, así que hay al menos 22 fuerzas. Pero sin nada bajo cero saldrían 18. **En esta clase de cuerdas siempre hay algún estado izquierdo bajo cero.** No es un defecto de M30 ni de M51. Con las fuerzas conocidas y rango 22 harían falta al menos 22 + 6 + 2 = 30.

*Cuidado:* el argumento dice «algún estado», y podría estar solo en la clase sin girar. En las 441 cuerdas de `core-families` no pasa: todas tienen además una clase girada en −1/2 o más abajo. La de menos fuerzas de las 441 tiene 74 (filas 307 y 336), y su clase doble sí está en −1/6.

**Así que «nada girado bajo cero» y «quarks con k_Y = 5/3» han salido hasta ahora de dos clases de cuerdas distintas.** La primera necesita que el toro gire también a la izquierda.

## 5. ¿Es una sola ley para los tres pasos?

| Paso | ¿Menos fuerzas? | ¿Qué deja abierto? |
|---|---|---|
| 1. D = 26 | sí: 0. Si se enrolla en un toro hay al menos 26 − D | entre toros elige D = 26. Con un interior que no sea un toro, no: hay construcciones sin ninguna fuerza en D menor, como la del Monstruo en D = 2 (*conocido, sin fuente abierta*) |
| 2. D = 10 | sí: 240, el mínimo entre las cuerdas **con el signo** en D = 10 | E8 × E8 y SO(32) tienen 496, sin taquión y con supersimetría: la operación no actúa a la izquierda. Y en D = 9 hay cuerdas con menos de 240 |
| 3. D = 4 | sí: 84 con signo y tercio, sin líneas | el orden 9 deja 56, también en D = 4 |

**Respuesta.** En los tres pasos la cuerda de la escalera es la de menos fuerzas *de su clase*. La fórmula es la misma y solo cambia el número fijo. Pero la clase (D, operación, líneas) hay que darla antes. **Es una ley común para el contenido, no para 26, 10 y 4.** Lo que da el techo de D sigue siendo la cuenta de energía de `core-share`.

## 6. ¿Hay una razón física para preferir pocas fuerzas?

**En el paso 2, la estabilidad.** Más de 240 fuerzas significa que hay taquión, y la cuerda evoluciona. Pero no se ha visto que evolucione hacia SO(16) × SO(16). Kaidi ([arXiv:2010.10521](https://arxiv.org/abs/2010.10521)) encuentra finales sin taquión para tres de ellas en *otras* dimensiones: E7 × E7 en 6, SU(16) en 8 y E8 en 9.

**En el paso 3, ninguna que haya encontrado.** La energía a un lazo no ayuda. Las clases con 108 fuerzas y un estado en −1/3 tienen *menos* energía que las de 84: −0,0396 M_s⁴ frente a 0 en los puntos fijos, y 0,076 frente a 0,116 en total en el toro E6 (`core-zero`, `core-tension`). Otras con más fuerzas tienen más energía. El signo no sigue al número de fuerzas. Y en D = 10 las cuerdas de 496 fuerzas con supersimetría tienen energía cero, menos que la de 240.

**¿Cabe nuestro universo?** Caben 12 fuerzas: con dos líneas hay cuerdas de 26 con SU(3) × SU(2), y tres familias. Pero si «menos fuerzas» se aplicara también a elegir las líneas, empujaría hacia romper todo. El suelo en esa clase es 16, una por unidad de rango, sin color ni fuerza débil. *Que se alcance no lo he comprobado.* La frase solo es compatible con nuestro mundo si las líneas se dan aparte.

## 7. La ley en tres pasos

| Paso | Impuesto | Observado | Deducido | Contraejemplo |
|---|---|---|---|---|
| 1. 24 ÷ 1 = 24 | cuerda bosónica | – | 0 fuerzas; todo es espacio | interior del Monstruo: 0 fuerzas y D = 2 |
| 2. 24 ÷ (1 + 2) = 8 | supercuerda, signo; menos fuerzas | electrones | 240 fuerzas ⟺ clase girada en cero ⟺ sin taquión | en D = 9 hay menos de 240 |
| 3. 24 ÷ [(1 + 2) × (1 + 3)] = 2 | tercio en todo lo interno; menos fuerzas | hay espacio | 84 fuerzas ⟺ clases giradas en cero ⟺ sin ceros en el balance | M30: 118, sin taquión y con mejor hipercarga |

**Qué gana la ley.** La condición impuesta tiene ya un enunciado que un físico entiende y una demostración. En el paso 2 es la estabilidad. **Qué le falta.** Una causa en el paso 3. Y saber que no es la condición de nuestro universo: las cuerdas más parecidas a él la incumplen por fuerza.

## 8. Correcciones y límites

- **A R11390 y R11391** (`core-share`): dejan de ser solo numéricos en orden 2, 3 y 2 × 3 con giro (1, 1, 1)/3. En los demás giros de orden 4, 6, 8 y 9 siguen siendo listas completas; no he escrito su número fijo.
- **A R11392:** la explicación probable es la de la sección 4. El número fijo cae donde ninguna cuerda llega. Solo lo he comprobado para el giro a la derecha en E6.
- **A R11055 y R11056** (`core-one`): el fallo de su cuenta por estados bajo cero queda explicado y con signo. Allí s = 0, y mi demostración pide s mayor que cero.
- **Al encargo:** «en el paso 2, SO(16) × SO(16) contra E8 × E8 y SO(32)» no es una comparación entre iguales. Las dos últimas no llevan el signo a la izquierda.
- El número fijo 18 y los coeficientes de la sección 4 son sumas truncadas, no fracciones demostradas.
- En D = 10, n para SO(32), SO(24) × SO(8), U(16) y E8 a nivel 2 está contado a mano. Coincide con la familia de 32, 16, 8, 4, 2, 1 taquiones de Kaidi, leída en su sección 2.1.
- La relación entre taquiones y fuerzas en D = 10 puede estar escrita en otra parte. No la he buscado a fondo y no digo que sea nueva.
- «Fuerzas» cuenta bosones de fuerza de origen izquierdo sin masa, U(1) incluidos, a toro genérico en la sección 3 y en el punto E6 en la 4.
- Ejecutado: `core_least.py` completo y `ruff` sobre ese archivo. Ni pytest ni Lean. Ninguna lista nueva.

## 9. Registro propuesto

| ID | Título | Estado |
|---|---|---|
| R11420 | Trace of the operation on the first left level = fixed number + sum over left states below zero, by residues against an Eisenstein series of weight 2 + (D-2)/2; zeros of the block do not enter | symbolic; blocks closing up to phases, D > 2 |
| R11421 | D = 10 with the sign: forces = 240 + 8 n, n = left states at -1/2 = tachyons; holds for the seven known heterotic strings | symbolic; n of four of them by hand |
| R11422 | Order 2 x 3 with the torus turned (1,1,1)/3: forces = 84 + positive terms (6, 24, 54, 96, 144 per state of the double class; 30/24 and 66/96 in the class of the third; 2/3 in the class of the sign) | symbolic with cusp expansions checked numerically; 705 + 64 classes |
| R11423 | Hence, in that class, nothing turned below zero <=> fewest forces (84) <=> no zeros in the balance; replaces R11390 | symbolic |
| R11424 | With Wilson lines of order 3: forces = (P + 12)/3 + mean over the fixed points of the added forces, P = forces left by the sign and the lines | symbolic; 705 one-line and 112 two-line strings |
| R11425 | For a left charge lattice the same sum holds with the Eisenstein series of its Weil representation; no coefficient of the wrong sign in the class of M30 | numerical; general sign is a known argument, source not opened |
| R11426 | exp(2 pi i Y) string, M30, M31 and M51 share the fixed number 18: forces 170, 118, 118, 92 = 18 + positive terms | numerical, error below 0.01 |
| R11427 | With the right-only turn (0,1,1,2)/6 at the E6 point some left state is always below zero: the rank asks 22 forces and the fixed number is 18 | numerical premise 18.00, then symbolic; for the discriminant form of these strings |
| R11428 | In step 2 the condition is stability; in step 3 the states below zero in the double class and in the class of the third are not tachyons | symbolic |
| R11429 | Fewest forces does not choose the dimension: it compares strings with the same D, operation and Wilson lines | verdict; counterexamples order 9 (56 forces), D = 9 |
| R11430 | One-loop energy does not favour the fewest forces: some classes with 108 forces lie below those with 84 | numerical, values of R11289 and R11326 |
| R11431 | The three-family strings with two lines keep 26 to 34 forces, the minimum for their lines; lines themselves are not chosen by the condition | numerical, stored list |

R11432 a R11439 quedan libres.

**Mapa.** M50: **laboratorio**, sin cambio. M30, M51: sin cambio de estado; no pueden cumplir «nada bajo cero».

**Siguiente paso.** Calcular el número fijo de cada giro derecho de la lista de `core-complete` (con y sin toro girado a la izquierda) y compararlo con el rango. Es una cuenta de minutos por giro y dice, sin hacer listas, en qué clases de cuerdas puede cumplirse la condición del techo. Si en ninguna con k_Y = 5/3 se puede, hay que soltar «empezar en cero» y buscar la ley en otra parte.

## Nota al integrar (29 de diciembre, integración 64)

- El número 18 de R11426 y R11427 es ya una fracción exacta (`core-rank`, R11461), y vale también para los demás toros mirados con signo y tercio (R11462).
- La causa del paso 3 no es la estabilidad, ni siquiera pedida en todos los puntos (R11470, R11472).

## Nota al integrar (30 de diciembre, integración 66)

- **Corrección (`core-replace`, R11609).** «Las cuerdas más parecidas a nuestro universo la incumplen por fuerza» es falso para la clase del giro solo a la derecha. M30, M43 y M51 la incumplen: se ve en sus niveles. Pero otras de la misma clase la cumplen, tres de ellas con tres familias (R11623).
- Un estado bajo cero añade siempre fuerzas, pero no siempre energía (`core-min`, R11503).
