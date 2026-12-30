**Decisión en 4D que cambia: «un peldaño de 1/6» no entra en la ley como origen de la hipercarga. La coincidencia p² = 5/3 = k_Y es casual. En 77 de las 473 cuerdas con tres familias y k_Y = 5/3 no hay ningún estado en −1/6. Lo que sí queda es una regla exacta que une k_Y con las cargas de los estados izquierdos, y vale igual con peldaño y sin él.**

# core-rung: ¿pide nuestra hipercarga un peldaño de 1/6?

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. CORE-62. IDs R11920 a R11931, solo propuestas. Rama `opus-5.5-high/core-rung`. Un autor, sin revisar, a nivel árbol. Programa: [core_rung.py](../scripts/core_rung.py). Salidas: [core_rung.txt](../data/core_rung.txt) y [core_rung.json](../data/core_rung.json), que guarda también los vectores de hipercarga, que antes no estaban guardados.

## 1. En una página

**De dónde venimos.** En la versión B del tercer paso el giro actúa solo a la derecha. A la izquierda están las cargas. Un estado izquierdo es un vector p, y su energía es p²/2 − 1.

1. Si p² = 2, la energía es 0. Puede dar una partícula sin masa.
2. Si p² = 5/3, la energía es −1/6. Es el **peldaño**.

`core-direct` encontró dos hechos en las listas. Si nada girado baja de cero, k_Y ≥ 7/3. Si se baja un escalón, aparece k_Y = 5/3. La pista era que el peldaño tiene p² = 5/3, el mismo número que k_Y.

**Respuesta: es una casualidad.** Tres razones, de la más corta a la más larga.

1. **El peldaño de 1/6 no hace falta.** «Un escalón» quería decir tres cosas distintas, una por cada clase de cuerda girada. De las 473 cuerdas, 396 bajan a −1/6 en la clase de la operación. Las otras **77 bajan a −1/3 en la clase del tercio** y no tienen ningún estado en −1/6. También tienen k_Y = 5/3.
2. **El peldaño no lleva nuestras cargas de una manera fija.** Unas veces es del todo neutro, otras tiene carga 1/2, otras lleva color. En M58 son seis estados: cuatro neutros y dos de carga 1/2. Ninguno siente el color ni la fuerza débil.
3. **k_Y ≥ 7/3 con Cero pesa poco como indicio.** Solo hay 9 cuerdas con Cero y tres familias. Un escalón más abajo, en las mismas cuatro redes, una de cada siete cuerdas de tres familias llega a 5/3. Con esa proporción, no ver ninguna entre 9 pasaría más o menos una vez de cada cuatro. *Estimación: supone que las dos listas se parecen.*

**Lo que sí es exacto.** Hay nueve reglas de suma, y solo nueve de este tipo. Cada una dice: suma las cargas al cuadrado de los estados izquierdos, con unos pesos fijos, y sale la fuerza de esa carga. La más corta, cuando la clase del tercio no baja de cero, es

        6 × k_Y = 2 A + B − C

donde A, B y C son sumas de hipercarga al cuadrado sobre tres grupos de estados de energía cero (§3). En M58 sale 6 k_Y = 2/3 + 23 − 41/3 = 10, y k_Y = 10/6 = 5/3. En M54 sale 28/3 + 28 − 70/3 = 14, y k_Y = 14/6 = 7/3.

**Qué significa.** La fuerza de la hipercarga no es un número que se añade aparte. La fijan las cargas de los estados de energía cero y de los que quedan debajo. Pero la regla sirve para cualquier k_Y: explica cómo se reparte, **no por qué vale 5/3**.

**Lo primero que falla.** No he podido demostrar que tres familias y k_Y < 2 obliguen a bajar de cero. La ruta pedida se rompe en un paso concreto (§4).

| Enunciado | Tipo | Confianza |
|---|---|---|
| Versión B, un solo desplazamiento, giro (1, 1, 2)/6 | IMPUESTO | – |
| Tres familias, color y débil separados | OBSERVADO | medido |
| k_Y = 5/3 aparece con peldaño y también sin él | **DEDUCIDO** | *lista completa de `core-direct`, energías exactas* |
| Las nueve reglas de suma | **DEDUCIDO** | *ocho a mano; la novena y «no hay más», por código* |
| k_Y ≥ 7/3 si nada girado baja de cero | hecho de las listas | *sin demostración* |
| p² = 5/3 = k_Y | casualidad | contraejemplo: 77 cuerdas |

## 2. Quién está bajo cero

He rehecho las 473 cuerdas de un escalón y las 9 de Cero, con todos sus estados izquierdos de p² ≤ 2.

| Lo más bajo de cada clase: operación, tercio, signo | Cuerdas | Con un solo up pesado | Y con las fracciones encerradas |
|---|---|---|---|
| −1/6, 0, 0 | 126 | 13 | **1: M58** |
| −1/6, 0, −1/3 con momento derecho | 270 | 42 | 6 |
| **0, −1/3, 0** | **63** | 7 | 4 |
| **0, −1/3, −1/3 con momento derecho** | **14** | 8 | 4 |
| Suma | 473 | 70 | 15 |

El escalón de −1/2 en la clase del signo no da ninguna con k_Y = 5/3.

**Qué cargas llevan.** Cuento lecturas de hipercarga, no cuerdas.

| Clase | Lecturas | Solo estados del todo neutros | Sin color ni débil, alguno con hipercarga | Alguno con color o débil |
|---|---|---|---|---|
| −1/6 | 418 | 8 | 219 | 191 |
| −1/3 en el tercio | 90 | 19 | 27 | 44 |

**Las cuerdas con nombre:**

| | k_Y | Bajo cero en las clases giradas (la mitad, sin las antipartículas) |
|---|---|---|
| M54 | 7/3 | nada |
| **M58** | 5/3 | clase de la operación, −1/6: 4 neutros y 2 de hipercarga 1/2 |
| M43 | 5/3 | operación: 11 en −1/6, 1 en −1/3, 1 en −1/2; tercio: 5 en −1/3; signo: 4 en −1/3 en las dos orientaciones |
| **M56** | 5/3 | operación: 12 en −1/6, 1 en −1/3; tercio: 3 en −1/3; signo: 10 en −1/3 en las dos orientaciones |

**Dato nuevo sobre M56.** Es también una cuerda de **un solo desplazamiento**. Su red izquierda viene de una de Niemeier con número de Coxeter 8. Baja dos escalones en la clase de la operación y uno en la del tercio, así que n = 3. En `core-direct` ponía «no calculado».

**¿Tiene p algo que ver con Y?** En los estados neutros, no: p · Y = 0. En los de hipercarga 1/2, la parte de p a lo largo de Y mide 2 × (1/2)² ÷ (5/3) = 3/10. El resto, 5/3 − 3/10 = 41/30, está en direcciones ocultas.

## 3. Las reglas de suma

**De dónde salen.**

1. La red izquierda L es una red de Niemeier N a la que se quita un A2. En N, con número de Coxeter h, la suma de (r · v)² sobre todas las raíces es 2 h v², para cualquier dirección v.
2. Una raíz de N es un vector de L con p² = 2, o uno con p² = 4/3 acompañado de un trozo del A2. De esos trozos hay 3.
3. La misma cuerda se puede escribir a partir de **ocho** redes izquierdas L distintas. Cada una da su regla. *A mano.*
4. Hay una novena que no viene de ninguna de las ocho. Es la única que ve los estados de −1/6.
5. Buscando todas las funciones que pueden emparejarse con el lado izquierdo salen exactamente 9. Hay 15 condiciones posibles y 6 están prohibidas: 9 + 6 = 15. *Por código.*

**La regla de la clase del tercio, a mano.** Junto cuatro de las ocho. Llamo fase a lo que la operación multiplica al estado, en vueltas.

- **A** = suma de Y² sobre los estados sin girar, p² = 2, de fase 1/2.
- **B** = lo mismo en la clase del tercio y su inversa, p² = 2, con la fase que pide la energía cero.
- **C** = lo mismo sin girar, p² = 2, con las otras fases distintas de cero.
- **T** = cuántos estados de la clase del tercio y su inversa tienen p² = 4/3. **E** = la suma de su Y².

        (6 + T) × k_Y = 2 A + B − C + 6 E

El 6 sale de los números de Coxeter. Si h₀ es el de la primera red y h₁, h₂, h₃ los de las otras tres, entonces h₁ + h₂ + h₃ − h₀ = 6 + T. Cada estado de p² = 4/3 aparece en dos de las cuatro redes; por eso no queda nada más.

**La novena, la del peldaño.** Para cada estado izquierdo miro su clase y su fase. El par (clase, fase) puede ser cero, de orden 2, de orden 3 o de orden 6.

| Estado | Peso |
|---|---|
| p² = 2, orden 1 (las fuerzas) | +2 |
| p² = 2, orden 2 | −2 |
| p² = 2, orden 3 | −1 |
| p² = 2, orden 6 | +1 |
| **p² = 5/3 (el peldaño)** | **+6** |
| p² = 4/3 | 0 |

Los estados más bajos, p² = 1 y 2/3, también tienen peso; está en el programa (`weight`). No aparecen en las 473.

En las cuerdas con un escalón o ninguno, si N es el número de estados en −1/6, contando antipartículas:

        N × k_Y ÷ 2 = suma sin masa con esos pesos + 6 × (suma de Y² de los peldaños)

En M58: N = 12 y 12 × (5/3) ÷ 2 = 10. A la derecha, 4 + 6 = 10.

**Lo curioso de Cero.** Si N = 0, la suma con pesos es cero para *toda* carga: hipercarga, débil, color y ocultas. Pero ahí k_Y desaparece de la cuenta. **La novena regla no prohíbe k_Y = 5/3 con Cero.** Tampoco las otras ocho.

*Comprobado en 561 lecturas de 482 cuerdas, y en M43 y M56. El mayor error relativo de las nueve reglas es 10⁻¹⁵. Que la suma de pesos sea 12 N lo he visto en esas 561 lecturas; no lo he demostrado.*

## 4. La demostración que se buscaba

**La ruta pedida.** Una partícula con ciertas cargas necesita una longitud mínima. Si la red de cargas tiene que contenerlas todas, quizá algún estado girado quede con p² < 2.

| Partícula | Color + débil + 2 Y² ÷ k_Y | con 5/3 | con 7/3 |
|---|---|---|---|
| Q | 2/3 + 1/2 + (1/18) ÷ k_Y | 6/5 | 25/21 |
| u | 2/3 + (8/9) ÷ k_Y | 6/5 | 22/21 |
| d | 2/3 + (2/9) ÷ k_Y | 4/5 | 16/21 |
| L, H | 1/2 + (1/2) ÷ k_Y | 4/5 | 5/7 |
| e | 2 ÷ k_Y | 6/5 | 6/7 |
| carga 1/2 suelta | (1/2) ÷ k_Y | 3/10 | 3/14 |

**Paso a paso:**

1. *Vale.* Cada partícula sin masa tiene p² = 2 y su parte visible es la de la tabla.
2. *Vale.* Junto un trozo de color (2/3), uno débil (1/2) y la hipercarga. Con k_Y = 5/3 esa suma X mide 7/6 + 5/6 = 2. Si todas las cargas fueran enteras, X sería una fuerza más y uniría color y débil en SU(5). Así que tiene que haber estados de carga fraccionaria. En las 473 cuerdas hay al menos 32.
3. *Vale.* La clase de la operación contiene estados con muchas cargas, porque la red de cargas es completa.
4. **No vale.** De ahí no sale un estado con p² < 2. La parte visible es corta, pero la oculta puede ser larga. La parte oculta vive en 18 direcciones, y nada en k_Y la acorta. Cero solo pide que mida lo bastante: 2 − 6/5 = 4/5 para Q, o 2 − 3/10 = 17/10 para la carga 1/2.
5. *Las nueve reglas tampoco lo arreglan.* Son igualdades con signos más y menos. El número de familias es una diferencia entre partículas y antipartículas, y en ellas entra Y², que no distingue unas de otras.

**Qué haría falta.** Una condición que use a la vez el número neto de familias y la distancia de V a toda la red. No la tengo. No recomiendo buscarla: k_Y ≥ 7/3 con Cero es compatible con el azar.

| Red | Con Cero y tres familias | Con un escalón: tres familias, k_Y ≤ 6 | De ellas, k_Y = 5/3 |
|---|---|---|---|
| E6⁴ | 3 | 129 | 26 a 29 |
| D8³ | 3 | 126 | 17 |
| A11D7E6, de A11 | 1 | 586 | 93 a 101 |
| A11D7E6, de E6 | 2 | 279 | 9 |
| Suma | **9, ninguna con 5/3** | 1120 | 145 a 156, un 13 o 14 % |

*Los dos números de una casilla son esta búsqueda, que cortó algunas ramas, y la de `core-direct`.* Con la proporción de cada red, ninguna de 9 tiene probabilidad (0,78)³ × (0,87)³ × 0,83 × (0,97)² ≈ 0,23.

## 5. M53, el contraejemplo

M53 es de la versión A: cumple Cero, tiene k_Y = 5/3 y tres familias. **Basta para tumbar «nuestra hipercarga pide un peldaño» como frase general.** Lo que una demostración para la versión B podría usar y M53 no tiene:

1. **El lado izquierdo no gira.** En M53 gira también a la izquierda. Los estados girados pagan energía de posición, y el listón deja de ser p² = 2.
2. **Las 22 direcciones izquierdas son todas de cargas.** Las nueve reglas usan eso. En M53 no valen tal cual.
3. **Supersimetría a la derecha.** M53 no la tiene.

Las cargas 1/2 sueltas de M53 **no** son la diferencia: también hay cuerdas de la versión B, con k_Y = 5/3, que las tienen.

## 6. Qué es el 1/6 en la versión B

Tres frases, por orden.

1. **Es el tamaño del escalón.** En la clase de la operación las energías izquierdas van de 1/6 en 1/6, porque la operación tiene orden 6. En la del tercio van de 1/3 en 1/3. En la del signo, de 1/2 en 1/2.
2. **El estado de −1/6 no es una partícula.** El lado derecho conserva supersimetría y no baja de cero. Una partícula necesita la misma energía a los dos lados. No hay con quién emparejarlo.
3. **Lo que lo sube es una vibración izquierda entera.** El lado izquierdo no gira, así que sus vibraciones cuestan 1, no 1/6. Queda en −1/6 + 1 = 5/6. A la derecha se llega a 5/6 con cinco vibraciones de 1/6. Es la primera partícula con esas mismas cargas: masa 2 × √(5/6) = **1,83 M_s**. Está fuera de cualquier experimento. No es ninguna de las nuestras.

**No confundir con el 1/6 de M52** (`core-sixth`). Allí el 1/6 es la energía de una vibración *derecha* que hace una partícula sin masa. Aquí es la distancia entre dos longitudes de carga, a la *izquierda*.

## 7. Impuesto, observado, deducido, contraejemplo

| Paso | Impuesto | Observado | Deducido | Contraejemplo |
|---|---|---|---|---|
| 1. 24 ÷ 1 | cuerda bosónica | – | D = 26 | – |
| 2. 24 ÷ (1 + 2) | supercuerda a la derecha | electrones | D = 10 | – |
| 3. versión B | una operación, giro (1, 1, 2)/6 solo a la derecha | espacio, materia de una mano | D = 4 | – |
| «Un 1/6 da la hipercarga» | – | k_Y cerca de 5/3 | **falso** | 77 cuerdas sin −1/6; M53 en la versión A |
| k_Y y las cargas | un desplazamiento | – | (6 + T) k_Y = 2A + B − C + 6E | ninguno en 561 lecturas |
| Cero pide k_Y ≥ 7/3 | Cero | tres familias | no demostrado | ninguno hallado en las listas |

**Qué añade a la ley 26 → 10 → 4.** Quita una frase que no le pertenece. El 1/6 del tercer paso y el valor de la hipercarga son dos cosas distintas. Lo común es más modesto: las cargas y sus fuerzas salen de la misma red izquierda, y las nueve reglas dicen cómo.

## 8. Correcciones y límites

- **A la pista del encargo y a la parte 65 de la guía.** «Ceder un peldaño, −1/6 a la izquierda, da 473 cuerdas» no es exacto. 396 bajan a −1/6 y 77 a −1/3 en otra clase.
- **A `core-direct` §6.** El n de M56 es 3.
- **A la palabra «ley» para k_Y ≥ 7/3.** Es un hecho de 9 cuerdas. R11665 sigue siendo cierto tal como está escrito.
- Las profundidades dependen de la forma de escribir la cuerda (`core-invariant`). Las nueve reglas, juntas, no: valen en todas.
- La novena regla es una elección. Sumándole las otras ocho salen formas igual de buenas.
- Un solo desplazamiento, giro (1, 1, 2)/6. No cubre el giro (1, 2, 3)/6 ni líneas de Wilson de verdad.
- No he mirado si estas reglas están publicadas. No digo que sean nuevas.
- Nivel árbol. Las 473 cuerdas y las 9 son las listas de `core-direct`; no he buscado otras.
- Ejecutado: todas las órdenes de `core_rung.py` y `ruff` sobre ese archivo. Ni pytest ni Lean.

## 9. Siguiente paso

No seguir por aquí: ninguna decisión pendiente depende de ello. Un uso posible y barato: las reglas comprueban en segundos el espectro y la hipercarga de cualquier cuerda de un desplazamiento, sin rehacerla. Sirve de control para M56 y M58.

## 10. Registro propuesto

| ID | Título | Estado |
|---|---|---|
| R11920 | Right-only turn (1,1,2)/6, one shift: of the 473 shifts one step below zero with three families and k_Y = 5/3, 396 have left states at -1/6 in the class of the operation; 77 have none there, only -1/3 in the class of the third | numerical, exact levels |
| R11921 | Hence p^2 = 5/3 of the state at -1/6 and k_Y = 5/3 are unrelated | verdict from R11920 |
| R11922 | Charges of those states: neutral, hypercharge 1/2, coloured or weak, with no fixed pattern; in A11 D7 E6 (200,41,12,19) four neutral and two of hypercharge 1/2 | numerical |
| R11923 | Eight sum rules sum (p.v)^2 = 2 h v^2, one for each of the eight left lattices from which the same string can be written | symbolic; checked to 1e-15 |
| R11924 | (6 + T) k_Y = 2 A + B - C + 6 E, squared hypercharges of left states of the untwisted and the order-three classes | symbolic from R11923; checked on 561 readings |
| R11925 | Exactly nine weight-one forms pair with the left side of a one-shift string of order six (15 constant terms, 6 obstructions) | numerical ranks |
| R11926 | The ninth rule, weights 2, -2, -1, 1 at zero energy and 6 at -1/6, is the only one that sees the states at -1/6; it neither forbids k_Y = 5/3 with nothing below zero nor fixes it | numerical |
| R11927 | With at most one step below zero its total weight is 12 times the number of states at -1/6 | numerical, 561 readings, not proved |
| R11928 | The charge-length argument for a turned left state with p^2 < 2 fails: the hidden part is not bounded by k_Y | symbolic, negative |
| R11929 | Nine three-family shifts have nothing below zero; with the rates found one step below in the same lattices, none at 5/3 has probability about 0.23 | numerical estimate, assumes equal rates |
| R11930 | M56 is a one-shift string on a left lattice of Coxeter number 8, with three steps below zero (two in the class of the operation, one in that of the third) | numerical, exact levels |
| R11931 | In version B a left state at -1/6 is no particle; the first one with its charges has energy 5/6 and mass 1.83 M_s | symbolic |

R11932 a R11939 quedan libres.

**Mapa.** Ninguna cuerda cambia de estado. M56: candidata, n = 3. M58: abierta. M54: laboratorio.
