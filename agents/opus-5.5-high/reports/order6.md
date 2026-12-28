# Orden 6: ¿puede el plano de las familias no ser el de la protección?

> **Nota (integración 35, 28 de diciembre de 2026).** **Corrección (R8590).** Los nueve modelos no eran todos: la búsqueda estaba cortada, como se avisaba. Terminada en [order6-hyper.md](order6-hyper.md), da 46 opciones vivas en al menos 36 espectros, todas con k_Y = 17/3, y quedan 73 sin decidir (R8727). Los 169 casos cortados de Z₃×Z₆ y los 92 modelos de Z₆-II también están terminados: ninguno vivo (R8728).

`opus-5.5-high` (Opus 5.6), 27 de diciembre de 2026. IDs R8580 a R8597, solo propuestas. Continúa [w-minus.md](w-minus.md). Un autor, sin revisar.

## Resultado

1. **Sí puede.** En Z₆-II, Z₃×Z₃ con una línea y Z₃×Z₆ las tres copias salen de tres puntos de un plano y W → −W es la media vuelta de otro. Las tres copias quedan en la misma clase. El 2 + 1 de orden 3 desaparece.
2. **Con la hipercarga de tipo SU(5) no queda ningún modelo.** Lista completa en cuatro geometrías, con color y fuerza débil en el mismo E₈. Uno solo pasa la prueba de clases, y en él D = 0 es imposible con la simetría exacta (certificado con números enteros).
3. **Con otra hipercarga quedan nueve modelos vivos, todos en Z₃×Z₃ con una línea y todos con k_Y = 17/3.** Pasan todo lo que pide R8284 y algo más: el grupo que queda es SU(3) × SU(2) × U(1)_Y, y ninguna simetría del vacío impide dar masa a lo que sobra. Quedan tres familias y un par de Higgs.
4. **En tres de los nueve las familias enteras (Q, u, d, L, e) salen de los tres puntos.** Es lo que se buscaba.
5. **Dos problemas abiertos y serios.** k_Y = 17/3 da sin²θ = 3/20 a la escala de la cuerda, y con solo tres familias y el Higgs eso no llega a los valores medidos. Y F = 0 está contado, no resuelto: en casi todos sobran ecuaciones.

## 1. En papel: qué plano hace qué

Condición para tres copias iguales: un plano donde el grupo de giro actúe **solo** como Z₃, sin línea en él. Condición para la protección: un giro exacto que cambie W → −W y no toque ese plano.

| geometría | giro (en vueltas) | ¿plano que triplica? | ¿media vuelta de otro plano, exacta? | líneas que quedan | ¿vale? |
|---|---|---|---|---|---|
| Z₆-I | (1/6, 1/6, −1/3) | plano 3, si no lleva su única línea | planos 1 y 2, siempre | ninguna | no: sin línea no sale el grupo exacto |
| Z₆-II | (1/6, 1/3, −1/2) | plano 2, sin la línea de orden 3 | plano 3, siempre, aun con sus dos líneas | dos de orden 2 | **sí** |
| Z₃×Z₃ | (1/3, 0, −1/3), (0, 1/3, −1/3) | cualquiera sin línea | otro plano sin línea | una de orden 3 | **sí** |
| Z₂×Z₆ | — | ninguno: el giro de 60° cambia dos de los tres puntos | — | — | no |
| Z₃×Z₆ | (1/3, 0, −1/3), (0, 1/6, −1/6) | plano 1, si no lleva la única línea | planos 2 y 3, siempre | ninguna | **sí** |

- **Por qué valen iguales.** Las tres copias forman un triplete irreducible del grupo de sabor Δ(54). Una simetría que conmuta con él les da a las tres la misma clase (lema de Schur). *Simbólico.*
- **¿Sobrevive a los vevs?** Sí, si los vevs son neutros bajo la simetría. Rompen Δ(54) y separan las masas, pero no la clase.
- **D₄ no basta.** Da doblete y singlete, 2 + 1, y deja libre la clase de la tercera. Es el caso publicado (punto 6).
- **Orden 4 o 6.** El giro de 60° de un plano da a W una clase de orden 6 y no protege mejor que la media vuelta. No lo he usado.

**Las reglas de los giros.** Uso las cargas R con las fases γ de [1308.3435](https://arxiv.org/abs/1308.3435) y [1301.2322](https://arxiv.org/abs/1301.2322), abiertas. El grupo es siempre giro × gauge, y busco todos los elementos gauge de orden 4 que lo acompañan.

## 2. ¿De dónde sale el tres?

**No está forzado.** En cada geometría salen muchos números de familias. El tres es natural en un sentido débil: cada punto da una copia y hay tres puntos.

| geometría | modelos | con 3 familias netas de Q | tres familias exactas, k_Y = 5/3 |
|---|---|---|---|
| Z₆-II sin línea de orden 3 | 76 834 | 5258 | 174 |
| Z₆-I con su línea | 33 394 | 2558 | 148 |
| Z₃×Z₃ con una línea | 397 638 | 48 472 | 4170 |
| Z₃×Z₆ sin línea | 474 606 | 49 204 | 748 |

Las listas son completas para esa clase. En Z₃×Z₃ faltan en la tabla los modelos con bosones de tipo SU(5). Las dos últimas columnas cuentan elecciones de modelo e hipercarga y tienen repeticiones por simetría. *Numérico, enteros exactos.* La ley de sumas de carga se cumple en todos los comprobados.

## 3. Con k_Y = 5/3 no queda ninguno

| geometría | qué falla |
|---|---|
| Z₆-II, familias en T₁ | con top a primer orden hay siempre un bosón de tipo SU(5) que nada rompe |
| Z₆-II, familias en T₂/T₄ | vienen con un par Q, Q̄ de clase 0 que no puede tomar masa de W |
| Z₆-I | las familias salen de los planos 1 y 2, no de los puntos. Es otra vez el 2 + 1 |
| Z₃×Z₆ | hay 9 modelos distintos, salvo simetría, con triplete, top y D = 0. Q, u y e tienen una clase cada uno, pero los d no |
| Z₃×Z₃ | 2 elecciones de 4170 pasan las clases (dos copias del mismo tipo). Su D = 0 es imposible |

**La regla de Z₆-II.** Si Q y u están en el mismo punto de T₁ y Q u H_u es cúbico, p_Q − p_u es una raíz sin romper. Es un bosón (3,2). *Simbólico; la lista lo confirma: 92 de 92 con top lo tienen y 0 de 456 sin él.*

**Por qué fallan los d en Z₃×Z₆.** Lo que está en los tres puntos cuenta de tres en tres en cada clase. Por tanto el resto debe ser múltiplo de tres *en cada clase*. En los nueve no lo es para ninguna elección. *Numérico, completo, también con clases de orden 8.*

**El modelo de Z₃×Z₃ que pasa las clases.** Q, u, e, d, L y H_u están juntos en el mismo punto, tres veces. Hay 96 patrones de estados neutros que respetan la simetría. En todos, una combinación entera de cargas impide compensar el término anómalo. Bastan cuatro combinaciones para los 96. *Simbólico.* Tampoco tiene top cúbico.

## 4. Con hipercarga general

Dejo Y libre en los U(1) del modelo (más la parte de color y débil si están en un grupo mayor). Pido: familias Q solo en los tres puntos, top a primer orden y tres familias exactas.

| | Z₆-II (T₁) | Z₃×Z₆ | Z₃×Z₃ |
|---|---|---|---|
| modelos con triplete y top | 0 | 2573 | 21 174, que son 8248 espectros distintos |
| pasan las clases sin fijar Y, o quedan sin decidir | — | 1804 | 7935 |
| elecciones de Y con tres familias | — | 122 | 5069 |
| pasan clases con esa Y | — | **0** | 29, en 19 modelos |
| además D = 0 y sin parejas sobrantes | — | — | **9 modelos** |

En Z₃×Z₆ ninguna de las 122 tiene los cinco tipos de campo enteros en los puntos. Siempre hay algún tipo que llega de otro sitio.

## 5. Los nueve modelos vivos

Todos: Z₃×Z₃, una línea en el plano 3, familias en el plano 1, protección con la media vuelta del plano 2, **k_Y = 17/3**.

| grupo del orbifold | qué sale entero de los tres puntos | clase 0 − bosones − clase 2 |
|---|---|---|
| **SU(4)² × SU(2)² × U(1)⁸, tres modelos** | **Q, u, d, L, e** | −5, −27, −33 |
| SU(5) × SU(4) × SU(2) × U(1)⁸ | Q, u, d | −3 y −23 (dos hipercargas) |
| SU(6) × SU(4) × SU(2) × U(1)⁷ | Q, u, d | −27 |
| SU(4) × SU(3)² × SU(2) × U(1)⁸, dos modelos | Q, u, d | −19, −27 |
| SU(3)³ × SU(2) × U(1)⁹ | Q, u, L | −13 |
| SU(4) × SU(3) × SU(2)³ × U(1)⁸ | Q | −11 |

**Lo que está calculado en cada uno:**

- **Espectro.** Tres familias netas y ninguna carga rara: lo que sobra son parejas con cargas del Modelo Estándar. En el modelo más limpio, sobran 2 parejas de Q, 5 de u, 10 de d, 29 de e y 26 de L o Higgs.
- **Clases.** Q, u, d, L y e con clase 1, los Higgs con clase 0 y W con clase 2. Es el patrón Z₄ᴿ conocido.
- **D = 0.** Se cumple encendiendo solo estados neutros bajo la simetría. Hay una solución con potencias enteras para cada modelo. Rompe todo lo que sobra: queda SU(3) × SU(2) × U(1)_Y y nada más, tampoco un grupo oculto.
- **Todas las simetrías que deja el vacío,** no solo la media vuelta: cargas, sectores y giros de 120° de los planos sin línea. Permiten masa para todas las parejas menos una de Higgs.

| permitido | prohibido, a todo orden en los vevs |
|---|---|
| Q u H_u, Q d H_d, L e H_d, L L H_u H_u | H_u H_d, L H_u, L L e, Q L d, u d d, QQQL, uude |

*Numérico con enteros exactos. "Permitido" quiere decir que ninguna de esas simetrías lo impide, no que el coeficiente esté calculado.*

**Lo que falta, por orden de peligro:**

1. **Las fuerzas.** k_Y = 17/3 da sin²θ = 3/20 a la escala de la cuerda. Con tres familias, un par de Higgs y supersimetría, los valores medidos piden 1,7 cuando α₂ = α₃ (cuenta a un bucle, a mano). Harían falta parejas extra de Q por debajo de esa escala, o correcciones grandes. Es una **tensión real**, no un detalle.
2. **F = 0.** Cada estado neutro de clase 2 da una ecuación y los de clase 0 son las incógnitas. La última columna de arriba es la cuenta. Sumando las tres formas de los planos, solo un caso llega a cero. Los demás tienen más ecuaciones que incógnitas. Pueden tener solución, pero no es lo genérico.
3. **Masas y mezclas.** No calculadas. La mezcla de quarks no queda prohibida por las clases.

## 6. Lo publicado

- **Z₄ᴿ exacta en Z₂×Z₂:** [1012.4574](https://arxiv.org/abs/1012.4574), con vacío, D = 0 y F = 0 contado. Es más completo que lo de aquí. Sus familias son doblete y singlete de D₄. Lo distinto aquí es que las tres copias están relacionadas por la geometría y la protección viene de otro plano.
- **Recuento por sabor:** [1808.06622](https://arxiv.org/abs/1808.06622) no encuentra modelos con Δ(54) en Z₆-II (1,1) con una o dos líneas, y sí en Z₃×Z₃. Encaja con el punto 3. No he comparado las listas una a una.
- **Condiciones de las líneas:** [hep-th/0702176](https://arxiv.org/abs/hep-th/0702176), ecuación 7 y nota 6.

No afirmo novedad.

## Impuesto y deducido

| | |
|---|---|
| **Impuesto** | E₈ × E₈ perturbativa, D = 4, orden del giro, número y lugar de las líneas, supersimetría, color y fuerza débil de nivel 1 en el mismo E₈, tres familias exactas, top a primer orden |
| **Elegido** | qué modelo de la lista, la hipercarga, el elemento gauge que acompaña a la media vuelta y qué estados se encienden |
| **Deducido** | una clase por tipo a partir del triplete; μ y los operadores del protón prohibidos; k_Y = 17/3 en los nueve, dentro de lo buscado |
| **Medidas reproducidas** | ninguna |

## Límites

- **Búsquedas de Y cortadas.** En Z₃×Z₃ se cortó por pasos en 4491 de 7935 espectros, y en Z₃×Z₆ en 169 de 1804. Puede haber más hipercargas y más modelos vivos, también con otra k_Y. En familias con parámetros libres usé la de menor k_Y.
- **18 elecciones de Y** de Z₃×Z₃ no se decidieron por tamaño.
- **Z₆-II con bosón (3,2) e hipercarga general** (92 modelos): empezado y no terminado. No está excluido.
- Los 8248 espectros son un representante por espectro. Dos modelos distintos con el mismo resumen contarían como uno.
- Clases de orden 4. Las de orden 8 solo se miraron en los nueve de Z₃×Z₆.
- D = 0 se comprueba en las cargas, no en todos los generadores.
- La regla de los tres puntos del plano 1 no se ha usado contra las masas: supone vevs en más de un punto.
- **Fuera:** color y fuerza débil en E₈ distintos, dos líneas en Z₃×Z₃, planos no separables, tres líneas de orden 2, giros asimétricos.
- **Errores míos corregidos:** la primera lista de Z₆-II no pedía las condiciones propias de las líneas y daba modelos falsos. La suma de la anomalía tenía mal el término de los gauginos. La primera prueba de masas olvidaba las raíces de color y decía que nada podía tomar masa; un control con todos los neutros encendidos lo delató. Todo está rehecho.

## Títulos propuestos

| ID | estado | título |
|---|---|---|
| R8580 | symbolic | *A plane where the point group acts as Z3 only and without line gives three copies in one class for every symmetry that commutes with its flavour group; this happens apart from an exact half turn of another plane in Z6-II, Z3 x Z3 and Z3 x Z6, not in Z2 x Z6* |
| R8581 | numerical | *Z6-II without the order 3 line, colour and weak in one E8: 76834 models, complete; three net quark doublets in 5258, not forced* |
| R8582 | symbolic | *Z6-II: if Q and u sit at one T1 point and Q u Hu is cubic, a (3,2) gauge boson is unbroken* |
| R8583 | numerical | *Z6-II, three families from the T1 or T2/T4 points: no model with cubic top meets the class test with SU(5) hypercharge* |
| R8584 | numerical | *Z6-I with its line: 33394 models, 148 choices with exactly three families, all untwisted or mixed, none with one class for each kind* |
| R8585 | numerical | *Z3 x Z6 without line: 474606 models, 748 choices with exactly three families at k_Y = 5/3, none passes the class test* |
| R8586 | numerical | *In the nine Z3 x Z6 models with triplet, cubic top and D = 0 the d quarks outside the three points are never a multiple of three in each class* |
| R8587 | numerical | *Z3 x Z3 with one line: 4170 choices with exactly three families at k_Y = 5/3, two copies of one type pass the class test* |
| R8588 | symbolic | *In that model D = 0 is impossible with the exact symmetry: four whole-number certificates cover the 96 patterns* |
| R8589 | numerical | *Z3 x Z6 with general hypercharge: 122 choices with triplet, cubic top and three exact families; none passes the class test* |
| R8590 | numerical | *Z3 x Z3 with one line and general hypercharge: nine models have an exact W -> -W with one class for each kind and a D = 0 direction to SU(3) x SU(2) x U(1)_Y* |
| R8591 | numerical | *In these nine the symmetries left by the vacuum allow masses for all extra pairs but one Higgs pair, the three Yukawa types and LLHuHu, and forbid mu and the listed proton operators* |
| R8592 | numerical | *In three of the nine the whole families Q, u, d, L, e come from the three points of the plane without line* |
| R8593 | numerical | *The nine have k_Y = 17/3, that is sin^2 theta = 3/20 at the string scale* |
| R8594 | heuristic | *Counting F = 0: in eight of the nine the neutral states of class 2 outnumber the free ones of class 0 even with three moduli; one hypercharge choice balances* |

R8595 a R8599 quedan sin usar.

## Siguiente paso exacto

1. **Las fuerzas primero.** Con los pares extra reales de los nueve modelos, ver si alguna escalera de masas lleva 17/3 a los valores medidos. Si no, los nueve se descartan.
2. **Terminar las hipercargas cortadas** en Z₃×Z₃ con la búsqueda guiada por clases, mirando k_Y más pequeñas.
3. Solo después, F = 0 en el modelo SU(5) × SU(4), que es el que equilibra la cuenta, y en el SU(4)² con familias enteras.

## Cómo repetirlo

Prueba dirigida `scripts/order6_test.py`: cuatro pruebas, unos segundos, con `-o addopts=`. Pasan. No corrí nada más, salvo `ruff`.

| programa | qué hace |
|---|---|
| `order6_z6ii.py`, `order6_full.py`, `order6_z6ii_steps.py`, `order6_hyper.py` | Z₆-II |
| `order6_more.py`, `order6_z6i_class.py` | motor de Z₆-I y Z₃×Z₆; cierre de Z₆-I |
| `order6_z36_*.py` | Z₃×Z₆, por pasos: net, exact, class, top, free, hyper, end, origin, why |
| `order6_z3z3.py`, `order6_z33_*.py` | Z₃×Z₃, por pasos: exact, class, pass; top, sig, general |
| `order6_class.py`, `order6_close.py` | prueba de clases; D = 0 y top |
| `order6_residual.py`, `order6_live.py`, `order6_fterms.py` | simetrías del vacío, modelos vivos, cuenta de F = 0 |

Datos: `data/order6.json` (recuentos, el modelo con certificado, las 122 de Z₃×Z₆) y `data/order6_live.json` (los nueve, con diez elecciones de hipercarga).
