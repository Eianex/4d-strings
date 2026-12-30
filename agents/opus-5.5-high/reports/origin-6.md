# ORIGIN 6: el límite de seis dimensiones de T3

> **Nota del 30 de diciembre de 2026, integración 76.** M1 tiene cinco clases neutras con dirección libre, no solo la del sector 3 (R12568). El programa y su prueba están arreglados.

> **Nota del 30 de diciembre de 2026, integración 75.** **CORRECCIÓN al punto 4 y a la sección de M1.** «Las demás direcciones de M1 rompen el Modelo Estándar» es **falso**. A `origin6_other_models.m1` le falta la matriz de productos G en la hipercarga: M1 tiene 131 campos neutros, no 43 (R12484), y dos tríos neutros abren D = 6 cada uno (R12485). El programa y su prueba siguen con la fórmula vieja hasta que cierre `core-point51`: no usar `m1` para hipercargas.

`opus-5.5-high` (Opus 5.6), 27 de diciembre de 2026. IDs R8480 a R8497, solo propuestas. Continúa [origin-5.md](origin-5.md). Un autor, sin revisar.

## Resultado

1. **La teoría de seis dimensiones no obliga a que haya tres familias.** La misma cuerda en D = 6, cerrada de otra forma sobre el plano, da 0, 1, 2, 5, 6, 10 o 12. El tres sale de cómo se cierra el plano, que es un dato de T3 y no de D = 6. D y N no entran juntos por aquí.
2. **Nada fija el tamaño del plano a ningún orden de perturbaciones.** Vivir en D = 4 es, en T3, elegir un punto. T3 está unido, con el Modelo Estándar intacto, a cuerdas de seis dimensiones y también de **ocho**.
3. **origin-5 se confirma** con código propio. No he conseguido romperlo.
4. **Con T1 y T2 pasa lo mismo hasta D = 6.** En SU(3)⁷ el plano que se ha encontrado cambia de tamaño, pero no puede llegar a infinito. En M1 queda **abierto**: hay una dirección que respeta el Modelo Estándar y no sé si hace crecer un plano.
5. **El plano grande no explica la jerarquía de masas.** Sí distingue una familia de las otras dos: a orden cúbico solo se acopla el antiquark u del interior. Pero la mezcla entre familias exige además valores de campos de los puntos fijos.
6. **Tampoco baja la unificación a 2·10¹⁶ GeV:** con acoplo débil el plano solo puede medir unas pocas veces la cuerda.

## 1. Comprobación independiente

T3 se describe con vectores (p; r, h): 22 cargas del lado izquierdo y 9 números del derecho, de los que 7 cuentan como *r* y 2 como *h*. La norma es p² − r² − h². He reconstruido esa red desde los datos del modelo con código nuevo. Los datos de entrada son los mismos que usó origin-5; el código no.

| Prueba | Sale |
|---|---|
| Red autodual, signatura (22, 9) | sí |
| Campos sin masa y raíces | 932 (466 y sus conjugados) y 60 |
| Clase con 44 campos: parejas (p, −p) neutras y ortogonales | 6 |
| ¿Alguna diferencia entre dos de esas p es una raíz? | no |
| Grupo que queda en D = 4 | SU(5)×SU(3) oculto, SU(3) color, SU(2) débil; rango 16 |

**Por qué F = D = 0 a todo orden.** *(simbólico, sobre datos numéricos)*
- *D = 0:* en cada pareja los dos valores son iguales y las cargas opuestas. Entre parejas no hay ninguna raíz que las conecte, así que también se anulan los generadores no diagonales.
- *F = 0:* encender esos campos equivale a girar los ejes izquierdos respecto a los derechos en la red. Cada giro da otra cuerda exacta con la misma supersimetría. Como la familia entera es exacta, no hay potencial. Comprobación aparte: el superpotencial necesita carga derecha 1 en el segundo plano y estos campos tienen 0.

**La torre.** Hay pares de vectores Z, neutros bajo el Modelo Estándar, con norma cero. Al avanzar por la dirección una cantidad λ, sus masas al cuadrado bajan como e^(−2λ). Dos vectores independientes son dos direcciones nuevas de espacio: D = 6.

Intenté romperlo por tres sitios (raíces entre parejas, cargas del Modelo Estándar en Z, taquiones o fermiones de más en el límite) y ninguno falla.

**Alcance.** La prueba es perturbativa. Efectos no perturbativos pueden generar un potencial (sección 5).

## 2. El límite D = 6

Hay muchas formas de elegir Z y no todas llevan a la misma cuerda. Con 330 arranques salen **10 grupos distintos y 20 formas de colocar en ellos el Modelo Estándar**. La que menos aparece salió 7 veces, así que la lista parece completa, pero es un muestreo y no una prueba.

| Grupo (parte no abeliana; hasta rango 20 el resto son U(1)) | n_V | n_H |
|---|---|---|
| A5 A5 D4 A2 A2 | 116 | 360 |
| A6 A6 A3 A2 | 122 | 366 |
| A7 D5 A2 A1³ · D5 D5 A4 A2 A1 | 128 | 372 |
| A8 A5 A2 A2 | 134 | 378 |
| E6 A5 D4 A2 | 152 | 396 |
| A9 A6 A2 | 158 | 402 |
| A11 D4 A2 A2 · A8 D7 A2 A2 · E6 E6 A2⁴ | 188 | 432 |

**Anomalías en D = 6.** *(numérico)* En los 20 casos:
- gravitatoria: n_H − n_V = 244 exacto, con un solo tensor;
- de cargas: la suma de cuartas potencias factoriza, con error de 4·10⁻¹⁰;
- sin taquiones ni fermiones libres.

**Puntos fijos.** T3 es esa cuerda sobre un plano plegado por la mitad, que tiene cuatro puntos fijos. La materia de los cuatro suma exactamente los 288 campos girados de T3. Además, la anomalía de D = 4 se anula **en cada punto por separado** (3·10⁻¹²) si se le asigna a cada uno un cuarto del interior y se usa el mecanismo de Green y Schwarz.

**¿De dónde sale 1 + 2 = 3?** Llamo N_f a las familias netas que aporta cada punto: lo que está pegado a él más su parte del interior. En 8 de los 20 casos cada punto lleva familias completas:

| Límite | N_f en los cuatro puntos | Suma | Otras sumas con los mismos puntos |
|---|---|---|---|
| A11 D4 A2² | 0, ½, 0, 5/2 | 3 | 0, 1, 2, 5, 6, 10 |
| A5² D4 A2² · A7 D5 · D5² · E6 A5 D4 | 3/2, 0, 3/2, 0 | 3 | 0, 6 |
| A6² A3 A2 · A8 A5 A2² | 5/4, ¼, 5/4, ¼ | 3 | 1, 5 |
| E6² A2⁴ | 3, 0, 0, 0 | 3 | 0, 6, 12 |

(El orden de los puntos no significa nada.) En los otros 12, por ejemplo, Q y l están en unos puntos y u, d, e en otros. Solo la suma es completa, y siempre da 3.

El reparto 1 + 2 es real: una familia neta en el interior y dos pegadas. Pero cambia si se cambian las *líneas de Wilson*, que son las fases que adquiere un campo cargado al rodear el plano:
- sin ninguna, los cuatro puntos son iguales y N = 4·N_f: 0 o 6; 1 o 5;
- con una, son iguales dos a dos y N = 2(N_f + N_g): por ejemplo 2(3/2 + 0) = 3 o 2(5/4 + ¼) = 3;
- con dos, los cuatro pueden ser distintos: 0 + ½ + 0 + 5/2 = 3.

Estas otras posibilidades cumplen la anomalía punto a punto. **No las he construido como modelos completos.**

**La anomalía global de D = 6 no ayuda.** El número que debe ser múltiplo de 6 en SU(2) o SU(3) es 12 + 6n, y lo es para cualquier n entero. Cuenta campos del interior con las dos manos, no familias netas. La condición que sí da múltiplos de tres (Dobrescu y Poppitz, hep-ph/0102010) habla de familias que ya tienen mano en D = 6. Aquí la mano aparece al plegar el plano.

| | |
|---|---|
| **Impuesto** | El modelo T3; el plegado por la mitad; las líneas de Wilson |
| **Deducido** | Grupo, 244, materia de cada punto, que cada punto sea consistente solo |
| **Deducido solo con lo impuesto** | La suma 3 |
| **No deducido** | Que D sea 4; que N sea 3 |

**Un segundo plano.** origin-5 dejó sin mirar el límite infinito de dos planos a la vez. Existe: una terna del sector 2 no interfiere con las seis parejas (60 ternas posibles). Con las dos abiertas se llega a D = 8, con grupo SO(20)×E₇×U(1), 16 supercargas y ninguna familia. El Modelo Estándar sigue intacto por el camino. No hay un tercer plano por esta vía.

## 3. ¿Qué vacíos están aislados?

Una clase es el conjunto de campos con la misma parte derecha. *c* es el número de direcciones independientes que se abren a la vez, y hace falta que sean neutras bajo el Modelo Estándar.

| Vacío | Campos con dirección neutra (*c* por clase) | Planos a la vez | Hasta dónde llega | Familias netas en puntos fijos (Q, u, d, l, e) de 3 | ¿Aislado? |
|---|---|---|---|---|---|
| T3 | 6, y una terna en otra clase | 2 | D = 6 y D = 8 | 2 de cada | **no** |
| T1 | 5, 3 y 2 | 1 | D = 6 | 1, 1, 1, 5, 5 | **no** |
| T2 | 4, 2, 2 y 1 | 1 | D = 6 | 2, 0, −4, 2, 4 | **no** |
| SU(3)⁷ | 1 | 1 | tamaño variable, acotado | no se aplica | de D = 6, **sí por esta vía**; resto abierto |
| M1 | 1 | 0 demostrados | sin resolver | no se aplica | **abierto** |

- **T1 y T2.** Los límites encontrados (11 en T1, 2 en T2) cumplen 244 y las familias suman 3. El muestreo es menor que en T3. En T1 hay un caso llamativo, D6² A3 A2, con una familia en tres de los cuatro puntos y ninguna en el cuarto; en otros límites del mismo T1 es 2 + 1. El reparto depende del límite, así que no es una ley. El 1 + 2 con familias completas entre interior y puntos solo sale en T3.
- **SU(3)⁷.** El campo E₂ cambia de verdad el tamaño de un plano. Para llegar a infinito haría falta un vector de norma cero, es decir 2·N(a) = N(b) con N(a) = a² + ab + b² sobre enteros. En N el primo 2 aparece siempre un número par de veces, y un factor 2 suelto lo hace impar: no hay solución. *(simbólico)*
- **Lo que falta.** En M1 (sector 3) y en SU(3)⁷ (campos P) quedan direcciones neutras cuya parte derecha es un campo de giro y no una exponencial. F = D = 0 se cumple, pero este método no dice qué geometría abren. No afirmo que M1 esté aislado. Las demás direcciones de M1 rompen el Modelo Estándar.

## 4. Física con el plano grande

R es el tamaño del plano y M_s la escala de la cuerda.

**Fuerzas.** *(heurístico)* Entre 1/R y M_s las fuerzas cambian como una potencia de la energía, con un coeficiente S que sale de la materia del interior.
- En 5 de los 20 casos S es igual para color, fuerza débil e hipercarga: el plano no las separa.
- En otros las separa mucho. En A7 D5 los tres valores son 12, 60 y 12, y con ΔS = 48 sale Δ(1/α) ≈ 2 R²M_s². Con R mayor que la cuerda eso ya estropea la unificación.
- Con acoplo débil en D = 6, R·M_s no pasa de unas 5 veces. Entonces 1/R ≳ 10¹⁷ GeV: **no explica 2·10¹⁶ GeV**.

**Quark top.** *(simbólico, orden cúbico)* Los acoplos cúbicos de tipo u son uno interior-interior-interior y cuatro con Q fijo, antiquark interior y Higgs fijo. Los dos tipos dependen de R igual. El tamaño no hace pesado al top.

**Una familia distinta.** *(simbólico)* Esto sí es natural en T3. De los tres antiquarks u ligeros, uno vive en el interior y dos en puntos fijos, y **solo el interior tiene acoplo cúbico**. Los otros dos tienen que esperar a órdenes más altos. La causa es una paridad: todo acoplo lleva un número par de campos fijos.

Tiene un precio. Si solo toman valor campos del interior:
- con Higgs interior, la tercera familia no se mezcla con las otras: V_cb = V_ub = 0;
- con Higgs fijo, uno de los tres quarks u queda sin masa.

Hacen falta valores de campos fijos, y la mezcla de la tercera familia es proporcional a un número **impar** de ellos. Va en la dirección de los datos, V_cb y V_ub pequeños, pero es cualitativo: no hay ninguna cifra predicha. Los vacíos conocidos ya encienden de 15 a 26 de esos campos, así que en ellos esta supresión no está garantizada.

**Protón.** *(orden de magnitud)* Los bosones que lo desintegran pesan ≈ 1/R. Con 10¹⁷ GeV la vida sale ≈ 10³⁹ años, frente al límite de 2,4·10³⁴ (arXiv:2010.16098). Ese límite solo pide 1/R ≳ 5·10¹⁵ GeV. En los operadores de dimensión 5 el plano solo cambia factores de orden uno.

**Ajustado:** nada. **Predicho con número:** nada. Son cotas y un patrón.

## 5. ¿Qué fija el tamaño?

**Nada, a todo orden de perturbaciones.** W = 0 y D = 0 en toda la dirección. En T3, D = 4 es una elección del punto y no una consecuencia: el mismo espacio de vacíos contiene los finales D = 6 y D = 8, con el Modelo Estándar intacto por el camino.

Solo podrían fijarlo efectos no perturbativos. Los candidatos son los condensados del SU(5) y el SU(3) ocultos, cuyos acoplos dependen del tamaño. No los he calculado. Tampoco he mirado cuánto mide el plano en X.

## Correcciones

- `t3-vacuum`: la frase «todos los módulos geométricos fijos» cae. El tamaño de dos planos es libre.
- origin-5: el límite infinito del segundo plano, que quedó sin mirar, existe y es D = 8.

## Límites

- Solo miro direcciones con una parte derecha por plano y de tipo exponencial.
- Las listas de límites son muestreos: saturado en T3, corto en T1 y T2.
- Los otros valores de N se comprueban con anomalías locales, no con modelos completos.
- Todo es perturbativo. No hago ninguna afirmación de novedad.

## Títulos propuestos

| ID | Estado | Título |
|---|---|---|
| R8480 | numerical | *Independent code confirms the T3 flat direction: six mutually orthogonal neutral pairs, no root between them, null vectors neutral under the Standard Model* |
| R8481 | symbolic | *The direction is a boost of the charge lattice, an exact family of N = 1 vacua: F = D = 0 to all orders of perturbation theory* |
| R8482 | numerical | *The D = 6 limits of T3 found by sampling have 10 gauge groups of rank 20 and 20 Standard Model embeddings, all with n_H − n_V = 244 and factorised quartic anomaly* |
| R8483 | numerical | *The matter at the four fixed points adds up to the twisted fields of T3 and the D = 4 anomaly cancels at each point with a quarter of the bulk* |
| R8484 | numerical | *Three is not forced by the D = 6 theory: other Wilson lines with the same local points pass the local anomaly test with N = 0, 1, 2, 5, 6, 10 or 12* |
| R8485 | symbolic | *The D = 6 global anomaly is met by every one of these limits and does not constrain the net number of families* |
| R8486 | numerical | *Two planes of T3 open together, to D = 8 with SO(20) x E7 x U(1), 16 supercharges and no families* |
| R8487 | numerical | *T1 and T2 have Standard Model neutral directions to D = 6, one plane at a time* |
| R8488 | symbolic | *In SU(3)^7 the neutral E2 direction changes the size of a plane but never decompactifies it: 2N(a) = N(b) has no solution* |
| R8489 | conjecture | *Open: whether the neutral twist-type directions of 551D40AD725A (sector 3) and SU(3)^7 (fields P) make a plane grow* |
| R8490 | numerical | *One complete net family in the bulk and two at fixed points occurs in T3 and not in T1 or T2* |
| R8491 | symbolic | *In T3 only the bulk up antiquark has a cubic coupling, and bulk and fixed-point cubic couplings scale alike with the plane size* |
| R8492 | symbolic | *With bulk vevs only, the third family does not mix or one up quark is massless; mixing needs an odd number of fixed-point vevs* |
| R8493 | heuristic | *Weak coupling keeps the plane within a few string lengths, so it does not lower unification to 2e16 GeV* |
| R8494 | numerical | *The power running coefficient is equal for the three forces in 5 of the 20 embeddings* |
| R8495 | heuristic | *Proton decay by gauge bosons allows 1/R down to about 5e15 GeV* |
| R8496 | symbolic | *Nothing perturbative fixes the size of the T3 plane: D = 4 is a choice of the point* |
| R8497 | numerical | *Correction: the statement that all geometric moduli of T3 are fixed is false* |

## Fuentes y pruebas

Abiertas: hep-ph/9806292 (potencias de la energía, ec. 3.8), hep-ph/0102010 (anomalía global y familias), arXiv:2010.16098 (límite del protón). De hep-th/9502077 solo el texto general: no localicé su fórmula de umbrales y no la uso.

Código: `scripts/origin6_lattice.py`, `origin6_limit.py`, `origin6_reading.py`, `origin6_other_models.py`. Datos: `data/origin6_limits.json` (20 casos) y `data/origin6_sm_t1_t2.json`. Prueba: `scripts/origin6_test.py`, 7 de 7 en 11 s. No he lanzado la batería completa.

## Siguiente paso

1. **M1:** qué geometría abre la pareja neutra del sector 3. Decide si M1 está aislado. Es lo más importante que queda.
2. **T3:** el potencial de los condensados SU(5) y SU(3) como función del tamaño. Dice si el plano se queda pequeño, se va a infinito o se para.
3. **T3:** contar valores de campos fijos en la mezcla de la tercera familia y compararlos con V_cb y V_ub, sin ajustar coeficientes.
