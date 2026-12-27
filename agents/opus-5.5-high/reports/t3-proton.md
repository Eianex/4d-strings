# T3 y la desintegración del protón (tarea t3-proton)

> **Corrección del 27 de diciembre de 2026 (integración 28).** `t3_proton_family.py` leía dos colores de d en distinto orden y daba un u d d demasiado grande en S1 con K por debajo de 10¹³ GeV (R8366). La fila de K = 10¹⁰ GeV de la tabla de la sección 1 es solo una cota por arriba. Con K de 10¹³ GeV o más los números coinciden y **la conclusión sobre S1 no cambia**. El choque entre el bottom y Q d L tiene ahora una regla exacta, que no alcanza a todo T3 (`t3-screen.md`, R8360 a R8362).

Fecha: 27 de diciembre de 2026. Rama `opus-5.5-high/t3-proton`. Identificadores propuestos: R8200 a R8207 y R8270 a R8276.

**Palabras.** **W** = superpotencial, **K** = potencial de Kähler. **Pareja** = partícula extra con su espejo; «en K» quiere decir que solo K puede darle masa.
**f**, **D**, **t**, **d**, **L** = parejas de singletes de carga ±1/2, dobletes de hipercarga 0, tripletes de hipercarga 1/6, espejos del quark down y parejas de Higgs. **Vev** = valor de fondo de un campo, en unidades de la escala de cuerda. **Fuente** = campo apagado cuya ecuación F hay que resolver. **S1 a S4** = vacíos de `t3-small`.
**udd**, **QdL**, **LLe** = acoplos cúbicos que rompen bariones (el primero) o leptones (los otros dos). **uude**, **QQQL** = operadores de dimensión cinco que rompen los dos.

## Resultado, los fallos primero

1. **No hay vacío nuevo.** No he resuelto ningún punto de T3 que cumpla a la vez: protón a salvo, todas las parejas en K, V < 10⁻⁵⁰ y ningún fotón extra. Las partes 3 y 4 del encargo quedan con conjuntos permitidos y sin vacío.
2. **S1 no vale con compañeros ligeros.** Protón, quark bottom y fuerzas piden tamaños de vevs distintos, y no hay uno que sirva para los tres.
   * **Protón:** se puede salvar. Los tres acoplos de la pareja d extra existen y valen exactamente g, pero **las combinaciones que son de verdad las tres familias no los heredan** (sección 1). Basta que el vev medio baje a 0,015 y que las parejas de K pesen 10¹³ GeV o más.
   * **Bottom:** su masa en W sale de la misma componente que rompe el número leptónico. Donde el protón está a salvo, el Yukawa del bottom queda por debajo de 10⁻¹³. Haría falta al menos unos 0,006 (1 GeV a escala alta entre 174 GeV; valor aproximado, no calculado aquí).
   * **Fuerzas:** con esos vevs, un acoplo diverge antes de la escala de cuerda, o el fallo es de 7,5. El mejor caso de toda la dirección plana es 3,4, con vevs grandes y dos números elegidos.
   * Con los vevs grandes de S1 (0,12) y parejas a 10¹⁴ GeV, los compañeros tendrían que pesar más de **2·10¹⁰ GeV**.
   * **Retiro dos cosas** que decía la primera versión de este informe: el fallo de 0,10 con dos escalas (ponía a la escala de cuerda parejas que pesan mucho menos) y que las direcciones planas no tocan a la d extra (sí la apagan).
3. **Una simetría gauge no basta.** La paridad de materia exacta dentro del grupo gauge de T3 exige dejar encendidos solo campos neutros, y con ellos no se rompe el U(1) extra: queda un fotón de más. Un Z2 distinto sí prohíbe udd solo, y es compatible con D = 0.
4. **Con simetrías R discretas sí se puede, sobre el papel.** Hay 902 conjuntos con W = 0, D = 0, todas las parejas en K, un quark up acoplado y sin udd y lepton a la vez en las familias. Al exigir además que ninguna pareja d extra haga de puente quedan **224**.
5. **Esos 224 no aguantan al resolverlos.** En 99 una ecuación F tiene un solo término y apaga un campo. De los 125 restantes he resuelto 27, los de menos fuentes de cada contenido. En todos se apagan campos: casi siempre vuelven las parejas extra, y donde siguen en K queda un grupo sin romper o el punto se cae con los términos de grado 7 a 9.

## 1. S1: los coeficientes que decidían

### 1.1 Los acoplos cúbicos de T3, exactos

* **Regla exacta.** Las 32 cargas de los tres campos (22 de la izquierda, momento R y 7 momentos derechos) tienen que sumar las de W. Ahí están ya la regla del grupo espacial, la del momento derecho y la de las cargas R. Ningún campo sin masa lleva osciladores.
* **Valor.** Cada campo es una sola onda, con un solo vértice por carga. Por eso no queda promedio de permutaciones ni suma de niveles que pueda anular nada: **un término permitido vale g y uno prohibido vale cero**.
* **Resultado:** 992 términos, 207 invariantes del grupo oculto, todos de módulo uno. Los signos salen de los cociclos y concuerdan con la invariancia gauge; al cambiar un signo a mano, el control lo detecta en 38 de 40 casos.

| Acoplo de la d extra de S1 | Términos (número de campo) | ¿Cero exacto? | Valor |
|---|---|---|---|
| quark-quark, u d d | 55·226·393, 77·226·367, 55·267·357, 77·267·369 | no | g |
| quark-lepton, Q d L | 65·226·341, 153·226·464, 65·267·419, 153·267·310 | no | g |
| u e D | 55·263·408, 77·263·446, 227·136·408, 227·161·446 | no | g |

### 1.2 Qué combinación es la familia

* Todos los Q d L cúbicos con L ligero pasan por **d226 o d267**. A un vev, los dos son pesados: d267 con D119, y d226 con D11 y D33.
* **Por qué d226 no deja resto.** La matriz de vevs que da masa a d220 y d226 es la misma, salvo signos, que aparece en las ecuaciones F de los campos 107 y 129. Si es invertible, F = 0 obliga a que los vevs 250 y 255 sean cero salvo órdenes más altos. Esos dos vevs eran los que metían d226 en la familia. Con vevs v, 0,5 v y 0,25 v, la parte de d226 es 0,063, 0,017 y 0,004: baja como v².
* **Con los signos exactos, S1, S2, S3 y S4 siguen siendo vacíos** (doble precisión, residuo < 10⁻¹¹, rango completo 8, 5, 10 y 6, todas las parejas en K). En los cuatro, las tres familias tienen Q d L cúbico igual a cero, y también el Yukawa cúbico del bottom.
* **W contra K.** En S1 una pareja d pesa por W con diez vevs (3,6·10¹¹ GeV con los vevs de S1, 45 TeV con vevs cinco veces menores) y también tiene masa en K. Si gana K, la tercera familia d es d142, sin acoplo leptónico cúbico. Si gana W, es una mezcla de 367, 379 y 393. Aquí se resuelve la matriz entera, sin suponer quién gana.
* **Con vevs pequeños y K grande, K cambia las tres familias d de sitio.** Con vev 0,015 y K a 10¹⁴ GeV las tres salen de la clase de los campos 0, 95, 142 y 144 (2,985 de 3). Esa clase no tiene Q d L cúbico, y el primero que W le permite lleva 11 vevs. Por eso el protón se salva ahí, y por eso el bottom se queda sin masa.

### 1.3 Caminos de desintegración que quedan en S1, por familias

Pareja = las dos familias iguales entre sí; tercera = la otra; clase 142 = los campos d 0, 95, 142 y 144. Tamaños sin los factores de lazo ni de mezcla de sabor, por eso son cotas por arriba. Dos puntos: **A** = vevs de S1 (0,12), K a 10¹⁴ GeV. **B** = vevs de 0,015, misma K.

| Camino | ¿Cuántas familias necesita? | Combinación que domina | A, compañeros a 3 TeV | B, compañeros a 3 TeV |
|---|---|---|---|---|
| Intercambio de un compañero de familia (u d d y Q d L) | **Al menos dos familias d**: u d d es antisimétrico en las dos d, y con una sola es cero | A: las cuatro de la pareja. B: d de la clase 142, Q de la tercera, L de la pareja | **excluido**, pide > 2·10¹⁰ GeV | a salvo |
| Escalar de la d extra, masa² abajo | **Basta una** | A: d y Q de la pareja, L de la tercera. B: d de la clase 142, Q y L de la pareja | a salvo, 0,1 de la cota | a salvo, 10⁻³ |
| Lo mismo por d267, de masa de cuerda | **Basta una** (la pareja) | 55·357 con 65·419 | a salvo, 10⁻³ de la cota o menos | a salvo |
| Dimensión cinco u u d e por la d extra | **Al menos dos familias u**: antisimétrico en las dos u por color | A: las dos u y la d de la pareja, e de la tercera. B: d de la clase 142, e de la tercera | **excluido**, unas 750 veces la cota | a salvo, 2·10⁻³ |
| Dimensión cinco u u d e directa de W | **Al menos dos familias u** | 5 vevs si gana W, 12 si gana K | no evaluada aparte | muy pequeña si gana K |
| Dimensión cinco Q Q Q L | **Al menos dos familias Q** | 10 vevs | no molesta | no molesta |

Con **una sola familia** solo quedarían los dos caminos de la d extra pesada con masa² abajo. Todos los que excluyen S1 necesitan dos o más. Es una cuenta de antisimetría en S1, no una explicación de que haya tres.

Las columnas usan los quarks u sin acoplo cúbico al Higgs (55 y 77). Contando también el 227, que a orden cúbico es el top, el intercambio de familias en B pediría 4·10⁷ GeV; ese tamaño solo llega al protón con mezcla del top derecho o con un lazo, y no lo he calculado.

### 1.4 Cuánto tienen que pesar los compañeros

| Vev medio | Masa de K (GeV) | Compañeros por encima de (GeV) | Dimensión cinco / cota, 3 TeV | Yukawa del bottom |
|---|---|---|---|---|
| 0,12 | 10¹⁰ | 2·10¹² | 10⁸ | 1·10⁻³ |
| 0,12 | 10¹⁴ | 2·10¹⁰ | 750 | 4·10⁻⁶ |
| 0,06 | 10¹⁴ | 3·10⁷ | 22 | 4·10⁻¹⁰ |
| 0,03 | 10¹⁵ | 1,4·10³ | 0,006 | 2·10⁻¹⁴ |
| 0,015 | 10¹³ | 45 | 0,1 | 2·10⁻¹⁶ |
| 0,015 | 10¹⁴ | 2 | 0,002 | 2·10⁻¹⁶ |

**Relación entre masa y protón.** Cuando el bottom recibe masa de W por este camino, su Yukawa y el acoplo leptónico Q d L son el mismo término con otro vector ligero, y salen iguales: 1,1·10⁻³ y 1,1·10⁻³; 4·10⁻⁵ y 4·10⁻⁵. Con un Yukawa de 0,006 y compañeros a 3 TeV, el acoplo u d d tendría que ser menor que unos 4·10⁻²². El natural en S1 es 10⁻³. **Un bottom con masa de W y un protón estable no caben juntos en S1.** Es numérico en este vacío, no un teorema.

**Cotas que he abierto:** p → e⁺π⁰ > 2,4·10³⁴ años (arXiv:2010.16098) y p → ν̄K⁺ > 5,9·10³³ años (arXiv:1408.1195). Ritmo y elementos de matriz de arXiv:2111.01608 (0,10 GeV²). Con un solo intercambio, el producto de los dos acoplos tiene que ser menor que **2,4·10⁻²⁴** con compañeros a 3 TeV. La cota de u u d e es una estimación de orden de magnitud (lazo de higgsino).

### 1.5 Las fuerzas con las masas de verdad

Antes, las parejas de W estaban todas a la escala de cuerda. Con los vevs reales, ocho parejas f y una d pesan entre 10¹¹ y 10¹² GeV, y mucho menos si los vevs bajan. K las sujeta en parte, y ya está contado. Dos lazos, sin umbrales de cuerda.

| Vev medio | Una masa de K, compañeros a 3 TeV: fallo | Compañeros a 10⁹ GeV | Dos masas de K, 3 TeV |
|---|---|---|---|
| 0,12 | 3,8 (K a 10¹¹) | 4,9 | 3,4 |
| 0,06 | 5,9 (K a 3·10¹⁴) | 6,2 | 6,0 |
| 0,03 | 7,8 (K a 3·10¹⁶; por debajo diverge) | 6,2 | diverge |
| 0,015 | 7,5 (K a 3·10¹⁶; por debajo diverge) | 6,1 | diverge |

### 1.6 Los otros vacíos

* **Rama S1b** (S1 con los vevs 250 y 255 apagados del todo): las familias tampoco tienen acoplos cúbicos peligrosos, pero solo 6 de 8 condiciones están fijadas. **No es un vacío certificado.**
* **S2:** familias sin u d d, Q d L ni L L e a orden cúbico. Tiene una pareja u y una e de más, y tres d. No he calculado sus fuerzas con masas reales.
* **S3:** L L e cúbico de orden uno en las familias; u d d y Q d L, cero.
* **S4:** u d d y L L e cúbicos de orden uno; Q d L, cero. El protón necesita entonces un paso más que no he calculado.
* **Top:** en S1 y S2 hay un solo up acoplado a orden cúbico, con valor g.

**Corrección a `t3-small`:** sus «6 y 7 vevs» de u d d salían de un solo representante de cada clase. Mirando todos los campos, el mínimo es 0. Lo que cuenta es la combinación ligera.

## 2. ¿Puede una paridad de T3 prohibir udd?

**Argumento del índice.** Sea P un elemento del grupo gauge que los vevs respetan. Las masas de W, las de K y los campos que se comen los bosones pesados quitan siempre un campo y su conjugado, de cargas opuestas. Por tanto, «campos menos conjugados» en cada clase de P no depende del vacío, y las cargas de las tres familias bajo P salen del espectro. Si el índice de una clase es negativo, queda una pareja sin masa.

*Hipótesis:* todas las parejas extra reciben masa; P es un carácter del grupo gauge y no actúa sobre W.

| Simetría gauge | Caracteres | Resultado |
|---|---|---|
| Orden 2, todos | 32 768 | 7 776 sin índice negativo |
| Paridad de materia (prohíbe udd, QdL y LLe; rangos 3, 3, 3) | 112, en 6 órbitas | **Ninguno con D = 0 a rango completo** |
| Z2 que prohíbe solo udd | 880, en 12 órbitas | 6 órbitas con D = 0; rangos como mucho 2, 2, 2 |
| Orden 3, todos | 43 046 721 | 1 458 243 sin índice negativo |
| Z3 igual para las tres familias que prohíbe udd, QdL, LLe, QQQL y uude | 25 272, en 126 órbitas | 29 órbitas con D = 0, pero con una sola pareja de Higgs solo hay Yukawas de tipo up |

* **Por qué falla la paridad de materia:** vive en el U(1) que en SO(10) distingue la familia del neutrino derecho. De los 171 campos neutros, 164 no tienen esa carga y 7 llevan carga ±1. Sin carga 2 no hay forma de romper el U(1) y conservar la paridad.
* **Alcance:** enumeración completa para órdenes 2 y 3. No cubre órdenes 4, 9 ni mezclas.
* **Los núcleos que faltaban:** de los 873 núcleos Z2, 740 quedan excluidos por el índice. He barrido los 133 restantes, con lo que la búsqueda Z2 está completa, incluidos los 191 pendientes.

**Simetrías R discretas.** Con la condición de K dentro de la búsqueda, 5 066 conjuntos en seis barridos (alguno puede repetirse entre barridos):

| Situación | Conjuntos |
|---|---|
| Sin ningún quark up acoplado en W | 1 658 |
| udd y un acoplo leptónico, los dos en W | 1 838 |
| Falta uno de los dos en W, sigue en K | 668 |
| A salvo en las familias, pero una d extra hace de puente | 678 |
| **A salvo del todo a dimensión cuatro y seis** | **224** |

## 3. Los 224 conjuntos

Fuerzas a dos lazos, compañeros a 3 TeV, todas las parejas a **una escala común elegida**.

| Contenido | Conjuntos | Sin bloqueo | Rangos up, down, leptón | Fallo de fuerzas (escala en GeV) |
|---|---|---|---|---|
| f2 L1 | 4 | 4 | 2, 2, 2 | 2,69 (2,6·10¹⁷) |
| D2 t2 L1 | 4 | 2 | 2, 1, 2 | **1,09** (4,6·10⁹) |
| f2 L2 | 96 | 38 | 2, 1, 1 o 1, 1, 2 | 2,71 |
| f1 D1 t1 L2 | 8 | 0 | 2, 1, 1 | 2,67 |
| f4 D1 t1 L2 | 1 | 1 | 1, 1, 2 | 2,70 |
| f8 D3 L1 | 16 | 14 | 2, 1, 2 | 2,75 |
| f6 D2 t2 L1 | 45 | 20 | 2, 1, 2 | 2,61 (3 TeV) |
| f4 D1 t4 L2 | 4 | 2 | 2, 2, 1 | 1,69 (4,5·10¹⁴) |
| f4 D4 t4 L2 | 22 | 20 | 1, 0, 2 | 1,67 (4·10¹⁴) |
| f24 D8 t8 d5 L3 | 24 | 24 | 1, 0, 1 | 2,04 (5·10¹⁵) |

* **Ninguno da fuerzas buenas con una escala.** Los contenidos con buenas fuerzas (por ejemplo f4 D4 t4 d2 L2, 0,19) llevan parejas d, y esas parejas hacen de puente.
* En los que llevan rangos 2, 1, 2 y parecidos, **uude sigue permitido en W** con un vev. Pide vevs ≲ 10⁻³ (estimación).

**Los puntos que más se acercaron**

| Punto | Campos | Qué cumple | Qué falla |
|---|---|---|---|
| **N1**, f6 D2 t2 L1 | 32 | Todas las parejas en K, sin udd en W ni en K; 3 ecuaciones resueltas y las otras 16 empiezan en grado 16 | **Un U(1) extra sin romper que sienten quarks y leptones.** V = 3·10⁻⁴⁵, no llega a 10⁻⁵⁰. Varias parejas espejo tienen masas con 17 a 25 vevs: en la práctica, sin masa. Fuerzas 2,61 |
| f4 D4 t4 L2 | 31 | V = 8·10⁻¹⁰⁴ con términos hasta grado 7, sin U(1) extra, queda un SU(2) oculto | Con los términos de grado 8 y 9 quedan 18 campos y vuelven las 24 f |
| f4 D4 t4 d2 L2 | 65 | Con los términos sueltos hasta grado 7 daba 20 condiciones y rango 20 | Con todos los productos de invariantes se apagan 6 campos. Y sus d hacen de puente |

La precisión de 60 cifras ha servido: el segundo parecía bueno en doble precisión (residuo 10⁻¹³) y se cae en 60 cifras.

## 4. Escogido contra reproducido

No hay vacío nuevo; la cuenta es la de **S1**.

* **Elegido:** los campos encendidos, el tamaño de los vevs, la masa de K y la de los compañeros. Los coeficientes de grado cuatro o más son de módulo uno con fase al azar.
* **Reproducido:** tres familias; un top acoplado con fuerza g; protón a salvo si los vevs son pequeños.
* **No reproducido:** las tres fuerzas, la masa del bottom, y todo ello a la vez.

## 5. La raíz de color equivocada

* **Dos rutinas de acuerdo:** udd, uude, QdL, LLe y QQQL coinciden en 87 conjuntos (S1 a S4, A, 40 de una pareja y 42 de dos) entre la cuenta por clases y la de pesos explícitos. El número mínimo de vevs de los acoplos cúbicos lo dan también dos rutinas. u e D lo da también la tabla exacta de términos cúbicos.
* **He leído los demás scripts que restan raíces de color.** El error estaba solo en `t3_vacuum_physics.py`, ya corregido. Lo usan `t3_point_test.py`, `t3_small_certify.py`, `t3_small_decays.py`, `t3_small_test.py` y los de esta tarea.
* **Identificadores tocados:** R8076 (su evidencia) y R8126. R8079 depende de R8076. Ninguno más.
* Los 82 conjuntos de una y dos parejas: en los 56 que dan masa a todo lo que no son tres familias, **udd y un acoplo leptónico están los dos en W**. En los otros 26 queda alguna pareja que ni W ni K emparejan.
* El campo `physics` de S1 en `data/t3_small_vacua.json` sigue diciendo udd = 0 y uude = 0. Se escribió antes del arreglo y no lo he tocado.

## Estado de cada afirmación

| Afirmación | Estado |
|---|---|
| Tabla de simetrías gauge de orden 2 y 3; 740 núcleos excluidos | `symbolic` (enumeración entera exacta) |
| Clases de udd, QdL, LLe, uude, QQQL; los 224 conjuntos; los 99 bloqueados | `symbolic`. «Permitido» no es «distinto de cero» |
| Los 992 términos cúbicos: permitidos, módulo g, signos | `symbolic`, con control de signos |
| S1 a S4 siguen siendo vacíos con los signos exactos; Q d L y bottom cúbicos nulos en las familias | `numerical`, doble precisión. En S1 los términos de grado 4 a 9 llevan coeficientes supuestos |
| La parte de d226 en la familia baja como v² por F = 0 | `symbolic` a primer orden, `numerical` en tres tamaños |
| Masas mínimas de los compañeros, dimensión cinco, relación bottom-protón | `heuristic`: coeficientes de módulo uno más allá del orden cúbico, mediana de 20 sorteos |
| Qué caminos necesitan varias familias | `symbolic` (antisimetría de color) |
| Fuerzas de S1 con masas reales | `heuristic`: dos lazos, pero masas con coeficientes de módulo uno y sin umbrales de cuerda |
| Los puntos de los 125 conjuntos pierden campos | `numerical`: 27 conjuntos, unos 45 arranques cada uno. **No demuestra que no haya vacío** |

## Límites

* **La supresión de K no está calculada.** He contado un operador que solo está en K como suprimido por m_susy/M. Si las parejas de K pesan 10¹³ a 10¹⁵ GeV por el mismo mecanismo, esa supresión sería mucho más débil. Los 224 conjuntos no dependen de ello para udd: allí no está ni en W ni en K para las familias.
* **Para excluir S1 sin «salvo»** faltan dos cosas: los coeficientes de grado 4 a 12 que dan masa a la pareja d y a las ocho f, y los coeficientes de K. Un cambio de un factor 10 en ellos no cierra el conflicto con el bottom, que es de once órdenes. El de las fuerzas sí podría moverse alguna unidad.
* El bottom podría recibir masa por otra vía (lazos con los compañeros, o K). No está calculado.
* El vev medio no pasa de 0,12. No he explorado vevs mayores: allí el desarrollo en vevs deja de valer.
* La mezcla entre el top derecho y los otros dos up no está calculada.
* No he resuelto 98 de los 125 conjuntos abiertos. Tampoco he buscado simetrías gauge de orden 4 o 9.
* Los invariantes de grado 6 y más entran como mucho dos por contenido.
* He añadido a `t3_point_fine.py` una opción (`scaled`) que por defecto no cambia nada.

## Títulos propuestos para el registro

| ID | Título | Estado |
|---|---|---|
| R8200 | At S1 of T3 one extra d pair is allowed to couple to Q L and to u d without vevs | symbolic |
| R8201 | At S1 proton decay by family squarks falls steeply with the vevs and is safe with 3 TeV partners for a median vev of about 0.015 | heuristic |
| R8202 | Not proposed any more: the miss of 0.10 with two scales put pairs of W at the string scale | withdrawn |
| R8203 | Superseded by R8273 | withdrawn |
| R8204 | Index of a gauge symmetry kept by the vevs fixes the charges of the three families; it excludes 740 of 873 Z2 kernels of T3 | symbolic |
| R8205 | No gauge matter parity of order 2 in T3 is compatible with D = 0 at full rank; a Z2 forbidding only u d d is | symbolic |
| R8206 | 224 sets of T3 with all pairs in K have no dimension-four proton decay nor an extra d bridge; none unifies with one scale | symbolic |
| R8207 | No vacuum found on 27 of the 125 unblocked proton-safe sets: fields switch off or an extra gauge group survives | numerical |
| R8270 | T3 has exactly 992 cubic superpotential terms of massless states, in 207 hidden-group invariants, all of modulus g; no allowed one vanishes | symbolic |
| R8271 | The three cubic couplings of the extra d pair of S1 (u d d, Q d L, u e D) are allowed and equal g | symbolic |
| R8272 | S1 to S4 stay transverse solutions with the exact cubic signs, and the three families there have no cubic Q d L nor cubic bottom Yukawa | numerical |
| R8273 | At S1 the F conditions of two fields remove d226 from the light family up to order v^2, so flat directions do suppress the bridge of the extra d pair | numerical |
| R8274 | At S1 with a median vev of 0.12 and K masses of 1e14 GeV the partners must weigh more than about 2e10 GeV | heuristic |
| R8275 | At S1 the bottom Yukawa of W and the lepton-number coupling Q d L come from the same light component and are equal; a stable proton and a bottom mass from W exclude each other | heuristic |
| R8276 | Along the flat direction of S1 the forces miss by 3.4 or more once the pairs of W have their own masses | heuristic |

R8076 y R8126 necesitan la corrección ya pedida por `t3-small`.

## Siguiente paso exacto

1. **No gastar más en S1.** En la búsqueda entera, exigir de entrada tres cosas que ahora son exactas y baratas: Yukawa cúbico del bottom **en la familia** distinto de cero, Q d L y u d d cúbicos de las familias iguales a cero, y todas las parejas de W con masa de como mucho dos o tres vevs. `t3_proton_light.py` las evalúa en segundos por punto.
2. Aplicar esa criba a los conjuntos ya guardados de T3 antes de abrir sorteos nuevos.

## Comprobaciones hechas

`ruff check agents/opus-5.5-high`: limpio. `python agents/opus-5.5-high/scripts/t3_proton_test.py`: seis pruebas, bien, unos 8 s. No he corrido pytest ni Lean.

**Datos:** `data/t3_proton_s1.json`, `t3_proton_dim5.json`, `t3_proton_gauge.json`, `t3_proton_known.json`, `t3_proton_sets.json`, `t3_proton_cubic.json` (lista completa de acoplos cúbicos), `t3_proton_light.json`, `t3_proton_family.json` (S1), `t3_proton_family_s2.json`, `t3_proton_kforces.json`, `t3_proton_size.json` y `t3_proton_split.json` (primera estimación, sustituida), `t3_proton_vacua.json` (N1, punto de estudio, **no** un vacío aceptado).

## Línea del mapa

T3 con S1: **apartado**. Tres familias y top de fuerza g; el protón se salva solo con vevs pequeños, y ahí el bottom queda sin masa y las fuerzas fallan por 7,5 o divergen. Con vevs grandes pide compañeros de más de 2·10¹⁰ GeV. Paridad de materia gauge en T3: **descartado** para orden 2 (deja un fotón extra).
