# T3 y la desintegración del protón (tarea t3-proton)

Fecha: 27 de diciembre de 2026. Rama `opus-5.5-high/t3-proton`. Identificadores propuestos: R8200 a R8207 (de R8200–R8209).

**Palabras.** **W** = superpotencial, **K** = potencial de Kähler. **Pareja** = partícula extra con su espejo; «en K» quiere decir que solo K puede darle masa.
**f**, **D**, **t**, **d**, **L** = parejas de singletes de carga ±1/2, dobletes de hipercarga 0, tripletes de hipercarga 1/6, espejos del quark down y parejas de Higgs. **Vev** = valor de fondo de un campo, en unidades de la escala de cuerda. **Fuente** = campo apagado cuya ecuación F hay que resolver. **S1 a S4** = vacíos de `t3-small`.
**udd**, **QdL**, **LLe** = acoplos cúbicos que rompen bariones (el primero) o leptones (los otros dos). **uude**, **QQQL** = operadores de dimensión cinco que rompen los dos.

## Resultado, los fallos primero

1. **No hay vacío nuevo.** No he resuelto ningún punto de T3 que cumpla a la vez: protón a salvo, todas las parejas en K, V < 10⁻⁵⁰ y ningún fotón extra. Las partes 3 y 4 del encargo quedan con conjuntos permitidos y sin vacío.
2. **S1 choca con el experimento** si sus compañeros pesan pocos TeV y los coeficientes son de orden uno. El culpable no es el que esperábamos.
   * El intercambio de compañeros de las tres familias **sí** se apaga con los vevs: el producto de los dos acoplos baja como v¹⁸ y basta v ≲ 0,05. El quark top sigue acoplado sin ningún vev. Por ahí S1 se salva.
   * **Una pareja d extra lo estropea.** Se acopla a la vez a quark-lepton (QdL) y a quark-quark (udd) **sin ningún vev delante**, así que las direcciones planas no lo tocan. Tiene que pesar más de unos 6·10¹⁴ a 10¹⁵ GeV. En S1 las parejas estaban a 5·10¹³.
   * Separar escalas arregla esa parte y **mejora las fuerzas**: d a 10¹⁵ GeV y el resto a 1,6·10¹³ dan un fallo de 0,10 a dos lazos, en vez de 0,43. Son dos números elegidos.
   * Queda otro camino: la misma pareja genera uude dividido por su masa, con coeficiente de unos 0,4. Con compañeros a 3 TeV se permite del orden de 10⁻⁶. **Falla por un factor de unos 10⁵.** Haría falta que los compañeros pesaran unos 10⁹ GeV, o que un coeficiente cúbico que no he calculado fuese cero.
3. **Una simetría gauge no basta.** La paridad de materia exacta dentro del grupo gauge de T3 exige dejar encendidos solo campos neutros, y con ellos no se rompe el U(1) extra: queda un fotón de más. Un Z2 distinto sí prohíbe udd solo, y es compatible con D = 0.
4. **Con simetrías R discretas sí se puede, sobre el papel.** Hay 902 conjuntos con W = 0, D = 0, todas las parejas en K, un quark up acoplado y sin udd y lepton a la vez en las familias. Al exigir además que ninguna pareja d extra haga de puente quedan **224**.
5. **Esos 224 no aguantan al resolverlos.** En 99 una ecuación F tiene un solo término y apaga un campo. De los 125 restantes he resuelto 27, los de menos fuentes de cada contenido. En todos se apagan campos: casi siempre vuelven las parejas extra, y donde siguen en K queda un grupo sin romper o el punto se cae con los términos de grado 7 a 9.

## 1. S1 y la vida del protón

**Cotas que he abierto:** p → e⁺π⁰ > 2,4·10³⁴ años (arXiv:2010.16098) y p → ν̄K⁺ > 5,9·10³³ años (arXiv:1408.1195). Ritmo y elementos de matriz de arXiv:2111.01608 (0,10 GeV²).
Con un solo intercambio, el producto de los dos acoplos tiene que ser menor que **2,4·10⁻²⁴** con compañeros a 3 TeV. El valor 10⁻⁹ de hep-ph/9601387 vale para cualquier combinación de familias.

| Vev común | Acoplo del top | Producto, intercambio de familias | Vida, 3 TeV (años) | Masa mínima de la d extra (GeV) |
|---|---|---|---|---|
| 0,30 | 0,9 | 9·10⁻¹⁰ | 5·10⁴ | 1,0·10¹⁵ |
| 0,15 | 0,9 | 3·10⁻¹⁵ | 4·10¹⁵ | 6·10¹⁴ |
| 0,08 | 0,9 | 4·10⁻²⁰ | 2·10²⁵ | 8·10¹⁴ |
| 0,03 | 0,9 | 9·10⁻²⁸ | 5·10⁴⁰ | 1,0·10¹⁵ |
| 0,01 | 0,9 | 2·10⁻³⁶ | 10⁵⁸ | 8·10¹⁴ |

* S1 está resuelto con vevs medios de 0,15 a 0,008 (R8160), así que el rango seguro existe.
* **Cómo se calcula:** matrices de masa con vevⁿ y números al azar de módulo uno; me quedo con las combinaciones sin masa y proyecto los acoplos sobre ellas. Mediana de 20 sorteos. No es una predicción: es el tamaño natural.
* **Corrección a `t3-small`:** sus «6 y 7 vevs» de udd salían de un solo representante de cada clase. Mirando todos los campos de la clase, el mínimo es 0. Lo que cuenta es la combinación ligera, y esa es la tabla.
* **Dimensión cinco en S1:** QQQL necesita 10 vevs y no molesta. uude directo necesita 5. El peligroso es udd × (u e D) / M a través de la d extra. La cota de uude es una estimación de orden de magnitud: lazo de higgsino con y_t·y_τ·V_td.
* **Los otros vacíos:** S2 tiene los mismos caminos que S1. S4 tiene udd y LLe en W. En S3 udd está prohibido en W y en K para las familias, pero le queda el camino uude por la d extra; además tiene 24 f ligeras.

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

No hay vacío nuevo, así que esta cuenta es la de **S1 con dos escalas**.

* **Elegido:** el conjunto de campos encendidos, el tamaño de los vevs (≲ 0,05), la masa de los compañeros (3 TeV), la escala de la d extra (10¹⁵ GeV) y la del resto (1,6·10¹³ GeV).
* **Reproducido:** tres familias; las tres fuerzas con fallo 0,10; top acoplado sin vevs; p → νK por intercambio de escalares, dentro de la cota.
* **No reproducido:** vida del protón por dimensión cinco; Yukawas de rango 3 (S1 tiene 2, 1, 1 en las familias).

## 5. La raíz de color equivocada

* **Dos rutinas de acuerdo:** udd, uude, QdL, LLe y QQQL coinciden en 87 conjuntos (S1 a S4, A, 40 de una pareja y 42 de dos) entre la cuenta por clases y la de pesos explícitos. El número mínimo de vevs de los acoplos cúbicos lo dan también dos rutinas. u e D solo tiene una.
* **He leído los demás scripts que restan raíces de color.** El error estaba solo en `t3_vacuum_physics.py`, ya corregido. Lo usan `t3_point_test.py`, `t3_small_certify.py`, `t3_small_decays.py`, `t3_small_test.py` y los de esta tarea.
* **Identificadores tocados:** R8076 (su evidencia) y R8126. R8079 depende de R8076. Ninguno más.
* Los 82 conjuntos de una y dos parejas: en los 56 que dan masa a todo lo que no son tres familias, **udd y un acoplo leptónico están los dos en W**. En los otros 26 queda alguna pareja que ni W ni K emparejan.
* El campo `physics` de S1 en `data/t3_small_vacua.json` sigue diciendo udd = 0 y uude = 0. Se escribió antes del arreglo y no lo he tocado.

## Estado de cada afirmación

| Afirmación | Estado |
|---|---|
| Tabla de simetrías gauge de orden 2 y 3; 740 núcleos excluidos | `symbolic` (enumeración entera exacta) |
| Clases de udd, QdL, LLe, uude, QQQL; los 224 conjuntos; los 99 bloqueados | `symbolic`. «Permitido» no es «distinto de cero» |
| La d extra de S1 tiene QdL y udd en W sin vevs | `symbolic`, dos rutinas |
| Vida del protón en S1 y masa mínima de la d | `heuristic`: coeficientes de módulo uno, mezcla genérica |
| Cota de uude y factor 10⁵ | `heuristic` |
| Fuerzas | `numerical`, dos lazos, sin umbrales de cuerda |
| Los puntos de los 125 conjuntos pierden campos | `numerical`: 27 conjuntos, unos 45 arranques cada uno. **No demuestra que no haya vacío** |

## Límites

* **La supresión de K no está calculada.** He contado un operador que solo está en K como suprimido por m_susy/M. Si las parejas de K pesan 10¹³ a 10¹⁵ GeV por el mismo mecanismo, esa supresión sería mucho más débil. Los 224 conjuntos no dependen de ello para udd: allí no está ni en W ni en K para las familias.
* Que la d extra pueda pesar 60 veces más que las otras parejas es una elección. No hay mecanismo.
* No he resuelto 98 de los 125 conjuntos abiertos. Tampoco he buscado simetrías gauge de orden 4 o 9.
* Los invariantes de grado 6 y más entran como mucho dos por contenido.
* He añadido a `t3_point_fine.py` una opción (`scaled`) que por defecto no cambia nada.

## Títulos propuestos para el registro

| ID | Título | Estado |
|---|---|---|
| R8200 | At S1 of T3 one extra d pair couples to Q L and to u d without vevs, so flat directions cannot suppress its exchange | symbolic |
| R8201 | At S1 proton decay by family squarks falls as v^18 and is safe for vevs below 0.05 while the top stays cubic | heuristic |
| R8202 | At S1 the extra d pair must weigh at least about 8e14 GeV; with it at 1e15 GeV and the rest at 1.6e13 GeV the forces miss by 0.10 | heuristic |
| R8203 | At S1 the extra d pair induces u u d e at dimension five, about 1e5 above the bound for partners at 3 TeV | heuristic |
| R8204 | Index of a gauge symmetry kept by the vevs fixes the charges of the three families; it excludes 740 of 873 Z2 kernels of T3 | symbolic |
| R8205 | No gauge matter parity of order 2 in T3 is compatible with D = 0 at full rank; a Z2 forbidding only u d d is | symbolic |
| R8206 | 224 sets of T3 with all pairs in K have no dimension-four proton decay nor an extra d bridge; none unifies with one scale | symbolic |
| R8207 | No vacuum found on 27 of the 125 unblocked proton-safe sets: fields switch off or an extra gauge group survives | numerical |

R8076 y R8126 necesitan la corrección ya pedida por `t3-small`.

## Siguiente paso exacto

1. **Calcular el acoplo cúbico u e D de la d extra en S1** (y udd con ella). Son acoplos de tres campos y su regla de selección completa se puede evaluar. Si uno es cero, S1 con dos escalas pasa el protón. Es lo más barato y decide S1.
2. Si no es cero, poner la condición «ninguna d extra hace de puente» **dentro** de la búsqueda entera, junto con «grado de cada F mayor que 9 o al menos dos términos», y ordenar por fuerzas con dos escalas.

## Comprobaciones hechas

`ruff check agents/opus-5.5-high`: limpio. `python agents/opus-5.5-high/scripts/t3_proton_test.py`: cuatro pruebas, bien, 6 s. No he corrido pytest ni Lean.

**Datos:** `data/t3_proton_s1.json`, `t3_proton_dim5.json`, `t3_proton_gauge.json`, `t3_proton_known.json`, `t3_proton_sets.json`, `t3_proton_vacua.json` (N1, punto de estudio, **no** un vacío aceptado).

## Línea del mapa

T3 con S1: **candidato**. Tres familias, top y fuerzas (0,10 con dos escalas elegidas); el protón falla por dimensión cinco, a través de una pareja d extra, salvo que un acoplo cúbico por calcular sea cero. Paridad de materia gauge en T3: **descartado** para orden 2 (deja un fotón extra).
