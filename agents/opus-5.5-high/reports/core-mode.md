**Decisión del 4D que esta nota cambia:** el tercer paso no se puede buscar como «la supercuerda, congelada una vez más». Esa operación deja la materia y pierde el gravitón. Hay que buscar una estructura con tres clases ligadas por una regla de orden tres, donde la gravedad y la materia estén en clases distintas.

> **Nota del 30 de diciembre de 2026, integración 70.** La duda del apartado 5 queda respondida: el tercer escalón de Berkovits y Vafa no tiene relación con nuestro tercer paso. Es un cambio de lenguaje que admite toda supercuerda, con cualquier D (R12006, `core-gauge2d` §4). Las tres clases W, A y Ā existen de verdad en la red del lado derecho (R12020), pero «W es la fuerza» falla en M50: ahí la clase 0 lleva también 176 fermiones con carga de cada mano (R12024).

# CORE-1: qué es la excitación de 1/6 (R10700–R10714 propuestos)

> **Nota del 30 de diciembre de 2026, integración 84.** 1/3 y 1/6 juntos **no hacen falta** para tener materia de una sola mano ni D = 4. El giro (1, 2, 5)/8 da las dos cosas con otro vacío, −1/8 = −2 × 1/16 (R13641). Lo de aquí describe el giro de M56.

`opus-5.5-high` (Opus 5.6), 29-12-2026. Rama `opus-5.5-high/core-mode`. Una sola persona autora, sin revisar. Las energías y la cuenta inversa de los ángulos son de Astra ([CONSTRUCCION.md](../../../CONSTRUCCION.md)). Aquí va lo que ocurre después de proyectar y con los dos lados de la cuerda.

## 1. La página corta

**Los tres pasos, vistos como lo que queda.** Cada paso aparta un trozo de la primera excitación.

1. Paso 1. La primera excitación cuesta 1 y paga 24 aportes de 1/24. D = 2 + 24 ÷ 1 = 26.
2. Paso 2. Se aparta 1/2. Queda 1 − 1/2 = 1/2. D = 2 + 24 ÷ (1 + 2) = 10.
3. Paso 3. Se aparta 1/3. Queda 1/2 − 1/3 = 1/6. D = 2 + 24 ÷ [(1 + 2) × (1 + 3)] = 4.

Es la identidad 1 = 1/2 + 1/3 + 1/6. El paso 1 → 2 es una operación conocida: se congelan 12 de los 24 bosones en un estado de peso 1/2 = 12/24. He probado si el paso 2 → 3 es la misma operación, congelando 8 unidades en un estado de peso 1/3 = 8/24. Quedan 4 unidades y 1/6 = 4/24.

**Qué hace la excitación de 1/6 en nuestras cuerdas.** Una cuerda cerrada tiene dos mitades. En la mitad derecha, un plano interno está girado 1/3 de vuelta y otros dos, 1/6. El campo que crea el estado de masa cero es el **fermión de la superficie del plano girado 1/3**, con frecuencia 1/2 − 1/3 = 1/6. Crea un escalar. Su compañero de espín 1/2 es un estado de energía cero del sector de Ramond, y tiene **una sola mano**. El par forma un multiplete de materia quiral, como el de un quark o un leptón. La carga la pone la otra mitad de la cuerda.

**Respuesta en una línea.** El 1/2 trajo los fermiones del espacio-tiempo. El 1/3 y el 1/6 juntos traen **materia de una sola mano**, sin movimiento libre en las seis direcciones internas y repartida en sectores cuyos números suman 1/6 + 1/3 + 1/2 = 1 cuando interactúan.

**Lo primero que falla.** La congelación del paso 3 da los números exactos y un multiplete quiral de masa cero, pero deja fuera el gravitón y el fotón. En el paso 2 una sola condición sirve para todo. En el paso 3 la gravedad necesita que la parte congelada esté en su vacío, y la materia, que esté en el estado de 1/3.

### Impuesto y deducido

| Enunciado | Tipo | Confianza |
|---|---|---|
| Supercuerda de partida, tres planos internos, giro (1/6, 1/6, 1/3) solo en la mitad derecha | IMPUESTO | – |
| El estado de masa cero de 1/6 es el fermión del plano de 1/3; los dos bosones de 1/6 se eliminan | DEDUCIDO | symbolic, fracciones exactas |
| Un escalar y un fermión de una sola mano; el sector 5 da las antipartículas | DEDUCIDO | symbolic |
| Vacío = −(primera frecuencia fermiónica) equivale a t3 = t1 + t2, la condición de supersimetría | DEDUCIDO | symbolic (una línea) |
| El valor 1/6 en particular | **NO deducido**: (1/7, 2/7, 3/7) cumple lo mismo con 1/14 | symbolic |
| La unidad que se añade en el paso 3 es un campo cúbico, de tamaño 1 y peso 1/6 | IMPUESTO | – |
| Con esa unidad y primera excitación 1/6, solo hay 2 direcciones y 1 campo cúbico | DEDUCIDO | symbolic, aritmética |
| Lo que deja el paso 3 contiene gravedad | **FALLA** | symbolic |

## 2. El sector de 1/6 por dentro

Ángulos (0, 1/6, 1/6, −1/3). El signo solo dice el sentido del giro. H = (helicidad; tres cargas internas). `core_mode_sectors.py`, exacto.

| Estado | Energía | H | ¿Queda? |
|---|---|---|---|
| Vacío NS | −1/6 | (0; 1/6, 1/6, −1/3) | no: es el taquión |
| Bosón del plano 1, frecuencia 1/6 | 0 | la misma | no |
| Bosón del plano 2, frecuencia 1/6 | 0 | la misma | no |
| **Fermión del plano 3, frecuencia 1/6** | **0** | (0; 1/6, 1/6, 2/3) | **sí: un escalar** |
| Vacío de Ramond, una mano | 0 | (+1/2; −1/3, −1/3, 1/6) | **sí: un fermión** |
| Vacío de Ramond, la otra mano | 0 | (−1/2; −1/3, −1/3, 1/6) | no |

- **Proyección de orden 2.** El número de fermiones ha de ser impar. Elimina el taquión y los dos bosones de 1/6. Es la misma regla que en el paso 2, y equivale a ser local respecto a la carga de supersimetría.
- **Proyección de orden 6 (la de 2 y la de 3 a la vez).** En este sector equivale a que las energías izquierda y derecha difieran en un entero. No elimina ninguno de los tres estados de 1/6 por sí sola: los tres tienen energía 0.
- **Lado izquierdo.** No está girado. En M30 y M43 todos los estados de este sector tienen P² = 2, sin oscilador izquierdo, y **ninguno es neutro** (0 de 78 y 0 de 73). La excitación de 1/6 no lleva carga eléctrica ni color.
- **Qué fermión va con cada estado de 1/6.** Los ángulos son los mismos en el vector y en los dos espinores: 0, 1/6, 1/6, 1/3. Por eso hay una descripción en la que las variables fermiónicas son un espinor de SO(8). Bosones y fermiones tienen entonces las mismas frecuencias, el vacío vale 0 y queda un modo cero complejo, que lleva helicidad 1/2. Vacío y modo cero ocupado son justo el escalar y el fermión de la tabla. El escalar de 1/6 va, pues, con el vacío de Ramond de una mano. Los dos bosones de 1/6 no tienen compañero: en su clase los recuentos son 1, 2, 4 y en la espinorial opuesta 0, 1, 4 (niveles −1/6, 0, 1/6).
- **En esa descripción el 1/6 no aparece como coste.** El coste 1/6 y el vacío −1/6 son la contabilidad del sector NS. Lo que no depende de la descripción es el multiplete quiral.

**Los seis sectores.** Sector 0: excitación 1/2 (gravitón, fuerzas y materia sin girar). Sector 1: excitación 1/6. Sector 2: el vacío NS ya tiene masa cero. Sector 3: el vacío NS también, con las dos manos antes de unir los dos lados. Los sectores 4 y 5 son las antipartículas de 2 y 1.

### La permutación 6A: por qué allí salen dos escalares

| | Giro (1/6, 1/6, 1/3) | Permutación 6A, con dos ciclos de 3 a la derecha |
|---|---|---|
| Quién da el 1/6 izquierdo | nadie; la carga P² = 2 | los bosones de los dos ciclos de 6: dos estados |
| Quién da el 1/6 derecho | el fermión del plano de 1/3: uno | un fermión por cada ciclo de 3: dos |
| Fermiones de masa cero | una mano | las dos manos |
| Planos sin girar a la derecha | uno, el espacio-tiempo | dos |
| Carga | siempre, del lado izquierdo | ninguna, a momento interno cero |
| Física | materia quiral | escalares neutros y sus compañeros, sin quiralidad |

La diferencia está en el plano de más que queda quieto. Ese plano da al fermión un segundo par de modos cero, y con él la otra mano. En la permutación, el fermión de 1/6 **es** el que aporta el término 1/144. En el giro no.

## 3. Los cuatro términos, uno a uno

**Corrección a la pista.** Las energías están bien. Pero el estado de masa cero no lo crea el plano que aporta −1/72 y −1/144. Lo crea el fermión del plano de 1/3, cuyos aportes son **+1/72 y +1/144** y compensan los del segundo plano de 1/6.

| Término | Campo (mitad derecha) | Qué crea | ¿Lleva carga gauge? | Si se quitara |
|---|---|---|---|---|
| 1/24 | posición en las 2 direcciones transversales | movimiento por el espacio, con momento continuo | no | no habría espacio donde propagarse |
| 1/48 | fermión compañero, frecuencia 1/2 | gravitón y fuerzas (con el lado izquierdo); en Ramond, el espín 1/2 | no; lleva helicidad | ni polarización de las fuerzas ni fermiones |
| 1/72 | fermión de un plano girado 1/6, frecuencia 1/3 | nada de masa cero; estados del primer nivel con masa | no; carga interna de giro | el sector pierde el ajuste con la izquierda y desaparece entero |
| 1/144 | bosón del mismo plano, frecuencia 1/6 | dos estados de masa cero que la proyección elimina; con el fermión de 1/6, el primer nivel con masa | no | lo mismo; además el plano recupera movimiento libre |
| +1/144 (compensado) | fermión del plano girado 1/3, frecuencia 1/6 | **el escalar de masa cero** | no; carga interna de giro | se pierde la materia del sector |

Quitar un campo del plano girado mueve el vacío 1/72 (los dos bosones) o 1/36 (los dos fermiones). Las energías izquierdas de ese sector son múltiplos de 1/6, así que nada encaja. En M30 perder el sector 1 deja sin anular la anomalía de color: los cuatro sectores suman 13 − 2 − 13 + 2 = 0 en unidades de un triplete.

**Partículas nuevas concretas.** El primer nivel con masa del sector 1 está en energía 1/6: α′M²/4 = 1/6. Es 1/√6 = 0,41 veces la masa del primer nivel normal de la cuerda. A la derecha hay cuatro escalares y cuatro fermiones, dos de cada mano: **dos copias, una por cada plano de 1/6**. En M30 hay 288 estados izquierdos que encajan sin oscilador izquierdo (`core_mode_heavy.py`): tipos quark, leptón, Higgs y neutros. Hay también singletes de color con hipercarga −1/3, todos con carga oculta. No he contado los que llevan oscilador izquierdo.

## 4. Qué partículas conocidas se hacen con el 1/6

`core_mode_matter.py`, sobre cuerdas guardadas. Números netos (partícula menos espejo); L neto significa L + Hd − Hu. *Numerical.*

| | Sector 0 (excitación 1/2) | Sector 1 (**1/6**) | Sector 2 (vacío) | Sector 3 (vacío) | Total |
|---|---|---|---|---|---|
| M30: Q | 4 | **−2** | 1 | 0 | 3 |
| M30: u | 0 | **0** | 5 | −2 | 3 |
| M30: d | −5 | **−2** | 10 | 0 | 3 |
| M30: e | −2 | **−2** | 7 | 0 | 3 |
| M30: L | 0 | **−6** | 5 | 4 | 3 |
| M43: Q | 0 | **1** | 2 | 0 | 3 |
| M43: u | 0 | **1** | 1 | 1 | 3 |
| M43: d | 0 | **2** | 1 | 0 | 3 |
| M43: e | 0 | **1** | 1 | 1 | 3 |
| M43: L | −1 | **1** | 3 | 0 | 3 |

- **M43:** el sector de 1/6 da en neto una Q, una u, dos d, una L y una e. Es una familia con una d de más.
- **M30:** da sobre todo antimateria neta: dos anti-Q, dos anti-d, dos anti-e. También tiene ocho Hu, dos L y seis e.
- **Conclusión:** la excitación de 1/6 no es una partícula concreta. Fija la mano, no la carga. El 1/6 de la frecuencia **no** es el 1/6 de la hipercarga de Q: en M30 ninguna Q nace en ese sector.
- **Los Higgs** están en los dos lados: en M30 hay 8 Hu en el sector 1 y 10 en el 2; en M43, 1 en el sector 0 y 2 en el 2.

**La interacción.** A tres campos, un estado de 1/6 solo se acopla con uno del sector 2 y otro del 3. Son 234 términos de 640 en M30 y 130 de 264 en M43, y no hay ninguno de otro tipo con el sector 1. Los números de sector suman 1/6 + 1/3 + 1/2 = 1. Es la cuenta de la conversación original, aquí como regla de conservación de orden 6. Vale para cualquier giro de orden 6 con estos ángulos.

## 5. ¿Es el paso 10 → 4 la misma operación que 26 → 10?

**Cómo aparece el 1/2 dentro del 24.** Leído en Englert, Houart y Taormina, hep-th/0203098, ec. 3 a 7. Se compactan 16 bosones en la red E8 × SO(16). Se quitan 12, los de E8 × SO′(8), y se conserva de ellos un modo cero de peso 1/2, «necesario para eliminar la energía −12/24». Las rotaciones del espacio pasan a ser las diagonales con el SO(8) interno que queda. Así una carga interna semientera se vuelve espín 1/2. El 1 se ha partido en 1/2 congelado y 1/2 libre.

**Tres candidatas para el paso siguiente:**

| Operación | 1 → 2 | 2 → 3 | ¿La misma? |
|---|---|---|---|
| Permutar los 24 bosones | parejas; vacío −1/2 | parejas y tríos; vacío −1/6 | sí, pero no da fermiones en ningún paso |
| Congelar una parte | 12 unidades en peso 1/2 | 8 unidades en peso 1/3 | mismos números; **falla con el gravitón** |
| Girar planos internos | – | un sector de la misma supercuerda | no: no se quita nada y el sector del gravitón sigue con su 1/2 |

**La prueba de congelar** (`core_mode_freeze.py`). Tomo las dos direcciones con sus fermiones, que cuentan 3, y un campo cúbico: el modelo mínimo N = 2 con W = Φ³, que cuenta 1 y cuyo primer campo pesa 1/6. Total, 4.

1. **Por qué uno solo.** Con n direcciones y m campos cúbicos, el tamaño es 3n/2 + m. Con primera excitación 1/6 hace falta 3n/2 + m = 4, y con n mayor que 0 la única solución es n = 2, m = 1. Con 1/2 la condición es 3n/2 + m = 12, y salen (8, 0), (6, 3), (4, 6), (2, 9): las compactificaciones conocidas de la supercuerda. *Deducido, si se acepta la unidad cúbica.*
2. **Control, paso 2.** Tras imponer supersimetría queda una sola clase, V8 − S8. Es invariante por sí misma, y contiene el vector.
3. **Paso 3.** Quedan **tres** clases, y el cambio de τ a −1/τ las mezcla con la matriz de orden tres:

| Clase | Estados más ligeros (helicidad) | Energía |
|---|---|---|
| W | ±1 y ±1/2 (el vector y su compañero) | **+1/3** |
| A | 0 y −1/2 (materia de una mano) | **0** |
| Ā | 0 y +1/2 (su antimateria) | **0** |

- **Lo que sale bien:** A y Ā tienen el mismo contenido de masa cero que el sector de 1/6 y su conjugado. Nadie ha puesto la quiralidad.
- **Lo que falla:** la única combinación invariante es A − Ā. El signo menos afecta también a escalares, así que no se explica por la estadística y no sirve de teoría por sí sola. W queda fuera.
- **Qué necesita W.** Le falta −1/3, que es la energía de las 8 unidades en su vacío. La gravedad pide esa parte en el vacío y la materia la pide en 1/3. Si se conservan las 8 unidades se vuelve a la supercuerda de siempre, con 12 a la derecha: D = 4 y un interior de tamaño 9.

La matriz de las tres clases es la de SU(3) a nivel uno. Es la misma que hep-th/9907131, ec. 46, da para tres campos cúbicos juntos, que forman un plano interno. *Literature para esa parte.*

**Veredicto.** Con lo construido, 2 → 3 se parece a 1 → 2 en los números y no es la misma operación. Queda una pista concreta. En el paso 2 lo nuevo es un signo. En el paso 3 lo nuevo son tres clases con suma módulo 3: W es la neutra, A más A da Ā, y A más Ā da W. *Heuristic como ley física.*

**Otra jerarquía publicada.** Berkovits y Vafa, hep-th/9310170, ven la cuerda bosónica como un vacío especial de la supercuerda N = 1, y esta como uno de la N = 2. Va en sentido contrario a congelar y es sistemática. No he comprobado si su tercer escalón tiene relación con el nuestro.

## 6. Límites

- Todo el apartado 2 usa la supercuerda y campos libres. La supersimetría está puesta en el giro. Sin ella, los dos bosones de 1/6 y el taquión pueden volver en otros sectores.
- «Una sola mano» vale para cualquier giro que no deje quieto ningún plano interno, no solo para 1/6. Es un hecho conocido. Lo propio del 1/6 es la coincidencia de los dos mínimos (Astra) y la regla 1/6 + 1/3 + 1/2.
- La tabla del apartado 4 depende de cada cuerda. Son dos ejemplos.
- La prueba de congelar se ha hecho con un solo candidato para el tamaño 4. Otro de igual tamaño podría dar otras clases.
- Que A coincida con el sector 1 vale para la masa cero. Los niveles con masa son distintos.
- Relacionado y anterior: R1101 (1/6 como fermión de un ciclo de 3) y `notes/core-10.md` (campos cúbicos en cada plano). Con core-order3 comparto las tres clases del apartado 5; el operador es suyo.

## 7. Comprobaciones hechas

- Igual número de escalares y fermiones en cada nivel calculado: hasta 1/3 en el sector 1, nivel cero en los demás.
- 6A: 1, 2 y 7 estados a energías −1/6, 0 y 1/6, como cuenta Astra.
- Condición t3 = t1 + t2 en 3 183 ternas de ángulos.
- M30: 448 campos, k_Y = 3, 640 términos cúbicos. M43: 368 campos y 264 términos, como en `guarded-build`. Anomalía de color nula en las dos.
- La matriz de las tres clases, exacta y además numérica: error 1·10⁻¹⁶.
- No he corrido pytest ni Lean.

## 8. Entradas propuestas para el registro

| ID | Título | Estado |
|---|---|---|
| R10700 | In the (1/6, 1/6, 1/3) sector the massless 1/6 state is the fermion mode of the plane turned by 1/3; both boson modes and the tachyon are projected out | symbolic |
| R10701 | The 1/6 scalar pairs with one Ramond ground state of a single helicity: one chiral multiplet | symbolic |
| R10702 | The NS vacuum equals minus the first fermion mode if and only if t3 = t1 + t2; this does not single out 1/6 | symbolic |
| R10703 | The 6A partner sector has two scalars and both helicities because a second plane stays unturned | symbolic |
| R10704 | Role of the four terms 1/24, 1/48, 1/72, 1/144 in the turned sector | symbolic |
| R10705 | The first massive level of the 1/6 sector has mass 1/sqrt(6) of the first string level and comes in two copies | symbolic |
| R10706 | Known particles by sector in M30 and M43: the 1/6 excitation fixes the helicity, not the charge | numerical |
| R10707 | Three-field couplings of the 1/6 states in M30 and M43 are only of the type 1/6 + 1/3 + 1/2 = 1 | numerical |
| R10708 | Massless states of the 1/6 sector of M30 and M43 are all charged and have no left oscillator | numerical |
| R10710 | With superstring directions and cubic fields as units, first excitation 1/6 allows only two directions and one cubic field | symbolic |
| R10711 | Freezing c = 8 at weight 1/3 leaves three classes mixed by the SU(3) level-one matrix; the only invariant is A − Ā | symbolic |
| R10712 | The frozen third step keeps a massless chiral multiplet and loses the massless vector, unlike 26 -> 10 | symbolic |

R10709, R10713 y R10714 quedan libres.

## 9. Siguiente paso exacto

Buscar un álgebra de la superficie con las tres clases W, A y Ā en la que W baje de +1/3 a 0 sin añadir a mano las 8 unidades. Primera prueba, barata: escribir las condiciones de ligadura de esa álgebra y ver si sus fantasmas aportan −1/3 en la clase W y 0 en A. Si aportan lo mismo en las tres clases, esta vía queda descartada. Encaja con core-order3.

## Nota al integrar (29 de diciembre, integración 58)

R10709, R10713 y R10714 siguen libres. La parte 5 pedía saber si los fantasmas de un álgebra de orden tres pueden bajar la clase W: con fantasmas libres, no (R10749, `core-order3.md`).

## Nota al integrar (29 de diciembre, integración 59)

- El campo cúbico no hay que ponerlo a mano: es la carga común de los tres planos internos (R10782).
- El signo menos de A − Ā no es un defecto. Los escalares se cancelan en todos los niveles, y la combinación cuenta materia menos antimateria (R10785).
- La pérdida del gravitón (R10712) es de la construcción congelada. En la cuerda cerrada, el gravitón y la materia de 1/6 están juntos (R10788).

## Nota al integrar (29 de diciembre, integración 60)

- Las clases W, A y Ā suman 0 módulo 3 solo donde se encuentran tres campos (R10946). Lo exacto es la potencia, módulo 6 (R10940).
- Las dos copias del primer nivel con masa forman un doblete exacto (R10945).
