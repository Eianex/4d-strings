**Decisión en 4D que cambia: «8 compartidas + 16 de carga» no se añade a la ley como requisito, porque lo cumple toda cuerda de esta clase. Lo que sí separa el 5 y el 2 × 3 de los demás órdenes es otra condición, y es impuesta: que un solo cuanto, sobre vibraciones libres, pague el vacío. Entre el 5 y el 2 × 3 decide la materia observada.**

# core-eight: 24 = 8 + 16

Línea opus-5.5-high (Opus 5.6), 29 de diciembre de 2026. IDs R11220 a R11232, solo propuestas. Rama `opus-5.5-high/core-eight`. Un autor, sin revisar, nivel árbol. Programa: [core_eight.py](../scripts/core_eight.py), unos veinte segundos; salida en [core_eight.txt](../data/core_eight.txt).

## 1. En una página

**La pregunta.** El lado izquierdo de la cuerda tiene 24 vibraciones. La operación de orden 2 × 3 las junta en 8 ciclos: 8 movimientos conjuntos y 16 relativos. El lado derecho de la supercuerda tiene 8 direcciones. ¿Puede la cuerda exigir «8 con 8, y 16 de carga», y elegir así el 2 × 3?

**Respuesta: la cuerda lo exige siempre, y por eso no elige nada.** Por pasos:

1. **Contado como direcciones quietas, el 8 es de la escritura.** La misma cuerda con exp(2πiY) en los dos E8 se escribe de 48 × 48 = 2304 maneras. Las direcciones izquierdas quietas van de 8 a 24. Solo una escritura da 8.
2. **Contado como torres, el 8 es de la cuerda.** Una *torre de paso s* es una vibración con todos sus armónicos: s, 2s, 3s… Si los estados de una clase girada se cuentan con torres, dos números salen fijos para **cualquier** operación que no toque el toro izquierdo:

        número neto de torres  =  8
        suma de sus longitudes =  24        (longitud = 1 ÷ paso)

3. **De dónde salen.** El 24 dice a qué ritmo crece el número de estados pesados, y ese ritmo es el mismo en todas las clases. El 8 son las vibraciones cuyas cargas no se están contando: 24 − 16. Las 16 de los E8 suman cero torres netas, giren como giren.

El 8 = 8 tiene por tanto una causa, y es la supercuerda. Vale igual para el orden 1, el 2, el 3 o el 5.

**Qué hay que añadir para que salga el 2 × 3.** Dos frases, impuestas:

- (a) todas las torres suman, ninguna resta. Es decir, los estados se fabrican solo con vibraciones libres;
- (b) un solo cuanto de la torre más fina paga el vacío. Es la regla de los tres pasos: **primer escalón = suma de los pasos ÷ 24.**

Con 8 torres y longitud total 24 hay 186 repartos. Cumplen (b) exactamente **dos**:

| Orden | Torres (longitud^número) | Cuenta | Giro derecho | Qué da |
|---|---|---|---|---|
| 5 | 1⁴ 5⁴ | 4 × (1 + 1/5) ÷ 24 = 1/5 | (0, 0, 1, 2)/5 | D = 6, taquión, sin supersimetría |
| **2 × 3** | **1² 2² 3² 6²** | **2 × (1 + 1/2 + 1/3 + 1/6) ÷ 24 = 1/6** | **(0, 1, 1, 2)/6** | **D = 4, estable a nivel árbol, materia de una mano** |

No he supuesto «el mismo número de cada longitud», ni que las longitudes dividan al orden, ni que haya una permutación. Sale solo. El 5 cae por un hecho observado: su giro deja un plano interno quieto, y entonces cada partícula tiene un gemelo de la otra mano con sus mismas cargas.

**Y el 1/6 no desaparece con la materia de una mano.** En la cuerda con exp(2πiY) en los dos E8, los 612 estados netos sin masa están **un solo cuanto por encima del suelo de su clase**:

| Clase | Suelo | Cuanto que paga | Estados netos |
|---|---|---|---|
| sin girar | −1 | 1 | 234 |
| 3 | −1/2 | 1/2 | 72 |
| 2 | −1/3 | 1/3 | 234 |
| 1 | −1/6 | **1/6** | 72, con quarks (3, 2) |

El cuanto es el de una fuerza de E8 que la operación rompió. En M51 y M30, con tres familias, eso se pierde: **ningún quark de las familias paga 1/6**.

| Enunciado | Tipo | Confianza |
|---|---|---|
| Supercuerda a la derecha; E8 × E8; una operación; toro izquierdo quieto | IMPUESTO | – |
| 8 torres netas y longitud total 24, con cualquier elemento, si la cuenta es de torres | DEDUCIDO | *simbólico* |
| (a) solo torres que suman; (b) un cuanto paga el vacío | IMPUESTO | – |
| Con (a) y (b), solo 1⁴ 5⁴ y 1² 2² 3² 6² | DEDUCIDO | *simbólico, lista completa* |
| La materia se distingue de su antipartícula a igual mano | OBSERVADO | medido en 4D |
| Entonces 2 × 3, giro (0, 1, 1, 2)/6 y D = 4 | DEDUCIDO de lo anterior, con supersimetría a la derecha | *simbólico; usa R10729 y R2451* |

**Lo primero que falla:** nada obliga a (a) y (b). M51 y M30 no las cumplen: sus dos primeros niveles, 15 y 12, y 2 y 7 (`core-match`), no son los de un producto de torres.

## 2. El requisito, y qué parte es de la cuerda

**Enunciado en versión escritura:** «la rotación izquierda deja quietas justo 8 direcciones». Reparto de las 2304 escrituras, por direcciones quietas:

| Quietas | 8 | 9 | 10 | 12 | 16 | 17 | 20 | 23 | 24 |
|---|---|---|---|---|---|---|---|---|---|
| Escrituras | 1 | 4 | 10 | 61 | 332 | 372 | 181 | 8 | 1 |

La cuerda, sus interacciones y su vacío −1/6 son los mismos en todas (R11062). El requisito cae.

**Candidatos invariantes:**

| Candidato | Valor | ¿Elige el 2 × 3? |
|---|---|---|
| Rango de las fuerzas que quedan | 16 en los E8, **22 en total** | no: igual para todo elemento sin giro izquierdo |
| Direcciones izquierdas menos derechas | 24 − 8 = 16 | no: vale en toda cuerda de este tipo |
| Existe una escritura con las 16 cargas girando | sí | no: hay 30 rotaciones así por bloque, de orden 2 a 30 |
| Torres netas de todos los pasos | 8 | no: vale siempre |
| Torres netas de paso 1 | 2 | no es el espacio (`core-match`) |
| **(a) + (b)** | se cumple | **sí, salvo el 5** |

Dos avisos sobre «8 compartidas y 16 de carga»:

- *Las cargas son 22, no 16.* Con el giro solo a la derecha, las seis direcciones izquierdas del toro no giran y también llevan carga.
- *Emparejadas de verdad con la derecha quedan 2.* Las otras seis tienen compañera derecha que gira. Eso es lo que quita los tamaños del toro.

**Demostración de 8 y 24.** Sea Z la cuenta de una clase girada, con las ocho vibraciones libres y las cargas de E8 × E8, a carga de toro cero.

1. El intercambio de las dos direcciones de la hoja de mundo (τ → −1/τ) lleva Z a la cuenta sin girar, con la operación insertada. Esa cuenta empieza siempre en el vacío, a energía −1, con coeficiente 1.
2. Las ocho vibraciones libres aportan 1/η(τ)⁸, de peso −4. Las cargas de E8 × E8 aportan peso 0, porque su suma de 16 cargas (peso +8) compensa sus 16 vibraciones (peso −8).
3. Si Z es un producto de torres de longitud d, m(d) de cada una, su peso es −(suma de m) ÷ 2 y su límite empieza en −(suma de d × m) ÷ 24.
4. Igualando: suma de m = 8 y suma de d × m = 24. ∎

Las longitudes tienen que ser enteras si todas las torres suman: una no entera daría energías no enteras en la cuenta sin girar. *Simbólico.* Comprobado con las 30 rotaciones de E8 que no dejan nada quieto: 0 torres netas y longitud 8 por bloque.

**Dónde está D.** Si se cuentan **todas** las cargas, también las del toro, quedan D − 2 torres netas. El número de estados izquierdos de energía n crece como

        n^(−(D + 1)/4) × e^(4π√n)

Los exponentes son 27/4, 11/4 y 5/4 para D = 26, 10 y 4. *Simbólico; fórmula asintótica conocida, derivada aquí y no citada.* Es un lugar donde D se lee sin escritura. **Se lee, no se deduce.**

## 3. Los patrones con 8 ciclos

**Lista a mano.** Pido 8 ciclos y el mismo número de cada longitud. Entonces la longitud media es 24 ÷ 8 = 3.

1. Una sola longitud: 3.
2. Dos longitudes que suman 6: 1 + 5, 2 + 4.
3. Cuatro longitudes distintas que suman 12: 1 + 2 + 3 + 6, 1 + 2 + 4 + 5.
4. Ocho distintas suman al menos 36. No caben.

Son cinco, no dos. Pedir que aparezcan **todos** los divisores del orden deja el 5 y el 2 × 3: (1 + 5) ÷ 2 = 3 y (1 + 2 + 3 + 6) ÷ 4 = 3.

| Patrón | Vacío izquierdo | Giro derecho compañero | D | ¿Taquión? | ¿Supersimetría? | ¿Materia distinta de su antimateria? |
|---|---|---|---|---|---|---|
| 3⁸ | −1/9 | (0, 1, 2, 4)/9 | 4 | **sí**, −1/9 en los dos lados | no | no mirado |
| 1⁴ 5⁴ | −1/5 | (0, 0, 1, 2)/5 | **6** | **sí**, −1/5 en los dos lados | no | **no**: en D = 6 es imposible |
| 2⁴ 4⁴ | −1/8 | (0, 1, 2, 3)/8 | 4 | no | sí | **no**: 720 campos, 0 netos |
| **1² 2² 3² 6²** | **−1/6** | **(0, 1, 1, 2)/6** | **4** | **no** | **sí** | **sí**: 692 campos, 612 netos (R10765) |
| 1² 2² 4² 5² | −13/80 | ninguno | – | – | – | los niveles no casan |

Las filas valen para un solo generador, con el toro izquierdo quieto y sin desplazamientos añadidos.

- **El orden 5.** La red es E8 × E8 × A4 a la izquierda y A4 a la derecha. En cada E8 quedan SU(5) × SU(5). El estado más ligero de cada clase girada tiene −1/5 a la izquierda y −1/5 a la derecha, y sobrevive: 5 × 5 = 25 copias en cada una de las cuatro clases. *Simbólico.* Es inestable aun antes de mirar la materia.
- **Por qué sobrevive.** En la clase del propio generador, la condición de proyección es la misma que casar niveles. Dos suelos iguales, si el signo de la supercuerda admite el derecho, dan siempre un estado físico. Con supersimetría ese signo lo quita.
- **El orden 4 es el contraejemplo a tener en cuenta.** Es una cuerda completa de D = 4, sin taquión ni anomalía, con 8 ciclos y dos longitudes repartidas por igual. Fuerzas SU(8)² × SU(2)² × SO(12). Lo que la aparta es (b): su primer cuanto es 1/4 y su vacío −1/8. Además no distingue mano. *Numérico.*
- **El 1² 2² 3² 6² sale de dos parejas de elementos**, no de una: exp(2πiY) en los dos E8, y SU(9) en uno con otro elemento de orden seis en el otro. La segunda es la pareja asimétrica de Astra (R2453). La cuenta de estados no las distingue.

**Las 465 parejas de rotaciones completas de E8.** Solo 31 tienen todas las torres sumando. De ellas cumplen (b) la del 5 y las dos del 2 × 3.

**Si quito el 8 y dejo solo (b)**, hay 13 patrones de 24: además del 1, 2, 3, 5 y 2 × 3 están el 4 (dos), 7, 8, 11, 14, 15 y 23. El 8 hace trabajo de verdad: los reduce a dos.

## 4. Los tres pasos en este idioma

| Paso | Lado | Torres netas | Longitud total | Solución de «un cuanto paga el vacío» |
|---|---|---|---|---|
| 1 | bosónico | 24 | 24 | 24 de paso 1; es la única: **1** |
| 2 | derecho, con fermiones | 8 | **12** | 8 × (1 + 1/2) ÷ 24 = **1/2** |
| 3 | izquierdo, con 16 cargas | 8 | 24 | 1⁴ 5⁴ o 1² 2² 3² 6²: 1/5 o **1/6** |

**Es una sola regla con dos datos que cambian en cada paso.** La regla es (b). Los datos son cuántas torres netas hay y a qué ritmo crecen los estados.

- Del paso 1 al 2 cambian los dos. Los fermiones bajan el 24 a 12. Con solo torres que suman, 8 torres de longitud total 12 no tienen solución. **El paso 2 necesita fermiones.**
- Del 2 al 3 no se inventa nada nuevo: el 8 viene de la supercuerda y el 24 del lado bosónico. **El paso 3 es la mezcla de los dos anteriores.** Es la heterótica, conocida.
- El paso al D es distinto cada vez. En el 1 y el 2 las torres netas son D − 2. En el 3, a carga de toro cero, son 8 = 2 de espacio + 6 de toro. El 2 del espacio lo pone el giro derecho.

Son pues una regla para la energía y dos para la dimensión.

## 5. Qué queda del 1, 1/2, 1/6 con materia de una mano

Para cada estado neto sin masa busco un estado de su misma clase, más bajo, al que se llega quitando **un solo cuanto de una fuerza cargada** de la cuerda de partida. Anoto el mayor cuanto posible. «Nada» quiere decir que no hay ninguno: el estado paga solo con carga.

| Cuerda | Suelos de g, g², g³ | Pagan 1 | 1/2 | 1/3 | 1/6 | Nada | Desde el suelo de su clase |
|---|---|---|---|---|---|---|---|
| exp(2πiY) en los dos E8 (612) | −1/6, −1/3, −1/2 | 234 | 72 | 234 | 72 | 0 | **612 de 612** |
| M51 (326) | −1/2, −1/3, −1/2 | 48 | 28 | 48 | 12 | **190** | 124 |
| M30 (424) | −1/3, −1/3, −1/3 | 80 | 0 | 200 | 36 | **108** | 280 |

**Los quarks conocidos y el Higgs:**

| | M51 | M30 |
|---|---|---|
| Q del quark pesado | clase 0, paga 1 | clase 2, paga 1/3 |
| Los otros Q | clase 2, nada; más parejas con 1/2 o nada | clase 0, paga 1 |
| u del quark pesado | clase 3, paga 1/2 | clase 2, 1/3 o nada |
| Higgs de los up | clase 3, paga 1/2, para el término pesado | clase 2, 1/3 o nada, para el término pesado |
| ¿Algún Q, u o d de las familias paga 1/6? | **no** | **no** (sí 4 espejos de los d de más) |
| Quién paga 1/6 | 2 de los e y 1 de los L | 8 de los Higgs en la clase 1 |

La identidad del quark pesado es de `core-level2` y `core-top`; aquí solo leo su clase y su coste.

**Lectura.**

1. `core-strands` encontró que en A₂¹¹ la mano y el −1/6 se excluyen. **No es general.** Con exp(2πiY) la materia tiene una sola mano, lleva carga y paga 1/6 en la clase 1.
2. Los cuantos 1, 1/2, 1/3 y 1/6 son las cuatro clases de una misma cuerda. El 1, el 1/2 y el 1/6 de la ley aparecen juntos en ella, además de ser tres pasos. *Observación.*
3. Lo que rompe la regla es lo que se añade para bajar a tres familias (h en M51) u otro elemento (M30).

## 6. La ley en cuatro pasos

| Paso | Impuesto | Observado | Deducido | Contraejemplo |
|---|---|---|---|---|
| 1. 24 vibraciones: 24 × 1 ÷ 24 = 1, D = 26 | cuerda cerrada bosónica | – | el 24 | – |
| 2. Un lado con fermiones: 8 × (1 + 1/2) ÷ 24 = 1/2, D = 10 | que el espín venga de ese lado | electrones | el 8; con torres que solo suman no hay solución | – |
| 3. El otro lado conserva 24 y le quedan 8 torres; una operación, solo torres que suman, un cuanto paga | **(a) y (b)**, E8 × E8, toro izquierdo quieto | – | orden 5 o 2 × 3, con vacío 1/5 o 1/6 | sin (b): el orden 4 de la sección 3 |
| 4. La materia se distingue de su antimateria | supersimetría a la derecha, un giro | medido en 4D | fuera el 5; 2 × 3, giro (0, 1, 1, 2)/6, D = 4 | M51 y M30 tienen esa materia y no cumplen (b) |

**Qué gana la ley.** La cuenta 24, 8, 1/6 tiene ahora una cadena con causa para el 8 y con una lista completa detrás del 2 × 3. Antes pedía una permutación o el elemento de la hipercarga. **Qué le falta.** Una razón para (a) y (b), y tres familias dentro de ella.

## 7. Correcciones y límites

- **`core-strands`, sección 7 y siguiente paso.** «No sé si es más que una coincidencia»: no es coincidencia, es forzoso, pero para toda operación. Y pedir 8 ciclos no deja solo el 5 y el 2 × 3: hay 186 patrones, cinco con reparto igual.
- **A la idea del encargo:** «las 16 son las cargas» vale para los E8; las cargas de la cuerda son 22.
- **`core-strands`, «la excitación de 1/6 desaparece en cuanto la materia tiene una sola mano»:** cierto en A₂¹¹, falso en general.
- (a) es fuerte: pide que la cuenta de una clase sea un producto de torres. De las cuerdas guardadas que he mirado solo lo cumple la de exp(2πiY).
- El resultado es para una operación con el toro izquierdo quieto. No cubre M50, que lo gira, ni cuerdas con un segundo elemento.
- La tabla de la sección 5 depende de qué operación se toma como g y de qué red de partida. En M51 es la red ya cambiada por h.
- No he probado que toda pareja de elementos con 1² 2² 3² 6² sea una de las dos halladas: la búsqueda cubre las rotaciones completas de E8.
- El 3⁸ lo descarto por su taquión sin construir su lista de campos.
- El paso 4 de la ley hereda las hipótesis de R10729 y R2451, y un dato medido en cuatro dimensiones. Encaja; no explica por qué hay cuatro.
- `four` usa el programa de `core-join`, incluido aquí sin cambios. `quarks` necesita para M51 los programas de la rama `core-level2`.
- Ejecutado: `core_eight.py all` y `ruff` sobre ese archivo. Ni pytest ni Lean.

## 8. Registro propuesto

| ID | Título | Estado |
|---|---|---|
| R11220 | The 2304 writings of exp(2 pi i Y) in both E8 leave from 8 to 24 left directions still, 8 in only one: '8 collective and 16 relative motions' belongs to the writing | symbolic, complete list |
| R11221 | If the states of a turned class of E8 x E8 with an unturned left torus are counted by free towers, their net number is 8 and their total length is 24 for every inner element: weight and leading exponent under tau -> -1/tau | symbolic; checked on the 30 elliptic rotations |
| R11222 | Counting all charges the net number of towers is D - 2; the number of left states at level n grows as n^(-(D+1)/4) exp(4 pi sqrt n), exponents 27/4, 11/4, 5/4 for D = 26, 10, 4 | symbolic |
| R11223 | The patterns of 24 strands with 8 cycles and equal numbers of each length are 3^8, 1^4 5^4, 2^4 4^4, 1^2 2^2 3^2 6^2 and 1^2 2^2 4^2 5^2; only those of order 5 and 6 use every divisor | symbolic, complete list |
| R11224 | Of the 186 patterns of 24 with 8 cycles, only 1^4 5^4 and 1^2 2^2 3^2 6^2 have a vacuum energy paid by one quantum of the longest cycle | symbolic, complete list |
| R11225 | Of the 465 pairs of elliptic elements of E8, 31 have only positive towers and three of them obey that rule: SU(5)^2 twice, exp(2 pi i Y) twice, and the asymmetric pair SU(9) with an element of order six | symbolic, complete list |
| R11226 | The order 5 string on E8 x E8 x A4 with right turn (0,0,1,2)/5 has D = 6, no supersymmetry and tachyons of energy -1/5 on both sides, 25 in each of the four turned classes | symbolic |
| R11227 | (SU(8) x SU(2)) in both E8 with right turn (0,1,2,3)/8 on D6 is a tachyon-free, anomaly-free D = 4 string with pattern 2^4 4^4 and 720 fields, all with an opposite | numerical |
| R11228 | Pattern 3^8 needs the right turn (0,1,2,4)/9, which has no supersymmetry and equal energy -1/9 on both sides: tachyon in D = 4 | symbolic |
| R11229 | Eight towers of total length 12 with positive numbers never obey the rule: step 2 needs fermions | symbolic, by hand |
| R11230 | With exp(2 pi i Y) in both E8 all 612 net massless states lie one quantum of a broken force above the floor of their class: quanta 1, 1/6, 1/3, 1/2 in classes 0, 1, 2, 3 | numerical, exact lattice data |
| R11231 | In M51 and M30 only 124 of 326 and 280 of 424 net states do so; no Q, u or d of the family kinds pays 1/6 | numerical, stored strings and readings |
| R11232 | CORRECTION to the reading of R11185: the exclusion between vacuum -1/6 and one-handed charged matter is special to A2^11 | numerical (R11230) |

R11233 a R11239 quedan libres.

**Siguiente paso.** Una pregunta sobre (b): ¿se puede pedir que **toda** la materia neta esté a un cuanto del suelo de su clase, como en exp(2πiY), y tener tres familias? Basta leer las 441 cuerdas guardadas de `core-families` con esa prueba. Si alguna la pasa, sería mejor laboratorio de la ley que M51.

**Mapa.** Cuerda de orden 4 con SU(8)² (720 campos): apartada, sin materia de una mano. Los demás modelos no cambian de estado.

## Nota al integrar (29 de diciembre, integración 63)

- **Corrección de `core-441` (R11242) a R11230:** los 612 de 612 valen en dos de las cuatro madres de la cuerda; en las otras dos, 0.
- **Corrección a R11231:** los 124 de 326 de M51 y «ningún quark paga 1/6» valen para la madre guardada. Desde E₈ × E₈ × E₆ son 244 y algún quark paga 1/6. La regla no sirve a favor ni en contra de una cuerda.
