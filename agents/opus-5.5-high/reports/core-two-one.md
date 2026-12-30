**Decisión en 4D que cambia: «tres familias, una distinta» deja de contarse como consecuencia de 2 × 3. La lectura falla como origen del número tres: el 2 nunca reparte un grupo de tres en 2 + 1; de cada grupo se queda con dos o con una y tira el resto. Lo que sí sale del tercer paso, en toda cuerda con este giro, es que las tres no pueden ser iguales por copias. Para M56 da una instrucción concreta: encender el neutro 25, que puede dar masa al charm.**

> **Nota del 30 de diciembre de 2026, integración 70.** La instrucción para M56 cae. El término con el neutro 25 existe y es fuerte (9,931; R11961), pero el 25 no puede encenderse con D = 0 y W hasta cuatro campos en ninguna de las 192 paridades buenas (R11962, `core-charm56`). Los mínimos por cargas son cotas: un término permitido puede valer cero (R12062).

> **Nota del 30 de diciembre de 2026, integración 71.** El paso «3 + 3 = 6 pasa a 2 + 1 = 3» es un caso de cuatro. La regla exacta es N(g) = N(g²)/2 + D, y tres familias salen también de 0, 3 o 9 (R12100 a R12102, `core-fourth`).

# core-two-one: ¿hacen las familias el 3 y el 2 del tercer paso?

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. CORE-63. IDs R11940 a R11952, solo propuestas. Rama `opus-5.5-high/core-two-one`. Un autor, sin revisar, a nivel árbol y con supersimetría. Programa: [core_two_one.py](../scripts/core_two_one.py). Salidas: [core_two_one.txt](../data/core_two_one.txt) y [core_two_one.json](../data/core_two_one.json).

## 1. En una página

**Lo que se vio.** En M56 las tres Q viven en la clase del giro aplicado dos veces, la de orden 3. Allí hay tres puntos fijos. Dos Q son iguales y una va suelta. La idea era: el 3 da tres copias, el 2 las parte en 2 + 1, y eso son las tres familias.

**La cuenta, por pasos.**

1. **El 3 solo.** Pongo los tres puntos en un círculo: 0, 1, 2. Una partícula puede estar en cualquiera de los tres. Salen siempre **tres copias iguales**.
2. **Añado el 2.** Media vuelta cambia x por −x. El 0 se queda, el 1 y el 2 se intercambian. Quedan dos combinaciones que no cambian (el 0; y 1 más 2) y una que cambia de signo (1 menos 2). Es decir, **3 = 2 + 1**.
3. **Qué sobrevive.** Una partícula de cargas dadas tiene una sola fase. Si encaja con las que no cambian, quedan **dos** copias. Si encaja con la otra, queda **una**. **Nunca las tres.**
4. **Entonces, ¿de dónde salen tres?** De dos grupos distintos. Del primero quedan dos y del segundo una: 3 + 3 = 6 pasa a 2 + 1 = 3. El 2 no parte un tres: **deja seis en tres**.

Los pasos 1 a 3 son una ley para toda cuerda con este giro. El paso 4 pide que la cuerda traiga dos grupos con las cargas de Q. Eso no lo obliga nada.

**Lo que sí queda deducido.** Con el giro (1, 1, 2)/6 solo a la derecha:

- Nunca hay tres Q con las mismas cargas.
- Un número impar de familias pide al menos una Q suelta, o un espejo suelto.
- Tres Q idénticas solo caben si una simetría de las cargas ocultas las une. **Existe un ejemplo**, así que no es imposible.

**En las 473 cuerdas guardadas.** Son 507 lecturas. Una lectura es una cuerda con sus fuerzas ya nombradas.

| Cómo se hace el 3 en Q | Lecturas de 507 |
|---|---|
| una pareja y una suelta, sin espejos | **465** |
| de ellas, las tres en la clase de orden 3, como M56 | **68** |
| dos unidas por una fuerza oculta y una suelta | 11 |
| tres sueltas distintas | 6 |
| tres unidas por una fuerza oculta | 1 |
| con espejos | 24 |

- El 2 + 1 es lo común. **No señala el up pesado:** hay un solo up pesado en el 15 % de las lecturas con 2 + 1 y en el 24 % de las demás.
- Lo normal es lo contrario de lo observado. De las 311 lecturas con alguna masa up a primer orden, **229 dan solo dos masas up iguales**: charm igual a top.

**Lo primero que falla.** El paso 4: la pareja y la suelta no son trozos del mismo grupo de tres. Y en la mayoría de las cuerdas la pareja y la suelta ni siquiera nacen en los tres puntos: 274 lecturas las tienen en la clase sin girar.

## 2. A mano: copias por clase (R11940, R11941)

«Copias» son partículas de la misma mano con las mismas 22 cargas. No depende de cómo se escriba la cuerda. El nombre de la clase sí puede depender (`core-check`).

| Clase | Estados derechos | Fases con las que encajan | Copias posibles |
|---|---|---|---|
| sin girar | tres planos: 8 − 2 = 6 direcciones, 6 ÷ 2 = 3 | los dos planos de 1/6: una fase; el de 1/3: otra | **2 o 1** |
| g, el 2 × 3 | √(3 ÷ 3) = 1 | una | **1** |
| g², el 3 | √(27 ÷ 3) = 3 puntos | dos fases, separadas media vuelta | **2 o 1** |
| g³, el 2 | √(16 ÷ 4) = 2 | dos fases, una para cada estado | **1** |

*De dónde salen las raíces:* 3, 27 y 16 son los determinantes de 1 − giro en las direcciones que se mueven. 3, 3 y 4 son los de la red que se mueve: E6, E6 y D4. Coincide con la lista del programa.

**Los dos sitios con copias funcionan igual.** En la clase sin girar, el 3 solo gira los tres planos lo mismo: tres copias. El 2 da media vuelta a dos planos y deja quieto el tercero: 2 + 1. En la clase g² lo mismo con los tres puntos.

**¿Y si dos clases dan las mismas cargas?** Entonces habría que sumar copias. Para Q:

1. Las clases a y b comparten cargas solo si (a − b) V está en la red dual L*.
2. Si V está en L*, toda la materia sin masa tiene las cargas de los portadores de fuerza. No hay Q con color y débil separados.
3. Si 2V está en L*, las fases sin girar son 0 o 1/2: no hay materia sin girar. Solo pueden coincidir g y g³: 1 + 1 = 2.
4. Si 3V está en L*, coinciden sin girar y g³, y solo la fase de 1/3: 1 + 1 = 2.

**El máximo es siempre 2.** En las 507 lecturas ninguna carga aparece en dos clases.

## 3. De cuántas maneras sale un 3 (R11942, R11943)

Neto = 2 × parejas + sueltas − 2 × parejas espejo − sueltas espejo = 3. El 3 es impar, así que **sueltas + sueltas espejo es impar: hay al menos una**.

Sin espejos quedan dos maneras:

| Manera | ¿Tres Q idénticas? |
|---|---|
| 2 + 1 | no |
| 1 + 1 + 1, sin relación | no |
| 1 + 1 + 1, unidas por una fuerza oculta de tres estados | **sí**, mientras esa fuerza no se rompa |

**Contraejemplo a «imposible».** N(A11 D7 E6) menos un A2 de E6, k_Y = 5/3. Su V está en el archivo de datos. Las tres Q nacen en g³ unidas por una fuerza oculta. Las tres reciben masa down a primer orden con un mismo Higgs, y las tres e también. Ningún up. Aviso: allí u y e son tres sueltas distintas; lo idéntico son las Q, no la familia entera. No es la única: 8 de las 12 lecturas de M48 (R11007) y 2010 lecturas de la lista de las 441 (R11404) tienen las tres Q así.

**Frente a lo medido.** Las tres familias tienen masas muy distintas. Si las une una fuerza oculta, tiene que romperse, y la diferencia sale de esa rotura. Con 2 + 1 la suelta es distinta desde el principio.

**Aviso.** «Deducido» quiere decir: impuestos la supercuerda, la operación única, el giro (1, 1, 2)/6 solo a la derecha y el número tres. El tres sigue siendo un dato puesto por nosotros.

## 4. El recuento (R11944 a R11946)

Las cuerdas son las de `core-direct` con n = 1, tres familias y k_Y = 5/3. No hay lista nueva. M56 no está entre ellas.

**Dónde nace cada Q.** P es pareja, S es suelta y el número es la potencia del giro.

| Q | Lecturas | Cuerdas | Con un solo up pesado, cuerdas |
|---|---|---|---|
| S0 + P0, todas sin girar | **274** | 265 | 27 |
| **S2 + P2, como M56** | **68** | 58 | **13** |
| S1 + P2 | 44 | 41 | 3 |
| P2 + S3 | 35 | 34 | 6 |
| P0 + S1 | 35 | 31 | 9 |
| S0 + P2, y P0 + S2 | 9 | 5 | 4 |
| dos unidas por fuerza oculta y una | 11 | 9 | 6 |
| tres sueltas | 6 | 6 | 2 |
| tres unidas | 1 | 1 | 0 |
| con espejos | 24 | 24 | 0 |

*Una cuerda con dos lecturas puede contar en dos filas.*

**Netas por clase, de media, de cada tres:**

| | Sin girar | g | g² | g³ |
|---|---|---|---|---|
| Q | **1,86** | 0,18 | 0,88 | 0,08 |
| u | 1,45 | 0,20 | 1,24 | 0,11 |
| d | −0,55 | 0,25 | **3,16** | 0,13 |
| e | 1,46 | 0,19 | 1,23 | 0,11 |

- **Parejas y sueltas, los demás.** Sin espejos y con 2 + 1: u en 474 lecturas, e en 470, d en 11. Las d casi siempre traen espejos (483 lecturas), así que la suma no se lee.
- **L.** Va mezclada con los dobletes de Higgs. No la separo.
- **Las tres Q, u y e todas como en M56:** 31 cuerdas de 473.

**¿2 + 1 y un solo up pesado?** Por lecturas:

| | Un solo up pesado | Otro caso | Parte con uno |
|---|---|---|---|
| Q = 2 + 1, donde sea | 71 | 394 | 15 % |
| lo demás | 10 | 32 | 24 % |
| Q = 2 + 1, todas en g² | 16 | 52 | 24 % |
| lo demás | 65 | 374 | 15 % |

- **No son equivalentes y ninguno implica el otro.** Hay ejemplos en las cuatro casillas.
- En g² «uno» es algo más frecuente. Por cuerdas es 13 de 58 frente a 57 de 421. Un reparto así sale por azar en un 8 % de los casos, y las cuerdas no son una muestra al azar. No lo cuento como señal.
- De las 70 cuerdas con un solo up pesado, **13** tienen Q = 2 + 1 en g².

## 5. La regla de la masa, a mano (R11947, R11948)

**En la clase g².** Una masa une Q, u y un Higgs, los tres en los tres puntos.

1. El 3 solo permite tres maneras de unirlos. Dos no cambian con la media vuelta. La tercera es el **determinante**: cada campo en un punto distinto, con signo según el orden.
2. Las sumas de fases del giro completo solo dejan el determinante. *Lo confirma la lista: entre campos de g² no aparece otro tipo de término en las 507 lecturas.*
3. La suelta es «1 menos 2». La pareja es «0» y «1 más 2». El determinante da cero con tres sueltas, con dos sueltas y una pareja, y con tres parejas. **Solo vive con una suelta y dos parejas.**

**En la clase sin girar** la regla es la misma con los tres planos: uno de cada.

**Qué masas salen, por pasos:**

| Caso | Masas |
|---|---|
| Solo el 3: Q, u y Higgs en tres copias cada uno | (m, m, 0): dos iguales |
| Con el 2, **Higgs suelto**: Q pareja × u pareja | (m, m): siguen dos iguales |
| Con el 2, **Higgs en pareja** y Q suelta: Q × (u₁ H₂ − u₂ H₁) | **una sola masa** |
| Con el 2, Higgs en pareja y u suelto | una sola masa, de una mezcla de la pareja Q |

Es decir: el 3 solo da siempre dos pesadas iguales. **El 2 puede quitar una de las dos.** Lo hace si el Higgs va en pareja. Ese es el papel útil del 2, y es una posibilidad, no una obligación.

**En la lista.** Copias de Q, u y Higgs en los términos de primer orden, por lecturas:

| Q, u, Higgs | Lecturas | Masas up |
|---|---|---|
| pareja, pareja, suelto | 229 | dos iguales |
| los tres sueltos (clases 0-3-3 y 1-2-3) | 54 | una |
| pareja, suelto, pareja | 10 | una |
| suelto, pareja, pareja, como M56 | 11 | una en 7, dos en 4 |
| los dos anteriores a la vez | 6 | dos, con Higgs distintos |
| pareja, pareja, suelto y además tres sueltos | 1 | tres |

- En las 81 lecturas con un solo up pesado, la Q pesada es suelta en 65, de una pareja en 10 y de los dos tipos en 6.
- **La causa más común de «uno» no es la de M56.** Es la vía de tres sueltos, donde no hay copias en juego.
- La masa única usa la suelta por la regla del determinante solo si u y Higgs van en pareja. **2 + 1 en Q no basta; decide el Higgs.**

## 6. Frente al 3 puro y al orden 4

**Con el 3 puro**, tres planos iguales sobre E6, toda materia viene de tres en tres iguales y las masas son (m, m, 0): dos pesadas iguales, contra lo medido (R10962). El número de familias es múltiplo de tres. Con otra red, A2 + A2 + A2, hay también sueltas (R11205). **Con el orden 4**, giro (1, 1, 2)/4, hay otra vez dos planos iguales y uno distinto, y `core-four` encontró tres familias 2 + 1 en tres cuerdas sin ningún 3 (R11266). Sobre D6 las copias van siempre de dos en dos y el tres no cabe. Así que «pareja y suelta» viene de tener **dos planos iguales y uno distinto**, no de los primos 2 y 3. Lo propio del orden 6 es que además aparece en los tres puntos de la clase de orden 3.

## 7. ¿Es la pareja igual para siempre? Charm y up (R11949 a R11951)

**Qué simetría.** Las que mueven el lado derecho y respetan el giro. Las que no tocan ningún campo suelto forman un grupo de ocho: 1, −1 y seis de orden 4 (R10960). Cambian un miembro de la pareja por el otro. **Vale a todos los órdenes mientras solo se enciendan campos sueltos** (R10961). Una regla corta: en todo término el número de campos de pareja es par.

**Cómo se rompe.** Encendiendo un neutro que sea él mismo de pareja. Ocurre en el vacío; no lo decide la ley.

**La tabla up de M56, por cargas.** El Higgs es la pareja que da masa al top.

| Casilla | Campos de pareja en Q, u, Higgs | ¿Basta con valores sueltos? | Valores como mínimo |
|---|---|---|---|
| Q suelta × u de pareja (top) | 2 | sí | **0** |
| Q de pareja × u suelto | 2 | sí | **1** |
| Q de pareja × u de pareja | 3 | **no** | **3** |
| Q suelta × u suelto | 1 | **no** | 3; con la paridad guardada, 4 |

1. Con solo valores sueltos, la tabla tiene **dos** masas distintas de cero. La tercera es exactamente cero.
2. **Charm y up se separan solos.** El charm puede salir con un valor. El up espera a un campo de pareja y a tres valores.
3. El orden es el observado: top, charm, up. No predice cocientes: faltan los valores y los coeficientes.

**La instrucción para M56.** El único término de un valor usa el neutro **25**: es suelto, no lleva carga del SO(8), SU(3) ni SU(2) ocultos, es par en las 12 paridades guardadas y D = 0 por cargas lo admite. **Ninguno de los 12 conjuntos de valores que he mirado de `core_forces_51.json` lo enciende.** Por eso el charm sale allí con cuatro valores o no sale.

**Límites de esto.** Si el Higgs ligero mezcla un doblete suelto (60, 100 o 102), aparece también la casilla de dos masas iguales y el argumento del cero cae. No he calculado el coeficiente del término ni F = 0 con el 25 encendido. Los mínimos son por cargas: son cotas por debajo.

## 8. Impuesto, observado, deducido, contraejemplo

| Enunciado | Tipo | Confianza | Contraejemplo o límite |
|---|---|---|---|
| Supercuerda a la derecha, una operación, giro (1, 1, 2)/6 solo a la derecha | IMPUESTO | – | orden 4 da un reparto parecido |
| Tres familias | OBSERVADO, impuesto al buscar | – | la ley no lo da |
| Una pesada, dos ligeras | OBSERVADO | – | 229 lecturas dan charm = top |
| 1 o 2 copias, nunca 3 | DEDUCIDO | *a mano y por código* | vale para iguales cargas |
| Tres netas piden una suelta | DEDUCIDO | *a mano; 507 de 507* | puede ser un espejo |
| Tres Q iguales es imposible | **FALSO** | *código* | A11 D7 E6: tres unidas por una fuerza oculta |
| Las tres familias son los tres puntos | **FALSO** | *a mano* | la pareja y la suelta son de grupos distintos |
| 2 + 1 en g² da un solo up | **FALSO** | *código* | 52 lecturas de 68 |
| Con Higgs en pareja, el 2 deja una masa de las dos | DEDUCIDO | *a mano* | con varios términos puede haber más |
| En M56 el up necesita un campo de pareja | DEDUCIDO | *a mano y por código, por cargas* | Higgs mezclado |

**Qué añade a la ley 26 → 10 → 4.** El paso 3 deja 8 − 6 = 2 direcciones quietas y 6 que giran: tres planos. Con dos planos iguales y uno distinto, cada partícula tiene dos copias o una. Eso es de toda cuerda con este giro. **No sale el número tres, ni cuál es la pesada.** Es la misma conclusión de `core-heavy` y `core-four`, ahora con la razón.

## 9. Correcciones y límites

- **A la lectura del encargo y de la parte 66 de la guía:** «el 3 da tres copias y el 2 las parte en 2 + 1» es cierto para los estados de los puntos. No para las partículas: ninguna conserva las tres.
- **A `core-check56` §3:** «el 2 + 1 de cada lista sale de los puntos fijos» necesita añadir que la pareja y la suelta tienen cargas distintas y vienen de dos grupos.
- `core-four` y `core-heavy`: sin cambio.
- La lista tiene n = 1, k_Y = 5/3 y tres familias. Está elegida de antemano: no mide lo frecuente que es el 2 + 1 en general.
- «Un solo up pesado» sigue el criterio de `core-direct`: con una sola componente del Higgs. En 10 de las 81 lecturas, dos Higgs distintos encendidos a la vez darían dos.
- Las hipercargas de cada lectura no están en `core_direct.json`. He usado los archivos intermedios de ese programa y he comprobado que cada lectura coincide en todos sus números con la guardada: 507 de 507. El JSON nuevo guarda el resultado por lectura.
- No he visto si alguien ha publicado esta regla. No digo que sea nueva.
- Ejecutado: `core_two_one.py` con `hand`, `right`, `count`, `table` y `m56`, y `ruff` sobre ese archivo. Ni pytest ni Lean.

## 10. Registro propuesto

| ID | Título | Estado |
|---|---|---|
| R11940 | Right-only turn (1,1,2)/6 on E6: a massless field of given left charges comes in 2 or 1 copies in the unturned class and in that of g^2, in 1 in those of g and g^3 | symbolic; checked with the engine |
| R11941 | In that class of strings at most two quark doublets of one hand have the same 22 charges, classes added together | symbolic; 507 stored readings |
| R11942 | An odd net number of any kind of field needs at least one single field or single mirror; without mirrors three are 2 + 1 or 1 + 1 + 1 | symbolic |
| R11943 | Three identical quark doublets are possible only through a symmetry of the hidden charges; example on N(A11 D7 E6) minus an A2 with k_Y = 5/3, a hidden triplet of Q and three first-order down and lepton masses | numerical, exact charges; masses at first order |
| R11944 | The pair and the single field of a 2 + 1 come from two different triples of the order-3 parent: the order-2 part keeps two or one of each triple | symbolic |
| R11945 | Of 507 readings of the 473 stored strings, 465 have Q as pair plus single without mirrors, 274 of them all unturned and 68 all in g^2 | numerical, complete stored list |
| R11946 | A single heavy up neither implies nor follows from Q = 2 + 1 in g^2: 16 of 68 readings against 65 of 439 | numerical |
| R11947 | Three fields of g^2 couple through the determinant of the three points, so only single x pair x pair survives; the unturned class obeys the same rule with the three planes | symbolic given the sign of g; numerical, no other term in 507 readings |
| R11948 | The order-3 turn alone gives masses (m, m, 0); the order-2 part leaves one mass if the Higgs field is paired and two equal ones if it is single; the second case is 229 of the 311 readings with a first-order up mass | symbolic and numerical |
| R11949 | In M56, with the Higgs pair of the top and single values only, the up table has rank at most two at every order: the third mass needs a paired value | symbolic, uses R10961 |
| R11950 | Least numbers of values in the up table of M56, by charges: 0 for the top, 1 for paired Q with single u, 3 for paired Q with paired u | numerical, lower bounds |
| R11951 | The one-value term of M56 uses the single neutral field 25, even in the twelve stored parities and allowed by D = 0 for the charges; none of twelve stored sets of values has it on | numerical |
| R11952 | Three families, one of them different, is not a consequence of the turn 2 x 3 | verdict |

R11953 a R11959 quedan libres.

**Mapa.** M56: **candidata**, sin cambio; gana una vía para el charm. N(A11 D7 E6) menos A2, tres Q unidas por una fuerza oculta: **control**, contraejemplo. M58: sin cambio.

## 11. Siguiente paso

En M56, buscar un conjunto de valores con el neutro 25 encendido, D = 0 para el grupo entero y F = 0, y calcular el coeficiente del término Q × u × Higgs × 25. Si no es cero, el charm sale con un valor y el up queda detrás, y se sabe si el resto de M56 lo aguanta. Se para en el primer fallo.
