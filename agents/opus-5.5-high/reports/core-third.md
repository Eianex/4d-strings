**Decisión en 4D que cambia: la cuerda de trabajo puede salir de la ley sola, con el tercio de vuelta y sin añadir ningún 2. El top no obliga a añadirlo. La cuerda se llama aquí N3 (M60).**

**Veredicto: el orden 3 solo sigue vivo, en una de las 14 cuerdas guardadas.** N3 da un solo quark up pesado con coeficiente exacto distinto de cero, y un solo quark down pesado en la misma familia. Tiene D = 0 y F = 0 hasta cuatro campos, las tres fuerzas se juntan con la supersimetría a 10⁹–10¹² GeV y el protón aguanta. No es todavía nuestro mundo. *Lo primero que falla* es F = 0 con seis campos, que no está resuelto, igual que en M56. *Lo más delicado* son las partículas sueltas de carga ±1/2.

# core-third: ¿puede ser nuestro mundo la cuerda del tercio, sin ningún 2?

> **Nota del 30 de diciembre de 2026, integración 86.** En 5.1, donde dice «83 tienen D = 0» debe decir **100**, y de las 1440 paridades de materia la cumplen 130; de esas, ocho dejan tres familias. El programa `core_direct.level` fallaba en los dos sentidos. Las conclusiones no cambian (R13923, R13924).

> **Nota del 30 de diciembre de 2026, integración 78.** **CORRECCIÓN** (`core-forces56`, `core-baryon60`): en el punto A las fuerzas se juntan solo con masas libres. No se ha rehecho en A; en Azc falla por 6 o más (R12586). El límite del protón puede apoyarse en un término nulo (R12724).

> **Nota del 30 de diciembre de 2026, integración 76.** En A y B el número bariónico es una fuerza entera, contado con enteros: E y G′ están apagados (R12663, R12667). El corte de `unbroken` es bueno en los puntos guardados.

> **Nota del 30 de diciembre de 2026, integración 75.** **CORRECCIÓN al «abierto 3».** El problema de los neutrinos es anterior a Q d L y L L e: el término L T Ψ H_u ata dos o tres neutrinos a campos sin masa, hasta cuatro campos (R12465 a R12467). «Las tres fuerzas se juntan» usa la misma libertad que en M56, cada masa libre hasta m_S; no se ha rehecho con un suelo (R12407).

> **Nota del 30 de diciembre de 2026, integración 74.** **Corrección.** El coeficiente del top es √2 veces mayor, 2,23526 y no 1,58057: faltaba la norma de las tres copias (R12260; R12124 queda sustituido). El top en A pasa a 0,93 y 0,70 con 1/α = 12 y 16. F a seis campos se resuelve apagando 11 valores pequeños (R12271), y el término directo del charm, al que aquí se daba 0,1 por tamaño, es cero (R12263). Lo primero que falla ahora son el tau y el muon (R12269, `core-charm60`).

> **Nota del 30 de diciembre de 2026, integración 73.** En M60 todo número neto es múltiplo de tres, porque su red derecha es E₆ y nada más toca ese lado (R12300). Es una razón a favor, no una predicción.

> **Nota del 30 de diciembre de 2026, integración 72.** La cuerda N3 de este informe se llama **M60**. M59 ya era N(D₆⁴) − A₂ (16, 28, 40, 17). En el mapa queda **abierta**, no candidata: faltan F = 0 a seis campos y el charm. M56 sigue como candidata, no viva. En B el primer término de F lleva nueve valores, diez campos con el suyo.

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. CORE-72. IDs R12120 a R12136, solo propuestas. Rama `opus-5.5-high/core-third`. Un autor, sin revisar, a nivel árbol y con supersimetría en el espacio. Programa: [core_third.py](../scripts/core_third.py). Salidas: [core_third.txt](../data/core_third.txt) y [core_third.json](../data/core_third.json).

## 1. En una página

**El problema.** La ley 26 → 10 → 4 termina en «un tercio de vuelta en tres planos». Con esa operación sola todo viene de tres en tres. Está bien para las familias y mal para las masas. A primer orden los tres quarks up pesan (m, m, 0): el charm pesaría igual que el top. En la naturaleza pesa más de cien veces menos.

**La cuenta, por pasos.**

1. **Por qué sale (m, m, 0).** El término de masa une una copia de Q, una de u y una del Higgs, y las tres copias han de ser distintas. Si el Higgs está en la copia 1, quedan dos maneras de repartir las copias 2 y 3. Son dos masas iguales.
2. **Cómo se escapa.** Hay cuerdas donde ese término directo no existe. El primero que aparece lleva un valor más, un campo neutro encendido que llamo φ. Su regla es otra: *dadas la copia del Higgs y la de φ, la copia de Q y la de u quedan fijas*. Queda una sola masa.
3. **¿Cuánto vale?** No basta con que esté permitido. Su coeficiente es exacto, λ/2π = 1,58057, y no es cero. El top sale con un acoplo de 0,65 si 1/α = 12 y de 0,49 si 1/α = 16. Hace falta alrededor de 0,5.
4. **¿Qué cuerda lo tiene?** De las 14 guardadas, solo una reúne esto y D = 0: N3.
5. **¿Aguanta el resto?** Aquí apareció lo que no esperaba. En N3 *el número bariónico es una fuerza de la propia cuerda*. El número bariónico cuenta quarks: 1/3 por quark. Si esa fuerza queda intacta, el protón no se desintegra nunca, pero habría una fuerza de largo alcance que no se ve. Si se rompe a la escala de la cuerda, el protón muere demasiado pronto.
6. **La salida.** Hay vacíos con campos neutros sin masa que llevan número bariónico ±1. Encender un poco uno de ellos rompe la fuerza a la escala que se quiera. Si es baja, el protón vive.

**Qué añade a la ley 26 → 10 → 4.** El 3 del último paso basta para tener un solo quark up pesado. El 2 deja de tener su única razón conocida, que era el top. La ley no fija todavía cuál de las redes de partida se usa ni los valores encendidos.

## 2. Impuesto, observado, deducido, primer fallo

| Impuesto (elegido por mí) | Observado (se usa como filtro) | Deducido | Primer fallo |
|---|---|---|---|
| Un tercio de vuelta en los tres planos, solo en los movimientos a derechas | Tres familias, color, fuerza débil, k_Y = 5/3 | D = 4, y tres copias de cada campo | |
| Red de partida A7² D5² y desplazamiento [8, 6, 9, 24] | Las cargas de los quarks y leptones | El término del top lleva un valor; un solo up pesado | |
| Unos 25 valores mayores que 0,1 y sus copias | Un solo Higgs ligero; top pesado | D = 0 y F = 0 hasta cuatro campos; un down pesado con el top | F = 0 con seis campos, sin resolver |
| La masa de supersimetría m_S y 1/α | Vida del protón; fuerzas que se juntan | La fuerza del número bariónico y su escala máxima | Cargas ±1/2 sueltas |

La red A7² D5² está en veinticuatro direcciones: 7 + 7 + 5 + 5 = 24. Es el mismo 24 de la ley.

## 3. Qué se calcula y qué se supone

| Se calcula | Se supone |
|---|---|
| Campos, cargas y reglas de selección de las 14 cuerdas | Los coeficientes de los términos de más de cuatro campos valen 1 |
| El coeficiente del top, exacto | Una pareja sin término de masa se pone en m_S |
| D = 0 de todo el grupo y F = 0 a cuatro campos, con sus cancelaciones | Gauginos y higgsinos a 3 TeV |
| Qué productos existen, hasta 12 o 18 valores | Un Higgs ligero afinado a mano |
| Fuerzas a un lazo, con el convenio de core-m56 | Una masa puede ser hasta 3 veces mayor que el convenio, o menor |

**Convenio de tamaños**, el de `core-m56`: un término con n valores pesa 1,94·10¹⁷ · g · √X · g · (0,317 g √X)ⁿ⁻¹ GeV. X es el cuadrado de un valor en unidades de la cuerda. D = 0 pide que las cargas de los valores se equilibren. F = 0 pide que se anule cada ecuación de las interacciones.

## 4. Todas las maneras de tener una sola masa pesada

*Por estructura; `symbolic`, a mano, con las reglas de R9541 a R9544. La columna «en las 14» es `numerical`.*

| Manera | ¿Da una sola masa? | Qué necesita | En las 14 |
|---|---|---|---|
| Término directo de tres campos | no: (m, m, 0) siempre | nada | 6 lo tienen |
| Mezcla con una pareja extra pesada de u o de Q | sí | una segunda clase de u o Q y su pareja espejo | 0 |
| **Sin término directo; el primero lleva un valor** | **sí, si H y φ están cada uno en una copia** | que Q sea de plano y u, H, φ de las tres clases de puntos | 4, y solo N3 con D = 0 |
| Copias sueltas en la red A2 + A2 + A2 | sí | otra red de llegada | no se encontró (core-second2) |
| Términos de cinco campos | no existen | | 0 |
| Términos de seis campos o más | corrigen, no deciden: son pequeños frente al directo | | |

**La cuenta de la mezcla, para quien quiera seguirla.** Sea ū la pareja espejo, unida a los u de la clase A y de la clase B. Con el término directo la unión con A tiene rango 2. Si la unión con B tiene rango 1, los u ligeros solo contienen una dirección de A. Entonces una masa es grande y dos son cero. Es correcto, pero ninguna de las 14 trae una segunda clase de u o de Q.

**La cuenta de la tercera.** H en la copia a y φ en la copia a + i fijan el plano i de Q y la copia a + 2i de u, contando 0, 1, 2 y vuelta a 0. Con un H y un φ hay una sola casilla llena en la tabla de 3 × 3.

**El coeficiente.** λ = π (Γ(1/3) / Γ(2/3))³ / √6 = 9,93100, y λ/2π = 1,58057. Es el valor cerrado de `core-ratio56`. Vale cuando los tres productos de la carga de Q con las de los puntos son −2/3. En N3 lo son: comprobado con las cargas. El top es y = 1,58057 · g² √X / 2π.

## 5. N3 por dentro

Fuerzas: nuestro SU(3) de color y SU(2) débil, más un grupo oculto SU(2)² × SU(3)³ × SU(4) × U(1)⁸ que contiene la hipercarga. k_Y = 5/3. *`numerical`, enteros exactos.*

| Campo | Copias | Nota |
|---|---|---|
| Q, u, e | 3 cada uno | una clase, sin espejo |
| d y su espejo | 9 y 6 | quedan 3 ligeros |
| L o H_d, y H_u | 9 y 6 | quedan 3 familias, y además un H_u y un H_d |
| Neutros | 189 | los que se pueden encender |
| Color con carga eléctrica no usual | 3 parejas | |
| Dobletes débiles de carga ±1/2 | 18 | 9 parejas |
| Sin color ni fuerza débil, carga ±1/2 | 33 parejas | |

### 5.1 Las paridades de costumbre no sirven

*`numerical`, todas las posibles.* Lo habitual es proteger el protón con una paridad exacta.

- **Paridad de materia (orden 2).** Hay dos tipos. En uno, strange y bottom pesan lo mismo a primer orden. En el otro, una pareja de quarks d de más no tiene masa hasta 9 valores.
- **Trialidad bariónica (orden 3).** De 500 clases, 83 tienen D = 0. En todas quedan parejas de carga ±1/2 sin masa, 2,5 clases como mínimo.

### 5.2 El número bariónico es una fuerza de la cuerda

*`numerical` y cuenta a mano.* Hay una carga del grupo que vale 1/3 en Q, −1/3 en u y d, y 0 en leptones y Higgs. Es el número bariónico B.

**Por pasos.**

1. La primera búsqueda dio 111 juegos de valores. B queda exacto en **todos**.
2. Una fuerza de este tipo debe estar equilibrada con la fuerza débil. Los quarks Q aportan 3 familias × 3 colores × 1/3 = 3.
3. Algo tiene que aportar −3. Son **seis dobletes de carga ±1/2 con B = −1/2**. Mientras B sea exacto no pueden pesar.
4. Con B exacto y nada que lo rompa, quedan esos seis dobletes sin masa y una fuerza de largo alcance entre bariones. Esos vacíos están descartados como nuestro mundo.

### 5.3 Romper B arriba mata al protón

*`numerical`; tamaños con coeficiente 1.* Busqué vacíos con B roto a la escala de la cuerda. Hay 14 juegos. En cinco de ellos resolví D = F = 0 con error menor de 10⁻¹⁴ y solo quedan nuestras fuerzas sobre la materia. Medí tres.

El término directo que quita un barión, u d d, aparece con 8 valores. El que quita un leptón, Q d L, aparece sin ninguno. Juntos desintegran el protón.

| m_S (GeV) | Error de las fuerzas | Ritmo del protón frente al límite |
|---|---|---|
| 10¹² | 0 | 70.000 veces mayor |
| 10¹³ | 0,6 a 0,9 | 300 veces mayor |
| 10¹⁴ | 2,3 a 2,6 | 1,5 veces mayor |

La última columna compara amplitudes, no años. El protón pide m_S por encima de 10¹⁴ GeV y las fuerzas por debajo de unos 10¹³. No se cumplen a la vez en los tres puntos medidos.

### 5.4 Romper B abajo lo arregla

El campo A lleva un color oculto y vive en tres copias. Si se enciende en **una sola copia**, hay seis parejas de campos neutros con B = ±1 que no reciben masa. Las llamo E y G′. Se encienden con el mismo tamaño y siguen cumpliendo D = 0 y F = 0 hasta cuatro campos. Su tamaño es libre, así que la escala a la que se rompe B también.

El producto que mata al protón necesita ahora un E. Cuanto menor es E, más vive.

## 6. Los dos mejores puntos

Los dos son soluciones de D = 0 y F = 0 hasta cuatro campos, con error menor de 10⁻¹⁴. Los números están en el JSON. *`numerical`.*

| Prueba | Punto A (`flatq_6`) | Punto B (`flatp_0`) |
|---|---|---|
| Up pesados a primer orden | uno | uno |
| Down pesados, y en el doblete del top | uno, sí | uno, sí |
| Higgs ligero | una pareja | una pareja |
| Fuerzas ocultas que quedan | un SU(2) oculto y B | un SU(2) oculto y B |
| Primer término de F sin resolver | seis campos, tamaño 0,005 | diez campos, tamaño 0,00005 |
| Parejas de color sin término de masa | ninguna | una, hasta 18 valores |
| Dobletes de carga ±1/2 | todos con masa; seis a través de E | uno sin término encontrado |
| Parejas ±1/2 sin color ni fuerza débil | 27 de 33 con masa; las otras 6 no se han mirado con E | todas con masa; seis a través de E |

El tamaño se mide frente a un término de un solo valor. No sé si el de seis campos en A se cancela.

### 6.1 Fuerzas y protón, con las mismas masas

**Punto A.**

| m_S (GeV) | Error de las fuerzas | 1/α | Mayor E permitido por el protón |
|---|---|---|---|
| 10¹⁰ | 0 | 8 | 4·10⁷ GeV |
| 10¹¹ | 0 | 12 | 5·10¹⁰ GeV |
| 10¹² | 0 | 16 | 3·10¹³ GeV |
| 10¹³ | 0,82 | 19 | no pasa las fuerzas |

El error permitido es 0,5. B pasa con 0 a 10¹⁰ y 10¹¹ y con 0,48 a 10¹².

**Los seis dobletes pesan poco.** Su masa es E por un producto de 15 valores. A m_S = 10¹¹ GeV eso da de 10⁶ a 10⁷ GeV como mucho. Repetí la cuenta con tres parejas ligeras:

| Masa de las tres parejas | Error a 10¹⁰ | A 10¹¹ | A 10¹² |
|---|---|---|---|
| 1 TeV | 0 | 0,30 | 1,99 |
| 10⁷ GeV | 0 | 0 | 0,48 |
| 10⁹ GeV | 0 | 0 | 0 |

Las fuerzas aguantan. La zona cómoda es m_S = 10¹¹ GeV con 1/α = 12.

### 6.2 Masas de los quarks

- **Top.** 0,65 con 1/α = 12 y φ de tamaño X = 6. Se baja a 0,5 con un φ menor.
- **Charm.** Ya no es igual al top. Su primer término lleva más valores. Por tamaño sería 0,1 veces el top o menos; hacen falta unas tres milésimas. El coeficiente no está calculado.
- **Up.** Por tamaño, por debajo de una milésima del top.
- **Bottom.** Su término no lleva ningún valor, así que nace *más pesado* que el top. Hay que arreglarlo con el reparto entre los dos Higgs. Es una elección.
- **Mezcla del tercer quark.** Top y bottom caen en la misma familia si se elige bien H_d. En otros puntos caen en familias distintas y no sirven.

### 6.3 Cargas fraccionarias

Hay partículas de carga ±1/2 sin color y sin ninguna fuerza oculta fuerte. **Están sueltas**: nada las confina. La más ligera es estable. En el punto A, las tres parejas de dobletes son una predicción concreta: carga ±1/2 y masa muy por debajo de E. Para no chocar con lo observado, en el universo temprano no debieron producirse o debieron diluirse. No lo he calculado.

## 7. Qué se elige más allá de la ley

1. Una de las redes de partida del 24.
2. El desplazamiento [8, 6, 9, 24].
3. Los valores encendidos y en qué copia está cada uno. Quedan unas 53 direcciones libres en A y 55 en B.
4. Qué doblete es H_d y el ajuste del Higgs ligero.
5. m_S, 1/α y el tamaño de E.

**No se elige:** ningún 2, ninguna paridad y ningún número pequeño para separar el charm del top.

## 8. Estado de cada afirmación

| ID | Título propuesto | Estado |
|---|---|---|
| R12120 | With the order-3 turn alone a three-field up coupling always gives masses (m, m, 0); a single heavy up quark needs mixing with a mirror and a second class, or no three-field term and a four-field one | symbolic, by hand |
| R12121 | A four-field term with Q in the planes and u, H_u and one value at points of the three classes gives exactly one mass when H_u and the value sit in one copy each | symbolic |
| R12122 | None of the 14 stored order-3 strings has a second class or a mirror of Q or u | numerical, exact integers |
| R12123 | Among the 14, only A7^2 D5^2 [8,6,9,24] (N3) has D = 0 and an up mass that starts with one value | numerical |
| R12124 | The top coefficient of N3 is the closed one, lambda/2 pi = 1.58057 | symbolic for the integral, numerical for the charges |
| R12125 | Every exact matter parity of N3 leaves strange equal to bottom at leading order, or an extra d pair without mass up to 9 values | numerical |
| R12126 | Every exact baryon triality of N3 with D = 0 leaves half-charged pairs without mass up to 9 values | numerical |
| R12127 | Baryon number is a gauge charge of N3 | numerical, exact |
| R12128 | While it is exact, six weak doublets of charge +-1/2 and baryon number -1/2 are massless | symbolic, anomaly count |
| R12129 | Baryon number is exact in the 111 sets of values found first | numerical |
| R12130 | Broken at the string scale, u d d appears with 8 values and Q d L with none; proton and gauge couplings then disagree on m_S in three exact points | numerical, sizes with unit coefficients |
| R12131 | With A in a single copy six neutral pairs of baryon number +-1 stay massless and can break that force at any scale | numerical |
| R12132 | Point A: D = F = 0 to four fields below 1e-14, one light Higgs pair, one heavy up and one heavy down in the same doublet | numerical |
| R12133 | Point A: the three couplings meet with miss 0 for m_S from 1e9 to 1e12 GeV | numerical, convention of core-m56 |
| R12134 | Point A: the proton limits the scale of baryon breaking to about 5e10 GeV at m_S = 1e11 GeV | numerical, unit coefficients |
| R12135 | Point B: no unsolved F term along a flat direction before products of nine values | numerical, charges and right-moving rule |
| R12136 | N3 has free particles of charge +-1/2 without colour or strong hidden force | numerical |

## 9. Lo que queda abierto

1. **F = 0 con seis campos** en el punto A. En B, a partir de diez.
2. **El coeficiente del charm** y las masas pequeñas.
3. **Número leptónico.** Q d L y L L e están permitidos. Pueden dar masas a los neutrinos demasiado grandes. No está mirado.
4. **La historia de las cargas ±1/2.**
5. **Supersimetría.** Se usa como herramienta y m_S se pone a mano.
6. **El bottom** pide un reparto extremo entre los dos Higgs.

**Límites de la búsqueda.** Los puntos salen de búsquedas acotadas con sorteo: 40 y 60 intentos. No agotan N3. No se ha demostrado que otras de las 14 sean imposibles por otros caminos con mezcla de Higgs. «Sin término» quiere decir que las cargas y la regla de los movimientos a derechas lo prohíben hasta el número de valores indicado.

**Un intento que no salió.** Encender A en tres copias, pero solo en dos de sus tres direcciones, daría masa a todas las parejas de color y dejaría campos E. Fueron 60 intentos y ninguno tiene solución término a término.

## 10. Controles

- W es invariante bajo las 34 raíces ocultas con los signos usados: cambio menor de 10⁻⁹.
- La anomalía de B con la fuerza débil da 3 − 3 = 0.
- La fórmula del top reproduce el 0,31 de `core-ratio56`.
- `ruff` sobre el programa, sin avisos. No se han lanzado pruebas completas ni Lean.

**Corrección propia.** Una primera versión permitía que un doblete tuviera masa consigo mismo. Está prohibido por antisimetría. Las tablas de los puntos A y B ya lo excluyen; las búsquedas anteriores solo orientan. En `core-second2`, R12053 y su texto dicen que al tercio solo le falta un quark up pesado. Es cierto para el término de tres campos y deja de serlo para N3.

## 11. Para el mapa

| Modelo | Estado | Motivo |
|---|---|---|
| N3 (M60) | candidato | solo orden 3; un up pesado, fuerzas y protón juntos; falta F a seis campos y las cargas ±1/2 |
| M56 | vivo, cuerda de trabajo | sin cambios; pierde su ventaja exclusiva, el top |
| Las otras 13 de orden 3 | en reserva | sin segunda clase; tres tienen el buen término pero no D = 0 |

## 12. Siguiente paso exacto

Partir del punto A y resolver F = 0 con seis campos, que tiene un único tensor conocido, S(U)p(T) − p(U)S(T). Son 53 direcciones libres y tres ecuaciones que las tocan con tamaño 0,005. Si hay solución, calcular el coeficiente del primer término del charm. Si no la hay, repetir desde B, donde el primer obstáculo está en diez campos, y buscar masa para su pareja de color.
