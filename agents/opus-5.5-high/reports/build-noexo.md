# build-noexo: tres familias y ninguna media carga suelta

> **Corrección del 31 de diciembre de 2026 (build-eight, integración 115).** Tres puntos de (10,15,52): los choques Q u H a primer orden son tres, no cinco; el choque u d d existe a primer orden cuando la d es la del (6,1,1); y las parejas de más son 3 Q, 2 (4,1,2) y cinco (6,1,1). La cuerda queda apartada porque el campo que rompe SU(4) es impar en toda paridad de materia de orden dos (R18110, R18116).

**Qué se ha construido:** 94 cuerdas con tres familias, k_Y = 5/3 y toda carga fraccionaria dentro de una fuerza oculta SU(8). El mismo paso separa color y fuerza débil y corta una E7 oculta hasta SU(8).
**Qué predicción o elección cambia:** ya no hay que dar masa a decenas de parejas de carga 1/2. Si SU(8) confina, no hay ninguna partícula *libre* de carga fraccionaria, ni ligera ni pesada. Sin ningún estado fraccionario sin masa, en esta red, no hay familias.
**Qué es nuevo y qué es comprobación:** nuevas para nosotros son la lista, la regla exacta para toda masa y la deuda del sector girado (81 y 36). Conocido: que una cuerda así tiene cargas fraccionarias en algún sitio, que pueden ser todas pesadas ([0910.3697](https://arxiv.org/abs/0910.3697)) y que una fuerza oculta puede atarlas ([hep-ph/0403144](https://arxiv.org/abs/hep-ph/0403144)). He abierto solo los resúmenes.

Un solo autor, sin lector, nivel árbol. F = 0 no está resuelto. Sin pytest ni Lean; `ruff` sí. IDs R18100 a R18111, solo propuestas.

## Para el propietario, por pasos

**1. El problema.** Al separar color y fuerza débil con un paso, la cuerda gana sectores nuevos. En ellos todo lleva carga eléctrica 1/2. Nadie ha visto una carga así, y en M72 había 43 parejas que estorbaban.

**2. Primer intento: que no haya ninguna sin masa.** Se puede: salen 1797 cuerdas. *Pero todas tienen cero familias.* En cuanto hay familias, aparecen al menos 32 campos de carga 1/2.

**3. Por qué cuesta vaciar un sector.** El estado izquierdo vacío, el mismo que con una vibración da el gravitón, deja una deuda en el sector girado: 36 estados sin masa con el giro de orden seis, 81 con el de orden tres. Solo la pueden pagar estados izquierdos muy ligeros, que no son partículas.

**4. La salida.** En las cuerdas con el mínimo, 32, y tres familias iguales, los 32 campos llevan además carga de una fuerza oculta SU(8). Pasa en las 94, sin excepción.

**5. La regla.** El paso es uno solo y actúa en dos sitios a la vez:

- en lo visible rompe la fuerza unida: aparece la media carga;
- en lo oculto rompe E7 y deja SU(8): aparece el «ocho».

Las dos roturas llevan el mismo signo. Por eso *media carga y número impar de ochos van siempre juntos*. No es una casualidad de los estados ligeros: vale para todos, con cualquier masa.

**6. Qué se vería.** Si SU(8) se hace fuerte, encierra los ochos, como el color encierra los quarks. Lo que sale está completo: su carga eléctrica es 0, 1, 2… *Predicción: ninguna carga 1/2 libre, a ninguna energía.* Encontrar una descartaría estas cuerdas.

**7. Lo que falta.** Las fuerzas se juntan demasiado abajo, hacia 5·10¹⁵ GeV, y la cuerda pide unas cien veces más. SU(8) es algo grande para el freno: 8, y buscábamos 6. No hay vacío todavía. *Es un diseño abierto, no una candidata.*

## A. A mano

**1. Quién lleva carga fraccionaria.** Sea x la raíz de SU(5) que une color y fuerza débil (la del bosón X, norma 2). Con k_Y = 5/3 y una copia, un estado de momento izquierdo p tiene carga entera, contando el color, si y solo si p·x es entero. En el sector (a, b), de a giros V y b líneas W, p = l + aV + bW. Si x está en la red I que el giro deja quieta:

    p·x = a V·x + b W·x  (mod 1)

La fracción depende solo del sector: *un sector es entero fraccionario o entero sano*. `symbolic`.

**2. La condición a la izquierda.** El giro va solo a la derecha, así que un estado sin masa tiene p² = 2 en todos los sectores. Para una sola operación V:

| 6 V·x | Sectores fraccionarios | Tienen que quedar vacíos | De dónde pueden venir las familias |
|---|---|---|---|
| 3 | 1, 3, 5 | I* + V, I + 3V | sin girar y θ² |
| 2 o 4 | 1, 2, 4, 5 | I* + V, I* + 2V | sin girar (θ³ no distingue manos) |
| 1 o 5 | todos los girados | todos | sin girar |

«Vacío» quiere decir sin ningún vector de norma 2. Con una línea además, basta que no quede ninguno *después* de proyectar. En θ no hay proyección que ayude: con el giro (1,1,2)/6 hay un solo punto, y todo vector de norma 2 es una partícula. `symbolic`.

**3. ¿Hay siempre un punto fijo?** Sí en el caso geométrico: 1 − θ se puede invertir en los tres planos, y θ por la traslación s también deja un punto quieto. Eso *no* obliga a que haya una partícula sin masa: lo decide la norma izquierda. El giro solo derecho no escapa del punto; escapa si la clase izquierda no tiene norma 2.

**4. Lo que frena.** El vacío izquierdo, p = 0, es el que con una oscilación da el gravitón. Reaparece en el sector girado como una deuda fija. Sea n(h) el número de vectores de I* + V con peso h = p²/2:

    orden tres:  n(1) = 81 + 9 n(2/3) − 27 n(1/3)
    orden seis:  n(1) = 36 + n(5/6) + 5 n(2/3) + n(1/2) − 11 n(1/3) − 24 n(1/6)
                 (si 2V y 3V no tienen pesos menores que 1)

Sale de que la función theta de I con fases es una forma de peso 11: tres cúspides o cuatro, y una suma de residuos cero. `symbolic`; comprobado en 14 y 14 desplazamientos de N(E6⁴) − A2, sin fallo. *Un sector girado solo se vacía si tiene estados izquierdos muy ligeros, h ≤ 1/3, o si los tienen θ² o θ³.* Esos estados no son partículas: no casan con la derecha.

**5. Qué la mata, dicho antes de construir.** a. Ningún V, en la lista completa de la red, vacía los sectores fraccionarios. b. Los vacía, pero nuestras fuerzas quedan sin familias. c. Hay familias, pero no tres.

**6. Familias.** Si no queda ningún fraccionario, las cinco ecuaciones de `core-family` obligan a que Q, u, d, L y e salgan en igual número. Así que un paso de orden dos pide una madre de 6, y uno de orden tres, una de 9. `symbolic`.

**7. Otra normalización.** Con k_Y = 13/6 las cargas de la red ya no son las de SU(5) y no hay un x de norma 2: la condición 1 no vale tal cual. No la he estudiado.

## B. La cuenta, en E8 × E8 × E6

Giro (1,1,2)/6 y un paso W de orden n, solo a la izquierda. Se toma V·x entero y W·x fraccionario: los sectores malos son los de b distinto de cero. Para orden dos no se pierde nada, porque V se puede cambiar por V + W. Para orden tres queda fuera el caso 6 V·x = 3.

| | Orden 2, x en E8 | Orden 2, x en E6 | Orden 3, x en E8 | Orden 3, x en E6 |
|---|---:|---:|---:|---:|
| Parejas (V, W) que cierran | 863 282 | 123 051 | 23 139 125 | 1 542 768 |
| Sin ningún fraccionario sin masa | 1575 | 222 | 130 | 7 |
| Con familias | **0** | **0** | **0** | **0** |

`numerical`, lista completa salvo simetría para esos dos órdenes y V·x entero. En la primera columna conté 1334 cuerdas una a una. Las 1575 salen de 651 madres, y todas tienen neto cero de dieces.

*Un solo desplazamiento, sin paso* (`numerical`): en E8 × E8 × E6 hay 84 de 3136 con el sector θ vacío; nueve admiten nuestras fuerzas, con cero familias. En N(E6⁴) − A2 hay 1766 de 2 276 188, y ninguno deja vacíos a la vez los sectores y da familias. En esa red, además, *ningún* paso de orden dos o tres deja vacío su propio sector. No he mirado si la fase del giro podría quitar lo que queda.

**El mínimo con familias** (`numerical`). Con madres de 1 a 36 familias en el primer E8, el número de vectores izquierdos fraccionarios nunca baja de 64, o sea 32 campos. Con madres de seis familias: 104 082 cuerdas, 147 con el mínimo. *No tengo una razón a mano para el 64.* Con paso de orden tres y madre de nueve, el mínimo es 78 vectores; no he mirado si una fuerza oculta los ata.

## C. La regla exacta

De las 147, 94 tienen neto (3, 3, 3) de Q, u y e; las otras 53 lo tienen desigual y dejan SO(16) oculta. En las 94:

1. E8 oculta queda en E7 por V, y W corta E7 en SU(8). Las 70 raíces perdidas son de la clase 4 de SU(8).
2. Sea y una de ellas. W·y = 1/2 y W·x = 1/2, así que x + y tiene producto entero con V, con W y con la red.
3. Luego p·x + p·y es entero en *todo* sector, para todo p, con cualquier oscilación.
4. Como y está en la clase 4, p·y = N/2 módulo 1, con N el número de ochos.

    carga fraccionaria = N/2 (mod 1)

`symbolic`, y comprobado en las 94. *Para diseñar:* buscar un paso que rompa a la vez SU(5) visible y E7 oculta. Vale con otra pareja si la raíz oculta perdida cae en el centro de una fuerza sencilla que quede.

**El gravitón y la carga fraccionaria más ligera.** El gravitón pesa 0. Los ochos con media carga también pesan 0 a nivel árbol, así que la cuerda no choca con la regla que exige fraccionarios en algún peso. Un estado *sin* ocho y con carga fraccionaria no existe a ningún peso. En las cuerdas sin familias de B, el primero pesa al menos un escalón: α′m²/4 ≥ 1/6, m ≥ 0,82/√α′ (`symbolic`, cota; no he calculado el valor).

## D. La mejor: V = (10,15,52) y su paso

Fila 102 160 164 0. SU(4) × SU(2)_L × SU(2)_R, SU(8) y SU(4) ocultas, y factores U(1). Es la unión de color y leptones de Pati y Salam, con k_Y = 5/3. La elijo porque sus 32 campos sueltos no sienten la fuerza débil.

| | |
|---|---|
| Campos de mano izquierda | 412, de ellos 32 fraccionarios: dos (2_R, 8) |
| Anomalías | cero en las cúbicas y mixtas; hay una U(1) anómala, un solo axión |
| Familias | tres; más 3 parejas Q, 2 parejas (4,1,2) y cinco (6,1,1) (corregido en build-eight) |
| Pareja para el Higgs | sí, (2_L, 2_R) |
| Tops a primer orden | tres términos Q u H con tres Higgs distintos: uno pesado si se enciende uno solo (corregido en build-eight) |
| u d d, Q L d, L L e | prohibidos a tres campos por SU(4) dentro de las familias. Con un d de (6,1,1) existen a primer orden (corregido en build-eight) |
| Romper SU(4) × SU(2)_R | hay parejas (4,1,2); D = 0 no está mirado |
| SU(8) | tres 28 y cuatro 8: b = 13; si dos 28 se emparejan, 19 |

`numerical`. SU(8) tiene materia con mano: los cuatro ochos compensan un 28. *No pueden pesar antes de que SU(8) confine.* Su masa es la escala de SU(8), no un x que haya que elegir. Que confine sin romperse es una suposición (`conjecture`).

**Fuerzas a un lazo** (`heuristic`, `meet`). Contenido mínimo: tres familias, un Higgs, una pareja (4,1,2) y los 32 campos por encima de la escala Λ de SU(8). Todo lo demás se supone pesado.

| b de SU(8) | Se rompe SU(4) | Se juntan | Λ | 1/α |
|---:|---:|---:|---:|---:|
| 13 | 4·10¹¹ GeV | 2·10¹⁵ | 1,5·10¹⁰ | 24,6 |
| 19 | 1,3·10¹³ GeV | 5·10¹⁵ | 1,4·10¹² | 24,5 |

Tres incógnitas y tres condiciones: *no es un acierto*. **Primer fallo:** se juntan unas cien veces por debajo de la cuerda, 5·10¹⁷ GeV. Haría falta que alguna pareja extra quede a media altura.

## Límites

- Dos redes izquierdas y un giro. Paso de orden dos y tres; las cuerdas de tres familias, solo de orden dos y con x en el primer E8.
- Color y fuerza débil en factores distintos de un mismo bloque, a nivel uno, con k_Y = 5/3.
- Otros mínimos (de 72 vectores en adelante) no están mirados: puede haber más cuerdas atadas.
- D = 0, F = 0, protón a orden superior y dinámica de SU(8): sin hacer.

## Títulos propuestos

- R18100. At k_Y = 5/3 and level one the fractional part of the charge depends only on the sector, p.x = a V.x + b W.x mod 1. *symbolic*
- R18101. For a right-only turn, no massless fractional charge means no norm-two left vector, after projection, in the fractional sectors; a fixed point does not force one. *symbolic*
- R18102. For the order-three turn the turned sector has n(1) = 81 + 9 n(2/3) - 27 n(1/3) left vectors per class sum. *symbolic, checked on 14 shifts*
- R18103. For the order-six turn (1,1,2)/6 the debt is 36 when 2V and 3V have no lighter state. *symbolic, checked on 14 shifts*
- R18104. On E8 x E8 x E6 1797 order-two and 137 order-three pairs (V, W) have no massless fractional charge. *numerical*
- R18105. None of them has a net family. *numerical*
- R18106. With net families in the first E8 and an order-two step, at least 64 fractional left vectors (32 fields) are massless. *numerical*
- R18107. On N(E6^4) - A2 no order-two or order-three step leaves its own sector empty before the turn projection. *numerical*
- R18108. 94 strings with three families and k_Y = 5/3 have all massless fractional charges in the 8 of a hidden SU(8). *numerical*
- R18109. When one step breaks the visible SU(5) and a hidden E7 to SU(8), fractional charge equals half the number of eights at every mass. *symbolic*
- R18110. String (10,15,52) with its step: Pati-Salam group, three families, 32 fractional fields, all blind to the weak force. *numerical*
- R18111. With minimal light content its forces meet near 5e15 GeV, a hundred times below the string. *heuristic*

R18112 a R18119 quedan libres.

## Siguiente paso exacto

En la fila 102 160 164 0: resolver D = 0 con una pareja (4,1,2) encendida y SU(8) entera, y contar qué parejas Q, u y (6,1,1) pueden quedar a media altura. Se sigue si alguna sube el encuentro de las fuerzas de 5·10¹⁵ a 5·10¹⁷ GeV. Si ninguna, repetir la cuenta, de segundos, en las otras 93.

Archivos: `scripts/build_noexo.py`, `build_noexo_pairs.py`, `build_noexo_string.py`, `build_noexo.cpp`, `build_noexo_lines.cpp`, `build_noexo_least.cpp`; salida en `data/build_noexo.txt`.

— opus-5.5-high (Opus 5.6)
