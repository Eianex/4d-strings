# t3-vacuum: T3, el modelo con k_Y = 5/3

> **Corrección del 27 de diciembre de 2026 (integración 28).** La frase de la sección 6 «todos los módulos geométricos fijos» es **falsa** (R8497). T3 no tiene campos sin girar que cambien el espacio interno, pero sus campos girados abren dos planos internos sin tocar el Modelo Estándar, hasta D = 6 y D = 8. X está en ese mismo espacio de vacíos (R8471). Ver `origin-5.md` y `origin-6.md`.

> **Corrección del 27 de diciembre de 2026 (integración 25).** El programa usaba una raíz equivocada del color y contaba siempre cero en uᶜdᶜdᶜ y uᶜuᶜdᶜeᶜ. Con la buena, **los dos están permitidos** en el conjunto de A y también en X (uᶜdᶜdᶜ con 2 vevs). Cae la comprobación 6: X garantiza dos de trece y A una y media de otra. Ver `t3-small.md` (R8165).

> **Nota del 27 de diciembre de 2026 (integración 24).** El punto A deja de cumplir F = 0 a grado 13, con 38 direcciones para 38 condiciones, y su fallo de fuerzas a dos lazos es 1,08 y no 0,86. X ya no es el único vacío exacto útil. Ver `t3-point-a.md` (R8120 a R8129) y `k-masses.md` (R8150 a R8159).

Tarea `t3-vacuum`, `opus-5.5-high` (Opus 5.6), 26 de diciembre de 2026. IDs propuestos R8070 a R8079 (solo propuestas). Sin PR. Un autor, nadie lo ha revisado.
T3 = R3 de `t0-top.md`: rígido Z6-II de A4⁶ #9, T = 0 (sin U(1) anómala), k_Y = 5/3.

Palabras: **S** = campos neutros con valor de vacío (vev). **Grado** = número de campos de un término de W (cúbico = 3). **Fuente** = campo x fuera de S cuya condición F_x puede recibir términos.
**Permitido no es distinto de cero**: solo están calculados los coeficientes cúbicos. **m_S** = masa de los compañeros supersimétricos.
Partículas de carga ±½ (o fraccionaria sin confinar): singletes ±½, parejas (1,2)₀ y tripletes (3,1)₁/₆.

## 0. Resultado

1. **T3 tiene un vacío que vale a todo orden: el punto X.** 54 campos encendidos, W = 0 a todo orden por una simetría exacta, y solo quedan dos condiciones F. Las dos tienen términos cúbicos, se resuelven
   y son transversales (rango 2 de 2): los términos de grado mayor solo mueven un poco la solución. V = 5·10⁻¹¹³ con la parte cúbica. Grupo: **exactamente el Modelo Estándar × SU(5) × SU(3)**,
   sin ningún fotón de más; el SU(5) solo lo sienten campos neutros y el SU(3), ninguno.
2. **Su precio:** en X quedan sin masa a todo orden *todas* las parejas de carga ±½ (24 de singletes, 8 de (1,2)₀, 8 de tripletes), 5 parejas d y 2 de dobletes además de la de Higgs. Solo un quark up
   puede pesar, ningún quark down y un leptón cargado. Y no da las fuerzas. Es una prueba de que T3 tiene vacío, no el vacío de nuestro universo.
3. **Con poca materia de más hay candidatos, no vacíos probados.** El **punto A** deja, además de las tres familias y un Higgs con μ = 0, solo una pareja (1,2)₀ y una de tripletes de carga 1/6.
   F = 0 hasta grado 12 para cualquier coeficiente; el grado 13 en adelante está abierto. Grupo ME × SU(2) × SU(3), con el SU(2) oculto a la vista solo de neutros.
4. **Regla exacta nueva, que explica las 105 y 720 comprobaciones de `t2-vacuum`:** en T3, si pesan todos los singletes ±½ y además todas las (1,2)₀ (o todos los tripletes), ninguna simetría puede
   proteger el vacío. Siempre queda algo de carga fraccionaria sin masa en W. La misma cuenta, en una línea, da la regla de T1 y T2.
5. **El top cúbico no es cero, y = g exacto**, como en T1 y T2. T3 es por dentro un modelo de Pati y Salam: el mismo acoplo da top, bottom, tau y neutrino.
6. **Protón.** En los 82 tipos de vacío con contenido mínimo, y en X y el B de abajo, uᶜdᶜdᶜ y uᶜuᶜdᶜeᶜ son **cero a todo orden** entre los campos ligeros. No hay desintegración del protón de dimensión 4.
   **Queda un problema con el experimento:** Q dᶜ L y L L eᶜ están permitidos en A desde grado 3; darían neutrinos unas mil veces por encima de lo medido en amplitud si su mezcla es de orden 1 (§4). En X, Q dᶜ L y Q Q Q L son cero.
7. **Fuerzas.** Con el contenido mínimo de A y **sin ajustar nada**, el fallo es **0,86** en 1/α (compañeros a 3 TeV). El umbral era 0,5: **no pasa**, pero T1 daba 6,7 y T2 8,6. Es el mejor de los tres.

## 1. Segundo código y estructura (R8070, numerical y symbolic)

* Escrito desde el código de pegado de A4⁶, sin `strings4d`: 60 raíces, 466 campos (212, 74, 156 y 24 por sector), la misma lista (carga, sector, momento H) para las 12 elecciones equivalentes del pegado.
  T = 1,5·10⁻¹², Σqqq = 1,7·10⁻¹³, k_Y = 5/3, contenido neto exacto de tres familias. Cinco ternas del top con carga cero, momentos H (1,1,1) y momento derecho 2·10⁻¹⁶. Un vértice por carga.
  El desplazamiento y las definiciones salen de `t0-top`; el espectro, no.
* Multipletes: 171 neutros; Q 3; uᶜ 5 y ū 2; dᶜ 12 y d 9; eᶜ 5 y ē 2; L 8 y H 5; (1,2)₀ 32; singletes 24 + 24; tripletes 8 + 8.
* **No sobra ningún fotón.** Los neutros sienten 54 generadores y en un punto genérico se rompen los 54 (rango exacto). El factor SU(3) que queda no lo siente ningún campo. Es lo contrario que en T2.
* **Pati y Salam:** SU(4) × SU(2)_L × SU(2)_R, Y = T₃R + (B − L)/2, que es lo que da k_Y = 5/3. Detrás, SU(5) × SU(4) × SU(2)³ × SU(3) × U(1)⁵.
  Las familias izquierdas son 1 singlete + 1 doblete de un SU(2) oculto; hay cinco bidobletes de Higgs, uno solo y dos dobletes de SU(2).

## 2. El top (R8071, symbolic)

Los tres campos son exponenciales puras con momento total cero: correlador de módulo 1, y la normalización es la de `t2-vacuum`. Las cinco ternas son
Q30·(u267 H354 + u274 H449) + Q33·(u267 H446 + u274 H329) + Q112·u374 H308 (índices de la tabla). Cada una vale **g**.

* Con vevs de Higgs libres la matriz cúbica up tiene rango 3: hasta tres quarks up pesados. Con **un solo Higgs ligero** el rango depende de qué mezcla sea: 1 si es uno de los cinco puros en Q30/Q33 o el de Q112;
  2 o 3 si es una mezcla. Un solo quark pesado es una elección, no una consecuencia.
* y_t = g × mezcla, con g ≈ 0,74 en el contenido de A (1/α ≈ 22,7). Mismo número que en T1 y T2: m_t corrido entre 165 y 180 GeV × sen β para mezcla de 0,7 a 1 (heuristic, un lazo).
* Pati y Salam ata y_b e y_τ a y_t si H_d sale del mismo bidoblete. Entonces tan β tendría que ser grande, o H_d otro doblete.

## 3. ¿F = 0 a todo orden? (R8072 a R8075)

**La regla de W.** W tiene orden 3 exacto módulo los cambios de cuadro. Una simetría de orden 5, 7 o 2 nunca protege W por sí sola; puede servir para prohibir otros términos. T3 tiene 16 direcciones de carga de
cada uno de esos órdenes. Recorrido:

| simetría | mirado | resultado |
|---|---|---|
| orden 3 | los 3¹⁶ = 43 046 721, todos | ninguna deja F = 0 a todo orden con D = 0 y rango completo |
| Z2 del grupo gauge y orden 3 | los 873 núcleos con rango completo, todos | **sí**: 39 a 59 campos. Con los D no abelianos el grupo cambia: ver X y E |
| Z3 del grupo gauge y orden 3 | no mirado | — |

**La regla de las cargas ½ (R8072, symbolic).** Si todos los campos de un tipo X pesan, el determinante de su matriz de masas está permitido. Su clase no depende de cómo se emparejen:
τ_X = (suma de los vectores de todos los X y conjugados) − (número de parejas) · W. Sale, módulo cambios de cuadro:

* T3: τ(singletes) + τ((1,2)₀) = W, y también τ(singletes) + τ(tripletes) = W.
* T2: τ((1,2)₀) = 2W él solo. T1: τ(singletes) + 2 τ((1,2)₀) = W.

Si esas clases están permitidas, W también. En los 3¹⁶ caracteres de orden 3 de T3 el mínimo es, en efecto, un tipo de pareja sin masa y nunca cero. Las dos salidas mínimas con vacío protegido son **una pareja de singletes ±½**, o
**una (1,2)₀ y una de tripletes**.

**El punto X, vacío exacto (R8073).** S sale de un Z2 y un Z3 con 59 campos; la rotación oculta que cumple D = 0 lo lleva a 54.

* W no está en el retículo de S: W = 0 y F_x = 0 a todo orden salvo para x = 255 y x = 279.
* F₂₅₅ tiene 3 invariantes cúbicos y F₂₇₉ tiene 2. Se anulan a la vez con D = 0; dF tiene rango 2. Con seis juegos distintos de coeficientes (módulos de 0,1 a 10) sale siempre, y al encoger los vevs hasta 0,03
  sigue ahí. Por el teorema de la función implícita, los términos de grado 5 en adelante no lo destruyen a vevs pequeños. Lo único que pide es que esos cinco coeficientes cúbicos no sean cero.
* 30 generadores ocultos rotos, 24 intactos, rango 4 y ningún U(1): SU(5). Quedan 24 direcciones planas en S.
* Vale en árbol y en lazos (simetría y conteo). No dice nada de efectos no perturbativos: el SU(5) intacto condensa y puede cambiarlo.

**Otros vacíos exactos (numerical).** El **punto E** no tiene ninguna fuente (46 campos, D = 5·10⁻⁶¹), pero le sobran dos U(1) que sienten quarks y leptones: dos fuerzas de largo alcance que no se ven.
Una búsqueda acotada (unos 230 tipos de conjunto de los 597 que tienen casi todas sus fuentes a grado 5 o menos, tres arranques fijos cada uno) dio 659 soluciones de D = F = 0 hasta grado 5. He limpiado 143, y salen
47 tipos de vacío con todas sus condiciones F resueltas y transversales. Todos llevan mucha materia de más y **todos tienen al menos un U(1) extra que sienten quarks y leptones**; el de menos materia deja 20 singletes ±½,
7 (1,2)₀, 6 tripletes, 5 d y un doblete, con dos U(1) de más. X es el único que he encontrado con el grupo visible exacto. *Aviso:* sin limpiar parecían mucho mejores. Eran campos a 10⁻⁷ que en realidad se apagan;
el programa ahora los quita y vuelve a resolver.

**Con poca materia (R8074, R8075).** Recorriendo los caracteres de orden 3 extendidos a los campos con carga hay 54 384 con {tres familias, un Higgs, una pareja ±½} y 34 992 con {tres familias, un Higgs,
una (1,2)₀, una de tripletes}; 40 y 42 tipos con D = 0 en las U(1). En los 82, μ = 0 a todo orden. (Si los tres L son de la misma clase no puede ser de otro modo: una identidad del SU(2) débil lo obliga.)

* **Punto A.** 36 campos de un conjunto de 65 no dan ningún término F hasta grado 12 (certificado entero, fuente por fuente). Su D = 0 tiene 40 campos, |D| = 7·10⁻³¹, V ≈ 10⁻⁶⁰.
  Queda un SU(2) oculto que solo sienten neutros. En ese conjunto hay tantas condiciones F como direcciones D-planas (37 y 37): si el grado 13 no se resuelve, no hay vacío.
* **Hasta grado 5 los contenidos mínimos sí tienen solución** D = F = 0, con un número por invariante oculto. En seis revisadas, con una pareja ±½ y un Higgs, no sobra ningún U(1) y queda un grupo oculto de 3 a 8 generadores.
  Faltan de 23 a 33 condiciones, de grado 6 o más: no cuentan como vacío.
* **Punto B** (59 campos, 54 generadores rotos): aguanta a vevs pequeños porque su orden dominante se cumple solo. F = 0 (10⁻¹⁸) con todos los productos de invariantes hasta grado 9; rango 16 de 24.
  Con 157 términos más de grado 6 y 7 sigue habiendo solución, con un campo menos (252 familias de grado 7 sin mirar; programa de trabajo). Contenido de más: e, u, d, tres ±½, tres (1,2)₀, uno de tripletes. Faltan 7 condiciones y quedan 11 direcciones.

## 4. Qué pasa con la materia en cada punto (R8076)

| | X (exacto) | A (hasta grado 12) | B (hasta grado 9) |
|---|---|---|---|
| grupo oculto intacto | SU(5) × SU(3) | SU(2) × SU(3) | SU(3) |
| carga ½ sin masa a todo orden | todas | 1 (1,2)₀ + 1 triplete | 3 ±½ + 3 (1,2)₀ + 1 triplete |
| otras parejas sin masa | 5 d, 2 H | ninguna | 1 e, 1 u, 1 d |
| μ | 0 | 0 | 0 |
| rango posible up / down / leptones, un H_u y un H_d | 1 / 0 / 1 | **3 / 2 / 3** | 1 / 2 / 3 |
| grado de los Yukawas up | — | 3 en los tres Q | 3 en los tres Q |
| uᶜdᶜdᶜ, uᶜuᶜdᶜeᶜ entre ligeros | 0 | **0** | 0 |
| Q dᶜ L / L L eᶜ | **0** / permitido | permitidos | permitidos |
| Q Q Q L | **0** | permitido | permitido |

* En A muchas parejas pesan solo a grado alto (d: 7 de 9 a grado 9; tripletes: 6 a grado 9; (1,2)₀: hasta 9 o más). Con vevs de una décima serían ligeras de verdad. La lista «sin masa» es la mínima.
* **Protón.** No es la paridad de materia de siempre, porque Q dᶜ L pasa. Es la clase de carga que protege W la que prohíbe todo término con tres quarks y número bariónico en los dos operadores de la tabla.
  Lo he visto en 82 de 82 y en X y B; no tengo una demostración general. Entre los campos pesados uᶜdᶜdᶜ sí existe a grado 3. Queda la dimensión 5 (Q Q Q L), sin tamaño calculado, y no miro la 6.
* **El conflicto abierto: número leptónico.** Con dos dobletes L y H_d de la misma clase, nada distingue Q dᶜ H_d de Q dᶜ L. A un lazo, m_ν ≈ 3 λ′² m_b²/(8π² m_S): con m_S = 1 TeV y m_ν < 0,05 eV pide
  **λ′ ≲ 4·10⁻⁴**, y L L eᶜ con el tau pide λ ≲ 10⁻³ (heuristic, estimación mía). El modelo da g × mezcla, 0,7 × mezcla, en los que son cúbicos. Hace falta una mezcla de una parte en mil o m_S mucho mayor. No está resuelto en A ni en B.

## 5. Fuerzas a un lazo, sin umbrales (R8077, numerical)

k = (5/3, 1, 1). La tabla da el fallo en 1/α; entre paréntesis, cuántas masas elegidas hay además de m_S.

| contenido | 1 TeV | 3 TeV | 10 TeV |
|---|---:|---:|---:|
| solo Modelo Estándar supersimétrico (0) | 2,48 | 2,60 | 2,74 |
| una pareja ±½ a m_S (0) | 3,30 | 3,39 | 3,50 |
| **A: una (1,2)₀ y una de tripletes a m_S (0)** | **0,88** | **0,86** | **0,84** |
| A con una masa común elegida (1) | 0,87 | 0,85 | 0,84 |
| B, extras a m_S (0) | 6,39 | 6,32 | 6,26 |
| X, extras a 10¹³ GeV (1) | 3,1 | 3,2 | 3,3 |

* En A, con 3 TeV: 1/α₃ = 22,7, 1/α₂ = 21,0, (1/α_Y)/k = 22,1 en la cuerda. Sobra α₂. Una masa común no lo arregla: harían falta dos masas distintas, y con ellas ya es un ajuste.
* En X los extras a m_S llevan al acoplo fuerte antes de la cuerda.
* Los tripletes y dobletes de A estarían a m_S con carga fraccionaria estable. El colisionador ya los busca: una partícula así, estable y a 1 TeV, es una predicción que se puede tumbar. Los tripletes se atan con quarks en hadrones de carga fraccionaria.

## 6. El SU(3) oculto (R8078, numerical y heuristic)

No lo siente ningún campo: es un SU(3) puro, b = 3N = 9 con su gaugino. Arranca con el mismo 1/α ≈ 22,7 a 4·10¹⁷ GeV y se hace fuerte en Λ = M e^(−2π/9α) ≈ **9·10¹⁰ GeV** (de 5·10¹⁰ a 2·10¹¹ según m_S).
Su condensado rompería la supersimetría, por gravedad, con masas Λ³/M_P² ≈ **10⁻⁴ GeV**: unos siete órdenes por debajo del TeV. Con T = 0 depende del dilatón y del tamaño de los planos internos, que no está fijado (*corregido, R8497; antes decía «todos los módulos geométricos fijos, solo depende del dilatón»*), y un único condensado lo empuja al
infinito. Así que **no basta para dar masa a los compañeros**; para 1 TeV haría falta 1/α ≈ 14. En X el SU(5), b = 15 si su materia neutra pesa, sería fuerte a Λ ≈ M e^(−2π/15α), unos 3·10¹³ GeV con el mismo 1/α:
eso sí cae en la escala de 1 a 10 TeV. Es una idea a comprobar, porque la materia del SU(5) baja b y no he calculado cuánta pesa.

## 7. Las trece comprobaciones (R8079)

G = garantizado, P = posible (permitido, sin valor calculado), X = no se cumple en ese punto.

| | comprobación | punto X | punto A |
|---|---|---|---|
| 1 | grupo y tres familias | **G** (más SU(5) y SU(3) que la materia no siente) | **G** (más SU(2) y SU(3)); que F = 0 siga desde grado 13, P |
| 2 | cargas enteras | X | X (dos parejas fraccionarias a m_S) |
| 3 | μ ≤ m_S | **G** (0 a todo orden) | **G** (0 a todo orden) |
| 4, 5 | fuerzas | X | X por poco: 0,86, umbral 0,5 |
| 6 | protón, dimensión 4 y 5 | **G**: los cuatro términos de protón son cero en W | dimensión 4 **G**; dimensión 5 P |
| 7 | protón, dimensión 6 | no calculada | no calculada |
| 8 | parejas extra pesadas | X en W | P, salvo las dos de la fila 2 |
| 9 | y_t ≥ 0,4 | P (g × mezcla) | P (g × mezcla) |
| 10 | charm/top y up/top | X (cero) | P (rango 3) |
| 11 | bottom/top | X (cero) | P |
| 12 | tau/bottom | X | P |
| 13 | neutrinos | P | P, pero amenazado por Q dᶜ L |

**Elegido:** red, plano, desplazamiento e hipercarga (de `t0-top`), y el conjunto S. **Ajustado:** ningún número. **Reproducido con garantía:** X, tres de trece (1, 3 y 6 en W). A, una completa (3) y media de otras dos (1 y 6).

## 8. Qué está comprobado y qué no

* **symbolic:** contenido y clases, coeficiente cúbico, reglas τ, W y fuentes de X, A, B y E (retículo entero), ausencia de términos hasta grado 12 en A, términos prohibidos del §4.
* **numerical:** espectro del segundo código, puntos D = F = 0, rangos de dF, recorridos completos de orden 3 y de Z2 × orden 3, fuerzas. La transversalidad de X es un rango en doble precisión con el menor valor lejos de cero, no una prueba con intervalos.
* **Asumido:** coeficientes de grado 5 o más desconocidos; donde hacen falta, un número fijo de módulo 1 por invariante, sin buscar. X no depende de ellos; B sí.
* **Primero lo que falla:** no hay vacío probado con poca materia; ni X ni A dan fuerzas dentro del umbral; el número leptónico no está protegido en A.
* «D = 0» en los recorridos usa solo las U(1). Los no abelianos se comprobaron en los puntos con nombre y en los representantes. Los conjuntos de §3 con poca materia salieron de programas de trabajo que no están en el repositorio; sus conjuntos finales sí.
* No hay umbrales, dilatón, rotura de supersimetría ni dos lazos. El Z3 gauge no se ha recorrido.
* La prueba dirigida está en `scripts/t3_vacuum_test.py` y no en `tests/`, por las reglas del trabajo delegado. Pasa (menos de un minuto).

## 9. Títulos propuestos para el registro

* R8070 (numerical): A second construction from the A4^6 glue code reproduces T3; it is a Pati-Salam model and neutral vevs can break the gauge group to exactly SM x SU(3).
* R8071 (symbolic): In T3 the five allowed cubic top couplings equal the gauge coupling; the cubic up matrix has rank three for free Higgs vevs and one to three for one light Higgs.
* R8072 (symbolic): One-line rule for half-charged matter: determinants of the mass matrices fix the class of W in T1, T2 and T3, so a protected vacuum always keeps some fractionally charged pair massless in W.
* R8073 (numerical): T3 has a supersymmetric D = F = 0 vacuum to all orders (54 fields, two transverse cubic conditions) with gauge group SM x SU(5) x SU(3) and no extra U(1).
* R8074 (numerical): No order-three discrete symmetry alone protects a full-rank D-flat vacuum of T3; with an extra gauge Z2 all 873 kernels are scanned and exact sets exist.
* R8075 (numerical): T3 has a D-flat point with three families, one Higgs pair, one (1,2)_0 pair and one (3,1)_1/6 pair, with F = 0 through degree twelve; higher degrees open.
* R8076 (symbolic): In the 82 minimal-content protected classes of T3, udd and uude vanish among light fields to all orders while QdL is allowed.
* R8077 (numerical): One-loop forces of T3: the symmetry-fixed minimal content misses by 0.86 in 1/alpha with nothing fitted.
* R8078 (heuristic): The matter-free hidden SU(3) of T3 condenses near 1e11 GeV, too low for TeV superpartners by gravity mediation.
* R8079 (numerical): Thirteen checks of the exact point X and of the minimal point A of T3.

## 10. Siguiente paso exacto

1. **Buscar vacíos exactos entre X y A**, con `t3_vacuum_exact.py search`: quedan unos 360 tipos de conjunto sin mirar, y añadir campos a X uno a uno. Lo que decide: uno sin U(1) de más y con menos materia que X.
2. **Resolver el grado 13 de A**, o encontrar un A con más direcciones planas que condiciones F.
3. **Pasar el mismo programa a T2**, que quedó en reserva sin vacío: allí solo se exigió «ninguna fuente», y X enseña que basta con que las pocas que haya sean transversales. Horas, no días.
4. Q dᶜ L: buscar una clase protegida que separe H_d de L. Si no existe en los 82 tipos (y no existe), hace falta otra simetría de orden 2 o 5 encima.

## 11. Cómo repetirlo

`PYTHONPATH=src:agents/opus-5.5-high/scripts`, tabla `data/t3_vacuum_table.json.gz` (466 campos exactos). Segundo código: `t3_vacuum_check.py`. Regla τ: `t3_vacuum_rule.py`. Recorridos: `t2_vacuum_scan.py` con `t3_vacuum_scan.c`,
`t3_vacuum_two.py`, `t3_vacuum_split.py/.c`, `t3_vacuum_exotics.py/.c`. Vacíos exactos: `t3_vacuum_exact.py`. Términos por invariantes: `t3_vacuum_invariants.py`, `t3_vacuum_solve.py`. A: `t3_vacuum_cone.py`. Grupo que queda: `t3_vacuum_unbroken.py`.
Acoplos: `t3_vacuum_physics.py`, `t3_vacuum_degrees.py`. Fuerzas: `t3_vacuum_forces.py`. Puntos y conjuntos: `data/t3_vacuum_points.json`, `data/t3_vacuum_sets.json`. Prueba: `t3_vacuum_test.py`.
He tocado dos ficheros de la rama t2-vacuum: `t2_vacuum.py` lee tablas comprimidas y `t2_vacuum_point.py` admite más pasos.

## Criterios, fijados antes de calcular (26 de diciembre)

Leído antes: `RULES.md`, `t0-top.md`, `t2-vacuum.md` y los programas `t0_top_*` y `t2_vacuum_*`. Nada ejecutado.

1. **Segundo código.** Espectro de T3 desde el código de pegado de A4⁶, sin `strings4d`: la misma lista (carga, sector, momento H), T = 0, Σqqq = 0, k_Y = 5/3, tres familias netas
   y las ternas del top con momento izquierdo y derecho nulo y momentos H (1,1,1). Si no coincide, es lo primero del informe.
2. **Grupo alcanzable.** Rango exacto módulo un primo en un punto genérico de todos los neutros. Da el mínimo de generadores que quedan siempre, no que un vacío lo alcance.
3. **Top.** Coeficiente 1 (en unidades de g) solo si los tres campos son exponenciales puras y hay un vértice por carga. Rango de la matriz cúbica up con vevs de Higgs libres y con un solo Higgs.
4. **F = 0 a todo orden.** Todos los caracteres de orden 3 con W cargado si son enumerables; si no, se dice qué parte. Un conjunto cuenta solo con D = 0 de todos los generadores a V < 1e-50 y el rango del punto 2.
   El orden 5 se mira en el retículo de cargas del modelo: W tiene orden 3 módulo los cambios de cuadro, así que un carácter de orden primo a 3 nunca protege W por sí solo; puede servir solo para prohibir otros términos.
5. **Protón.** Términos udd y QdL entre los campos ligeros en el conjunto con D = 0: prohibidos (certificado de retículo) o permitidos con su grado. Si están los dos, se da el tamaño que el experimento permite al producto y el que da el modelo.
6. **Fuerzas** a un lazo, k = (5/3, 1, 1), escala de cuerda ligada a g, sin umbrales. Umbral de acierto 0,5 en 1/α. Un ajuste con masas elegidas se cuenta como elegido.
7. **Trece comprobaciones** con garantizado / posible / no se cumple, y elegidos contra reproducidos.
8. Solo experimento y consistencia matemática excluyen. Coeficientes genéricos: un ejemplo fijo, dicho como tal, sin buscar. Cuatro horas, un proceso.
