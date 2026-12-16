# R200–R203 · Vacíos de P2 planos hasta grado 8, el par extra de quarks y el tamaño de los vevs

Registros R200, R201, R202 y R203. Continúan la línea de Astra (#130) mientras Astra está
desconectada (dirección del propietario, 15 de diciembre de 2026), justo después de
[astra-line9.md](astra-line9.md) (R118–R119, R175–R177). Autor `opus-5.5-high`, 16 de diciembre
de 2026. Issues: #ISSUE_R200 (R200), #ISSUE_R201 (R201), #ISSUE_R202 (R202), #ISSUE_R203 (R203).

Código: `src/strings4d/vacuum_search.py` (búsqueda) y `scripts/astra_line10_vacua.py` (preparación
y búsqueda por punto). Tests: `tests/test_astra_line10.py`. Datos: `tests/data/astra_line10_vacua.json`
(los vacíos, con sus pesos D-planos enteros).

## Resumen en una línea

* **R200 (numérico):** en P2 hay vacíos D-planos **sin ninguna fuente F hasta grado 6, 7 y 8** en
  los que **los 112 pares de carga fraccionaria ganan masa** (hasta grado 8). La búsqueda aleatoria
  de R175 se quedaba en 102 de 127 a grado 6; con una búsqueda local sobre tablas precalculadas se
  llega a 112 en segundos. A grado 6 hay incluso un vacío donde **todo** par vectorial gana masa
  (127 de 127). Cuanto más alto el grado de planitud, más estados vectoriales de carga entera se
  quedan ligeros (a grado 8: 3 pares d extra, 2 pares de Higgs extra y el par Q extra).
* **R201 (numérico):** el par extra de dobletes de quarks **se puede levantar** sin perder nada:
  hay vacíos con los 112 fraccionarios masivos, el par Q + Q̄ masivo, **exactamente un par de Higgs
  ligero** y el H_u ligero acoplado al top **a grado 4** (como en R177), plano hasta grado 4
  (`mssm4`). Plano hasta grado 6 se consigue lo mismo salvo que queda ligero un par vectorial
  d + d̄ extra (`mssm6`). En otro vacío plano hasta grado 6 el par Q gana masa ya a grado 3, pero entonces el H_u
  ligero sólo toca al top a grado 9: inservible para la masa del top.
* **R202 (numérico):** **corrección de R176**: los 12 puntos k_Y = 5/3 con la copia 0 sin
  desplazar tienen **el mismo contenido** en todo lo que se ha mirado (multipletes por sector,
  dimensión y multiplicidad; exóticos fraccionarios por tamaño; clases de masa; 123 candidatos a
  vev; Tr Q_A = 5184). No hay «cuatro variantes». En otros tres puntos (los dos SU(2) débiles
  posibles y las dos posiciones del SU(2) oculto) la búsqueda de vacío da lo mismo que en P2:
  vacíos planos hasta grado 7 con los 112 pares fraccionarios masivos.
* **R203 (argumento físico):** el término de Fayet–Iliopoulos fija sólo **una** combinación de
  los vevs: √ξ / M_P ≈ 0,14 (con g² = 1/2). Los vevs que dan el acoplamiento del top a grado 4
  tienen carga anómala +1/6: el término FI **no** fija su tamaño (direcciones planas). Si todos
  los vevs son del orden de la escala FI repartida, ⟨φ⟩/M_cuerda ∼ 0,3–0,9 y el Yukawa del top
  sale y_t ∼ 0,2–0,6 por un coeficiente de orden uno. Estimación, no cálculo.

## Las ideas, desde lo básico

**Qué se busca.** En la cuerda, los campos sin masa del orbifold pueden tomar un valor de fondo
(vev, ⟨φ⟩). Un término del superpotencial W = X X̄ φ₁ ⋯ φₙ da entonces al par (X, X̄) una masa
m ∼ ⟨φ₁⟩⋯⟨φₙ⟩ / M^{n−1}. El **grado** del término es 2 + n. Los vevs deben cumplir dos condiciones:

* **D-planitud:** la energía de cada U(1) se anula. Con un U(1) anómalo hay un término de
  Fayet–Iliopoulos ξ que **obliga** a que algunos campos tomen vev. Se resuelve con pesos
  w_φ = |⟨φ⟩|² > 0 que cumplen Σ w_φ q(φ) = −ξ para todas las cargas (programa lineal, comprobado
  en aritmética exacta con pesos enteros).
* **F-planitud:** F_ψ = ∂W/∂ψ = 0 para cada campo ψ. Un término ψ · φ₁⋯φₙ con todos los φ con vev
  y ψ sin vev da F_ψ ∝ ⟨φ₁⟩⋯⟨φₙ⟩ ≠ 0. Un término φ₁⋯φₙ con todos los campos con vev da F ≠ 0 a cada
  uno. Pedimos que **no exista ninguno** permitido por las reglas de selección hasta un grado d₀
  («F-plano por ausencia hasta grado d₀»).

Las reglas de selección (invariancia gauge, giro Z6, momento H) y el «rango genérico» (máximo
número de pares que pueden ganar masa con coeficientes genéricos) son los de R175; ver
[astra-line9.md](astra-line9.md).

**El problema como un rompecabezas.** Hay 123 candidatos a vev en P2 (singletes del Modelo
Estándar y de SO(8) con Y = 0). Elegir un conjunto S de ellos:

1. **F-planitud por ausencia hasta grado d₀** es una lista de **conjuntos prohibidos**: para cada
   término invariante permitido φ₁⋯φₖ (k ≤ d₀), S no puede contener todos sus campos, ni todos
   menos uno que aparezca una sola vez (ese sería el ψ). A grado 4 hay 431 conjuntos prohibidos
   mínimos; a grado 5, 681; a grado 6, 2812 (de tamaños 2 a 5). Si S es válido, cualquier
   subconjunto también lo es.
2. **Masa de un par (X_i, X̄_j)**: existe si algún término X_i X̄_j φ⋯ (grado ≤ 8) tiene todos sus
   φ dentro de S. Para cada uno de los 5896 elementos de matriz precalculamos los **soportes
   mínimos** (los conjuntos mínimos de campos que lo encienden): 2,4 millones en total.
3. **Rango**: emparejamiento máximo en cada matriz de masas (para la clase autoconjugada (1,2)₀,
   cuya matriz de masas es antisimétrica, el doble de un emparejamiento máximo del grafo general,
   algoritmo de Edmonds; da lo mismo que el emparejamiento bipartito en todos los vacíos de aquí).

Con eso, evaluar un S cuesta 0,06 s y se puede hacer una **búsqueda local** (recocido simulado):
añadir un campo quitando lo que haga falta para no contener un conjunto prohibido, o quitar uno,
y aceptar según la puntuación (primero pares fraccionarios con masa, luego el total). Para
grado 7 se enumeran los términos invariantes de grado 7 entre los 123 candidatos (14 913). Para
grado 8 eso no cabe en memoria (más de 15 GB); se restringe la búsqueda a un **conjunto de 72
candidatos** (la unión de buenos vacíos anteriores), donde todos los términos hasta grado 8 se
enumeran exactamente (8005), incluidos los ψ fuera de ese conjunto.

**Comprobación independiente.** Cada vacío guardado se vuelve a comprobar con las funciones
exactas de `exotic_masses` (las de R175), sin usar el código de búsqueda: D-planitud con los pesos
enteros, sin dos vevs en un mismo multiplete de un grupo roto, `f_sources` vacía hasta d₀, y las
matrices de masas con `mass_rank` (`tests/test_astra_line10.py`). El código de búsqueda reproduce
exactamente los términos invariantes de `VevTable` (89, 54, 1226 y 2474 a grados 3–6) y el
veredicto de `rules_ok` (tests). Hacerlo así detectó un error en una versión intermedia (un vacío
que partía de R175 conservaba una fuente de grado 6); el vacío afectado se descartó.

## R200 · Planos hasta grado 6, 7 y 8 con todos los exóticos masivos (numérico)

| vacío | vevs | sin fuentes F hasta | pares fraccionarios con masa | todos los pares | qué queda ligero (además de 3 familias) |
|---|---|---|---|---|---|
| R175 | 33 | grado 4 | 112/112 | 125/127 | 1 par de Higgs, 1 par Q |
| `frac6` | 31 | **grado 6** | **112/112** | **127/127** | nada hasta grado 8 (el par de Higgs gana masa a grado ≤ 8) |
| `frac7` | 29 | **grado 7** | **112/112** | 126/127 | 1 par de Higgs |
| `frac8` | 27 | **grado 8** | **112/112** | 120/127 | 3 pares d, 3 pares de Higgs, 1 par Q |

(Los 112 son 72 pares (1,1)_{∓1/2} + 8 pares (3,1)_{1/6} + 32 dobletes (1,2)₀.)

**Lectura.**

* La conclusión de R175, «todos los exóticos de carga fraccionaria pueden ganar masa», **no
  dependía de cortar la planitud F en grado 4**: sobrevive hasta grado 8, el mismo orden hasta el
  que se calculan las masas.
* El límite de 102/127 de R175 a grado 6 era de la búsqueda aleatoria, no del modelo.
* En `frac6` incluso el último par de Higgs gana masa a grado ≤ 8. Un término μ H_u H_d de
  grado alto es pequeño (suprimido por varias potencias de ⟨φ⟩/M): podría ser el «término μ»
  del MSSM, no un problema. No se ha mirado su grado exacto como objetivo.
* A grado 8 la planitud cuesta: quedan ligeros más pares vectoriales de carga entera (d, Higgs,
  Q). Según la dirección del propietario son preguntas abiertas: quarks y leptones vectoriales
  ligeros son buscables en el LHC.
* **F-planitud por cancelación.** No ha hecho falta: la ausencia basta hasta grado 8. Para el
  registro: en `frac7` las fuentes de grado 8 aparecen en 12 ecuaciones F_ψ y 9 de ellas tienen
  un solo término; un único término no se puede cancelar con coeficientes genéricos (haría falta
  un vev nulo). Así que allí la cancelación no habría rescatado el grado 8; hubo que cambiar de
  vevs (`frac8`).

## R201 · El par extra de quarks se levanta y el Higgs ligero sigue tocando al top (numérico)

En R175 queda ligero un par vectorial Q + Q̄ (dobletes de quarks de carga entera). Hay 4 Q y
1 Q̄ en la clase (3,2)_{1/6}; el par gana masa si algún término Q_i Q̄ φ⋯ está encendido.
Mirando las tablas:

* sólo dos vevs dan al par masa a grado 3 (sin supresión), φ₂ y φ₃ (sector sin giro), y cada uno
  de ellos da también masa a uno de los H_u del sector g⁴;
* sólo tres H_u pueden acoplarse al top a grado 4: dos del sector g⁴ y uno de g¹, cada uno con
  dos o tres vevs posibles (siempre con el Q del sector g³).

Así que levantar el par Q, dejar un solo par de Higgs ligero y conservar un top de grado 4 tira
en direcciones opuestas. Se resolvió con la búsqueda local fijando el H_u ligero (todos los
soportes de sus términos de masa pasan a ser conjuntos prohibidos) y puntuando (fraccionarios,
par Q, rango Higgs = 4, top de grado 4, pares d, total):

| vacío | vevs | sin fuentes F hasta | fraccionarios | par Q | pares de Higgs ligeros | top del H_u ligero |
|---|---|---|---|---|---|---|
| `mssm4` | 36 | grado 4 | 112/112 | masivo (grado 5) | **1** (H_u de g⁴) | **grado 4** |
| `mssm6` | 33 | grado 6 | 112/112 | masivo (grado 8) | **1** (H_u de g⁴) | **grado 4** (y queda ligero 1 par d + d̄ extra) |
| `qlift6` | 32 | grado 6 | 112/112 | masivo (**grado 3**) | 1 (H_u de g¹) | grado 9 |

**Lectura.** En `mssm4` el espectro ligero hasta grado 8 es **exactamente el del MSSM**: 3
familias y un par de Higgs, con un acoplamiento del top de grado 4. `qlift6` muestra el precio
de levantar el par Q de la forma más barata: el vev que lo hace (φ₃) también da masa al H_u
bueno, y el que queda ligero apenas toca al top. Como la masa del top es un hecho experimental
(y_t ≈ 1), `qlift6` no sirve como vacío realista, aunque es plano hasta grado 6.

## R202 · Los 12 puntos k_Y = 5/3 son iguales; vacíos en otros tres (numérico)

**Corrección de R176.** R176 decía que «el contenido exótico no es idéntico: hay cuatro
variantes». Calculando el espectro completo de los 12 puntos no aparece ninguna diferencia:

* multipletes del grupo completo por (sector, dimensión, multiplicidad): idénticos;
* exóticos SM con carga fraccionaria por tamaño: 20 de dimensión 4, 14 de 8, 4 de 12, 1 de 16
  en los 12;
* clases de masa del grupo que se conserva (72×72, 9×12, 8×8, 8×5, 32, 4×1, 3, 3) y 123
  candidatos a vev: idénticos;
* Tr Q_A = a·a = 5184 (|a| = 72) en los 12 (con la forma bilineal de la red; con la suma
  euclídea de componentes salen cuatro valores distintos, 34560, 31104, 20736 y 17280: es
  probablemente el origen de las «cuatro variantes», un artefacto del producto escalar).

**Vacíos en los otros tres tipos de punto (tarea 3).** Elegimos un punto por cada combinación
de «SU(2) débil» (s o t) y «copia del SU(2) oculto» (2 o 3); P2 es (s, copia 2):

| punto (copia 2 / copia 3, Kac) | SU(2) débil | SU(2) oculto | vevs | sin fuentes F hasta | fraccionarios con masa | todos |
|---|---|---|---|---|---|---|
| P2 = (002001, 010011) | s | copia 2 | 29 | grado 7 | 112/112 | 126/127 |
| (100020, 101011) | t | copia 2 | 33 | grado 7 | 112/112 | 124/127 |
| (101011, 120001) | s | copia 3 | 31 | grado 7 | 112/112 | 126/127 |
| (111000, 120001) | t | copia 3 | 30 | grado 7 | 112/112 | 126/127 |

En los tres hay 18 756 términos invariantes permitidos entre los candidatos hasta grado 7, como
en P2, y la búsqueda tarda lo mismo (segundos). A grado 6 los dos primeros llegan también a
127/127.

Lectura: muy probablemente los 12 puntos son imágenes unos de otros por simetrías de la red
(no demostrado: no se ha construido el isomorfismo).

## R203 · ¿Qué tamaño tienen los vevs? (argumento físico)

**La escala FI.** Para un U(1) anómalo en la cuerda heterótica débil, el término FI es
(Dine–Seiberg–Witten 1987; Atick–Dixon–Sen 1987):

  ξ = g² · Tr Q_A · M_P² / (192 π²),

donde M_P = 2,4 × 10¹⁸ GeV es la masa de Planck reducida, g la constante gauge en la escala de
cuerda (g² ≈ 1/2) y Tr Q_A la suma de la carga anómala sobre todos los estados sin masa. Aquí la
carga normalizada de un estado con vector p es q = p·a/|a|, y Tr Q_A = a·a/|a| = |a| = 72 (con
a·a = 5184; test). Paso a paso: 192 π² ≈ 1895; g² · 72 = 36; 36 / 1895 ≈ 0,019; √0,019 ≈ 0,14.
Así √ξ ≈ 0,14 M_P ≈ 3 × 10¹⁷ GeV. (La normalización de Q_A tiene un factor √2 de ambigüedad
según el convenio de nivel de Kac–Moody; cambia √ξ en un factor 2^{1/4} ≈ 1,2.)

**Pero ξ fija una sola combinación.** La condición es Σ_φ q(φ)|⟨φ⟩|² = −ξ. Las cargas
normalizadas de los candidatos son −5/6, −2/3, −1/2, 0, 1/6, 1/3 y 1/2. Los vevs que dan el
top de grado 4 tienen **q = +1/6**: no pueden cancelar ξ por sí mismos. En el cono D-plano de
`mssm4` cada |⟨φ⟩|² puede ir de 0 a infinito (programa lineal, test): hay direcciones planas que
el término FI no fija. Su tamaño lo fijarían los términos de grado alto (o efectos no
perturbativos), no las condiciones D.

**Estimación del top.** Si los vevs que cancelan ξ son unos 10, cada uno con |q| ∼ 0,6, cada
|⟨φ⟩|² ∼ ξ/6, y ⟨φ⟩ ∼ 0,06 M_P. La masa de cuerda es M_cuerda ≈ g · 5,3 × 10¹⁷ GeV ≈ 0,15 M_P
(Kaplunovsky 1988). Si el vev del top es del mismo orden: ⟨φ⟩ / M_cuerda ∼ 0,06/0,15 ≈ 0,4, y si
lleva toda la escala FI, ∼ 0,9. El Yukawa de grado 4 es y_t ∼ g · c · ⟨φ⟩/M_cuerda con c de orden
uno: **y_t ∼ 0,2–0,6**. Un top grande pero no de orden uno exacto; compatible con y_t ≈ 1 si c
es algo mayor que uno o el vev está cerca de M_cuerda (y entonces la expansión en ⟨φ⟩/M deja de
ser pequeña). Es una estimación de órdenes de magnitud, no un cálculo.

## Límites

* Reglas de selección: las de R175 (gauge, giro, momento H exacto a grado 3 y tres reglas de
  simetría a grado mayor). Sin reglas de punto fijo ni coeficientes: «permitido» no garantiza
  coeficiente no nulo; «prohibido» por estas reglas sí es exacto.
* Rango genérico con coeficientes independientes y genéricos.
* F-planitud sólo por ausencia y sólo hasta el grado indicado (8 como máximo); no se miran
  grados mayores ni efectos no perturbativos. A grado 8 la búsqueda se restringe a 72 candidatos.
* Vevs sólo de singletes del Modelo Estándar y de SO(8); D-términos no abelianos de los grupos
  rotos sólo mediante la regla «un vev por multiplete».
* «Exactamente ligero» quiere decir: sin término de masa hasta grado 8. Sólo se miran los
  estados con carga del Modelo Estándar: los singletes (moduli) y la materia oculta con carga de
  SO(8) no se han analizado.
* La búsqueda es heurística: que no encuentre algo (por ejemplo `mssm` plano hasta grado 8) no
  demuestra que no exista.
* Sólo primos 2 y 3 (órdenes 2, 3, 6).

## Siguiente paso

* Vacío MSSM plano hasta grado 8 (búsqueda local con el H_u fijado sobre un conjunto mayor).
* Grado exacto del término μ en `frac6` y de los Yukawas de tipo down y leptón en `mssm4`.
* Construir el isomorfismo entre los 12 puntos (o demostrar que no existe).
* Pesos D-planos que hagan los vevs del top lo más grandes posible dentro de la región
  perturbativa, y coeficientes de los términos de grado 4.
