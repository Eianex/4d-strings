# R114–R117 · Barrido completo: 276 puntos de tres familias con hipercarga, el punto de R099 y la regla «mod 3»

Registros R114, R115, R116 y R117. Continúan la línea de Astra (#130) mientras
Astra está desconectada (dirección del propietario, 15 de diciembre de 2026).
Autor `opus-5.5-high`. Código: `src/strings4d/hidden_neutral_scan.py`,
`scripts/hidden_neutral_scan.py` (etapa 1) y `scripts/hidden_neutral_stage2.py`
(etapa 2). Tests: `tests/test_hidden_neutral_scan.py`. Los datos de red y las
descomposiciones son exactos; las trazas con giro se calculan en coma flotante y
se redondean a semienteros (tolerancia 1e-6), como en R099–R112.

## Resumen en una línea

* **R114 (corrección):** la búsqueda de hipercarga de R110 tenía mal el signo de
  los pares vectoriales de quarks. Corregida, las conclusiones de R110 y R112 se
  mantienen.
* **R115 (numérico, búsqueda completa):** en el punto de tres familias de R099,
  **rompiendo el SU(4) oculto y con SU(2)_t como SU(2) débil, sí hay
  hipercarga**: exactamente 3 familias del Modelo Estándar más pares vectoriales.
  Fue la primera hipercarga encontrada en esta línea; R116 encuentra muchas más
  sin romper nada oculto.
* **R116 (numérico, barrido completo):** de los 16172 puntos, 2436 tienen tres
  familias. Ninguno tiene todo el color sin carga oculta, pero **276 admiten una
  hipercarga del Modelo Estándar sin romper ningún grupo oculto**. En 48 la
  normalización es **k_Y = 5/3, la de la unificación SU(5)**, y 12 de ellos tienen la
  copia 0 sin desplazar.
* **R117 (numérico, exhaustivo):** la regla s ≡ t (mod 3) vale exactamente para
  los desplazamientos de la copia 0 equivalentes a no desplazar; no se encontró
  una demostración estructural.

## Las ideas, desde lo básico

**Familias.** Un quark izquierdo del Modelo Estándar es un doblete de SU(2) y un
triplete de color: lo escribimos (3,2). Contamos los (3,2) menos los (3̄,2): es
el número neto de familias, s para el primer SU(2) visible y t para el segundo.
El Modelo Estándar tiene 3.

**Hipercarga.** Además del color y del SU(2), cada partícula tiene una carga Y (la
hipercarga). La carga eléctrica es Q = T₃ + Y, con T₃ = ±1/2 en un doblete. En una
familia: Q en Y = 1/6, u^c en −2/3, d^c en 1/3, L en −1/2, e^c en 1. En la imagen
de desplazamiento cada estado tiene un vector de momento p, y una carga es un
producto escalar Y = p·y con un vector fijo y. Buscar una hipercarga es buscar
ese y.

**Par vectorial.** Un estado (R, Y) y otro (R̄, −Y) (la representación conjugada con
la carga opuesta) pueden ganar masa juntos sin romper nada del Modelo Estándar.
Por eso el criterio «estricto» admite cualquier número de esos pares, además de
las 3 familias.

## R114 · Corrección del signo de los pares (numérico)

La búsqueda de R110 da a cada estado una de estas opciones: tomar un valor del
Modelo Estándar, tomar Y = 0 (solo singletes), o formar par vectorial con otro
estado de su clase. Para la clase de los dobletes de quarks (y la de los
tripletes singletes) el par es (3,2) con Y más (3̄,2) con −Y. La ecuación correcta
es

  Y_i + Y_j = 0,

pero el código imponía Y_i − Y_j = 0. Con eso se perdían ramas y la búsqueda no
era completa. Un ejemplo de juguete que solo tiene la solución con el par está en
`test_pairing_sign`.

Repetido todo con la corrección:

* **R110** (punto de R099, ocultos sin romper): sigue sin hipercarga en las dos
  lecturas izquierda-derecha. Con SU(5) roto y SU(2)_s débil, tampoco. El
  criterio débil en el plano de SU(2)_s débil, tampoco (4586 estratos).
* **R112** (punto P0): sigue sin hipercarga para cualquier elección de grupos
  ocultos rotos. Con SU(3)′ sin romper, el sector de dobletes de quarks deja dos
  subespacios y falla el sector (3̄,1).

**Búsqueda por etapas.** La búsqueda nueva (`staged_search`) hace lo mismo clase
por clase: primero Q, luego D (tripletes de color singletes de SU(2)), luego L y
E. Cada etapa guarda todos los subespacios en los que esa clase ya es
exactamente la del Modelo Estándar. Elige siempre el estado con menos opciones
posibles («primero el que falla»). Sigue siendo completa: toda solución está en
algún subespacio de cada etapa. En el caso de R115 pasa de 10988 nudos a 177.

**Barrido rápido.** El cálculo de un punto bajó de 15–40 s a unos 0,7 s sin cambiar
ningún número: los vectores de la red se enumeran una vez por sector con enteros
en lugar de fracciones, la parte derecha se guarda en caché y el sector sin giro
usa cargas precalculadas. El test `test_fast_path_matches_slow` compara con el
camino lento; el barrido completo reproduce exactamente la tabla de R099 en los
389 puntos con la copia 0 sin desplazar.

## R115 · Una hipercarga en el punto de R099 (numérico, búsqueda completa)

El punto: desplazamiento visible 000123; Kac (1,0,1,0,0,0) en la copia 2 y
(0,1,0,0,1,1) en la copia 3; copia 0 sin desplazar. Grupo: visible SU(3) ×
SU(2)_s × SU(2)_t × U(1)²; oculto SO(8) × SU(5) × SU(4) × U(1)⁵.

Se busca Y ortogonal al U(1) anómalo, que conmute con SU(3) de color, con el
SU(2) débil y con los grupos ocultos que se dejan sin romper. Resultado de la
búsqueda completa para cada elección:

| ocultos sin romper | SU(2) débil | hipercargas |
|---|---|---|
| SO(8), SU(5), SU(4) | s | 0 |
| SO(8), SU(5), SU(4) | t | 0 |
| SO(8), SU(5) (SU(4) roto) | s | 0 |
| **SO(8), SU(5) (SU(4) roto)** | **t** | **4** |
| SO(8), SU(4) (SU(5) roto) | s | 0 |
| SO(8), SU(4) (SU(5) roto) | t | 0 |
| SU(5), SU(4) (SO(8) roto) | s | 0 |
| SU(5), SU(4) (SO(8) roto) | t | 0 |

Con SU(4) y SU(5) rotos, o con todo roto, la búsqueda no terminó en esta sesión. Las
filas de la tabla son búsquedas completas.

**Las 4 soluciones** (SO(8) y SU(5) sin romper, SU(2)_t débil):

* cada una da **exactamente 3 familias del Modelo Estándar** más pares
  vectoriales y estados con Y = 0;
* Y es ortogonal al U(1) anómalo, así que no tiene anomalías;
* Y tiene componentes en el Cartan de SU(4) y de SU(2)_s: **rompe SU(4) y
  SU(2)_s**. SU(2)_s hace el papel del SU(2)_R de los modelos
  izquierda-derecha;
* Y no tiene componente en la copia 0;
* normalización k_Y = 2 y·y = **8/3**. En una gran unificación SU(5) sería 5/3.
  8/3 no es la de SU(5); es una pregunta abierta, no un defecto;
* las cuatro difieren solo en la copia 3 (el Cartan de SU(4)); probablemente son
  imágenes por el grupo de Weyl de SU(4) (no comprobado).

**El espectro con la solución 0** (número de estados contando la dimensión de
SO(8) × SU(5); signo + para (3,2) y (3̄,1), − para los conjugados):

| clase | Y: estados |
|---|---|
| dobletes de quarks (3,2) | 1/6: 4 con signo +, 1 con signo − → **3 netos** |
| (3̄,1) | −2/3: 4 (+) y 2/3: 1 (−) → **3 u^c**; 1/3: 12 (+) y −1/3: 9 (−) → **3 d^c**; pares en ±1/6 (5 + 5) y ±5/6 (1 + 1) |
| dobletes sin color | −1/2: 13 y 1/2: 10 → **3 L**; 10 dobletes con Y = 0; ±1: 1 + 1 |
| singletes | 1: 8 y −1: 5 → **3 e^c**; 145 con Y = 0; ±1/2: 62 + 62 |

**Qué es exótico.** Todo lo que no es de las 3 familias viene en pares vectoriales
(o tiene Y = 0), pero muchos de esos pares tienen **carga eléctrica
fraccionaria**: tripletes de color con Y = ±1/6 y ±5/6, singletes con Y = ±1/2 y
dobletes con Y = 0 (cargas ±1/2). Siguiendo la dirección del propietario, son
preguntas abiertas: pueden ganar masa a la vez sin romper el Modelo Estándar,
pero no se ha comprobado que haya acoplamientos que lo hagan.

**Qué falta para que sea un modelo.** Romper SU(4) y SU(2)_s necesita un Higgs con
las cargas adecuadas y una dirección plana. No se ha estudiado. Tampoco el
espectro vectorial, solo el índice quiral.

## R116 · El barrido completo y los puntos sin carga oculta (numérico)

**Etapa 1: familias en los 16172 puntos (numérico, completo).** Para cada punto
coherente (y₀, y₂, y₃) se calcula el espectro quiral neto con las 22 cargas y se
cuentan s y t. Tabla completa en `WHOLE_SCAN` del test. Lo principal:

| (s, t) | puntos |
|---|---|
| (−1, −1) | 4804 |
| (−2, −2) | 1572 |
| (−2, −1) y (−1, −2) | 1422 cada uno |
| (0, 0) | 1030 |
| (−3, −1) y (−1, −3) | 636 cada uno |
| (1, 1) | 576 |
| **(−3, −3)** | **336** |
| (−3, 0) y (0, −3) | 300 cada uno |
| (3, 3) | 36 |
| otros 43 valores | 2994 en total |

* **2436 puntos tienen 3 dobletes netos de quarks para al menos un SU(2)**, y 372 para
  los dos. Son los candidatos a tres familias: el SU(2) con |s| = 3 (o |t| = 3) hace de
  SU(2) débil.
* La tabla es simétrica bajo s ↔ t, punto por punto en número.
* Aparecen hasta 12 familias netas, (−12, 0).

**Etapa 2a: ¿hay color sin carga oculta? (numérico, completo).** Para cada candidato se
cuentan los estados izquierdos con color que llevan carga de un grupo oculto no abeliano.
Se usa una fórmula exacta y rápida: el número de singletes de un carácter es
Σ_w signo(w) · m(ρ − wρ), una suma sobre el grupo de Weyl (51840 términos para E₆).
Resultado:

* **ningún candidato tiene todo el color sin carga oculta**;
* el mínimo son **12 estados** (por ejemplo un (3, 4) de SU(4) oculto), en 216
  candidatos; el máximo, 114.

**Etapa 2b: hipercarga con todos los ocultos sin romper (numérico, búsqueda completa).**
La pregunta pasa a ser si los estados con carga oculta **bloquean** la hipercarga. En
cada candidato y para cada SU(2) con 3 familias se hace la búsqueda por etapas, con Y
ortogonal al U(1) anómalo y conmutando con SU(3), con el SU(2) débil y con **todos** los
grupos ocultos. Ningún grupo oculto se rompe. Todas las búsquedas terminan (ninguna
llega al límite de nudos).

* **276 puntos admiten una hipercarga del Modelo Estándar** con los ocultos intactos:
  exactamente 3 familias más pares vectoriales y estados con Y = 0, sin anomalías. En
  total son 312 lecturas: 264 con una solución y 48 con dos.
* Por (s, t): 72 en (−3, −3), 72 en (−3, −1), 72 en (−1, −3), 48 en (−3, 0) y 48 en
  (0, −3).
* **La carga oculta del color no bloquea.** Los 144 puntos con el mínimo de 12 estados
  con carga oculta tienen hipercarga. Los estados con carga oculta acaban en pares
  vectoriales.
* En ninguna solución rompe Y el otro SU(2). Queda como un SU(2) extra intacto. Bajo él,
  algunos estados del Modelo Estándar pueden ser dobletes: una especie de simetría
  horizontal, pregunta abierta.
* **Normalización.** k_Y = 2y·y vale 35/3 (144 lecturas), 2 (72), 3 (48), o el par
  {5/3, 17/3} (48 lecturas, dos soluciones). **k_Y = 5/3 es el valor de la unificación
  SU(5)**, el que da sin²θ_W = 3/8 a la escala de la cuerda. Sale en 48 puntos: 12 con
  y₀ = 0 (dentro del barrido de R099) y 12 en cada una de las tres imágenes.

**El punto P2 (k_Y = 5/3), con la copia 0 sin desplazar** (test
`test_gut_normalised_hypercharge_at_y0_zero`):

* copia 2 con Kac (0,0,2,0,0,1) y copia 3 con (0,1,0,0,1,1), el mismo desplazamiento
  de la copia 3 que en R099;
* (s, t) = (−3, 0), con SU(2)_s débil;
* oculto SO(8) × SU(2) × SU(4) × SU(4) × U(1)'s;
* sin anomalías salvo Green–Schwarz.

Con la hipercarga de k_Y = 5/3:

| clase | Y: estados |
|---|---|
| (3,2) | 1/6: 4 (+) y 1 (−) → **3 Q** |
| (3̄,1) | −2/3: 3 → **3 u^c**; 1/3: 10 (+) y −1/3: 7 (−) → **3 d^c** y 7 pares; ±1/6: 8 + 8 |
| dobletes sin color | −1/2: 7 y 1/2: 4 → **3 L** y 4 pares; 32 con Y = 0 |
| singletes | 1: 3 → **3 e^c**; 129 con Y = 0; ±1/2: 56 + 56 |

Fuera de las tres familias todo va en pares vectoriales. Los exóticos tienen otra vez
**carga eléctrica fraccionaria**: tripletes con carga ±1/6, singletes con ±1/2 y
dobletes con Y = 0. Pueden ganar masa a pares sin romper el Modelo Estándar, pero no se
ha comprobado que haya acoplamientos que lo hagan.

**El punto P1 (k_Y = 35/3)** (test `test_three_families_with_hidden_groups_unbroken`):

* y₀ = (0,0,0,2), copia 2 con (0,1,0,0,1,1) y copia 3 con (1,0,0,0,0,4);
* (s, t) = (−1, −3), con SU(2)_t débil;
* oculto SU(4) × SU(4) × SO(8);
* 72 estados de color, 12 con carga oculta;
* una sola hipercarga.

**Lectura.** La hipótesis de partida era que la hipercarga fallaba por los exóticos de
color con carga oculta. No es así en general: había un error de signo en la búsqueda
(R114). Con la búsqueda corregida, **una de cada nueve configuraciones de tres familias
admite exactamente el Modelo Estándar** sin romper nada oculto. En una de cada seis de
esas la normalización es la de la gran unificación.

## R117 · La regla s ≡ t (mod 3) (numérico, exhaustivo)

**La regla.** [R099](three-family-scan.md) observó que, con la copia 0 sin desplazar,
los dobletes netos de los dos SU(2) cumplen siempre s ≡ t (mod 3): s − t es múltiplo de
3. [R111](copy0-shift-scan.md) mostró que falla con la copia 0 desplazada. La tarea era
demostrarla donde vale.

**Dónde vale exactamente (numérico, barrido completo).** De los 130 puntos de Kac del D₄
de la copia 0, 40 admiten puntos coherentes. La regla vale en **todos** los puntos
(y₂, y₃) de solo cuatro de ellos:

* y₀ = 0 (389 puntos);
* (0,0,0,6), (0,0,6,0) y (6,0,0,0) (389 puntos cada uno).

Los tres últimos llevan un 6 en un nodo exterior: y₀ es un peso minúsculo de D₄. En el
barrido dan **exactamente el mismo (s, t) que y₀ = 0 en cada uno de los 389 puntos**.
Es la imagen de y₀ = 0 por la simetría del diagrama de D₄ extendido. En los otros 36
valores de y₀ hay entre 96 y 204 puntos que violan la regla. Ejemplo comprobado en
el test: y₀ = (0,0,0,2), copia 2 (0,0,0,0,0,3), copia 3 (0,0,0,0,1,1) da (s, t) =
(−1, −3).

**Qué está demostrado.** En el subespacio y₀ = 0 la regla es un enunciado sobre 389
modelos, y los 389 están calculados ([R099](three-family-scan.md), recalculados aquí por
el camino rápido). Es, por tanto, un **resultado exhaustivo comprobado por código**,
no una muestra.

**Qué no.** No encontramos una demostración estructural. Lo que se intentó:

* **sector por sector.** Se calcularon (2s, 2t) por separado en el sector sin giro y en
  los sectores g, g² y g³ (los 389 puntos y 38 más). La diferencia s − t **no** es
  múltiplo de 3 sector por sector. Solo la suma lo es. Por ejemplo, los restos módulo 3
  (sin giro, g, g², g³) salen (0, 1, 2, 0), (0, 2, 1, 0), (0, 0, 2, 1) o (0, 1, 1, 1).
  Una demostración tiene que mezclar sectores, por ejemplo con la invariancia modular;
* **identidad de Green–Schwarz.** La identidad lineal de R111 (Σ n·X igual en los
  dobletes de los dos SU(2), para todo U(1) X) daría la regla si hubiera un X cuyas
  cargas fueran, módulo 3, 1 en los tripletes, −1 en los antitripletes y 0 en los
  singletes de color. Con las dos U(1) visibles (h₃, h₅ de R080) no hay ninguno: las
  cargas de los dobletes de quarks y de leptones cambian de sector a sector.

**Lectura.** La regla vale solo cuando la copia 0 no está desplazada de verdad (y₀ = 0
o sus tres imágenes). Cualquier desplazamiento efectivo la rompe en algún punto, sea de
orden 2, 3 o 6. Por ejemplo, (0,3,0,0) es de orden 2 y la rompe en 120 puntos. Una
explicación plausible, sin demostrar (**conjetura**): con y₀ = 0 el SO(8) de la copia 0
queda entero, y la regla sería una propiedad de los modelos con ese SO(8) intacto.

## Límites

* Solo el índice quiral neto; no se calcula el espectro vectorial.
* Solo desplazamientos de orden que divide a 6 (primos 2 y 3).
* «Romper» un grupo oculto quiere decir que Y puede tener componente en su Cartan;
  no se construye el Higgs que lo rompe.
* El criterio estricto exige exactamente el contenido del Modelo Estándar más
  pares; no se buscan modelos con exóticos quirales.
