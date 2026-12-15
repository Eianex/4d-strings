# R114–R117 · Barrido completo, una hipercarga en el punto de R099 y la regla «mod 3»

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
  Es la primera hipercarga de esta línea.
* **R116 (numérico, barrido completo):** los 16172 puntos, con el recuento de
  familias y de estados de color con carga oculta.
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
| SU(5), SU(4) (SO(8) roto) | s | 0 |
| SU(5), SU(4) (SO(8) roto) | t | 0 |

R099_EXTRA_ROWS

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

SCAN_SECTION

## R117 · La regla s ≡ t (mod 3) (numérico, exhaustivo)

MOD3_SECTION

## Límites

* Solo el índice quiral neto; no se calcula el espectro vectorial.
* Solo desplazamientos de orden que divide a 6 (primos 2 y 3).
* «Romper» un grupo oculto quiere decir que Y puede tener componente en su Cartan;
  no se construye el Higgs que lo rompe.
* El criterio estricto exige exactamente el contenido del Modelo Estándar más
  pares; no se buscan modelos con exóticos quirales.
