# R590–R596 · 6A × Z6-II después de core-27: dos familias exactas en un vacío plano a todos los órdenes (punto c49), so(10)₁ sin familias, y la obstrucción de B − L es general

Registros R590–R596. Autor `opus-5.5-high`, 16 de diciembre de 2026. Continúa
[core-27.md](core-27.md) (R540–R546). Solo usamos los primos 2 y 3. Código:
[`src/strings4d/core_twentynine.py`](../src/strings4d/core_twentynine.py); pruebas:
[`tests/test_core_twentynine.py`](../tests/test_core_twentynine.py) (rápidas, unos 3 min). Espectro
congelado nuevo: `core_twentynine_point_c49.json` (punto c49, marco (0, 6)).

## Respuesta corta

1. **Dos familias en un vacío consistente** (R592). El punto **c49** (raíces A2³ + D4 + E7) tiene
   Pati–Salam de nivel 1 con **exactamente dos familias** (índice con signo 2, 2, 2, 2, 2 y ningún
   otro estado neto con carga del Modelo Estándar, k_Y = 5/3). Una búsqueda **exhaustiva** encuentra
   **12 vacíos** D-planos y F-planos **a todos los órdenes** que conservan SU(4) × SU(2)_L × SU(2)_R:
   las dos familias sobreviven. Es lo que en c48 no conseguimos. Pero en esos vacíos las reglas de
   selección **prohíben los acoplamientos de Yukawa** hasta grado 10: los quarks no ganarían masa.
2. **Tres familias con k_Y = 5/3, pero con trampa** (R591). En c48 la búsqueda completa de
   hipercargas (con el índice con signo) **demuestra** que con el SU(2)_L de Pati–Salam no hay tres
   familias con k_Y ≤ 5/3. Sí las hay si SU(2)_L es la **diagonal de dos SU(2) de nivel 1** (nivel 2):
   índice 3, 4, 4, 3, 4 con k_Y = 5/3 exacto, más 2 × (1, 1)₋₁/₂ y 2 × (3, 1)₁/₆, estados de **carga
   eléctrica fraccionaria** (−½ y 1/6 o 2/3). Es un candidato, no un modelo: nivel 2 en SU(2)_L y
   carga fraccionaria quiral son preguntas abiertas.
3. **so(10)₁ no da familias** (R590). En las cuatro clases con so(10)₁ que el marco sabe calcular
   (c90, c93, c96, c99) el número neto de 16 es **cero**. La quinta (c107) no tiene marco entero.
4. **La obstrucción de Pati–Salam → Modelo Estándar es general** (R593). B − L vive en el Cartan de
   SU(4), es ortogonal al término de Fayet–Iliopoulos, y en c52, c33, c48 y c49 todos los singletes del
   Modelo Estándar con B − L ≠ 0 tienen el **mismo signo**. Por un teorema de geometría invariante
   (Kempf–Ness / Luna–Richardson, caso del toro) **ningún** vev D-plano, ni siquiera una superposición
   ni un vev de los módulos sin torcer (moverse del punto), rompe Pati–Salam. Sin supersimetría
   cuesta energía D: 5/4 · x₀² (x₀ = |ν^c|²). No hay pares vectoriales (4, 1, 2) + (4̄, 1, 2) que
   ayuden.
5. **Los demás puntos de Pati–Salam** (R594): c26 y c51, una familia de nivel 1; c19, **dos
   familias** pero con SU(2)_R de nivel 2 (k_Y = 8/3); c27, ninguno de sus 16 marcos da cuentas
   enteras (no calculado).
6. **Paisaje** (R595). Máximo con k_Y = 5/3, todos los factores de nivel 1 y vacío probado: **dos
   familias** (c49). Tres con k_Y = 5/3 solo con SU(2)_L de nivel 2 y exóticos fraccionarios (c48),
   sin vacío estudiado.
7. **Yukawas en las puntos de una familia** (R596). En c52 y c33 los Yukawa de quark arriba, abajo y
   leptón existen **a nivel renormalizable** (grado 3, sectores θ θ θ⁴) en sus vacíos de core-27.

| Registro | Contenido | Confianza |
|---|---|---|
| R590 | Censo R541 reconstruido (etiquetas c0–c109 por número de puntos; reproduce c14, c26, c33, c48, c52, c58, c90); clases so(10)₁ c90, c93, c96, c99: g0 = so(10)₁ + su(6)₁ + su(2)₁⁵ (+ u(1)), 435, 438, 432 y 432 quirales, **16 netos = 0** (solo 6 × (10, complejo)); c107: ningún marco con Φ entero | comprobado por código |
| R591 | c48: búsqueda completa (ramificación y poda) de hipercargas con índice con signo; con SU(2)_L de Pati–Salam: 2 familias con k_Y mínimo 5/3 y **ninguna hipercarga con 3 familias y k_Y ≤ 5/3**; con SU(2)_L diagonal (factores 4 + 7, nivel 2): **3, 4, 4, 3, 4 con k_Y = 5/3**, más 2 (1,1)₋₁/₂ + 2 (3,1)₁/₆ | comprobado por código |
| R592 | Punto c49 (A2³ + D4 + E7, det 108, marco (0, 6) tras 6 marcos inconsistentes): g0 = su(4)₁ + su(3)₂ + su(2)₁³ + su(2)₂ + u(1)⁷, 324 quirales, Green–Schwarz (|t_A|² = 3616); índice SM 2, 2, 2, 2, 2 y nada más, k_Y = 5/3; búsqueda exhaustiva: 12 vacíos D- y F-planos a todos los órdenes que conservan Pati–Salam (pesos p. ej. 28, 48, 16, 72, 32, 44); sin 3 familias con k_Y ≤ 5/3 en esa inmersión; Yukawas prohibidos hasta grado 10 | comprobado por código (reglas de selección necesarias) |
| R593 | Obstrucción PS → SM: B − L ⟂ t_A; cargas B − L de los singletes SM: c52 {+1}, c33 {+1}, c48 {−1, −1}, c49 {+1, +1}; ningún vev D-plano (superposiciones y módulos sin torcer incluidos) rompe PS; coste D sin supersimetría 5/4 x₀² | comprobado por código + teorema (literatura) |
| R594 | c26: 401 quirales, 1 familia PS de nivel 1; c51: 347, 1 familia de nivel 1; c19: 386, 2 familias con SU(2)_L nivel 3 y SU(2)_R nivel 2 (k_Y = 8/3) o al revés (11/3); c27: los 16 marcos con ajuste de niveles dan cuentas no enteras | comprobado por código (un marco por punto) |
| R595 | Paisaje Z6-II: máximo de familias exactas con k_Y = 5/3, niveles 1 y vacío F-plano a todos los órdenes = 2 (c49) | comprobado por código (búsquedas completas en los puntos calculados) |
| R596 | Yukawas renormalizables (grado 3) en los vacíos de c52 y c33; ninguno hasta grado 10 en dos vacíos de c49 | comprobado por código (reglas necesarias, sin coeficientes) |

## 1. Lo básico (lo justo para leer el resto)

**Familia.** Una familia del Modelo Estándar son cinco piezas: Q = (3, 2)₁/₆ (quarks izquierdos),
u^c = (3̄, 1)₋₂/₃, d^c = (3̄, 1)₁/₃, L = (1, 2)₋₁/₂ y e^c = (1, 1)₁. El primer número es la
representación de color SU(3), el segundo la de isospín SU(2)_L y el subíndice la hipercarga Y. El
**índice** cuenta N(R) − N(R̄): cuántas copias de cada pieza quedan sin pareja con la que ganar masa.
«n familias» quiere decir índice n, n, n, n, n.

**Pati–Salam.** SU(4) × SU(2)_L × SU(2)_R. La familia cabe en (4, 2, 1) + (4̄, 1, 2) y
Y = T3_R + (B − L)/2 (core-27, sección 1).

**k_Y.** La constante de la hipercarga en la escala de cuerdas es g_Y² = g²/k_Y. Con todos los
niveles 1, k_Y = 1 + 2/3 = 5/3, el valor que pide la unificación del MSSM. En la red de cuerdas
k_Y = 2|Y|² (la norma del vector de la hipercarga).

**Vacío plano a todos los órdenes.** El término de Fayet–Iliopoulos obliga a dar vev a algunos
campos. Un vacío supersimétrico necesita D = 0 (los vevs se compensan, «D-plano») y F = 0 (ningún
término del superpotencial empuja, «F-plano»). Decimos «a todos los órdenes» cuando las reglas de
selección (carga gauge, ℤ6 y momento H) no permiten ningún término que dé F ≠ 0 hasta el grado que
la cota de programación lineal de R502 declara máximo; más allá ningún término es invariante gauge.

## 2. R590: el censo y las clases so(10)₁

**Reconstrucción.** Rehicimos el censo de R541 (unos 10 min: 775 sistemas de raíces). Ordenando
las 110 clases por número de puntos salen las etiquetas c0–c109 de core-27: c14, c26, c33, c48, c52,
c58 y c90 tienen exactamente las raíces, el determinante y el número de puntos de la tabla de
core-27, y el representante de c48 es el mismo plano que el JSON congelado. Guardamos un
representante por clase en `CLASS_REPS`.

**Las cinco clases con so(10)₁** son c90, c93, c96, c99 (144 puntos cada una) y c107 (6 puntos):
582 en total, como R541. En las cuatro primeras

  g0 = so(10)₁ ⊕ su(6)₁ ⊕ su(2)₁⁵ ⊕ u(1)^(3–5),

con 435, 438, 432 y 432 quirales (marcos (0, 2), (0, 2), (0, 4), (0, 2); en c96 el primer marco da una
cuenta no entera y usamos el siguiente). El 16 de SO(10) es una familia entera (con ν^c). El número
neto N(16) − N(16̄), sumando los demás factores por dimensión, es **0 en las cuatro**. El contenido
neto con so(10) solo tiene 6 × (10, R) con R compleja de su(6) o su(2)'s: no son familias. En c107
`shift_frame` no encuentra ninguna elección de diagrama con Φ entero (otro representante de la clase
quizá sí; no lo probamos).

Confianza: **comprobado por código** (`test_r590_class_representatives` para las etiquetas; el
cálculo de los espectros so(10) tarda 3–4 min por punto y no está en las pruebas rápidas).

## 3. R591: ¿tres familias en c48? Búsqueda completa de hipercargas

**El método nuevo.** En core-27 la búsqueda de familias tenía tiempo límite y contaba solo una
parte del índice. Ahora: fijamos SU(3) y SU(2)_L; las hipercargas posibles son los vectores y del
conmutante (ortogonales a SU(3), SU(2)_L y t_A). Para cada pieza f de la familia, su índice con
signo es la suma de multiplicidades netas de las clases q con y · q = Y_f, **menos** las de las
conjugadas con y · q = −Y_f (`core_twentyfive.signed_counts`, R501). Buscamos y con las cinco
cuentas ≥ k por ramificación y poda:

* un nodo es un espacio afín A de hipercargas; en un punto genérico de A solo cuentan las
  ecuaciones que A implica;
* si una pieza se queda corta, cualquier y bueno dentro de A cumple alguna ecuación más de esa pieza
  (con multiplicidad positiva) que A no implica: una rama por ecuación;
* poda 1: la cota (implicadas + positivas compatibles) < k;
* poda 2: el mínimo de k_Y = 2|Y|² sobre A supera el umbral (añadir ecuaciones solo lo sube);
* los espacios afines ya visitados se saltan (forma reducida canónica).

Sin tiempo agotado, «no encontrado» es una **prueba** (dentro de la inmersión fijada).

**Control.** En c48 con SU(3) ⊂ SU(4) y el SU(2)_L de Pati–Salam (factor 1): dos familias con
k_Y ≤ 5/3, y el mínimo es exactamente 5/3 (la Y de Pati–Salam). Tres familias con k_Y ≤ 5/3: **no
existen** (búsqueda completa, 134 nodos).

**Con SU(2)_L diagonal.** Si SU(2)_L es la diagonal de dos SU(2) de nivel 1 (factores 4 y 7, o 3 y 7,
o 3/4 con 5), hay una hipercarga con **k_Y = 5/3 exacto** y índice con signo

  n_Q, n_u, n_d, n_L, n_e = 3, 4, 4, 3, 4,

más 2 × (1, 1)₋₁/₂ y 2 × (3, 1)₁/₆ netos. Lo comprobamos dos veces: con la búsqueda (cargas del
conmutante) y con un recuento independiente agrupando solo por Y (`sm_index_general`). Es decir,
**tres familias** y además un u^c, un d^c, un e^c y cuatro estados exóticos. Las anomalías del
Modelo Estándar se cancelan solas (p. ej. color: 2 × 3̄ de u^c, d^c extra contra 2 × 3).

Dos pegas, que dejamos como preguntas abiertas (no como defectos):

* **Nivel 2 de SU(2)_L.** La diagonal de dos SU(2)₁ tiene nivel 2. Con k_3 = 1, k_2 = 2 y
  k_Y = 5/3 los acoplamientos en la escala de cuerdas no son los de la unificación estándar
  (α₂ = α/2 frente a α₃ = α): habría que rehacer la evolución.
* **Carga eléctrica fraccionaria.** Q = T3 + Y da −½ en (1, 1)₋₁/₂ y 1/6 en (3, 1)₁/₆ (hadrones con
  carga fraccionaria). Son quirales: solo ganan masa al romper la simetría electrodébil. Las
  búsquedas de partículas con carga fraccionaria son un dato experimental fuerte; habría que ver si
  existe un vacío que les dé masa pesada o los confine en el sector oculto.

Con SU(3) dentro del su(4)₁ y SU(2)_L una raíz (nivel 1), solo dos factores dan cota ≥ 3 (el 1 y el
6), y en los dos la búsqueda completa **no encuentra tres familias con k_Y ≤ 5/3** (10 112 y 134
nodos; igual para las cuatro elecciones del A2 dentro de su(4)). Con k_Y ≤ 11/3 sí aparecen (k_Y
mínimo 1261/348 ≈ 3,62, índice 4, 5, 3, 4, 7). Las inmersiones con SU(3) en el su(3)₂ oculto o
diagonales no las terminamos.

Confianza: **comprobado por código** (`test_r591_c48_no_three_families_at_ky_five_thirds`).

## 4. R592: c49, dos familias que sobreviven

**El punto.** c49 tiene planos A2(−3) en B6, A2(−2) en B3 y A2(−1) en B2; raíces de Γ_L A2³ + D4 + E7,
det 108, 13 824 puntos. En core-27 su primer marco daba una cuenta no entera (2/3). Probamos los
siguientes: los seis primeros fallan y el **marco (0, 6)** pasa todas las comprobaciones (cuentas
enteras, CPT, Green–Schwarz con |t_A|² = 3616 y t_A central):

  g0 = su(4)₁ ⊕ su(3)₂ ⊕ su(2)₁ ⊕ su(2)₁ ⊕ su(2)₁ ⊕ su(2)₂ ⊕ u(1)⁷,

con 90 + 64 + 32 + 80 + 58 = 324 quirales.

**Dos familias exactas.** Con SU(4) = factor 0, SU(2)_L = factor 2 y SU(2)_R = factor 4 (los tres de
nivel 1): n_L = n_R = 2. El índice de verdad bajo SU(3) × SU(2) × U(1)_Y:

  n_Q, n_u, n_d, n_L, n_e = 2, 2, 2, 2, 2,

**y ningún otro estado neto** con carga del Modelo Estándar; k_Y = 5/3. (Con SU(2)_L = factor 3 sale
4, 2, 2, 4, 2: dos familias más dos Q y dos L sueltos.) En esta inmersión no hay tres familias con
k_Y ≤ 5/3 (búsqueda completa).

**El vacío.** Al contrario que c48, aquí 14 singletes de todo g0 sí cancelan el término FI, pero
sus vértices solo son F-planos hasta grado 3 (búsqueda exhaustiva: ninguno plano a todos los
órdenes). Con los 66 singletes de Pati–Salam con Y = 0 la búsqueda exhaustiva (2125 nodos, completa)
da **12 vacíos planos a todos los órdenes**. Uno de ellos:

  S = {65, 82, 93, 103, 157, 180}, pesos 28, 48, 16, 72, 32, 44: 28 μ₆₅ + 48 μ₈₂ + … + t_A = 0.

* D-plano exacto, sin pares de vevs que difieran en una raíz.
* F-plano a todos los órdenes: la cota de programación lineal da grado 9, y no hay ninguna fuente
  de F hasta grado 9.
* Grupo no roto: su(4) ⊕ su(2)⁴ ⊕ u(1)³ (dimensión 30), con Pati–Salam entero y los u(1) sin
  anomalías. Se rompen el su(3)₂ oculto y 4 de los 7 u(1).
* Tamaño: vevs entre 0,065 y 0,14 M_P (g² = ½).

Como Pati–Salam no se rompe, el índice (que es topológico) se conserva: **dos familias en un vacío
supersimétrico consistente**. Hay 296 vértices más que no podemos decidir (cota de grado 27, mayor
que nuestro tope de 9).

**Espectro ligero y Yukawas.** Con términos de masa hasta grado 6 en los vevs, 34 de los 324 estados
ganan masa (a nivel de pesos, coeficientes genéricos). Entre los ligeros hay dos dobletes tipo H_u y
dos tipo H_d (candidatos a Higgs) además de las familias. Pero **ningún Yukawa** Q u^c H_u, Q d^c H_d ni
L e^c H_d pasa las reglas de selección hasta grado 10 en dos de los vacíos. Con estas reglas
(necesarias, no completas) los quarks se quedarían sin masa: es la pregunta abierta principal de
c49.

Confianza: **comprobado por código**. Supuestos: un marco por punto (el primero consistente); vevs
en estados de peso; reglas de selección necesarias.

## 5. R593: la obstrucción de Pati–Salam → Modelo Estándar

Para romper SU(4) × SU(2)_R al Modelo Estándar hay que dar vev a un estado con Y = 0 y B − L ≠ 0
(el ν^c de un (4̄, 1, 2), o el de un (4, 1, 2)). Tres hechos:

1. **B − L no tiene término FI.** B − L es una dirección del Cartan de SU(4) y t_A es central:
   B − L · t_A = 0 en los cuatro puntos. Así que el término D de B − L es D_BL = Σ q_i |φ_i|², sin
   constante.
2. **Las cargas.** Las cargas B − L de todos los singletes del Modelo Estándar (estados de peso, con
   sus copias) son: c52 {+1}, c33 {+1}, c48 {−1, −1}, c49 {+1, +1}. Siempre del **mismo signo**.
3. **El teorema.** Para un toro (aquí el U(1) de B − L restringido al subespacio de singletes del
   Modelo Estándar), una órbita compleja es cerrada (contiene un punto con D = 0) solo si 0 está en
   la envolvente convexa de las cargas con vev (Kempf–Ness; para el subgrupo, Luna–Richardson). Con
   todas las cargas del mismo signo, el único vev D-plano tiene ν^c = 0.

Esto vale para **cualquier superposición** de estados, no solo para estados de peso, y para los
**módulos sin torcer**: moverse un poco del punto (girar los planos derechos) es dar vev a estados
sin torcer del espectro, que ya están en la lista. Tampoco hay pares vectoriales (4, 1, 2) +
(4̄, 1, 2) que aporten un ν^c de signo opuesto: no aparecen singletes con el otro signo.

**Sin supersimetría.** El propietario no exige supersimetría en el espacio-tiempo. Si forzamos
|ν^c|² = x₀, el mínimo de la energía D (todos los demás singletes del Modelo Estándar libres,
unidades g²/2 = 1) es exactamente **5/4 · x₀²** en los tres puntos de core-27: positiva y creciente.
La ruptura solo puede venir de una masa negativa (taquiónica) para el escalar de ν^c, que los
términos D no dan. A escala baja eso daría bosones de Pati–Salam (leptoquarks) ligeros, que los
experimentos excluyen por debajo de ~10³ TeV; a escala alta (supersimetría rota cerca de la escala
de cuerdas) es posible, pero necesita el potencial a un lazo: pregunta abierta.

Confianza: **comprobado por código** (`test_r593_bl_obstruction_and_d_cost`) más el teorema
(literatura: Kempf y Ness 1979; Luna 1975).

## 6. R594: los demás puntos con su(4)₁

| clase | raíces | marco | g0 (sin u(1)) | quirales | familias PS |
|---|---|---|---|---|---|
| c19 | A1⁴ + A5 + D4 + D8 | (0, 1) | su(4)₁² + su(2)₁³ + su(2)₂ + su(2)₃ | 386 | 2, con SU(2)_L nivel 3, SU(2)_R nivel 2 (k_Y = 8/3) o al revés (11/3); índice SM 2, 2, 2, 2, 2 y nada más |
| c26 | A1 + A2 + D4 + D6 + D8 | (0, 1) | su(4)₁² + su(2)₁⁶ | 401 | 1, todo de nivel 1 |
| c27 | A1 + A5 + D4 + D8 | — | su(4)₁² + su(2)₁⁴ + su(2)₂ | — | ninguno de los 16 marcos da cuentas enteras |
| c49 | A2³ + D4 + E7 | (0, 6) | su(4)₁ + su(3)₂ + su(2)₁³ + su(2)₂ | 324 | **2, todo de nivel 1** (sección 4) |
| c51 | A1⁴ + A2 + D6 + D8 | (0, 1) | su(4)₁² + su(2)₁³ + su(2)₃ | 347 | 1, de nivel 1 |

Confianza: **comprobado por código** (un marco por punto; espectros de c19, c26, c51 en
`local/`, no congelados).

## 7. R595: el paisaje

Puntos de 6A × Z6-II calculados (core-27 y este): Gepner, c14, c19, c26, c33, c48, c49, c51, c52, c90,
c93, c96, c99. Máximo de familias **exactas** (índice n, n, n, n, n y nada más) con k_Y = 5/3:

* **dos**, en c48 y c49; solo en **c49** hay un vacío supersimétrico probado que las conserva;
* tres aparecen solo en c48 con SU(2)_L diagonal de nivel 2 y estados de carga fraccionaria, o con
  k_Y ≥ 3,6 (lejos de 5/3);
* so(10)₁: ninguna.

Estado de las búsquedas que no terminamos: en c48, la búsqueda exhaustiva de vacíos sobre los 82
singletes de Pati–Salam con Y = 0 no terminó en el tiempo de la sesión (más de 3 horas). Una primera
versión, que por un error se saltaba ramas, recorrió 884 nodos sin encontrar ningún vacío plano a
todos los órdenes; 86 vértices distintos (400 costes aleatorios) son F-planos como mucho hasta grado 3. Sigue abierto si c48 tiene un
vacío así. Las inmersiones de c48 con SU(3) fuera del su(4) tampoco las terminamos (sección 3).

## 8. R596: Yukawas en los puntos de una familia

En los vacíos de tres singletes de core-27, c52 ({150, 151, 174}) y c33 ({136, 142, 146}), los tres
Yukawa (arriba, abajo, leptón) pasan las reglas de selección **a grado 3** (renormalizables, sin
vevs), con la familia en θ y el doblete de Higgs en θ⁴. Si ese Higgs es un bidoblete (1, 2, 2), que
no comprobamos, sería la forma de libro (4, 2, 1)(4̄, 1, 2)(1, 2, 2), con m_b = m_τ en la escala de
cuerdas. En c49, en cambio, ninguno hasta grado 10.

Confianza: **comprobado por código** (reglas necesarias; no calculamos los coeficientes).

## 9. Qué es conocido y qué es nuestro

**Conocido:** Pati–Salam (Pati y Salam, Phys. Rev. D 10 (1974) 275); el criterio de órbitas cerradas
para D-planitud (Kempf y Ness, Lecture Notes in Math. 732 (1979) 233; Luna, Invent. Math. 29 (1975)
231; en física, Luty y Taylor, arXiv:hep-th/9506098); niveles y k_Y (Dienes, arXiv:hep-th/9602045);
cotas de leptoquarks de Pati–Salam (Valencia y Willenbrock, arXiv:hep-ph/9409201). No releídos.

**Nuestro** (sin búsqueda en la literatura): la búsqueda completa de hipercargas con índice con
signo y poda por k_Y; los puntos c49, c19, c51 y las clases so(10)₁; los vacíos de c49; la
generalidad de la obstrucción en estos puntos.

## Siguiente paso

1. c49: buscar Yukawas fuera de los estados de peso (superposiciones) o en los 296 vértices no
   decididos (grado de la cota hasta 27); sin Yukawas, el vacío no da masas a los quarks.
2. c48 con SU(2)_L diagonal: buscar un vacío que conserve SU(3) × SU(2)_diag × U(1)_Y y estudiar los
   estados de carga fraccionaria (¿pueden ganar masa con vevs singletes?).
3. Romper Pati–Salam a escala alta sin supersimetría: potencial a un lazo del ν^c.
4. Otros representantes de c27 y c107 (quizá con marco entero).
5. Umbrales de cuerdas (core-26) en c49 con dos familias.

## Referencias

* J. C. Pati y A. Salam, Phys. Rev. D 10 (1974) 275 (no releído).
* G. Kempf y L. Ness, «The length of vectors in representation spaces», Lecture Notes in Math. 732
  (1979) 233 (no releído).
* D. Luna, «Adhérences d'orbite et invariants», Invent. Math. 29 (1975) 231 (no releído).
* M. A. Luty y W. Taylor, arXiv:hep-th/9506098 (no releído).
* K. R. Dienes, Phys. Rept. 287 (1997) 447, arXiv:hep-th/9602045 (no releído).
* G. Valencia y S. Willenbrock, Phys. Rev. D 50 (1994) 6843, arXiv:hep-ph/9409201 (no releído).
* [core-27.md](core-27.md), [core-25.md](core-25.md), [core-22.md](core-22.md).
