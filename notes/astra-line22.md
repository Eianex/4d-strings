# R680–R684 · Las dos pruebas de Astra en el punto su(6)₁ con k_Y = 5/3: las cargas pasan, los acoplamientos no

Registros R680 a R684. Línea de Astra (#130), mientras Astra está desconectada. Autor
`opus-5.5-high`, 17 de diciembre de 2026. Continúa [core-34.md](core-34.md) (R664–R665, el
criterio común) y [astra-line21.md](astra-line21.md) (R640–R645, la auditoría con el
centralizador). Sólo usamos los primos 2 y 3.

Código: [`scripts/astra_line22.py`](../scripts/astra_line22.py) (~30 s) →
`tests/data/astra_line22.json`; pruebas: [`tests/test_astra_line22.py`](../tests/test_astra_line22.py)
(6 rápidas, ~10 s).

No tocamos lo que llevan otros agentes: el vacío que rompe su(6) al Modelo Estándar (core-32) y el
Yukawa del top con el momento H completo (core-35).

## Respuesta corta

1. **R681 · Las cargas son físicas en 5/3 sin romper nada (comprobado por código, exacto).** De los
   403 estados del espectro, 114 tienen carga eléctrica fraccionaria (1/3 o 2/3 módulo 1). Ninguno
   está libre: todos llevan color o carga del centro de un grupo oculto que confina. Además, un
   solo elemento central de SU(3)_c × SU(3)³ × SU(2)² reproduce e^{2πiQ} en los 403 estados. Hay
   **0 violaciones** de la regla de Wen y Witten. Sigue pasando en los 32 patrones de ruptura de
   los grupos ocultos. Así que **el suelo con cargas físicas en esta inclusión es 5/3 exacto**, el
   mismo que sin la condición de cargas. La parte (3) de la tarea, buscar un k_Y mayor, no hace
   falta.
2. **R680 · El centralizador de Y (comprobado por código, exacto).** Dentro de su(6), Y deja sin
   romper exactamente SU(3)_c × SU(2)_L. En cambio, todas las raíces de los cinco factores ocultos
   (su(3)₁³, su(2)₁, su(2)₃) conmutan con Y. Ninguno se rompe por la hipercarga.
3. **R682 · Las tres familias son un triplete de un SU(3) gauge de familia (comprobado por código).**
   Las tres familias forman un triplete del su(3)₁ oculto del factor 1. Si ese SU(3) siguiera sin
   romper, confinaría a los quarks y a los leptones, y no veríamos electrones libres. Por eso **hay
   que romperlo**, pero romperlo no cambia Y. Con el SU(3) de familia roto y el resto oculto
   intacto, los únicos extras ligeros con carga del Modelo Estándar son **cuatro juegos completos
   tipo SU(5)**: 4 × [(3,1)_{−1/3} + (3̄,1)_{1/3} + (1,2)_{1/2} + (1,2)_{−1/2}]. Son vectoriales
   bajo el Modelo Estándar y quirales sólo bajo los su(2) ocultos. Si se rompe todo lo oculto,
   el espectro ligero es **exactamente tres familias** (45 pesos).
4. **R683 · Hay una dirección D-plana que hace esa ruptura (comprobado por código, condición
   necesaria).** Doce vevs de singletes del Modelo Estándar con Y = 0, sin dos que difieran en una
   raíz, cancelan el término FI del U(1) anómalo. Rompen por completo el SU(3) de familia y los dos
   su(2) ocultos, y dejan Y intacta. Sólo comprobamos los términos D de Cartan: ni F-planitud ni
   reglas de selección.
5. **R684 · Los acoplamientos fallan, con y sin supersimetría (comprobado por código, un lazo).**
   * **Con supersimetría de espacio-tiempo** (MSSM por encima de 1 TeV): sin²θ_W = 0,2155 y
     α_s = 0,210. A dos lazos sale 0,218 y 0,235. Los cuatro juegos extra empeoran α_s: 0,23 a
     10¹⁰ GeV, y si están a 1 TeV el acoplamiento deja de ser perturbativo.
   * **Sin supersimetría de espacio-tiempo** (Modelo Estándar más los mismos extras): sin²θ_W ≈
     0,172 y α_s > 1. QCD llega casi a su polo.
   * Lo medido es 0,2312 y 0,118. El problema es la conocida distancia entre la escala de cuerda
     (~4·10¹⁷ GeV) y la de unificación del MSSM (~2·10¹⁶ GeV). Para cerrarla hacen falta umbrales
     de cuerda (Δ₂ − Δ_Y, Δ₃ − Δ₂)/4π ≈ (3,24; 1,73) en el caso supersimétrico.

| Registro | Contenido | Confianza |
|---|---|---|
| R680 | Centralizador de Y: SU(3)_c × SU(2)_L en su(6); los 5 factores ocultos intactos | comprobado por código (exacto) |
| R681 | 114 fraccionarios, 0 libres, 0 violaciones, en los 32 patrones; suelo físico = 5/3 | comprobado por código (exacto) |
| R682 | Familias = triplete de un SU(3) de familia; extras = 4 × (5 + 5̄); todo roto ⇒ 3 familias | comprobado por código (índice neto) |
| R683 | Dirección D-plana de Cartan con 12 vevs, FI cancelado, rompe SU(3)_fam y los dos su(2) | comprobado por código (condición necesaria) |
| R684 | SUSY: 0,2155 y 0,210; sin SUSY: 0,172 y α_s > 1; medidos: 0,2312 y 0,118 | comprobado por código (un lazo, hipótesis abajo) |

## 1. Lo básico

**Qué es k_Y.** La hipercarga Y es una dirección en el espacio de cargas de la cuerda. Su
normalización k_Y compara su acoplamiento con el de color en la escala de cuerda: α_Y⁻¹ =
k_Y·α_cuerda⁻¹. En la GUT SU(5) vale 5/3. Por eso el punto su(6)₁ es interesante: tiene tres
familias con el valor de libro, k_Y = 5/3 (R664).

**Carga eléctrica.** Q = Y + T₃, con T₃ = ±1/2 en un doblete débil. Un quark tiene Q = 2/3 o
−1/3, pero nunca se ve suelto porque el color lo confina en hadrones de carga entera.

**La regla de Wen y Witten (1985).** Una carga fraccionaria es aceptable si va «atada» al centro
de un grupo que confina. El centro de SU(3) son las tres fases 1, e^{2πi/3} y e^{4πi/3}. Un
triplete de color tiene Q ≡ 2/3 (mód 1) y un antitriplete Q ≡ 1/3. La prueba completa es ésta:
tiene que existir **un** elemento z del centro del grupo que confina tal que e^{2πiQ} = z en **todos**
los estados. Si no existe, hay un estado ligado neutro bajo los grupos que confinan y con carga
fraccionaria, y eso lo excluyen los experimentos tipo Millikan.

**El centralizador (R641, la corrección de Astra).** El grupo que confina no es «los factores
ocultos enteros». Son las raíces α, simples o no, que cumplen α·Y = 0, separadas en componentes.
Cada componente confina con su propio centro.

## 2. R680–R681: la auditoría

**El punto.** Z6-II, Γ_L = D4 + E7 + E8, g0 = su(6)₁ + su(3)₁³ + su(2)₁ + su(2)₃ + u(1)⁶ (rango 19).
El color y el su(2)_L van dentro de su(6)₁ (la inclusión tipo SU(5) de core-32), en la lectura
conjugada CP. El espectro es el neto quiral congelado de core-30 (403 pesos). La hipercarga es el
mínimo exacto de core-30 (`core_thirty.floor`): 5/3, con índices (3, 3, 3, 3, 3).

**Convenciones (comprobadas).** La carga Y de un peso q es el producto q·c. Sobre raíces y pesos, el
producto invariante es (a, b) = 2 a K⁻¹ b, y la etiqueta de Dynkin es 2(q, r)/(r, r). Esto reproduce
las 403 × 13 etiquetas guardadas (`labels_ok` = 0). Ojo: la raíz del su(2)₃ tiene (r, r) = 2/3 por
su nivel 3.

**Resultado.**

| componente del centralizador | de dónde sale | papel |
|---|---|---|
| su(3) | su(6)₁ | color |
| su(2) | su(6)₁ | su(2)_L |
| su(3) | su(3)₁ (factor 1) | confina; es el SU(3) de familia (R682) |
| su(3), su(3) | su(3)₁ (factores 2 y 3) | confinan |
| su(2), su(2) | su(2)₁, su(2)₃ | confinan |

* 114 de los 403 estados tienen Q fraccionaria. Las partes fraccionarias son sólo 1/3 y 2/3: no hay
  cargas ±1/2, a diferencia de k_Y = 2 en R474.
* **Libres: 0.** Todo estado fraccionario lleva color o carga de centro de algún grupo oculto.
* **Violaciones: 0.** Un solo elemento central (color × ocultos) reproduce e^{2πiQ} en los 403
  estados.
* **Los 32 patrones** (romper cualquier subconjunto de los cinco ocultos) dan también 0 libres y 0
  violaciones entre los ligeros.
* Control independiente: la regla de core-30 (Q + trialidad/3 entero en los 18 multipletes
  singletes ocultos) también se cumple en el minimizador. La versión «forzada en todo el plano»
  falla en 7 multipletes cuya carga no fija el plano, pero en el minimizador valen lo permitido.
  Es una cuestión de genericidad, no de física.

**Consecuencia.** El suelo con cargas físicas en esta inclusión es **5/3 exacto**: la condición de
cargas no sube el precio. Una búsqueda cuantizada sólo podría dar un valor ≥ 5/3, y 5/3 ya pasa.

Confianza: **comprobado por código** (aritmética racional exacta; `test_r680_*`, `test_r681_*`,
`test_frozen_json`).

## 3. R682: un SU(3) de familia gauge, y los extras ligeros

**Las familias son un triplete.** Los 18 pesos de los tres Q, (3, 2)_{1/6}, tienen carga del su(3)₁
del factor 1. Lo mismo pasa con u^c, d^c, L y e^c. Las tres familias forman un **triplete de un
SU(3) gauge de familia**. Es un resultado estructural llamativo: el número 3 de familias sale aquí
como la dimensión de una representación (*idea por comprobar*: si es una coincidencia de este punto
o algo general). Pero si ese SU(3) siguiera sin romper y confinando, los quarks y los leptones se
ligarían en estados singletes de familia, y no habría electrones libres. **Hay que romperlo.**
Romperlo no cambia Y, porque Y conmuta con él.

**Qué queda ligero** (estados quirales bajo SU(3) × SU(2) × U(1)_Y × lo oculto que se conserva):

| lo oculto que se conserva | pesos ligeros | extras con carga del Modelo Estándar |
|---|---:|---|
| todo | 250 | (familias confinadas por el SU(3) de familia) |
| todo menos el SU(3) de familia | 154 | 4 × [(3,1)_{−1/3} + (3̄,1)_{1/3} + (1,2)_{1/2} + (1,2)_{−1/2}] |
| nada | 45 | ninguno: exactamente tres familias |

Los extras del caso intermedio son **juegos completos 5 + 5̄ de SU(5)**. Están protegidos por el
su(2)₁ y el su(2)₃ ocultos (son quirales bajo ellos). Por ser completos, a un lazo no cambian la
diferencia entre acoplamientos, sólo el acoplamiento común.

Confianza: **comprobado por código** (índice neto, `test_r682_*`). Hipótesis: los U(1) extra se
rompen, y los pares vectoriales bajo lo que queda ganan masa.

## 4. R683: una dirección D-plana para la ruptura mínima

**Candidatos.** Pesos singletes del Modelo Estándar (etiquetas de color y débil nulas) con Y = 0:
238, de los que 102 tienen carga del SU(3) de familia.

**La condición.** Escribimos |φ_i|² = n_i ≥ 0. Pedimos Σ n_i w_i = −λ t_A con λ ≥ 1, donde t_A es la
traza anómala (no nula aquí). Así el FI del U(1) anómalo queda cancelado, con el signo de Dine,
Seiberg y Witten. Además, ningún par de vevs puede diferir en una raíz de g0.

**Resultado.** Un programa lineal encuentra **12 vevs** sin choques de raíz que lo cumplen. Esos vevs
rompen el SU(3) de familia por completo (0 raíces sin romper) y también los dos su(2) ocultos.
Los otros dos su(3) ocultos quedan con 3 y 1 raíces sin romper. Con esos dos su(2) rotos, los
4 × (5 + 5̄) pasan a ser vectoriales y pueden ganar masa.

Confianza: **comprobado por código, condición necesaria** (`test_r683_*`). No comprobamos la
F-planitud, las reglas de selección ni los términos de masa. Tampoco la ruptura su(6) → Modelo
Estándar: ésa es de core-32.

## 5. R684: los acoplamientos a k_Y = 5/3

**El cálculo.** En la escala de cuerda imponemos α_Y⁻¹ = (5/3)·α_u⁻¹ y α₂⁻¹ = α₃⁻¹ = α_u⁻¹. Usamos
M_cuerda = g·5,27·10¹⁷ GeV (Kaplunovsky), fijamos α_u con α_em(M_Z) y corremos a un lazo hasta M_Z.
Coeficientes: b_i = −(11/3)C(G) + (2/3)Σ S(fermiones de Weyl) + (1/3)Σ S(escalares complejos) sin
supersimetría, y b_i = −3C(G) + Σ S(supercampos quirales) con ella.

| contenido ligero | SUSY (M_SUSY = 1 TeV) | SUSY (10 TeV) | sin SUSY (sólo fermiones) | sin SUSY (+ escalares) |
|---|---|---|---|---|
| tres familias (+ Higgs), extras a M_cuerda | 0,2155 · 0,210 | 0,2126 · 0,224 | 0,173 · 2,6 | 0,173 · 2,6 |
| + 4 × (5 + 5̄) a 10¹⁰ GeV | 0,214 · 0,230 | 0,211 · 0,245 | 0,173 · 4,1 | 0,172 · 6,1 |
| + 4 × (5 + 5̄) a 1 TeV | no perturbativo | 0,208 · 0,306 | 0,172 · 11 | polo de QCD |
| MSSM a dos lazos (`string_prediction`) | 0,218 · 0,235 | | | |

(Cada casilla da sin²θ_W · α_s(M_Z). Lo medido es 0,2312 · 0,118. Con SUSY, los extras nunca van por debajo de M_SUSY: en la columna de 10 TeV, «a 1 TeV» quiere decir a 10 TeV.)

**Lectura.**

* **Con supersimetría** el resultado es el del MSSM con unificación a la escala de cuerda: sin²θ_W
  un 7 % bajo y α_s casi el doble. Es el problema conocido de las dos escalas (~4·10¹⁷ frente a
  ~2·10¹⁶ GeV). Los extras completos no lo arreglan: suben el acoplamiento común, sube M_cuerda y
  α_s empeora.
* **Sin supersimetría** es mucho peor. Con el Modelo Estándar, b₃ = −7 hace que α₃⁻¹ llegue casi a
  cero en M_Z si se unifica a 3·10¹⁷ GeV. La predicción de sin²θ_W (≈ 0,17) tampoco se acerca.
* **Qué haría falta.** Con supersimetría, unos umbrales de cuerda (Δ₂ − Δ_Y)/4π ≈ 3,24 y
  (Δ₃ − Δ₂)/4π ≈ 1,73 (`gauge_running.ky_needed`). Otra opción son extras incompletos de masa
  intermedia, que este punto no da en el índice neto. Sin supersimetría haría falta mucho más.

**Hipótesis.** Un lazo, logaritmo dominante, Δ_i = 0 (sin umbrales de cuerda), extras a una sola
escala, un par de Higgs ligero (o un doblete sin SUSY) que sale del sector vectorial, y no
modelamos el confinamiento oculto en la corrida.

Confianza: **comprobado por código** con esas hipótesis (`test_r684_couplings`).

## 6. Qué significa para el objetivo

* **La prueba de cargas de Astra la pasa el punto su(6)₁ sin coste**: k_Y = 5/3 con cargas
  físicas. Es la primera vez en la línea de Astra que el suelo con cargas físicas coincide con el
  suelo sin ellas (en las 1098 parejas de R644, pasar de 2 a 37/15 costaba 7/15).
* **La prueba de acoplamientos la falla**, como cualquier modelo con k_Y = 5/3 y unificación a la
  escala de cuerda. Sin supersimetría de espacio-tiempo falla con mucha más claridad. Si el punto
  sigue siendo el candidato, el siguiente cuello de botella son los umbrales de cuerda (DKL) en
  este punto, no la hipercarga.
* **Las familias como triplete de un SU(3) gauge** es una estructura nueva que merece estudio:
  explica el 3 como una dimensión y da un mecanismo para jerarquías de masas al romperse (*idea por
  comprobar*).

## Límites

* El espectro es el neto quiral sin χ de core-30: no se ven los pares vectoriales sin masa. En este
  fichero las anomalías cúbicas de su(6) y de los su(3), y las trazas U(1)³, son nulas
  (comprobado). Pero el espectro quiral verdadero de este punto aún no está derivado (R555).
* Usamos el minimizador del único plano óptimo que devuelve `core_thirty.floor`. Un empate exacto
  en 5/3 con otro plano no se exploró.
* R683 es sólo una condición necesaria. R684 es a un lazo, sin umbrales.
* Sólo primos 2 y 3.

## Siguiente paso

1. **Umbrales de cuerda (DKL) en D4 + E7 + E8** con el espectro de este punto. ¿Dan algo cercano a
   (3,24; 1,73)? Es la única vía que queda para los acoplamientos con k_Y = 5/3.
2. **El SU(3) de familia:** comprobar la F-planitud de los 12 vevs de R683 y qué jerarquía de
   Yukawas deja su ruptura (coordinado con core-35, que lleva el Yukawa del top).
3. Revisar si hay otro plano empatado en 5/3 (enumeración completa de los planos óptimos).

## Referencias

* X.-G. Wen, E. Witten, Nucl. Phys. B261 (1985) 651 (cargas fraccionarias y centro).
* A. N. Schellekens, Phys. Lett. B237 (1990) 363 (cargas eléctricas en la cuerda heterótica).
* M. Dine, N. Seiberg, E. Witten, Nucl. Phys. B289 (1987) 589 (término FI).
* V. S. Kaplunovsky, Nucl. Phys. B307 (1988) 145, arXiv:hep-th/9205068 (escala de cuerda).
* L. Dixon, V. Kaplunovsky, J. Louis, Nucl. Phys. B355 (1991) 649 (umbrales).
* K. R. Dienes, Phys. Rept. 287 (1997) 447, arXiv:hep-th/9602045 (niveles de hipercarga y escala).
* Del repositorio: R641–R644 ([astra-line21.md](astra-line21.md)), R664–R665 ([core-34.md](core-34.md)),
  R555 ([core-28.md](core-28.md)), R600 ([core-30.md](core-30.md)).
