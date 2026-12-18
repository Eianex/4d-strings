# Frente B-40 · El modelo M24 entero: la mitad leptónica de la trinificación, con sin²θ_W = 3/8

Registros R2000–R2008 (issue #606). Autor `opus-5.5-high`, 18 de diciembre de 2026. Código:
[`src/strings4d/front_b40.py`](../src/strings4d/front_b40.py); pruebas:
[`tests/test_front_b40.py`](../tests/test_front_b40.py) (las rápidas, unos 2 min con una pasada del
motor exacto; las lentas, `STRINGS4D_SLOW=1`, unos 10 min). Sin Lean. Continúa
[front-b-37.md](front-b-37.md) (R1843: el modelo M24).

## La idea en seis frases

1. **El espectro completo (R2000).** El modelo de N(A₁²⁴) con el elemento 6A de M24, el plano
   A₂(2) sin raíces, D₁ = 3 y Z6-II tiene, en cada uno de sus 8 desplazamientos quirales, 182
   supercampos quirales: 26 sin torcer, 81 en el sector ⅙ (las familias), 12 + 12 en los sectores
   ⅓ y ⅔, y 51 en el sector ½. Los 8 desplazamientos y los 4 planos con D₁ = 3 dan el mismo
   contenido. *(Código, motor exacto.)*
2. **Sin anomalías de ningún tipo (R2001).** Todas las anomalías U(1), mixtas SU(2)² × U(1) y
   gravitacionales se cancelan solas, y el número de dobletes de cada SU(2) es par (36): no hace
   falta el mecanismo de Green–Schwarz. *(Código.)*
3. **Las familias son leptones izquierda-derecha (R2002).** Hay una única carga B − L que conmuta
   con los dos SU(2) y da −1 al doblete izquierdo, +1 al derecho y 0 al bidoblete:
   B − L = (t₂ − t₁)/3, con t_i el «λ₈» de la línea i. Con Y = T3_R + (B − L)/2 salen exactamente
   las cargas eléctricas de los leptones (ν, e), (e^c, ν^c) y de dos dobletes de Higgs. Cada
   familia es el **bitriplete leptónico de la trinificación**: (3, 3̄) de SU(3) × SU(3) partido en
   (2, 2) + (2, 1) + (1, 2) + (1, 1). *(Código.)*
4. **Ninguna carga fraccionaria en todo el espectro (R2003).** B − L y Q son enteros en toda la red
   de cargas y en todos los sectores. La razón: un mismo ℤ₃ («trialidad») actúa igual sobre las
   tres líneas. *(Código + papel.)*
5. **sin²θ_W = 3/8 sin gran unificación (R2004).** Los dos SU(2) tienen nivel 6 y la
   hipercarga nivel 10: el cociente es 10/6 = 5/3, el de SU(5) y SO(10), y el ángulo de Weinberg a
   la escala de la cuerda es 6/(6 + 10) = 3/8. *(Código.)*
6. **No hay Pati–Salam (R2006–R2007).** Sobre las 27 cargas de un punto fijo solo puede actuar
   SU(3) × SU(3) × SU(3), una por línea; SU(4) no cabe. En N(A₁²⁴) ni siquiera cabe un SU(3):
   todas sus raíces son A₁. Y por la trialidad, **quarks y leptones no pueden compartir sector**:
   los quarks no son «los otros tres colores» de estas líneas. *(Código + papel.)*

| Registro | Contenido | Confianza |
|---|---|---|
| R2000 | espectro completo: 182 supercampos, tabla por sector, 24 pares vectoriales, contenido neto | código (motor) |
| R2001 | anomalías U(1)⁶, SU(2)² × U(1), gravitacionales y globales (Witten): todas nulas; sin Green–Schwarz | código |
| R2002 | B − L único = (t₂ − t₁)/3; Y = T3_R + (B − L)/2 da las cargas leptónicas; familias = bitripletes leptónicos | código |
| R2003 | B − L y Q enteros en toda la red de cargas; trialidad diagonal (k, k, k) en el sector k | código + papel |
| R2004 | niveles k₂ = 6, k_{B−L} = 16, k_Y = 10; k_Y/k₂ = 5/3, sin²θ_W = 3/8 | código |
| R2005 | ruptura SU(2)_R × U(1)_{B−L} → U(1)_Y: plana en D; la prueba F estricta falla, la débil pasa | código (reglas de selección necesarias) |
| R2006 | techo de simetría de las familias: su(3)³ con 27 = (3, 3, 3); sin SU(4), SU(5) ni SO(10) | código + papel |
| R2007 | no-go de Pati–Salam en N(A₁²⁴) (todos los planos y desplazamientos) y obstrucción de trialidad | código + papel |
| R2008 | síntesis: el modelo M24 es la mitad leptónica de una trinificación con normalización de GUT | argumento físico sobre piezas comprobadas |

## 1. Lo básico

El escenario es el de front-b-37 (sección 1 de esa nota). La parte izquierda de la cuerda
heterótica es la red de Niemeier N(A₁²⁴) (24 copias de la red A₁ pegadas por el código de Golay),
girada por el elemento 6A del grupo de Mathieu M24 (ciclos 1²2²3²6²). Las cargas gauge viven en
I, la parte de la red fija por el giro y perpendicular al plano del espacio-tiempo: 6 dimensiones,
así que el rango gauge es 6.

* **Las tres líneas.** Las 27 cargas de familia de cada punto fijo son q = u₁ + u₂ + u₃, con u_i
  uno de los tres pesos de una «línea» i (un plano de I). En cada línea los tres pesos tienen norma
  1/9 y forman el triplete de un SU(3) (R1422). Es el patrón 3 × 3 × 3 = 27.
* **Los dos SU(2).** En la línea 1 sobrevive una raíz c_L (c² = ⅓); en la línea 2, otra c_R. Cada
  una parte el triplete de su línea en doblete + singlete (el SU(2) ⊂ SU(3) de la línea). La
  línea 3 (la que comparte el plano del espacio-tiempo) queda abeliana.
* **Las cargas abelianas.** En la línea i, t_i es el «λ₈» del SU(3) de esa línea: +1 en los dos
  pesos del doblete, −2 en el singlete. Con T3_L, T3_R, t₁, t₂ y los dos pesos de la línea 3
  quedan descritas las 6 direcciones de I.
* **Supercampos quirales.** Un supercampo quiral es un fermión de Weyl izquierdo (helicidad −½)
  junto a su escalar. Contamos todos los fermiones de helicidad −½ del motor exacto en todos los
  sectores (cada partícula de Weyl una vez) y quitamos los gauginos. El escalar compañero tiene
  momento H a la derecha r_b = r_f + ½(1, −1, −1, −1); comprobamos que existe para los 182.

## 2. R2000: el espectro completo

Los 8 desplazamientos quirales dan la misma tabla. Aquí está por sector, en multipletes de
SU(2)_L × SU(2)_R con su B − L (definido en la sección 4). La multiplicidad incluye los puntos
fijos y los valores de la línea 3.

| sector | contenido (multiplicidad × (SU(2)_L, SU(2)_R)_{B−L}) |
|---|---|
| 0 (sin torcer) | 3 × (3, 1)₀ + 3 × (1, 3)₀ + 4 × (1, 1)₀ + 2 × (1, 1)₊₂ + 2 × (1, 1)₋₂ |
| 1 (⅙, familias) | 9 × [(2, 1)₋₁ + (1, 2)₊₁ + (2, 2)₀ + (1, 1)₀] |
| 2 (⅓) | 3 × (2, 1)₊₁ + 3 × (1, 2)₋₁ |
| 4 (⅔) | 3 × (2, 1)₋₁ + 3 × (1, 2)₊₁ |
| 3 (½) | 17 × (1, 1)₀ + (1, 1)₊₂ + (1, 1)₋₂ + 2 × (3, 1)₀ + 2 × (1, 3)₀ + (2, 1)₊₁ + 2 × (2, 1)₋₁ + 2 × (1, 2)₊₁ + (1, 2)₋₁ + (4, 1)₊₁ + (1, 4)₋₁ |

* **Familias.** 9 = 3 puntos fijos × 3 valores de la línea 3, cada una (2, 1) + (1, 2) + (2, 2) +
  (1, 1) = 9 estados.
* **Pares vectoriales.** 24 parejas (R, R̄) se pueden dar masa entre sí: por ejemplo los sectores
  ⅓ y ⅔ son exactamente conjugados (3 + 3 pares de dobletes).
* **Contenido neto** (quitando los pares): 10 × (2, 1)₋₁ + 10 × (1, 2)₊₁ + 9 × (2, 2)₀ +
  12 × (1, 1)₀ + (4, 1)₊₁ + (1, 4)₋₁ + (1, 1)₊₂ + (1, 1)₋₂. Es decir, las 9 familias más un resto
  del sector ½: un doblete extra de cada tipo y dos **cuadrupletes** (isospín 3/2). Con nivel 6
  un SU(2) admite isospín hasta 6/2 = 3, así que el cuadruplete está permitido.
* **Materia oculta.** No hay grupo no abeliano oculto: las únicas cargas «ocultas» son U(1)_X
  (X = t₁ + t₂) y los dos U(1) de la línea 3, que actúan como números de sabor.

*(Código: `test_r2000_chiral_superfields_by_sector`, `test_r2000_lr_multiplets_vector_like_and_net`;
los 8 desplazamientos y los 4 planos en la prueba lenta.)*

## 3. R2001: anomalías

* U(1)⁶: las anomalías cúbicas y gravitacionales mixtas se anulan (ya estaba en R1843).
* SU(2)² × U(1): la suma Σ T3² · Z sobre todos los estados (proporcional al índice de Dynkin) es 0
  para Z = B − L, X, Y y las dos cargas de la línea 3, y para los dos SU(2). Es automático: el
  Cartan de cada SU(2) está dentro de I, así que es una componente del tensor cúbico U(1)⁶.
* Anomalía global de Witten: un SU(2) es inconsistente si el número de fermiones en
  representaciones de isospín ½, 5/2, … es impar (el cuadruplete cuenta 10, par). Salen 36 dobletes
  efectivos para cada SU(2): par.
* Por tanto **no hay U(1) anómalo** ni término de Fayet–Iliopoulos: Green–Schwarz no interviene.

## 4. R2002: B − L e hipercarga

**Pregunta.** ¿Hay una combinación de los U(1) que haga de B − L, con los leptones en −1?

Imponemos: B − L conmuta con los dos SU(2) (se anula sobre c_L y c_R), vale −1 en todo estado
de familia de tipo (2, 1), +1 en los de tipo (1, 2) y 0 en el bidoblete (2, 2). Son ecuaciones
lineales en las 6 componentes; **la solución es única** *(código: `bl_solutions`)*:

  B − L = (t₂ − t₁)/3.

Comprobación a mano: en un (2, 1), t₁ = +1 (doblete de la línea 1) y t₂ = −2 (singlete de la
línea 2), así que B − L = (−2 − 1)/3 = −1. En un (1, 2), (1 − (−2))/3 = +1. En el (2, 2),
(1 − 1)/3 = 0. En el singlete (1, 1), (−2 − (−2))/3 = 0.

Con Y = T3_R + (B − L)/2 y Q = T3_L + Y:

| multiplete | B − L | Y | Q | lectura |
|---|---|---|---|---|
| (2, 1) | −1 | −½ | 0, −1 | doblete leptónico L = (ν, e) |
| (1, 2) | +1 | +1, 0 | +1, 0 | L^c = (e^c, ν^c) |
| (2, 2) | 0 | ±½ | +1, 0, 0, −1 | dos dobletes de Higgs H_u, H_d |
| (1, 1) | 0 | 0 | 0 | singlete neutro N |

Es justo el **bitriplete leptónico de la trinificación** [SU(3)_C × SU(3)_L × SU(3)_R, con los
leptones en (1, 3, 3̄)]: 9 estados = L + L^c + H_u + H_d + N. Aquí cada línea lleva el SU(3) de
su lado, roto a SU(2) × U(1) porque solo sobrevive una de sus tres raíces.

## 5. R2003: ninguna carga fraccionaria, y por qué

En los 182 supercampos, Q vale 0 (96), ±1 (42 + 42) o ±2 (1 + 1, dentro de los cuadrupletes):
**ningún exótico fraccionario**. Es más fuerte: B − L y Q son enteros sobre toda la red de cargas
(los vectores de I*) y sobre una carga de familia, así que en cualquier sector de cualquier
desplazamiento.

**La razón es la trialidad.** El centro de cada SU(3) de línea es ℤ₃: la trialidad de una carga
en la línea i es t_i mód 3. Las familias tienen trialidad (1, 1, 1) en las tres líneas, los
estados sin torcer (0, 0, 0), y en general el sector k tiene (k, k, k): **el mismo ℤ₃ actúa a la
vez sobre las tres líneas**. Entonces t₂ − t₁ ≡ 0 (mód 3) siempre, y B − L = (t₂ − t₁)/3 es entero.

## 6. R2004: los niveles y el ángulo de Weinberg

Una carga abeliana Z(q) = q · y (con y un vector de I) tiene nivel de Kac–Moody k = 2|y|² (así un
T3 de SU(2) de nivel 1, T3 = p · α/2, tiene k = 2 · ½ = 1). Las constantes de acoplamiento a la
escala de la cuerda cumplen 1/g_a² = k_a/g_cuerda². Resultados *(código)*:

* T3_L y T3_R: y = c/c², |y|² = 1/c² = 3, **k₂ = 6** (el SU(2) diagonal de seis copias).
* B − L: **k = 16**; (B − L)/2: k = 4.
* Y = T3_R + (B − L)/2: **k_Y = 6 + 4 = 10**.

Por tanto k_Y/k₂ = 10/6 = **5/3**, la normalización de SU(5) y SO(10), y

  sin²θ_W = g_Y²/(g₂² + g_Y²) = k₂/(k₂ + k_Y) = 6/16 = **3/8**

a la escala de la cuerda, **sin ningún grupo de gran unificación**. *(Código.)* No es casualidad:
cada t_i es el λ₈ de un SU(3) de nivel 6 (k(t_i) = 72, y 6 + 2 · 72/36 = 10), y la trinificación
con sus tres SU(3) al mismo nivel da siempre 5/3 *(papel)*.

**El precio del nivel 6** *(argumento físico)*: los SU(2) son 6 veces más débiles que un grupo de
nivel 1, 1/α₂ = 6/α_cuerda. Para llegar al α₂ ≈ 1/25 típico de la unificación haría falta
α_cuerda ≈ 0,24, un acoplamiento de cuerda grande. Es una pregunta abierta, no un defecto.

## 7. R2005: romper SU(2)_R × U(1)_{B−L} → U(1)_Y

Hace falta dar valor de vacío a campos singletes de SU(2)_L con Y = 0 y B − L ≠ 0 (el ν^c, como
en los modelos izquierda-derecha), sin romper la supersimetría:

* **Planitud D.** Como el modelo no tiene U(1) anómalo, la condición es Σ n_i q_i = 0 con n_i ≥ 0
  (el filtro de front-a-20, implementado aquí como programa lineal entero). **Hay soluciones**: por
  ejemplo un ν^c del sector ⅙ con su conjugado exacto del sector ⅓, o el par vectorial
  (ν^c, ν̄^c) del sector ½. *(Código.)*
* **Planitud F cúbica, forma estricta** (ningún término cúbico permitido contiene dos campos con
  valor de vacío; reglas de selección: cargas que suman 0, sectores que suman 0 mód 6, momentos H
  que suman (−1, −1, −1)): **falla**. Cada par D-plano aparece en un término φ φ̄ S con un singlete
  neutro S (sin torcer o del sector ½), que da F_S ≠ 0.
* **Planitud F, forma débil** (condición necesaria para que se cancelen: todo F_S que recibe un
  monomio de dos valores de vacío recibe al menos dos distintos): **pasa**, con dos pares
  vectoriales del sector ½, (ν^c, ν̄^c) y (S, S̄), que alimentan el mismo F de un módulo neutro;
  con acoplamientos genéricos, λ₁ ν^c ν̄^c + λ₂ S S̄ = 0 fija la razón de los dos valores de vacío.

*Confianza:* código, con dos supuestos: las reglas de selección son solo necesarias (un acoplamiento
permitido puede anularse), y los campos se tratan por tipo (no se distinguen copias en puntos fijos
distintos). Términos de orden superior: no estudiados.

## 8. R2006: el techo de simetría de las familias

Para que un vector c sea raíz de un álgebra gauge que actúa sobre las 27 cargas, el peso
2 q · c/c² tiene que ser entero para las 27. Con las diferencias de dos cargas del patrón 3³
*(código: `admissible_roots`)*:

* diferencias en una línea (norma ⅓): pesos enteros. Son las 6 raíces del SU(3) de esa línea;
  18 en total;
* diferencias en dos líneas (norma ⅔) o en tres (norma 1): siempre hay alguna carga con peso ½ o
  ⅔. Ejemplo: c = (e₀ − e₁, e₀′ − e₁′, 0) y q = (e₀, e₂′, ·) dan q · c = ⅙ y 2 q · c/c² = ½.

Así que **el mayor grupo gauge que puede actuar sobre las familias es SU(3) × SU(3) × SU(3)**, con
las 27 en el (3, 3, 3). SU(4) no está dentro (un factor simple de rango 3 no cabe en SU(3)), y
tampoco SU(5) ni SO(10).

## 9. R2007: la respuesta a «¿pueden los quarks ser los otros tres colores?» es no

**Pregunta.** ¿Hay otro levantamiento, desplazamiento o plano de la misma red, o el 6A de M24 con
otro plano, donde los U(1) y las líneas se junten en SU(4) ⊃ SU(3)_color × U(1)_{B−L}, de modo que
los quarks aparezcan como los otros tres «colores» de las mismas líneas?

**Respuesta: no.** Tres obstrucciones independientes:

1. **Red.** Todas las raíces de N(A₁²⁴) son las 48 raíces ±α_i de sus 24 copias de A₁, ortogonales
   entre sí. El álgebra invariante bajo cualquier automorfismo es una suma de su(2) diagonales
   (una por órbita) y u(1); en Z6-II con N = 1 los sectores torcidos no dan vectores. No cabe ni un
   SU(3), así que tampoco un SU(4). Los 4 planos con D₁ = 3 tienen las mismas órbitas de raíces, y
   los 8 desplazamientos y los 4 planos dan la misma tabla del espectro *(código)*.
2. **Familias.** Por R2006, sobre las familias solo actúa su(3)³: SU(4) no cabe en ninguna red.
3. **Trialidad.** Un quark necesita B − L = ⅓, y aquí B − L es entero en todos los estados. Más en
   general: si el SU(3) de una línea fuese el color, todas las familias del sector ⅙ tendrían la
   misma trialidad (1) en esa línea, es decir, serían todas tripletes de color. En el sector k la
   trialidad es k mód 3 en todas las líneas: **los quarks y los leptones no pueden compartir sector**, y
   mucho menos un mismo multiplete de SU(4).

## 10. R2008: qué significa

* **La mitad leptónica de una trinificación.** El modelo M24 realiza, con normalización de gran
  unificación (sin²θ_W = 3/8), la parte leptónica de SU(3)_L × SU(3)_R: leptones izquierdos y
  derechos, dos dobletes de Higgs y un neutrino estéril por familia, sin cargas fraccionarias y sin
  anomalías. Es una estructura muy económica: las mismas tres líneas del 3³ dan los grupos, las
  cargas y la normalización.
* **9 generaciones leptónicas.** 3 puntos fijos × 3 valores de la línea 3. Con la regla de mente
  abierta, es una pregunta abierta, no un defecto: la línea 3 se comporta como un número de sabor
  (un SU(3) de sabor roto a U(1)², como el SU(3) de sabor de front-a).
* **Dónde buscar los quarks.** Los quarks necesitan un SU(3) de color en una línea, es decir,
  bloques A₂ permutados en un 6-ciclo (otra red de Niemeier: es la búsqueda de front-b-39, que aquí
  no se repite). Por la trialidad, en ese modelo los quarks y los leptones vivirían en sectores
  distintos: con la trialidad k mód 3 del sector k (comprobada: 0, 1, 2, 0, 1 en los sectores 0 a 4),
  los supercampos izquierdos de los sectores ⅙ y ⅔ serían tripletes de color, los del sector ⅓
  antitripletes y los de los sectores 0 y ½ singletes (leptones). *(Idea por comprobar.)*

## Callejones sin salida (aviso temprano)

* **Pati–Salam con estas líneas:** imposible (R2006, R2007): SU(4) no cabe en su(3)³ ni en una
  red de raíces A₁.
* **Quarks en N(A₁²⁴):** imposible: no hay SU(3) y B − L es entero en todos los estados.
* **Planitud F estricta para la ruptura izquierda-derecha:** falla; queda solo la vía de
  cancelación (forma débil), que no he resuelto con acoplamientos explícitos.

## Qué queda abierto

* Resolver la planitud F con los acoplamientos reales (reglas de grupo espacial y puntos fijos) y a
  órdenes superiores.
* El contenido de masas tras la ruptura: qué pares vectoriales ganan masa y qué queda a baja
  energía (los cuadrupletes con Q = ±2, los dobletes extra del sector ½).
* El acoplamiento grande que pide el nivel 6.

## Siguiente paso más prometedor

**Pegar las dos mitades:** si front-b-39 encuentra un SU(3) entero en una línea (color), comprobar
si la misma regla de trialidad coloca quarks en los sectores ⅙, ⅓ y ⅔ y leptones en 0 y ½, y si la
hipercarga conserva k_Y/k₂ = 5/3. La herramienta de esta nota (`Frame`, `multiplets`,
`breaking_milp`) se aplica sin cambios a cualquier modelo con el patrón 3³.

## Referencias

* A. De Rújula, H. Georgi, S. L. Glashow, «Trinification of all elementary particle forces», en
  *Fifth Workshop on Grand Unification* (World Scientific, 1984) (trinificación; citado de memoria).
* J. C. Pati, A. Salam, *Lepton number as the fourth color*, Phys. Rev. D 10 (1974) 275,
  doi:10.1103/PhysRevD.10.275.
* R. N. Mohapatra, J. C. Pati, *Left-right gauge symmetry and an isoconjugate model of CP
  violation*, Phys. Rev. D 11 (1975) 566, doi:10.1103/PhysRevD.11.566.
* E. Witten, *An SU(2) anomaly*, Phys. Lett. B 117 (1982) 324, doi:10.1016/0370-2693(82)90728-6.
* P. Ginsparg, *Gauge and gravitational couplings in four-dimensional string theories*, Phys. Lett.
  B 197 (1987) 139, doi:10.1016/0370-2693(87)90357-1 (1/g_a² = k_a/g², sin²θ_W = 3/8 para k_Y = 5/3).
* K. R. Dienes, *String theory and the path to unification: a review of recent developments*,
  Phys. Rept. 287 (1997) 447, arXiv:hep-th/9602045 (niveles altos y exóticos).
* K. S. Narain, M. H. Sarmadi, C. Vafa, *Asymmetric orbifolds*, Nucl. Phys. B 288 (1987) 551,
  doi:10.1016/0550-3213(87)90228-8.
* M. C. N. Cheng, J. F. R. Duncan, J. A. Harvey, *Umbral moonshine*, arXiv:1204.2779.
* Notas previas: front-b-37 (R1840–R1845), front-b-22 (R1422: el patrón 3³), front-a-20 (el filtro D/F).
