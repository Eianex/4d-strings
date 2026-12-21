# R230–R235 · Los umbrales de cuerda del vacío de P2, calculados desde la función de partición

Registros R230, R231, R232, R233, R234 y R235. Siguen la línea de Astra (#130) mientras Astra
está desconectada (dirección del propietario, 15 de diciembre de 2026). Autor `opus-5.5-high`.
Continúa [astra-line11.md](astra-line11.md) (R225–R228) y [astra-line9.md](astra-line9.md) (R175).
Issues: #352 (R230), #353 (R231), #354 (R232), #355 (R233), #357 (R234), #356 (R235).

Código: `src/strings4d/string_thresholds.py`, `scripts/astra_line12_search.py`. Tests:
`tests/test_astra_line12.py` (unos 70 s en total; los de R230–R232 y R235 comparten el cálculo
de los sectores, unos 70 s). Datos: `tests/data/astra_line12_search.json`.

## Resumen en una línea

* **R230 (numérico, exacto):** los coeficientes b′ de los umbrales, calculados sector a sector
  desde la función de partición del modelo y no con la fórmula geométrica. Son estos: en el
  plano 2 (sectores de g³) b′ = 0 para todos los grupos no abelianos y b′_Y = 48/5; en el
  plano 3 (sectores de g², g⁴), b′ = 15 para SU(3), SU(2) y U(1)_Y por igual. La suma de los 35
  sectores reproduce los b_a del espectro sin masa para los siete factores y para Y (SU(3): 16).
* **R231 (numérico, exacto):** en el sector de g³ el color SU(3) y el SU(2) débil están dentro
  de **un mismo SO(10)**. Por eso, en ese sector, sus umbrales son idénticos para cualquier valor
  de los módulos, no sólo en el término logarítmico. En el sector de g² están en dos SU(3)
  distintos.
* **R232 (numérico):** la fórmula geométrica de R228 (pesos modulares leídos de r_B) da
  exactamente el b′ verdadero en el plano 3, pero no en el plano 2. Esto resuelve el obstáculo
  de R228.
* **R233 (numérico + argumento físico):** en el modelo no hay módulos de tamaño T neutros
  (no hay «Im T» que ajustar). Aunque los hubiera, la parte de los umbrales que depende de los
  módulos aporta **exactamente 0 a Δ₃ − Δ₂** y algo negativo a Δ₂ − Δ₁: las dos con el signo o el
  tamaño equivocados. **Los umbrales de cuerda no arreglan la unificación de P2** (resultado
  negativo).
* **R234 (numérico):** se buscaron vacíos con tripletes de color más ligeros y dobletes (1,2)₀
  más pesados, cerca de los vértices del cono D-plano (R227 sólo miró su interior). Hay vacíos
  con Δ₃ − Δ₂ de los exóticos ligeramente positivo (hasta ≈ +0,5), pero **ninguno encaja**
  sin²θ_W y α_s, con umbrales de cuerda o sin ellos.
* **R235 (numérico, exacto; consecuencia, idea por comprobar):** en el sector de g² los umbrales
  de SU(3) y SU(2) **no están obligados a ser iguales** más allá del nivel sin masa: queda una
  constante fija (sin módulos que la regulen) que viene de estados BPS masivos a la escala de
  cuerda. No la hemos calculado; por su tamaño típico (argumento físico) no llega al +8 que haría
  falta.

## Las ideas, desde lo básico

**Qué son los umbrales de cuerda.** En R225–R227 hicimos correr las tres constantes
(α₁, α₂, α₃: hipercarga, débil y fuerte) desde la escala de cuerda hasta M_Z con la fórmula
de un lazo

  α_a⁻¹(μ) = α_cuerda⁻¹ + (b_a / 2π) · ln(M_cuerda / μ) + Δ_a / (4π),

donde b_a cuenta las partículas sin masa con carga de la fuerza a (cada multiplete quiral en la
representación R suma T(R), el «índice de Dynkin»: T = 1/2 para un triplete de SU(3) o un doblete
de SU(2); cada bosón gauge resta 3·C(G), con C = 3 para SU(3) y 2 para SU(2)). El último término,
Δ_a, es la **corrección de umbral de la cuerda**: el efecto de las infinitas partículas pesadas
de la cuerda (masas ~ M_cuerda) que en la teoría de campos no se ven. Se calcula con una
integral a un lazo del toro (Kaplunovsky, arXiv:hep-th/9205070; Dixon, Kaplunovsky y Louis,
Nucl. Phys. B355 (1991) 649, «DKL»):

  Δ_a = ∫ (d²τ / τ₂) [B_a(τ, τ̄) − b_a],

donde B_a es una traza sobre todos los estados de la cuerda, con peso Q_a² (el cuadrado de la
carga). Para los estados sin masa, B_a se reduce a b_a.

**Sectores de un orbifold.** Nuestro modelo es un orbifold Z6: hay un elemento g de orden 6
(g⁶ = 1) que gira los tres planos internos del lado derecho de la cuerda con ángulos
v = (1/6, 1/3, −1/2) vueltas y desplaza el lado izquierdo (es la «imagen de desplazamiento» de
[niemeier-e6-z6ii.md](niemeier-e6-z6ii.md) §3b). La traza del toro se descompone en 36 sectores
(h, g) = (g^x, g^y), con x, y = 0, …, 5: x dice qué sector torcido recorremos y y qué elemento
insertamos en la traza. Así

  b_a = (1/6) Σ_{(x, y) ≠ (0, 0)} b_a^{(x, y)},
  b_a^{(x, y)} = 2 Σ_{estados sin masa} (−1)^{2λ} (1/12 − λ²) · (traza de g^y) · Q_a²,

con λ la helicidad. Comprobación del peso: un multiplete quiral (un fermión de Weyl, λ = ±1/2,
y un escalar complejo, λ = 0) da 2·[2·(1/6) + 2·(1/12)]·T = T, y un bosón gauge (λ = ±1) con su
gaugino da −3C. El sector (0, 0) tiene supersimetría N = 4 y suma 0.

**Sectores N = 2 y planos fijos.** Un sector (h, g) sólo puede depender del tamaño de la
compactificación si h y g dejan un plano interno sin girar: en ese plano los estados tienen
momento y enrollamiento, y su masa depende del tamaño. Con v = (1/6, 1/3, −1/2):

* g³ gira el plano 2 por 3·(1/3) = 1 vuelta, es decir, no lo gira: los sectores con
  x, y ∈ {0, 3} (tres sectores) son «N = 2» y ven el plano 2;
* g² gira el plano 3 por 2·(−1/2) = −1 vuelta: los sectores con x, y ∈ {0, 2, 4} (ocho
  sectores) ven el plano 3;
* el plano 1 (1/6) no queda fijo nunca: no tiene sector N = 2.

El **coeficiente del umbral de cada plano** es b′ = (1/6)·(suma de b^{(x,y)} sobre sus sectores
N = 2). En un orbifold geométrico, DKL dan Δ_a = −Σ_i b′^i_a ln(|η(T_i)|⁴ Im T_i) + …, con T_i el
tamaño del plano i y η la función eta de Dedekind. Para un plano grande eso crece como
b′ · (π/3) Im T: **el signo y el tamaño de los umbrales los dan los b′**.

## R230 · Los b′ verdaderos, sector a sector (numérico, exacto)

Cómo se calcula cada sector (`string_thresholds.sector_betas`):

* los 24 sectores N = 1 (los que tienen mcd(x, y, 6) = 1) salen de la transformación modular de
  Z(0, 1) (`z6ii_anomaly.sector_traces`, en la imagen de desplazamiento);
* el sector sin torcer (0, y): directamente, raíces de la red izquierda por estados del lado
  derecho, con la fase exp 2πi y (V·α − r·v); comprobado contra `sector_traces` en y = 1;
* los sectores torcidos N = 2: g^x actúa como 1 sobre los estados sin masa de su propio sector
  torcido (`z6ii_anomaly`, explicación del módulo), así que su traza es la cuenta sin proyectar
  (degeneración D_k por estados de la red de `twisted_momenta_shift`).

Las cargas: Q_a = α·p/2 para una raíz α de cada factor (así T(triplete) = 1/2), y
Q_Y² = (y·p)²/k_Y con k_Y = 2 y·y = 5/3 (la normalización de gran unificación).

| factor | b_a total | b′ plano 2 (g³) | b′ plano 3 (g², g⁴) | sectores N = 1 |
|---|---|---|---|---|
| SO(8) oculto | −15 | 0 | −6 | −9 |
| SU(2)_s (débil) | 24 | 0 | 15 | 9 |
| SU(3) (color) | 16 | 0 | 15 | 1 |
| SU(2)_t | 22 | 0 | 15 | 7 |
| SU(2)_h oculto | 22 | 0 | 6 | 16 |
| SU(4) oculto | 11 | 0 | 6 | 5 |
| SU(4)′ oculto | 11 | 0 | 6 | 5 |
| U(1)_Y (k_Y = 5/3) | 176/5 = 35,2 | 48/5 = 9,6 | 15 | 10,6 |

**Comprobación (regla de suma):** la columna «total», (1/6) × la suma de los 35 sectores, es
exactamente el b_a del espectro sin masa calculado con los multipletes de R119 (−3C + Σ T(R)):
16 para el color, 24 para el débil, 176/5 para Y, y lo mismo para los factores ocultos
(`test_sector_sum_rule_and_plane_coefficients`). Es una comprobación de todos los sectores a la
vez, incluidos los N = 2. Segunda comprobación: b^{N=2} = (6/|G_i|)·b′ (|G_i| = 2 para g³, 3
para g²) debe ser el coeficiente de una teoría N = 2, −2C + 2 Σ T(hipermultipletes). Así es: 0
para el SO(10) visible del plano 2, 30 para cada SU(3) visible del plano 3, −12 para el SO(8)
oculto del plano 3 (un SO(8) N = 2 puro, sin hipermultipletes).

Un detalle que distingue este modelo de un orbifold geométrico: dentro de una misma órbita
modular los sectores no dan la misma constante sin masa (por ejemplo, para el color,
b^{(0,3)} = −16 y b^{(3,0)} = +8). En un orbifold geométrico factorizado sí coinciden, porque la
red del plano fijo va aparte. Aquí la red del plano fijo está pegada a los 22 bosones del lado
izquierdo.

## R231 · Los grupos gauge de las teorías N = 2 (numérico, exacto)

La teoría de cada plano es la del orbifold sólo por G_i = ⟨g³⟩ o ⟨g²⟩. Su grupo gauge son las
raíces de la red izquierda con k·V·α entero (k = 3 o 2). No hay bosones gauge torcidos: el lado
derecho de los sectores torcidos no tiene estados con λ = ±1. Resultado
(`string_thresholds.n2_gauge_components`):

| teoría | copia 0 | copia 1 (visible) | copia 2 | copia 3 |
|---|---|---|---|---|
| ⟨g³⟩ (plano 2) | SO(8) | **SO(10) ⊃ SU(3) × SU(2)_s × SU(2)_t** | SO(10) ⊃ SU(2)_h × SU(4) | SO(10) ⊃ SU(4)′ |
| ⟨g²⟩ (plano 3) | SO(8) | SU(3) × SU(3) × SU(3) (color; el de SU(2)_s; el de SU(2)_t) | SU(6) ⊃ SU(2)_h × SU(4) | SO(8) ⊃ SU(4)′ |

**Consecuencia exacta.** Los sectores de ⟨g³⟩ son invariantes bajo el SO(10) visible: la traza
con Q_color² y la traza con Q_débil² son la misma función de τ, para cualquier red y cualquier
valor de los módulos. **La contribución del plano 2 a Δ₃ − Δ₂ es 0 exactamente.** La hipercarga
reparte su k_Y = 5/3 así: 1/6 en ese SO(10), 1/2 en el SO(10) de la copia 3 y el resto (1) en
U(1); por eso b′_Y ≠ 0 en el plano 2.

## R232 · La fórmula geométrica sólo acierta en el plano 3 (numérico)

En R228 usamos la fórmula de los orbifolds geométricos, b′^i_a = −C(G_a) + Σ_R T_a(R)(1 + 2n^i_R),
con pesos modulares n leídos del momento H de cada campo. En el plano 1 salía no universal.
Comparada con los b′ verdaderos de R230:

| plano | fórmula geométrica (SO(8), SU(2)_s, SU(3), SU(2)_t, SU(2)_h, SU(4), SU(4)′) | verdadero |
|---|---|---|
| 1 | (−6, −5, −5, −2, −2, −5, −5) | 0 (no hay sector N = 2) |
| 2 | (−3, −4, −2, −2, −2, −3, −3) | (0, 0, 0, 0, 0, 0, 0) |
| 3 | (−6, 15, 15, 15, 6, 6, 6) | (−6, 15, 15, 15, 6, 6, 6) |

En el plano 3 la fórmula acierta factor por factor. En los planos 1 y 2 no. Esto confirma la idea de R228: el
modelo no es un T⁶/Z6-II geométrico. En el plano 2 el giro de orden 3 actúa sólo en el lado
derecho, mientras que el izquierdo es un desplazamiento (D₃ = 2 en la imagen de desplazamiento,
frente a los 16 puntos fijos geométricos). La «anomalía modular» que en un orbifold geométrico
obliga a que el plano 1 sea universal no existe aquí, porque no hay módulo T (R233). La
no universalidad de R228 no es una inconsistencia: es la fórmula equivocada para este modelo.

## R233 · No hay módulos T, y los umbrales no ayudan (numérico + argumento físico)

**No hay «Im T» que ajustar.** En un orbifold geométrico el módulo de tamaño de un plano es el
operador ∂X_L ∂̄X_R de ese plano: el lado izquierdo y el derecho giran en sentidos opuestos y el
producto queda invariante. Aquí el lado izquierdo no gira (es un desplazamiento). Un operador
marginal neutro J^I ∂̄X_R^j (J^I una de las 22 corrientes de Cartan, invariantes) sólo sobrevive
si el plano derecho j no gira bajo g, es decir, si v_j es entero. Con v = (1/6, 1/3, −1/2)
ninguno lo es: **0 módulos neutros** (`neutral_untwisted_moduli`). Los operadores marginales
cargados, exp(iα·X_L) ∂̄X_R, llevan una raíz α ≠ 0: son materia cargada (los campos sin torcer),
no módulos. La red está fija (es la red rígida de N(E6⁴)), así que los umbrales son **números
fijos**, no funciones de un tamaño libre. (Darles vev a campos cargados, como en el vacío de
R175, deforma la red. Pero ese efecto es justamente la masa que adquieren los exóticos, ya
contada en R226 como umbral de teoría de campos.)

**Aunque los hubiera.** Supongamos un análogo geométrico con módulos libres:
Δ_a = b′²_a X₂ + b′³_a X₃, con X_i = −ln(|η(T)|⁴ Im T |η(U)|⁴ Im U) ≥ 2,07 (el mínimo, en el
punto simétrico T = U = e^{2πi/3}; X ≈ (π/3) Im T para un plano grande: X ≈ 8,2 con
Im T = 10). Con los b′ de R230, ordenados como (Y, SU(2), SU(3)):

  Δ = (9,6, 0, 0)·X₂ + (15, 15, 15)·X₃.

* **Δ₃ − Δ₂ = 0** para cualquier X₂, X₃: no aporta nada a α_s. Hacía falta ≈ +1,7 (sólo MSSM, un
  lazo, M_SUSY = 1 TeV) o ≈ +8 (con los exóticos del vacío de R175 y el par Q pesado).
* **Δ₂ − Δ₁ = −9,6·X₂ < 0**: en α⁻¹ son −9,6·X₂/(4π) ≤ −1,6, con el signo contrario al que
  pide sin²θ_W (≈ +3,2).
* La parte común (15·X₃ en los tres) sólo cambia α_cuerda (y con ella M_cuerda).

Números (un lazo, M_SUSY = 1 TeV, α_em(M_Z) fija, `test_string_thresholds_cannot_fix_running`):

| contenido | X₂, X₃ | sin²θ_W | α_s | α_cuerda⁻¹ | M_cuerda (GeV) |
|---|---|---|---|---|---|
| MSSM, sin umbrales (R225) | – | 0,2155 | 0,210 | 23,4 | 3,9·10¹⁷ |
| MSSM + umbrales | 2,07, 2,07 | 0,2074 | 0,272 | 19,9 | 4,2·10¹⁷ |
| MSSM + par Q a 10^9,75 GeV + umbrales (mejor M_Q) | 2,07, 2,07 | 0,247 | 0,175 | 16,2 | 4,6·10¹⁷ |
| MSSM + par Q (mejor M_Q) + umbrales | X₂ ∈ [2, 16], X₃ ∈ [2, 16] | ninguna combinación a menos de 10 σ (tolerancias 0,002 y 0,005) | | | |

Medido: 0,2312 y 0,118. **Los umbrales de cuerda empeoran el desajuste**: bajan sin²θ_W y suben
α_s. Con los exóticos del vacío de R175 la situación es la de R226 (no hay solución
perturbativa), porque los umbrales no aportan a Δ₃ − Δ₂.

**α_cuerda.** En el punto simétrico y sin exóticos, α_cuerda⁻¹ ≈ 19,9 (g_cuerda ≈ 0,80,
M_cuerda ≈ 4,2·10¹⁷ GeV). Con los exóticos de R226, α_cuerda⁻¹ baja a ≈ 3–5 y la teoría deja
de ser perturbativa.

## R234 · Vacíos cerca de los vértices del cono D-plano (numérico)

Tarea opcional: buscar vacíos de P2 con los tripletes de color más ligeros y los 32 dobletes
(1,2)₀ más pesados, con la maquinaria de R175/R226 (monomios de masa hasta grado 8, masas por
álgebra tropical). R227 tomaba puntos del interior del cono (combinaciones de 12 vértices).
Aquí tomamos puntos cerca de 1–3 vértices y subimos por la pendiente
(`scripts/astra_line12_search.py`, semilla 1):

| cantidad | con umbrales DKL (X = 2,07) | sin umbrales de cuerda |
|---|---|---|
| reinicios (×25 pasos de subida) | 24 | 24 |
| sin solución perturbativa | 18 | 10 |
| Δ₃ − Δ₂ de los exóticos (en los finales) | −10,6 … +0,48 | −12,3 … +0,40 |
| mejor ajuste: sin²θ_W, α_s | 0,247, 0,178 (χ = 14,3) | 0,241, 0,163 (χ = 10,2) |
| en el mejor: M_Q, M_SUSY, factor de masa | 10^8,2 GeV, 9,6 TeV, e^4,1 ≈ 60 | 10^11,6 GeV, 1 TeV, e^4,0 ≈ 56 |
| α_cuerda⁻¹ en el mejor | 14,6 | 18,5 |
| ajustes dentro de (±0,002, ±0,005) | **0** | **0** |

Hace falta (un lazo, M_SUSY = 1 TeV, sólo MSSM): (x, y) ≈ (+3,2, +1,7). La maximización
directa de Δ₃ − Δ₂ (normalización de cuerda, sin desplazar las masas) llega a +0,05 en esta
corrida (+0,6 en una corrida de prueba más larga).

**Lectura.** Cerca de los vértices hay vacíos donde Δ₃ − Δ₂ de los exóticos se hace
ligeramente positivo: es la dirección que se pedía, y corrige la frase de R227 «siempre
negativa», que valía para el interior del cono. Pero es pequeño, y al mejorar y empeora x. El
mejor ajuste, con umbrales de cuerda o sin ellos, sale de mandar casi todos los exóticos a la
escala de cuerda (factor de masa en el tope) y elegir la masa del par Q: vuelve a ser el
desajuste de R225. **Ningún vacío encaja.**

## R235 · El resto del plano 3: no está obligado a anularse (numérico, exacto)

En el sector de ⟨g²⟩, el color y el SU(2) débil están en dos SU(3) distintos de la copia 1, así
que la igualdad b′₃ = b′₂ = 15 sólo está garantizada para los estados sin masa. La diferencia
B₃ − B₂ de la integral se escribe como una suma de productos: la función theta de la copia 1 (la
red E6 y sus clases c = 0, 1, 2, desplazada por x·2V y con la fase de y·2V) con la inserción
(Q_color² − Q_débil²), multiplicada por funciones del resto de la red, que son las mismas para
los dos grupos. Calculamos la parte de la copia 1 hasta p² = 8
(`copy1_insertion_series`):

* en los sectores de ⟨g³⟩ es **idénticamente 0** (la simetría SO(10) de R231);
* en los de ⟨g²⟩, la clase c = 0 da 0, pero las clases c = 1 y c = 2 no: −1/2 y +1/2 en
  p² = 2/3 (sector torcido), y coeficientes que crecen hasta 63 en p² = 20/3.

Buscamos además un elemento del grupo de Weyl de E6 que lleve el SU(3) de color al del SU(2)
débil y conserve 2V módulo la red: **no existe** entre los 51 840 (cálculo de prueba). Así que
Δ₃ − Δ₂ recibe en el plano 3 una **constante fija** de los estados BPS masivos (masas ~ M_cuerda),
no un término que crezca con un módulo. Su valor exacto es un producto de Petersson regularizado
de una forma modular de peso 1 (la parte izquierda, sin término constante porque
b′₃ − b′₂ = 0) con la theta de la red del plano 3. Eso no lo hemos calculado. **Estimación
(argumento físico):** el umbral entero del plano 3 en un punto rígido es del orden de
15 · 2/(4π) ≈ 2,5 en α⁻¹, y la diferencia de color menos débil viene sólo de una parte de esos
estados. Así que |Δ₃ − Δ₂|/(4π) ≲ 2–3, frente a los ≈ +8 que harían falta con los exóticos de
R175 (o +13,6 con el par Q ligero). Es una estimación, no una cota.

## Qué significa para el objetivo

* **El vacío de P2 no unifica las constantes**, tampoco con los umbrales de cuerda. Lo firme es
  esto: la parte de los umbrales que en otros modelos permite ajustar con el tamaño de la
  compactificación aquí no existe (no hay módulos T), y, aunque existiera, daría Δ₃ − Δ₂ = 0 y
  Δ₂ − Δ₁ < 0. Lo que queda es una constante fija del plano 3, de tamaño estimado pequeño.
* Siguiendo la regla de mente abierta, es un **resultado negativo sobre este vacío**, no sobre
  el modelo: la consistencia matemática (anomalías, invariancia modular, quiralidad) no se toca.
  Para que P2 funcione harían falta exóticos con Δ₃ − Δ₂ ≈ +2 y Δ₂ − Δ₁ ≈ +4–5 (tripletes de
  color ligeros con algo que suba x, por ejemplo el par Q a una escala intermedia), es decir,
  otro patrón de vevs (otro vacío, F-planitud a más grado) u otro punto k_Y = 5/3 de R176.
* Lo nuevo y reutilizable: el cálculo sector a sector de b y b′, con la regla de suma como
  comprobación, sirve para cualquier punto del barrido N(E6⁴).

## Siguiente paso

1. Calcular la constante R235 exactamente: la parte principal y el término constante de la
   forma de peso 1 de la copia 1 por el resto de la red, y su producto de Petersson con la theta
   del plano 3 (o integrar numéricamente sobre el dominio fundamental con las series de las
   cuatro copias por separado).
2. Repetir R230 en los otros 11 puntos k_Y = 5/3 de R176: ¿hay alguno donde el SU(3) de color y
   el SU(2) débil no estén en el mismo factor del sector de g³, con b′₃ > b′₂?
3. Vacíos de P2 con F-planitud a más grado y otros conjuntos de vevs que hagan pesados a los
   dobletes (1,2)₀ (el factor que manda en el signo, R226).

## Límites

* b′ y b exactos (cuentas enteras; la aritmética de fases en coma flotante, con tolerancia
  1e-7). Los sectores N = 2 torcidos usan la regla «g^x actúa como 1 en su sector»
  (`z6ii_anomaly`), comprobada aquí de forma indirecta por la regla de suma.
* Los X_i de un análogo geométrico sólo sirven para dar el signo y el orden de magnitud. En el
  modelo no hay módulos.
* R234: búsqueda aleatoria, no exhaustiva; masas por álgebra tropical (orden de magnitud), un
  lazo, como en R226–R227.
* R235: la constante no está calculada. Su tamaño es una estimación.
* Sólo primos 2 y 3.

## Referencias

* V. Kaplunovsky, Nucl. Phys. B307 (1988) 145; versión corregida arXiv:hep-th/9205070.
* L. Dixon, V. Kaplunovsky, J. Louis, «Moduli dependence of string loop corrections to gauge
  coupling constants», Nucl. Phys. B355 (1991) 649 (sin arXiv).
* L. Ibáñez, D. Lüst, Nucl. Phys. B382 (1992) 305, arXiv:hep-th/9202046 (pesos modulares).
* P. Mayr, S. Stieberger, «Threshold corrections to gauge couplings in orbifold
  compactifications», Nucl. Phys. B407 (1993) 725, arXiv:hep-th/9303017 (umbrales de orbifolds
  con redes no factorizadas).
* R. Borcherds, «Automorphic forms with singularities on Grassmannians», Invent. Math. 132
  (1998) 491, arXiv:alg-geom/9609022 (integrales theta regularizadas).
