# R500–R506 · El punto su(4)₁ de 6A × Z6-I a fondo: espectro ligero, ruptura de Pati–Salam, Yukawas, evolución, el punto su(7)₁ y la cuenta de familias corregida

Registros R500–R506. Autor `opus-5.5-high`, 16 de diciembre de 2026. Continúa
[core-22.md](core-22.md) (R440–R445). Solo usamos los primos 2 y 3. Código:
[`src/strings4d/core_twentyfive.py`](../src/strings4d/core_twentyfive.py) (reutiliza `core_twenty`,
`core_twentytwo` y `ky_running`); pruebas:
[`tests/test_core_twentyfive.py`](../tests/test_core_twentyfive.py) (8 rápidas, unos 3 min; 1 lenta con `STRINGS4D_SLOW=1`). El
espectro del punto su(7)₁ está congelado en `core_twentyfive_point_su7.json` (marco (0, 0)).

## Respuesta corta

1. **Corrección (R501).** Las cuentas del Modelo Estándar de R445 (n_Q, n_u, n_d, n_L, n_e =
   4, 1, 7, 10, 2) eran **cotas superiores**, no el índice: el código sumaba solo las clases de
   carga con multiplicidad neta positiva y olvidaba restar los conjugados con los mismos números
   cuánticos del Modelo Estándar. El índice de verdad, bajo SU(3) × SU(2) × U(1)_Y solo, es
   **n_Q, n_u, n_d, n_L, n_e = 3, 1, 1, 3, 1**: sigue siendo **una familia**, ahora con menos
   extras: 2 Q y 2 L de más, 4 (3̄, 1)_{−1/6} y 4 (1, 1)_{1/2}. La conclusión de R445 (una
   familia) se mantiene; los números cambian.
2. **Espectro ligero de R445 (R500).** Con los tres singletes de R445 solo ganan masa 25
   multipletes, todos autoconjugados (singletes, 6 de su(4), 14 de sp(6), dobletes…). **Ningún 4
   ni 4̄ de su(4) gana masa, a ningún orden.** Quedan 56 multipletes ligeros (252 estados).
3. **Pati–Salam → Modelo Estándar (R502).** Hay un vacío D-plano exacto que rompe
   SU(4) × SU(2)_R → SU(3) × U(1)_Y: los tres singletes de R445 más un estado de θ³ con B − L = −1
   (la componente «neutrino derecho» de un (4, 1, 2)) y otro de θ² con B − L = +1 (la de un
   (4̄, 1, 2)), con pesos 50, 22, 47, 2, 2. Es **F-plano a todos los órdenes** por una razón muy
   limpia: ningún término ψφⁿ con n ≥ 2 es invariante gauge (cota de programación lineal).
   Grupo no roto: SU(3) × SU(2)_L × U(1)_Y × [sp(6) × su(2) × su(2) × u(1)] oculto, sin anomalías
   en los u(1). La escala de ruptura es ⟨H⟩ ≈ 0,016 M_P ≈ 4 · 10¹⁶ GeV.
4. **El Modelo Estándar ligero y los Yukawas (R503).** De los 374 estados, 176 ganan masa. Entre
   los ligeros: 4 Q + 1 Q̄, 2 u^c + 1 ū, 1 d^c, 7 (1, 2)_{−1/2} + 4 (1, 2)_{+1/2} (es decir 3 L y
   4 pares de Higgs H_u, H_d), 4 e^c + 3 ē, y extras exóticos con carga eléctrica fraccionaria.
   Los tres tipos de Yukawa (arriba, abajo, leptón) están permitidos **ya a orden cúbico**.
5. **Evolución (R504).** Con k_Y = 11/3 y su(2)_L, su(3) de nivel 1, la evolución de R402 da
   sin²θ_W = 0,137 (MSSM) o 0,038 (solo Modelo Estándar) y α_s no perturbativo. Una etapa de
   Pati–Salam intermedia con el espectro ligero de R445 puede llevar sin²θ_W a 0,23 si
   M_PS ~ 10¹² GeV (con supersimetría) o ~10⁷ GeV (sin ella), pero α₃ siempre se hace fuerte
   antes de M_Z. **Los acoplamientos medidos no salen.**
6. **El punto su(7)₁ (R505).** 410 quirales, quiral, Green–Schwarz con κ = 1/4. Contenido neto bajo
   su(7): un 35, un 21 y un 7. Solo hay 3 singletes de todo g0 y los tres tienen Q_A > 0, así que
   el término FI obliga a romper su(7): los vacíos D/F-planos que encontramos dejan su(6) o
   **su(5) de nivel 1**, pero bajo su(5) (o su(6)) el espectro es **totalmente vectorial**: cero
   familias de SU(5).
7. **Tres familias (R506).** Ninguna inclusión regular del Modelo Estándar en los puntos su(4)₁
   y su(7)₁ da 3 familias: lo mejor encontrado son 2 (con una hipercarga que no sabemos si
   sobrevive a un vacío), y 1 en el vacío completo de R502. No hay tres familias en lo que
   miramos.

| Registro | Contenido | Confianza |
|---|---|---|
| R500 | Vacío R445: términos de masa permitidos (gauge, ℤ6, momento H; conjugación correcta), cota de todos los órdenes 11; 25 de 81 multipletes ganan masa, todos autoconjugados; ningún 4/4̄ de su(4); 56 ligeros (252 estados) | comprobado por código |
| R501 | Índice SM verdadero en el punto su(4)₁ con Y = T3_R + (B − L)/2: 3, 1, 1, 3, 1 (una familia) + 4 (3̄,1)_{−1/6} + 4 (1,1)_{1/2}; las cuentas de R445 (y las de R443) eran cotas superiores | comprobado por código |
| R502 | Vacío de Pati–Salam → SM: 5 vevs (w = 50, 22, 47, 2, 2), D-plano exacto, F-plano a todos los órdenes por invariancia gauge sola; no roto SU(3) × SU(2) × U(1)_Y × sp(6) × su(2)² × u(1); u(1) sin anomalías | comprobado por código |
| R503 | Espectro ligero de ese vacío (176 de 374 masivos, matriz de masas genérica a nivel de pesos): contenido SM ligero y exóticos; Yukawas arriba/abajo/leptón cúbicos permitidos | comprobado por código (reglas necesarias) |
| R504 | Evolución con k_Y = 11/3: sin² = 0,137 / 0,038, α_s no perturbativo; con etapa de Pati–Salam (su(2)_R de nivel 3) sin² = 0,23 en M_PS ~ 10¹² GeV (SUSY) pero α₃ no perturbativo | comprobado por código (un lazo) |
| R505 | Punto su(7)₁: 410 quirales (136 + 32 + 122 + 120), κ = 1/4 (Tr Q_A = 1288, Tr Q_A³ = 103684, h_A² = 322), neto 35 + 21 + 7 de su(7); 3 singletes con Q_A > 0; vacíos D/F-planos con su(6) o su(5) de nivel 1, todos vectoriales | comprobado por código |
| R506 | Paisaje de familias con cuentas con signo: en el punto su(4)₁ (380 inclusiones regulares) y en el su(7)₁ (385) lo mejor encontrado son 2 familias, nunca 3; en su(7)₁ la cota sin signo es 3 | comprobado por código (búsqueda con tiempo límite, no exhaustiva) |

## 1. Lo básico

**Qué es una familia.** Una familia del Modelo Estándar son 15 fermiones de mano izquierda:

  Q = (3, 2)_{1/6}, u^c = (3̄, 1)_{−2/3}, d^c = (3̄, 1)_{1/3}, L = (1, 2)_{−1/2}, e^c = (1, 1)_{1}.

El primer número dice cómo se transforma bajo el color SU(3) (3 = triplete, 3̄ = antitriplete,
1 = singlete), el segundo bajo SU(2)_L (2 = doblete) y el subíndice es la hipercarga Y. La carga
eléctrica es Q_em = T3 + Y (T3 = ±½ en un doblete). Ejemplo: el quark u en Q tiene T3 = +½,
Y = 1/6, Q_em = ½ + 1/6 = 2/3.

**El índice.** Una masa empareja un campo R con su conjugado R̄ (mismos números cuánticos con el
signo cambiado). Así que lo que no puede ganar masa sin romper el grupo es la diferencia
N(R) − N(R̄). Por ejemplo, n_Q = N(Q) − N(Q̄). El número de familias es el mínimo de las cinco
diferencias.

**El error de R445.** Antes de fijar Y, el código agrupa los estados por **todas** sus cargas
abelianas (vector q). Para cada clase calcula N(R, q) − N(R̄, −q), y luego sumaba las clases
positivas con Y(q) = 1/6. Pero un Q̄ = (3̄, 2)_{−1/6} de otra clase q′ (con Y(q′) = −1/6)
también se empareja con Q bajo el Modelo Estándar, y había que restarlo. Ejemplo con números:
si hay una clase con 2 Q y otra con 1 Q̄ (y cargas abelianas distintas), el código decía n_Q = 2,
y el índice de verdad es 2 − 1 = 1. Corregido (`signed_counts`, `sm_index`):

| campo | R445 (core-22) | índice de verdad |
|---|---|---|
| Q | 4 | **3** |
| u^c | 1 | **1** |
| d^c | 7 | **1** |
| L | 10 | **3** |
| e^c | 2 | **1** |

Comprobación de la anomalía SU(3)³ (cada triplete cuenta +1, cada antitriplete −1): Q da
3 × 2 = 6 tripletes, u^c y d^c −1 cada uno, los 4 (3̄, 1)_{−1/6} −4: 6 − 1 − 1 − 4 = 0.

El mismo error afecta a R443 (punto B): en su ejemplo, el índice de verdad da e^c = 1, no 2. Como
R444 ya dice que ningún vacío del punto B conserva esas hipercargas, la conclusión «ninguna
familia en el punto B» no cambia; el «máximo 2» de R443 pasa a ser una cota.

Confianza: **comprobado por código** (`test_r501_true_sm_index`,
`test_r501_signed_counts_point_b`).

## 2. R500: el espectro ligero del vacío de R445

**Las reglas.** Un término de masa es Φ_A Φ_B φ₁^{n₁} φ₂^{n₂} φ₃^{n₃} en el superpotencial, con
φ_i los tres singletes con vev. Lo permitimos si (1) es invariante gauge (las cargas suman cero),
(2) los sectores torcidos suman 0 mod 6 (regla ℤ6) y (3) en los cúbicos los momentos H suman
(1, 1, 1). Son reglas necesarias: pueden permitir un término cuyo coeficiente sea cero, nunca
prohibir uno que exista. Por eso «gana masa» es una cota superior. La cota de todos los órdenes
(grado ≤ 11) sale de que |Σ n_i μ_i| no puede superar el doble del peso más largo.

**Una corrección técnica.** `core_twenty.light_spectrum` conjugaba las etiquetas de su(n)
dándoles la vuelta, lo que solo vale si las raíces simples van en orden de cadena. En este punto
no van así, y el 4 de su(4) salía «autoconjugado». Aquí conjugamos con `_conj_hw` (menos el peso
más bajo), que no depende del orden.

**Resultado.** De 81 multipletes, ganan masa 25, todos autoconjugados: 4 singletes, 2 tripletes
de un su(2)₃, pares de dobletes, 3 de los 6 de su(4), el 14 de sp(6)… Los términos que aparecen
son de grado 3 y 4. **Ningún 4 ni 4̄ de su(4) gana masa**: los pares (4, 2, 1) + (4̄, 2, 1),
(4, 1, 2) + (4̄, 1, 2), etc., quedan ligeros. Quedan 56 multipletes (252 estados). En particular
los (4̄, 1, 2) y (4, 1, 2) que rompen Pati–Salam son ligeros.

Confianza: **comprobado por código** (`test_r500_light_spectrum_r445`).

## 3. R502: un vacío que rompe Pati–Salam al Modelo Estándar

**Qué hace falta.** En Pati–Salam, el leptón es el «cuarto color»: el 4 de SU(4) contiene los tres
quarks (B − L = 1/3) y un leptón (B − L = −1). Para quedarse con SU(3) × U(1)_Y hay que dar vev a
la componente de un (4̄, 1, 2) con B − L = +1 y T3_R = −½: su hipercarga es
Y = T3_R + (B − L)/2 = −½ + ½ = 0, así que no rompe Y. Es la componente que en la física de
neutrinos se llama ν^c (el antineutrino derecho). Para que el término D de B − L se anule hace
falta otra con B − L = −1 y T3_R = +½ (de un (4, 1, 2)).

**La búsqueda.** Candidatos: estados de peso que son singletes de SU(3)_c × SU(2)_L con Y = 0
(113 clases). Solo tres tienen B − L ≠ 0: dos de θ³ (B − L = ±1) y uno de θ² (B − L = +1).
Buscamos vértices del cono D-plano obligando a que alguno de ellos tenga vev.

**El vacío.** S = {E₃ (Q_A = −2/91), θ² singlete (−1/84), E₃ (−5/364), θ³ con B − L = −1 y
T3_R = +½, θ² con B − L = +1 y T3_R = −½}, pesos (50, 22, 47, 2, 2) y λ = 2 (en la convención
en que la familia es Q = (3, 2)_{1/6}; los dos tienen Y = 0):

  50 μ₁ + 22 μ₂ + 47 μ₃ + 2 μ_H + 2 μ_H̄ + 2 t_A = 0 (exacto).

* **D-plano**: exacto en todo el Cartan; no hay dos vevs de la misma clase que difieran en una
  raíz (no hay términos D fuera de la diagonal).
* **F-plano a todos los órdenes**: los cinco pesos son dependientes (2μ₁ − 2μ₂ − μ₃ + 2μ_H +
  2μ_H̄ = 0, con signos mezclados), así que la cota de core-20 no vale. Usamos otra: para cada
  estado ψ, maximizamos n = Σ n_i con Σ n_i μ_i = −μ_ψ y n_i ≥ 0 reales (programación lineal).
  El máximo es < 2: ningún ψφⁿ con n ≥ 2 es invariante gauge, y como el superpotencial empieza en
  grado 3, no hay ninguna fuente de F. Tampoco hay φⁿ invariantes (el cono es puntiagudo). Esto
  no usa ni la regla ℤ6 ni la del momento H: es más fuerte que en R445. (La misma cota da 1 para
  el vacío de R445, mejor que el 7 de core-22.)
* **Grupo no roto** (dimensión 40): su(3)_c × su(2)_L × u(1)_Y × sp(6) × su(2) × su(2) × u(1)_X.
  Los dos u(1) tienen Tr Q = Tr Q³ = 0.
* **Tamaños**: ⟨φ⟩/M_P = 0,081, 0,054, 0,079, 0,016, 0,016 (g² = ½). La escala de Pati–Salam es
  ⟨H⟩ ≈ 0,016 M_P ≈ 4 · 10¹⁶ GeV.

Hay más vacíos del mismo tipo (27 vértices; 5 con el mismo grado de planitud y grupos de
dimensión 35–40).

Confianza: **comprobado por código** (`test_r502_pati_salam_breaking_vacuum`). Supuestos: vevs en
estados de peso; reglas necesarias, no completas.

## 4. R503: el Modelo Estándar ligero y los Yukawas

**Masas.** Ahora los vevs no son singletes, así que trabajamos estado por estado: la entrada
(a, b) de la matriz de masas está permitida si μ_a + μ_b + Σ n_i μ_i = 0 con n ≥ 1 (cota de todos
los órdenes: n ≤ 5) y las reglas. Con coeficientes aleatorios, el rango genérico es 176: ganan
masa 176 de los 374 estados (cota superior), quedan 198.

**El contenido ligero bajo el Modelo Estándar:**

| campo | ligeros | conjugados ligeros | neto |
|---|---|---|---|
| Q = (3,2)_{1/6} | 4 | 1 | 3 |
| u^c = (3̄,1)_{−2/3} | 2 | 1 | 1 |
| d^c = (3̄,1)_{1/3} | 1 | 0 | 1 |
| L / H_d = (1,2)_{−1/2} | 7 | 4 (H_u) | 3 |
| e^c = (1,1)_{1} | 4 | 3 | 1 |
| exóticos | 8 (1,2)_0; 6 (3̄,1)_{−1/6} + 2 (3,1)_{1/6}; 14 (1,1)_{1/2} + 10 (1,1)_{−1/2}; 63 singletes | | |

El índice no cambia (3, 1, 1, 3, 1), como debe ser. Hay **cuatro pares de dobletes de Higgs**
(1, 2)_{±1/2}. Los exóticos tienen carga eléctrica fraccionaria: los (1, 2)_0 tienen Q_em = ±½,
los (1, 1)_{±1/2} también, y los (3̄, 1)_{−1/6} tienen Q_em = −1/6. Es una pregunta abierta (no un
defecto, como pide el propietario): si son ligeros, formarían «hadrones» con carga fraccionaria.

**Yukawas.** Q u^c H_u (arriba), Q d^c H_d (abajo) y L e^c H_d (leptón) están permitidos **a
orden cúbico** (sin vevs: son términos renormalizables): por ejemplo Q de los estados sin torcer
con u^c y H_u de θ³. No calculamos los coeficientes, ni sabemos si los estados que acoplan son
justo los ligeros.

Confianza: **comprobado por código** (`test_r503_light_sm_spectrum_and_yukawas`) con las reglas
necesarias; los coeficientes no están calculados (la matriz genérica da una cota superior de las
masas).

## 5. R504: la evolución de los acoplamientos

**La fórmula.** En la escala de cuerdas M_cuerda = g · 5,27 · 10¹⁷ GeV (Kaplunovsky), un factor de
nivel k tiene α_a⁻¹ = k α_cuerda⁻¹. Aquí su(4) y su(2)_L tienen nivel 1 y su(2)_R nivel 3. La
hipercarga es Y = T3_R + (B − L)/2, y B − L = √(8/3) T₁₅ en su(4); por tanto

  α_Y⁻¹ = α_R⁻¹ + (2/3) α₄⁻¹ = (3 + 2/3) α_cuerda⁻¹ = (11/3) α_cuerda⁻¹: k_Y = 11/3.

(Con su(2)_R de nivel 1 saldría 1 + 2/3 = 5/3, el valor de SU(5).)

**Sin etapa intermedia** (R402, `ky_running.both(11/3)`): sin²θ_W(M_Z) = 0,137 (MSSM a un lazo) y
0,038 (solo Modelo Estándar); a dos lazos no hay solución; α_s(M_Z) es no perturbativo. Medido:
0,2312 y 0,118.

**Con etapa de Pati–Salam** (nuevo, un lazo, `run_ps`). Por encima de M_PS corren su(4),
su(2)_L, su(2)_R con el espectro ligero de R445 (b = −3C + Σ T: b₄ = 1, b_L = 11, b_R = 18 con
supersimetría). Debajo, el MSSM hasta 1 TeV y el Modelo Estándar hasta M_Z:

| M_PS (GeV) | sin²θ_W (SUSY) | sin²θ_W (sin SUSY) | α₃ |
|---|---|---|---|
| 4 · 10¹⁶ (el vacío R502) | 0,157 | 0,055 | no perturbativo |
| 10¹⁴ | 0,204 | 0,100 | no perturbativo |
| 10¹² | 0,241 | 0,135 | no perturbativo |
| 10⁸ | — | 0,205 | no perturbativo |
| 10⁶ | — | 0,240 | no perturbativo |

Un su(2)_R que corre deprisa baja α_R⁻¹ y con ello el k_Y efectivo, y así puede arreglar sin²θ_W.
Pero α_em(M_Z) obliga a un α_cuerda grande, y entonces α₃ (que empieza igual que α_cuerda y
crece al bajar) se hace no perturbativo. Con todo el espectro ligero de R503 por debajo de M_PS
(en vez del MSSM) tampoco sale (sin supersimetría da sin² = 0,213 pero α₃ fuerte; con
supersimetría no hay solución).

Lectura: **con estos niveles, los acoplamientos medidos no salen**. Es lo mismo que R402 ya
decía para k_Y ≥ 19/6. Faltan los umbrales de cuerdas (Δ_a), que pueden ser grandes en orbifolds
con planos N = 2.

Confianza: **comprobado por código** a un lazo (`test_r504_running`); sin umbrales.

## 6. R505: el punto su(7)₁

**El punto.** Un plano de det 64 de B6 (Γ_L = A1³ + A3³ + E8) con el átomo de B3:
g0 = su(7)₁ ⊕ su(2)₃ ⊕ sp(4)₃ ⊕ u(1)³ (dimensión 64, rango 12). De los 24 marcos, pasan el ajuste
de niveles 4 ((0, 0), (1, 0), (2, 0), (3, 0)); los dos calculados dan lo mismo.

**El espectro.** 136 + 32 + 122 + 120 = 410 quirales (sin torcer, θ, θ², θ³). Quiral. Anomalías
por Green–Schwarz con κ = 1/4: Tr Q_A = 1288, Tr Q_A³ = 103684 = 1288 · 322 / 4, h_A² = 322.
Contenido neto bajo la parte semisimple: **un 35, un 21 y un 7 de su(7)** (los 35, 21 y 7 son las
potencias antisimétricas Λ³, Λ², Λ¹ del 7). La anomalía de su(7) cuadra:
A(7) = 1, A(21) = 7 − 4 = 3, A(35) = (7 − 3)(7 − 6)/2 = 2, y con las orientaciones del espectro
3 = 1 + 2.

**Vacíos.** Solo hay 3 singletes de todo g0 y los tres tienen Q_A > 0: no pueden cancelar el
término FI (que necesita Q_A < 0). Así que cualquier vacío rompe su(7). La búsqueda (vértices del
cono, vevs en estados de peso) encuentra vacíos D-planos que dejan su(6) ⊕ su(2)₃ ⊕ sp(4)₃ ⊕ u(1)
(3 vevs) o **su(5)₁** ⊕ su(2)₃ ⊕ sp(4)₃ ⊕ u(1) (4 vevs), F-planos a todos los órdenes por la cota
lineal (grado 1 en los de su(5)).

**Pero son vectoriales.** Bajo su(5) ⊂ su(7) (7 = 5 + 1 + 1):
21 = Λ²(5 + 1 + 1) = 10 + 5 + 5 + 1, 7 = 5 + 1 + 1 y 35 = Λ³ = 10̄ + 10 + 10 + 5 (con 10̄ = Λ³5).
Con las orientaciones del espectro todo se cancela: **cero 10 netos y cero 5̄ netos**. Lo mismo
bajo su(6). Ningún vacío que deje un su(5) regular de su(7) tiene familias de SU(5).

Confianza: **comprobado por código** (`test_r505_su7_point`; lenta: el cálculo desde cero).

## 7. R506: ¿tres familias?

**La pregunta.** ¿Hay alguna forma de meter SU(3)_c × SU(2)_L × U(1)_Y en el grupo gauge de
estos dos puntos que dé 3 familias? Probamos todas las inclusiones «regulares»: su(3)_c generado
por dos raíces de g0 (un A2) dentro de un factor, su(2)_L una raíz que conmuta con él (o la
diagonal de dos raíces de factores distintos), e Y cualquier combinación del Cartan que conmute
con ambos y sea ortogonal al U(1) anómalo. Para cada inclusión buscamos la Y que da más familias
**con las cuentas con signo** (R501). La búsqueda es la de core-22 (exhaustiva en la elección de
una clase de carga por campo, refinada un nivel), con un tiempo límite por inclusión.

**Punto su(4)₁** (380 inclusiones con su(3) dentro de un factor, 4 s cada una):

| color | su(2)_L | máx. familias encontradas |
|---|---|---|
| su(4)₁ | raíz de un su(2) | **2** (2 de 16 inclusiones) |
| su(4)₁ | diagonal realizable | **2** (26 de 60) |
| su(4)₁ | diagonal no realizable | 2 (18 de 108) |
| su(4)₁ | raíz de sp(6) | 0 |
| sp(6)₁ | cualquiera | ≤ 1 |

**Ninguna da 3.** El máximo es 2, y ninguna de esas hipercargas ha sido comprobada en un vacío
D-plano (la de Pati–Salam, que sí sobrevive al vacío de R502, da 1). 100 de las 380 búsquedas
llegaron al tiempo límite: el «2» es lo mejor encontrado, no un máximo demostrado.

**Punto su(7)₁** (385 inclusiones con su(2)_L de una raíz, 1 s cada una). Si su(2)_L está en
sp(4)₃ o en su(2)₃, la cota superior (sin fijar Y) ya es 0. Si está dentro de su(7), la cota es 3
y la búsqueda encuentra 2. Todas estas inclusiones (su(3) y su(2) dentro de su(7)) son
equivalentes por el grupo de Weyl de su(7), y el espectro es invariante bajo él, así que basta
mirar una con más tiempo. Con 700 s (y un nivel de refinamiento) sigue saliendo **2**
(Q, u, d, L, e = 2, 2, 2, 2, 2), sin terminar la búsqueda. Además, en este punto cualquier vacío tiene que
romper su(7) (R505), y no hemos comprobado que la Y de 2 familias sobreviva.

**Lectura.** En el mejor caso, estos dos puntos dan 2 familias con una hipercarga sin vacío
comprobado, y 1 familia en un vacío completo (R502). Para 3 hace falta salir de aquí.

**Lo que no exploramos** (honestamente): 6A × Z6-II (la maquinaria de core-17/22 está escrita
para Z6-I), planos con mayorante > 12 o normas −6, líneas A2(−k) de B3 con otros planos, otros
marcos de la red, y desplazamientos discretos tipo línea de Wilson. Y vevs que no son estados de
peso (superposiciones), que podrían romper a subgrupos diagonales.

## 8. Qué es conocido y qué es nuestro

**Conocido (literatura):** Pati–Salam y su hipercarga (Pati y Salam, Phys. Rev. D 10 (1974) 275);
la ruptura con (4̄, 1, 2) + (4, 1, 2) en cuerdas de nivel 1 (Antoniadis, Leontaris y Rizos,
Phys. Lett. B245 (1990) 161); k_Y y la evolución desde la escala de cuerdas (Kaplunovsky,
arXiv:hep-th/9205070; Ibáñez, Lüst y Ross, Phys. Lett. B272 (1991) 251); el término FI
(Dine, Seiberg y Witten, Nucl. Phys. B289 (1987) 589). No releídos.

**Nuestro** (sin búsqueda en la literatura): todo lo demás de esta nota.

## Siguiente paso

1. Umbrales de cuerdas Δ_a en el punto su(4)₁ (planos N = 2): ¿pueden bajar α_cuerda lo
   suficiente para que α₃ sea perturbativo con k_Y = 11/3?
2. Rehacer R443 (punto B) con las cuentas con signo.
3. Extender la maquinaria a 6A × Z6-II y a planos fuera de las cotas del censo, buscando un
   su(4)₁ con su(2)_R también de nivel 1 o un índice de 3.

## Referencias

* J. C. Pati y A. Salam, Phys. Rev. D 10 (1974) 275 (no releído).
* I. Antoniadis, G. K. Leontaris y J. Rizos, Phys. Lett. B245 (1990) 161 (no releído).
* V. Kaplunovsky, arXiv:hep-th/9205070 (no releído).
* L. E. Ibáñez, D. Lüst y G. G. Ross, Phys. Lett. B272 (1991) 251 (no releído).
* M. Dine, N. Seiberg y E. Witten, Nucl. Phys. B289 (1987) 589 (no releído).
* [core-22.md](core-22.md), [core-20.md](core-20.md), [astra-line17.md](astra-line17.md) (R402).
