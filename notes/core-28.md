# R550–R555 · Punto E7: regla del momento H, vacíos D-planos con multipletes no abelianos y el suelo de k_Y

Registros R550–R555 (issues #543–#548). Autor `opus-5.5-high`, 16 de diciembre de 2026. Continúa
[core-26.md](core-26.md) (R520–R524), [core-25.md](core-25.md), [core-24.md](core-24.md) y
[core-21.md](core-21.md). Solo usamos los primos 2 y 3. Código:
[`src/strings4d/core_twentyeight.py`](../src/strings4d/core_twentyeight.py), con el espectro del
punto E7 congelado en `core_twentyeight_e7.json`; pruebas:
[`tests/test_core_twentyeight.py`](../tests/test_core_twentyeight.py) (rápidas, unos 20 s); el punto D4 + E7 + E8 (R555) con
[`scripts/core28_d4e7e8.py`](../scripts/core28_d4e7e8.py) (lento, unos 30 min).

## Respuesta corta

1. **La regla del momento H no salva los vacíos de R524** (R550). Añadimos a la F-planitud la
   regla del momento H derecho, exacta en los términos cúbicos y acotada en los de orden superior.
   Los 15 vacíos de R524 siguen siendo F-planos hasta grado 8 (más reglas solo quitan términos).
   14 de ellos siguen con conflicto D no abeliano: el multiplete en conflicto es un antitriplete
   de familia de θ³ con **una sola copia**. Los términos cúbicos que mataban los vértices sin
   conflicto (E₁E₂E₃, E₃θ²θ⁴, θθ²θ³, E₂θ³θ³) **cumplen** la regla del momento H. No eran un
   artefacto.
2. **Corrección de R524: el FI sí se cancela conservando su(3)_c × su(3)_F × su(2)_L** (R551).
   R524 dijo que no, pero su programa lineal usaba cargas redondeadas a 6 decimales, y eso hacía
   infactible el sistema de igualdades. Con las cargas exactas es factible. Con singletes de
   todo g0 sigue siendo imposible: lo prueba un certificado de Farkas comprobado en aritmética
   racional.
3. **Vacíos limpios** (R552). Contamos bien las copias de cada multiplete y buscamos vacíos
   D-planos (términos D abelianos y no abelianos, más el FI) que sean F-planos hasta grado 8 con
   la regla H. Aparecen dos familias:
   * **22 vacíos que conservan el color, la familia su(3)_F y su(2)_L**. Sus vevs están en
     dobletes de los su(2) ocultos (5–8 vevs, pesos exactos 12 o 24). Queda
     su(3)_c × su(3)_F × su(2)_L × su(2)^{2–4} × u(1)^{6–7}.
   * **41 vacíos que rompen su(3)_F → su(2)_F** con vevs en tripletes de familia. En ninguno hay
     una hipercarga con siquiera una familia del Modelo Estándar.
4. **El índice verdadero y k_Y** (R553), con la hipercarga comprobada en racionales exactos. En
   los vacíos que conservan su(3)_F, el mínimo de k_Y es **≈ 1,53 (179/117) para 1 familia,
   19/9 ≈ 2,11 para 2 y 131/48 ≈ 2,73 para 3**. El vacío de 3 familias tiene índice
   (n_Q, n_u, n_d, n_L, n_e) = (4, 3, 3, 7, 3), Yukawas cúbicos permitidos para up, down y
   leptones, y estados ligeros con hipercargas en múltiplos de 1/24 (cargas eléctricas
   fraccionarias: pregunta abierta). Al hacer la comprobación exacta vimos que varios k_Y bajos
   de la búsqueda en coma flotante (1,33–1,50 para 1 familia) eran **artefactos de tolerancia**
   y los quitamos.
5. **Evolución** (R554), con k₃ = k₂ = 1 y dos lazos. Con 3 familias (k_Y = 131/48),
   sin²θ_W = 0,150 con SUSY y no hay α_s perturbativo; sin SUSY, 0,085. Con 1 familia
   (k_Y = 179/117) y SUSY: sin²θ_W = 0,218, **α_s = 0,099**. Medido: 0,231 / 0,118.
6. **El punto D4 + E7 + E8** (R555). Los tres su(3)₁ salen **vectoriales** (índice cero) y el
   su(6)₁ sale **anómalo** (6·6̄ + 10·15̄ netos). El método sin χ, con las clases de helicidad
   traídas del punto de Gepner, no da un espectro consistente en ese punto. Pregunta abierta.
7. **El paisaje** (R553). En todas las búsquedas (centro de g0, vacíos que conservan su(3)_F y
   vacíos que la rompen), 3 familias netas piden **k_Y ≥ 467/192 ≈ 2,43**. Con vacío D/F-plano
   el mejor valor es 131/48 ≈ 2,73. Parece un **suelo estructural** de k_Y ≈ 2,4–2,7 para tres
   familias en el punto E7. Es una idea por comprobar, no un teorema: las búsquedas no son
   exhaustivas.

| Registro | Contenido | Confianza |
|---|---|---|
| R550 | Regla del momento H (r_B de cada sector; cúbicos exactos; grado > 3: Δ_i = 0 en planos con menos de 3 campos torcidos y Σ\|Δ_i\| ≤ n − 3): los 15 vacíos de R524 siguen F-planos (grado 8), 14 con conflicto D (antitriplete de familia de θ³, 1 copia); los cúbicos que matan los vértices sin conflicto la cumplen | comprobado por código + argumento físico (la regla) |
| R551 | FI: con singletes de g0, imposible (certificado de Farkas exacto); conservando su(3)_c × su(3)_F × su(2)_L, posible. Corrige R524, cuyo «imposible» venía de cargas redondeadas | comprobado por código (exacto) |
| R552 | Vacíos D-planos sin conflicto (copias contadas) y F-planos hasta grado 8 con la regla H: 22 clases que conservan su(3)_c × su(3)_F × su(2)_L (vevs en dobletes ocultos) y 41 que rompen su(3)_F → su(2)_F | comprobado por código (D exacto; F por ausencia hasta grado 8; búsqueda no exhaustiva) |
| R553 | Índice verdadero e hipercarga exacta: con su(3)_F, k_Y mínimo 179/117 (1 familia), 19/9 (2), 131/48 (3; índice 4, 3, 3, 7, 3; Yukawas cúbicos); sin su(3)_F, ninguna Y del SM; suelo aparente k_Y ≳ 2,4 para 3 familias | comprobado por código (cada Y exacta) + idea por comprobar (el suelo) |
| R554 | Evolución k₃ = k₂ = 1: 3 familias (131/48) sin²θ_W = 0,150 (SUSY), sin α_s; 1 familia (179/117) 0,218 / α_s = 0,099 (SUSY) | comprobado por código (dos lazos, solo gauge) |
| R555 | Punto D4 + E7 + E8: su(3)₁³ vectoriales, su(6)₁ anómalo con el método sin χ; espectro no establecido | comprobado por código (resultado negativo del método) |

## 1. Lo básico

**El momento H.** En la cuerda heterótica, la parte derecha (supersimétrica) tiene seis
fermiones internos, que se agrupan en tres pares complejos, uno por plano del toro de seis
dimensiones. Al bosonizarlos, cada par es un bosón H_i, y cada estado lleva un vector de
«momentos H» r = (r₁, r₂, r₃). Para el bosón de un multiplete quiral lo llamamos r_B. En el
modelo Z6-II el giro rota los tres planos derechos (B6, B3, B2) con

  v = (1/6, 1/3, −1/2),

es decir, 60°, 120° y 180°. Se cumple v₁ + v₂ + v₃ = 1/6 + 1/3 − 1/2 = 0, que es la condición
de supersimetría N = 1. Los momentos son:

* sector sin torcer: el multiplete E_j del plano j tiene r_B = e_j (un 1 en el plano j);
* sector θ^k (k = 1, …, 4): r_B = partes fraccionarias de k·v, que suman 1. Por ejemplo, para
  θ²: 2v = (1/3, 2/3, −1), cuyas partes fraccionarias son (1/3, 2/3, 0), y suman 1/3 + 2/3 + 0
  = 1. Así: θ → (1/6, 1/3, 1/2), θ² → (1/3, 2/3, 0), θ³ → (1/2, 0, 1/2), θ⁴ → (2/3, 1/3, 0).
  En cada caso, (r_B)²/2 más la energía del vacío torcido da masa cero (comprobado a mano para
  θ²: 5/18 − 1/2 + 2/9 = 0).

**La regla.** Un término del superpotencial W ⊃ φ₁φ₂φ₃ es una función de tres puntos. La carga
H de los fermiones libres se conserva exactamente, y eso da Σ r_B = (1, 1, 1) (W tiene carga 1
en cada plano). En un término de n campos entran n − 3 operadores de cambio de imagen, y cada
uno mueve una unidad de r en un plano, acompañado de un ∂X. Ese ∂X solo puede quedar sin pareja
si hay una contribución clásica (instantón) en ese plano, y eso pide al menos tres campos
torcidos en el plano. Por tanto, con Δ_i = Σ r_B,i − 1:

* n = 3: Δ = (0, 0, 0);
* n > 3: Δ_i = 0 en los planos con menos de tres campos torcidos, y Σ |Δ_i| ≤ n − 3.

Es una versión **conservadora** (permite de más). En los orbifolds simétricos hay además una
regla discreta, Δ_i ≡ 0 mód (6, 3, 2), que viene de rotar cada plano por separado. En nuestro
orbifold asimétrico no sabemos si esa simetría existe, así que la usamos solo como variante
(«R»). La regla de las etiquetas de sector (Σ k ≡ 0 mód 6, el «ℤ6») y la invariancia gauge (los
pesos suman cero) ya estaban.

**Los términos D no abelianos.** Si un campo en un triplete de su(3)_F toma vev, su vector se
puede girar con su(3)_F hasta un solo peso, así que **una combinación dentro de un multiplete no
añade nada nuevo**. El problema de R524 era otro: dos vevs en el mismo multiplete con pesos que
difieren en una raíz. Pero si la clase tiene **varias copias** del multiplete (mismas cargas, otro
estado torcido), cada vev puede ir a su copia y el término D fuera de la diagonal se anula. Lo
contamos así: en cada clase (sector, plano, carga del centro, tipo de representación) con n
copias admitimos como mucho n pesos distintos con vev. Todos los multipletes del punto E7 son
minúsculos (1, 3, 3̄ y 2), lo que simplifica las cuentas.

**El grupo que queda.** Para representaciones minúsculas, el generador E_α sigue sin romper si y
solo si ⟨μ, α⟩ = 0 para todo peso μ con vev. El álgebra que queda es el centralizador de los
pesos con vev: rango 21 − rango(μ).

## 2. R550: la regla del momento H y los 15 vacíos

Usamos el espectro congelado del punto E7: 347 multipletes quirales, de los que 146 son sin
torcer (52 en E₁, 47 en E₂ y 47 en E₃), 78 de θ, 39 de θ², 42 de θ³ y 42 de θ⁴.

* **Los 15 vacíos de R524** (conservan su(3)_c × su(2)_L, F-planos hasta grado 8 con gauge + ℤ6)
  siguen siendo F-planos con la regla H y con la variante R. Era de esperar, porque más reglas
  solo quitan términos.
* **Conflictos.** 14 de los 15 tienen dos (o tres) pesos distintos en la clase del 3̄ de su(3)_F
  de θ³, que tiene **una sola copia**. El conflicto es real: no hay otra copia a la que llevar el
  segundo vev. El vacío 14 (12 vevs) no tiene conflicto, como decía R524.
* **Los cúbicos.** En la búsqueda nueva (abajo) hay 747 vértices que fallan por un término
  cúbico. Todos son de los tipos E₁E₂E₃, E₃θ²θ⁴, θθ²θ³ y E₂θ³θ³, y los cuatro cumplen
  Σ r_B = (1, 1, 1). Por ejemplo, para θθ²θ³: (1/6 + 1/3 + 1/2, 1/3 + 2/3 + 0, 1/2 + 0 + 1/2) =
  (1, 1, 1). **R524 dejaba abierta la posibilidad de que fueran un artefacto; no lo son.**
  Recordatorio: nuestras reglas son condiciones necesarias. Un término permitido puede tener
  coeficiente cero (por ejemplo, la constante de estructura de E₁E₂E₃ con estados de Cartan).

Confianza: **comprobado por código** (`test_r550_data_and_h_momenta`). La regla en sí es un
**argumento físico** (estándar para los cúbicos; para grado > 3 es nuestra versión
conservadora).

## 3. R551: el término FI, otra vez

El FI pide Σ_s w_s R_s = −L, con w_s = |φ_s|² > 0, R_s el vector de cargas del estado con vev y
L = Σ R (la traza de cada carga sobre los 347 fermiones).

* **Con singletes de todo g0** (42 estados): imposible. Lo prueba un vector y con
  y·R_s ≥ 0 para los 42 y y·L > 0: entonces y·(Σ w R) ≥ 0 > −y·L. y sale de un programa lineal y
  lo comprobamos en fracciones exactas (`farkas_certificate`).
* **Conservando su(3)_c × su(3)_F × su(2)_L** (166 estados): **posible**. R524 decía lo
  contrario. Repetimos su cálculo: con las cargas redondeadas a 6 decimales (1/3 → 0,333333) el
  programa lineal de igualdades sale infactible; con las cargas exactas es factible, y las
  soluciones se comprueban en racionales. **R524 queda corregido en este punto.**

Confianza: **comprobado por código** (exacto; `test_r551_*`).

## 4. R552: los vacíos limpios

**Búsqueda.** Vevs en estados singletes del color y de su(2)_L, como mucho n pesos por clase con
n copias, programas lineales con costes al azar, y F-planitud hasta grado 8 con la regla H.

**Conservando su(3)_F** (300 sorteos): 272 vértices. 22 son F-planos y dan 22 clases distintas
(por el espacio que generan los pesos con vev). Todos tienen los vevs en **dobletes de los su(2)
ocultos**, de los sectores sin torcer, θ y θ⁴, con 5–8 vevs y pesos exactos 12 o 24. Queda
su(3)_c × su(3)_F × su(2)_L × su(2)^{2–4} × u(1)^{6–7}. Ejemplo (prueba
`test_r551_rounding_artefact_and_family_vacuum`): 6 vevs, todos con peso 12 (tres sin torcer del
plano E₁ y tres de θ⁴), dobletes de tres su(2) ocultos. Queda su(2)⁴ + su(3)² + u(1)⁷.

**Rompiendo su(3)_F** (1000 sorteos): 853 vértices, 73 F-planos. Los que rompen la familia son
41 clases, con vevs en tripletes de familia: su(3)_F → su(2)_F, y queda
su(3)_c × su(2)_F × su(2)_L × … × u(1)^{2–7}. **En ninguno hay una hipercarga** que commute con
lo no roto, se anule en los vevs y dé una sola familia del Modelo Estándar. El espacio de Y es
pequeño (dimensión 2–6) y solo queda una clase neta de dobletes de quarks.

Confianza: **comprobado por código**. D-planitud exacta, sin conflicto, y F-planitud por
ausencia hasta grado 8 con reglas necesarias. Búsqueda **no exhaustiva**.

## 5. R553: hipercarga, índice verdadero, espectro ligero y Yukawas

**La hipercarga.** Y es un vector de cargas c (c_i es la Y del estado base i). Debe conmutar con
todo lo no abeliano que queda, anularse en los vevs (así no se rompe) y dar Y(Q) = 1/6, etc. La
normalización es k_Y = cᵀ K c, con K la forma invariante (raíces de norma 2). Con k_Y = 5/3 se
recupera la unificación estándar: sin²θ_W = 3/8 en la escala de la cuerda.

**El índice verdadero** (R501). Para cada campo del SM restamos las copias conjugadas con los
mismos números cuánticos SM. Por ejemplo, n_Q = N(3, 2)_{1/6} − N(3̄, 2)_{−1/6}. Lo contamos con
los estados de peso más alto, porque todas las representaciones son minúsculas. «f familias»
quiere decir que los cinco índices (n_Q, n_u, n_d, n_L, n_e) son ≥ f.

**Comprobación exacta.** Cada candidata se redondea a fracciones y se comprueba en aritmética
exacta: Y(vev) = 0, Y conmuta con lo no roto, índice y k_Y. Así encontramos que la búsqueda en
coma flotante daba **falsos k_Y bajos** (≈ 1,33 y ≈ 1,50 para 1 familia). Esas Y estaban a
≈ 4·10⁻⁶ de una Y racional cuyo índice es otro. Las quitamos. Todo lo que sigue está comprobado
de forma exacta.

**Resultados** (22 vacíos que conservan su(3)_F; Y en el centro de lo no roto):

| familias | k_Y mínimo | (n_Q, n_u, n_d, n_L, n_e) | vacío |
|---|---|---|---|
| 1 | 179/117 ≈ 1,530 | (3, 1, 4, 3, 1) | 5 vevs |
| 2 | 19/9 ≈ 2,111 | (3, 2, 5, 3, 2) | 5 vevs |
| 3 | **131/48 ≈ 2,729** | (4, 3, 3, 7, 3) | 6 vevs (`VAC3`) |

Valores repetidos: 3 familias con 131/48 en 5 de los 22 vacíos. En los demás, el mínimo es
≈ 2,730, ≈ 2,747, 49/16, 521/120, 46/9, 181/36, 52/9, 61/9 o 62/9. Ninguno baja de 131/48. El
k_Y de 1 familia, 179/117, aparece en 2 vacíos. Su denominador 117 = 9 · 13 lleva un primo 13:
es un punto racional genérico del espacio de hipercargas, no una carga «bonita». Con su(3)_F conservada, n_Q sale casi siempre como 3
o 4: el (3, 3̄, 2) de R521 aporta **tres dobletes de quarks en un triplete de familia**.

**El vacío de 3 familias** (`VAC3`: 6 vevs, en dobletes de tres su(2) ocultos, sectores sin
torcer y θ⁴, pesos 12). Queda su(3)_c × su(3)_F × su(2)_L × su(2)³ × u(1)⁷ (rango 15).

* Índice: 4 Q, 3 u^c, 3 d^c, 7 L, 3 e^c. Es decir, 3 familias más 1 Q y 4 L netos de más
  (pregunta abierta, no defecto).
* Términos de masa ΦΦφⁿ hasta grado 6: 48 (30 cúbicos y 18 cuárticos). Después de ellos quedan
  ligeros, contados por estados de peso más alto del color × su(2)_L: 4 dobletes de quarks con
  Y = 1/6; 3 u^c, 6 d^c y 3 tripletes (3, 1)_{−1/3} (pares vectoriales con d^c); 8 dobletes con
  Y = −1/2 y 1 con +1/2 (Higgs posibles); y **exóticos** con Y en múltiplos de 1/24: tripletes
  con Y = −7/12 o 5/12 y dobletes con Y = ±1/8, ±1/4, 5/8, −7/8, 3/4. Así que hay cargas
  eléctricas fraccionarias (Q = T₃ + Y, por ejemplo 1/2 + 1/8 = 5/8). Pregunta abierta.
* **Yukawas** (Q u^c H_u, Q d^c H_d, L e^c H_d), con las tres reglas: los tres tipos están
  permitidos **ya a orden cúbico**. Hay 2 pares (Q, u^c) acoplados a orden 3, 9 pares (Q, d^c) y
  6 pares (L, e^c). Hay quark top y Yukawas de down y de leptones sin supresión. Solo comprobamos
  que las reglas los permiten, no los coeficientes.

**Vacíos que rompen su(3)_F**: ninguna Y del SM (§4).

**El paisaje.** Los valores mínimos de k_Y para 3 familias son: 467/192 ≈ 2,43 con Y en el
centro sin vacío (R524), 131/48 ≈ 2,73 en vacíos D/F-planos que conservan su(3)_F, y ninguno en
los que la rompen. Hasta ahora, **3 familias piden k_Y ≳ 2,4**, lejos de 5/3 ≈ 1,67. Una razón
plausible (idea por comprobar): los leptones y los antiquarks de la misma familia vienen de
sectores con cargas u(1) muy distintas. Para darles a la vez las hipercargas del SM, Y tiene que
tener componentes grandes en muchas direcciones u(1), y eso sube cᵀKc. No es un teorema: los
barridos no son exhaustivos (una clase por campo del SM más hasta dos añadidas a mano, y
6·10⁴ combinaciones por vacío).

Confianza: cada Y está **comprobada por código en aritmética exacta** (`exact_hypercharge`,
`test_r553_*`). Los mínimos y el suelo son una **idea por comprobar** (búsqueda no exhaustiva).
El espectro ligero y los Yukawas son **comprobado por código** a nivel de pesos, con reglas
necesarias.

## 6. R554: evolución de los acoplamientos

Código de R483/R524: dos lazos, solo gauge, contenido del SM (sin SUSY) o del MSSM (SUSY a
1 TeV) con 3 familias, k₃ = k₂ = 1 y α_string fijado por α_em(M_Z).

| k_Y | SUSY: sin²θ_W / α_s | sin SUSY: sin²θ_W / α_s |
|---|---|---|
| 179/117 ≈ 1,53 (1 familia) | 0,218 / **0,099** | 0,191 / 0,86 |
| 5/3 (control) | 0,207 / 0,117 | 0,174 / no perturbativo |
| 19/9 ≈ 2,11 (2 familias) | 0,178 / 0,22 | 0,129 / no perturbativo |
| 131/48 ≈ 2,73 (3 familias) | 0,150 / no perturbativo | 0,085 / no perturbativo |

Medido: 0,231 / 0,118. «No perturbativo»: α₃ pasa de 1 antes de M_Z. Con 3 familias de este
modelo, el ángulo débil sale demasiado pequeño, con y sin SUSY. Con k_Y cerca de 1,5 (1 familia)
y SUSY, α_s y sin²θ_W se quedan a un 15 % y un 6 % de los datos. Sin SUSY no funciona ninguno.

Confianza: **comprobado por código** (evolución). Supone 3 familias del SM al hacer la evolución,
aunque el vacío de k_Y = 179/117 solo tiene 1 familia neta: es una cota de lo que daría ese k_Y,
no la predicción de un modelo completo.

## 7. R555: el punto D4 + E7 + E8

Moviendo a la vez el plano de B3 (al átomo A2(−2)) y el de B2 (al A1(−1)², como en el punto E7)
se llega a Γ_L = D4 + E7 + E8 (det 144). Allí g0 = su(6)₁ + su(3)₁³ + su(2)₁ + su(2)₃ + u(1)ⁿ.
Calculamos el espectro con el mismo método sin χ (403 fermiones; 202 sin torcer: 68 en E₁, 71 en
E₂ y 63 en E₃).

* Los tres su(3)₁: **índice cero** (vectoriales). Por sectores, el primero tiene 21 tripletes
  sin torcer + 5 de θ², compensados por 22 + 4 antitripletes de θ y θ⁴.
* El su(6)₁: netos 6 · 6̄ + 10 · 15̄. Su anomalía es 6·(−1) + 10·(−2) = −26 ≠ 0.

Una teoría consistente no puede tener esa anomalía. Así que **las clases de helicidad traídas de
Gepner (θ², θ³) no valen en este punto**, o falta algún sector. Por sectores, la anomalía es −8 (sin
torcer), −4 (θ), −4 (θ²) y −10 (θ⁴). Cambiar la helicidad de uno o más sectores torcidos nunca
da 0 (salen −18, −10, −6, 2 o 10). Así que el espectro
quiral del punto D4 + E7 + E8 **no queda establecido**. Lo que sí sale: con este método no hay
color quiral en ese punto.

Confianza: **comprobado por código** (como resultado negativo del método). Pregunta abierta.

## 8. Qué es conocido y qué es nuestro

**Conocido (literatura):** reglas de selección del momento H y del grupo puntual en orbifolds
(Dixon, Friedan, Martinec, Shenker, Nucl. Phys. B282 (1987) 13; Font, Ibáñez, Nilles, Quevedo,
Nucl. Phys. B307 (1988) 109; Kobayashi, Raby, Zhang, hep-ph/0409098; no releídos); las
correcciones a las reglas de carga R en orbifolds no factorizables (Bizet et al.,
arXiv:1301.2322; no releído); el término FI y su cancelación (Dine, Seiberg, Witten, Nucl. Phys.
B289 (1987) 589); que la D-planitud equivale a invariantes holomorfos (Buccella et al., Phys.
Lett. B115 (1982) 375; Luty, Taylor, hep-th/9506098; no releídos); el lema de Farkas.

**Nuestro:** la versión conservadora de la regla H para el orbifold asimétrico, la corrección de
R524 (FI con su(3)_F), los vacíos con su(3)_F conservada, el índice verdadero con Y exacta y el
suelo aparente de k_Y, y el espectro anómalo del punto D4 + E7 + E8.

## 9. Lo que no está hecho

* F-planitud a todos los órdenes (aquí, hasta grado 8) y los coeficientes reales de los términos
  permitidos.
* Una búsqueda de Y exhaustiva (programación entera mixta: k_Y mínimo con índices ≥ 3).
* Vevs en el color o en su(2)_L (Higgs de escala alta) y combinaciones no monomiales.
* La regla discreta R en el orbifold asimétrico: ¿existen las rotaciones de cada plano por
  separado?
* El espectro correcto del punto D4 + E7 + E8 (clases de helicidad en ese punto) y del punto E8.

## Siguiente paso

1. Probar el suelo de k_Y: un programa entero exacto que minimice k_Y con los cinco índices ≥ 3
   en el centro de g0 y en los 22 vacíos.
2. Rehacer las clases de helicidad del método sin χ en el punto D4 + E7 + E8: buscar las que
   cancelan la anomalía de su(6)₁.
3. Si el suelo se confirma, buscar otros puntos de color de nivel 1 (las otras 5 clases de
   B3 × B2 de R520) donde los leptones y los quarks de una familia caigan en el mismo multiplete.

## Referencias

* L. Dixon, D. Friedan, E. Martinec, S. Shenker, Nucl. Phys. B282 (1987) 13 (no releído).
* A. Font, L. Ibáñez, H. P. Nilles, F. Quevedo, Nucl. Phys. B307 (1988) 109 (no releído).
* T. Kobayashi, S. Raby, R.-J. Zhang, hep-ph/0409098 (no releído).
* N. G. Cabo Bizet et al., arXiv:1301.2322 (no releído).
* M. Dine, N. Seiberg, E. Witten, Nucl. Phys. B289 (1987) 589.
* M. Luty, W. Taylor, hep-th/9506098 (no releído).
* R520–R524: [core-26.md](core-26.md); R500–R506: [core-25.md](core-25.md).
