# R400–R405 · Todos los puntos SU(3)³ sin protección: la regla del plano 2, una y rígida que sólo depende de b′, y la hipercarga que no baja de 17/3

Registros R400 a R405. Siguen la línea de Astra (#130) mientras Astra está desconectada
(dirección del propietario, 15 de diciembre de 2026). Autor `opus-5.5-high`, 16 de diciembre de
2026. Continúa [astra-line16.md](astra-line16.md) (R350–R356) y
[astra-line15.md](astra-line15.md) (R325–R331). Para la evolución sin supersimetría, ver
[nosusy-unif.md](nosusy-unif.md) (R370–R374). Issues: #484 (R400), #485 (R401), #486 (R402), #487 (R403), #488 (R404), #489 (R405); revisión de dot en #483.

Código:

* `scripts/astra_line17_scan.py`: el barrido por etapas, de la más barata a la más cara
  (plano 2 → recuento de familias → plano 3); un b′ por plano unas diez veces más rápido; las
  tablas por clase;
* `scripts/astra_line17_hyper.py`: la constante rígida del plano 3 (y), la búsqueda de
  hipercarga, los umbrales completos y la evolución de los pares con y > 0; el resumen de datos;
* `src/strings4d/ky_running.py`: la evolución de arriba abajo para **cualquier** k_Y, con el
  MSSM o sólo con el Modelo Estándar, a uno y dos lazos (generaliza R201).

Tests: `tests/test_astra_line17.py` (rápidos, ~1 min). Datos: `tests/data/astra_line17.json`.

## Resumen en una línea

* **R400 (numérico):** barrido completo de los **17 550** puntos SU(3)³ sin protección (R354
  había mirado 86), de lo más barato a lo más caro. Hay **1728 pares de tres familias** con el
  plano 3 sin proteger y con el plano 2 sin empujar en contra. Un b′ por plano diez veces más
  rápido, con el mismo resultado.
* **R401 (numérico, exhaustivo):** **la regla del plano 2.** b′₃ − b′₂ sólo depende de la
  paridad de la copia 0 y de cómo rompe g³ las copias 2 y 3. Vale 0 sólo con la copia 0 impar y
  las copias 2 y 3 rotas igual (las dos SO(10) × U(1) o las dos E6). En todos los demás casos
  es negativo (−8, −16, −24, −32), nunca positivo.
* **R402 (numérico):** evolución de arriba abajo para **cualquier k_Y**, con el MSSM o sólo
  con el Modelo Estándar, a uno y dos lazos. Reproduce R353 y R371.
* **R403 (numérico + argumento físico):** **por qué el plano 2 iguala color y débil en el par
  de R356.** No es una simetría de red (búsqueda exhaustiva: no existe). El plano 2 tiene la
  forma universal de Kiritsis–Kounnas–Petropoulos–Rizos, Δ_a = 2,067·b′_a + U, así que b′
  iguales dan integrandos iguales. Y los b′ se igualan por un balance: los hipermultipletes
  (20, 2) sin torcer dan 16/3 al débil, y los estados torcidos dan 16/3 al color.
* **R404 (numérico):** **la y rígida sólo depende de b′.** Vale **+1,2078** si el plano 3 da
  +6 y **+0,3839** si da +1, en las 96 clases calculadas de los tres desplazamientos. Así,
  **1098 de los 1728 pares tienen y > 0**.
* **R405 (numérico, muestra):** **pero la hipercarga no baja de 3.** En una muestra aleatoria
  de 64 pares con y > 0 hay hipercarga en 16, siempre con k_Y = 19/6, 11/3 o 17/3. Una de las
  copias 2 o 3 aporta siempre 8/3, así que k_Y ≥ 3. **Ningún k_Y = 5/3, ninguno cerca de
  1,26.** Con las constantes rígidas, α_s no es perturbativo, con el MSSM y sin él.

## Las ideas, desde lo básico

**Qué se busca.** Las tres fuerzas (hipercarga Y, débil SU(2), fuerte SU(3)) tienen
acoplamientos α_Y, α₂, α₃ que cambian con la energía. En la escala de cuerda se escriben

  α_a⁻¹ = k_a α_cuerda⁻¹ + Δ_a/4π

* k_a es el nivel: 1 para SU(2) y SU(3), y k_Y para la hipercarga (k_Y = 5/3 en la GUT «de
  libro»).
* Δ_a es el **umbral de cuerda**: el efecto de las infinitas partículas pesadas de la cuerda.

Lo que importa son dos diferencias:

  x = (Δ₂ − Δ_Y)/4π y y = (Δ₃ − Δ₂)/4π.

Con el contenido del MSSM y k_Y = 5/3, los valores medidos (sin²θ_W = 0,2312, α_s = 0,118)
piden x = +3,24 e y = +1,73 a un lazo (R248). Sólo con el Modelo Estándar (sin superpartículas,
R370–R374) basta k_Y ≈ 1,26 con x ≈ 0, y entonces y = 0,60 (un lazo) o 1,37 (dos lazos).

**Por qué y > 0 era difícil.** En todos los modelos anteriores con k_Y = 5/3, el plano 2 (el
plano interno que deja fijo el elemento g³ de orden 2 del orbifold) empuja y hacia valores
negativos (R331, R352–R353). R356 encontró el primer par de tres familias con y > 0, en un punto
SU(3)³ con la copia 0 desplazada donde la simetría de trinificación no protege el plano 3. Allí
la hipercarga sólo salía con k_Y = 17/3.

**El encargo de esta sesión.** Recorrer **todos** los puntos de esa clase (no una muestra), de
lo más barato a lo más caro. En cada par de tres familias: calcular y con las constantes de
verdad, hacer la búsqueda de hipercarga en los que tienen y > 0 y buscar k_Y = 5/3 (o cerca de
1,26, el valor que pide el Modelo Estándar sin supersimetría).

## R400 · El barrido completo, por etapas (numérico)

Los puntos: en los tres desplazamientos SU(3)³ de la copia 1 (s₁ = 000100, 000103, 300100), los
puntos (s₀, s₂, s₃) con ajuste de niveles donde el criterio de R350 falla para algún par
(SU(3), SU(2)) de la copia 1. Son **5850 por desplazamiento, 17 550 en total**. R354 había
recorrido 86.

**Dos observaciones hacen barato el barrido.**

1. **El plano 2 sólo ve 3V, y el plano 3 sólo ve 2V.** Los sectores del plano 2 son (1, g³),
   (g³, 1) y (g³, g³). Sólo dependen del desplazamiento multiplicado por 3, es decir, de las
   coordenadas a del desplazamiento módulo 2. Del mismo modo, el plano 3 depende de a módulo 3.
   Por tanto el b′ del plano 2 (y toda su constante rígida) es una función de la **clase**
   (s₁, a mod 2), y el del plano 3 de (s₁, a mod 3).
   * Clases del plano 2: **3375**.
   * Clases del plano 3: 13 014 (1296 con pares de tres familias).
2. **Un b′ unas diez veces más rápido.** En `string_thresholds.plane_betas`, el 80 % del tiempo
   se iba en recalcular unas etiquetas del lado derecho que no dependen del punto, y en
   reducciones LLL que sólo dependen del modelo. Con las dos cosas guardadas, un plano cuesta
   ~1 s en vez de ~10 s, con **el mismo resultado hasta 4·10⁻¹⁵** (`test_fast_plane_betas`).

Un detalle que costó un error (corregido antes de usar los datos): la tabla de una clase hay que
indexarla por la **posición dentro de la copia 1**. Puntos de la misma clase pueden tener un
número distinto de factores de la copia 0, y entonces el índice global de los factores de la
copia 1 cambia.

**Las etapas.**

| etapa | qué calcula | cuántos | resultado |
|---|---|---|---|
| plano 2 | b′ del plano 2 por clase | 3375 clases | la regla de R401 |
| recuento | familias netas (3, 2) de los pares sin protección | 2916 puntos «abiertos» | 1728 pares de tres familias en 1296 puntos |
| plano 3 | b′ del plano 3 por clase | 1296 clases | b′₃ − b′₂ ∈ {+6, +1, −1, −6} |
| y rígida | integral del plano 3 | 96 clases | R404 |
| hipercarga | búsqueda de R327 | 64 de los 1098 pares con y > 0 | R405 |

Los 1728 pares se reparten igual entre los tres desplazamientos (576 cada uno). Por su
b′₃ − b′₂ en el plano 3: +6 en 450, +1 en 648, −1 en 216 y −6 en 414.

## R401 · La regla del plano 2 (numérico, exhaustivo)

En las 3375 clases, la diferencia del plano 2 entre el color y el débil, b′₃ − b′₂, de **todos**
los pares sin protección depende sólo de dos cosas:

* si la copia 0 está desplazada de forma **par o impar** (s₀ módulo 2 nulo o no);
* el **tipo** del grupo que g³ deja en las copias 2 y 3. Para una copia E6 hay tres
  posibilidades:
  * A = SU(6) × SU(2);
  * D = SO(10) × U(1);
  * E = E6 entero (g³ no rompe nada en esa copia).

| copia 0 | tipos de las copias 2 y 3 | b′₃ − b′₂ (plano 2) | pares (por desplazamiento) |
|---|---|---|---|
| par | A y D | −8 | 864 |
| par | A y E | −24 | 96 |
| impar | A y A | −16 | 378 |
| impar | D y E | −32 | 228 |
| impar | **D y D** | **0** | 666 |
| impar | **E y E** | **0** | 18 |

Los tres desplazamientos dan **la misma tabla, con los mismos números** (`test_plane2_rule`).
Nunca sale positivo. Por tanto el plano 2 deja pasar el signo bueno de y sólo si la copia 0 es
impar y las copias 2 y 3 se rompen igual (las dos D o las dos E). Eso deja **2916 de los 17 550
puntos**.

## R402 · La evolución para cualquier k_Y, con y sin supersimetría (numérico)

`strings4d.ky_running.prediction(k_Y, M_S, Δ, dos_lazos)` hace la evolución de arriba abajo:

* en M_cuerda = g·5,27·10¹⁷ GeV, α_Y⁻¹ = k_Y (α_cuerda⁻¹ + Δ_Y/4π) y
  α₂,₃⁻¹ = α_cuerda⁻¹ + Δ₂,₃/4π;
* por encima de M_S corre el MSSM y por debajo el Modelo Estándar. Con M_S por encima de
  M_cuerda, todo es Modelo Estándar;
* α_cuerda se fija con α_em(M_Z), y el Yukawa del top con su valor medido, como en R201.

Comprobaciones (`test_running_generalises_r201`):

* con k_Y = 5/3 y los umbrales de R353 reproduce R353 a dos lazos (sin²θ_W = 0,21736,
  α_s = 0,3699) y `ky_prediction` a un lazo;
* sólo con el Modelo Estándar y k_Y = 1,2555 (R371) da sin²θ_W = 0,2312 y α_s = 0,142.

Si α₃ llega a un polo de Landau antes de M_Z, α_s se da como «no perturbativo».

## R403 · Por qué el plano 2 iguala el color y el débil en el par de R356 (numérico + argumento físico)

El encargo era «buscar la simetría». **No hay simetría de red.** Y no hace falta: la igualdad
sale de dos hechos más simples.

**1. No es una isometría (exhaustivo).** El color está en el SU(6) y el débil en el SU(2) del
grupo SU(6) × SU(2) que g³ deja en la copia 1. Se buscó una isometría (1, σ₁, σ₂, σ₃, 1) de la
red del plano 2 que conserve la fase y lleve el color al débil, entre las 103 680 isometrías de
E6 de cada copia (el método de R350). No existe ni un σ₁ candidato. La razón: una isometría que
conserva la fase conserva el grupo SU(6) × SU(2), y no puede mandar un factor al otro.

**2. La forma universal del plano 2 (numérico, 5 puntos).** En los cinco puntos donde se ha
calculado la integral rígida del plano 2, para todos los grupos a (Y, débil, color) a la vez:

  Δ_a(plano 2) = X·b′_a + U,  X = 2,06704 (el toro en T = U = e^{2πi/3}, R352).

Aquí U es igual para todos los grupos de un mismo punto (puede cambiar de un punto a otro).
Ejemplos:

* en el candidato k_Y = 5/3, (4, 12, 4) → (6,059, 22,595, 6,059) con U = −2,209;
* en P2, U = −2,209;
* en el par de R356, U = −2,075 para Y y −2,078 para el color, iguales dentro del
  truncamiento.

Ésta es la forma que Kiritsis, Kounnas, Petropoulos y Rizos demostraron para los sectores N = 2
de los modelos heteróticos (hep-th/9608034): la parte que distingue unos grupos de otros es
b′_a por una función común. **Consecuencia: si dos grupos tienen el mismo b′ en el plano 2,
tienen el mismo integrando a todos los niveles de masa.** Basta con explicar la igualdad de b′.

**3. El balance de b′ (numérico, exacto).** El b′ del plano 2 se separa en dos partes
(`plane_betas_k(..., split=True)`):

* **la parte sin torcer** es siempre (color, débil) = (0, 16/3). Viene de la rotura
  78 = (35, 1) + (1, 3) + (20, 2) de E6 → SU(6) × SU(2) en la copia 1: vectores en los dos
  adjuntos e hipermultipletes (20, 2). En N = 2, b ∝ 2(Σ T(hiper) − T(adjunto)), con T el
  índice de Dynkin (T = 1/2 para el fundamental de SU(N)). Para el SU(6) del color,
  2 × T(20) = 2 × 3 = 6 = T(35): se cancela. Para el SU(2), 20 × T(2) = 10 frente a T(3) = 2,
  así que 2(10 − 2) = 16, y el factor 1/3 del orbifold da 16/3. Sólo depende de s₁;
* **la parte torcida** (los estados de los sectores de g³) depende del resto del punto.

| copia 0, tipos 2–3 | torcida (color, débil) | total b′₃ − b′₂ |
|---|---|---|
| impar, D D (el par de R356) | (16/3, 0) | **0** |
| impar, E E | (16, 32/3) | **0** |
| impar, A A | (0, 32/3) | −16 |
| impar, D E | (0, 80/3) | −32 |
| par, A D | (4, 20/3) | −8 |
| par, A E | (4, 68/3) | −24 |

En el punto de R356, los estados torcidos con masa nula tienen normas (1/2, 5/6, 1/3, 1/3) en
las copias (0, 1, 2, 3). Son singletes del débil y tienen carga de color. Su contribución
(16/3) compensa exactamente la de los (20, 2) sin torcer. Ese estado sólo existe si la copia 0
aporta norma 1/2, es decir, si s₀ es impar módulo 2.

**Estado.** El punto 1 es una búsqueda exhaustiva. El punto 2 está comprobado en cinco puntos
(es el teorema de KKPR para los sectores N = 2, aplicado aquí). El punto 3 es exacto en las 3375
clases. Por qué el balance sale exactamente 0 en D D y E E (y no en A A ni D E) no está
demostrado. La idea es que las anomalías de la teoría 6D del orbifold ⟨g³⟩ fijan b′ por factor
(como en la factorización de Green–Schwarz): **idea por comprobar**.

## R404 · La y rígida sólo depende de los b′ (numérico)

Para cada par de tres familias con b′₃ − b′₂ = 0 en el plano 2 y > 0 en el plano 3 se calculó la
integral rígida del plano 3 (truncamiento p_L²/2, |p_R|²/2 ≤ 2, convención de Kaplunovsky).
Resultado: **en todas las clases calculadas, las dos constantes (débil, color) son las mismas
hasta la quinta cifra**, y sólo dependen de b′₃ − b′₂ en el plano 3:

| b′₃ − b′₂ (plano 3) | Δ (débil, color), plano 3 | y = (Δ₃ − Δ₂)/4π | clases calculadas |
|---|---|---|---|
| +6 | (2,54348, 17,72156) | **+1,2078** | 42 |
| +1 | (12,61727, 17,44098) | **+0,3839** | 54 |

(El plano 2 no contribuye: b′₃ − b′₂ = 0 y la forma de R403.) El valor +1,2078 es el de R356.
Así, de los 1728 pares de tres familias sin protección:

* 450 pares tienen y = +1,2078 y 648 tienen y = +0,3839: **1098 pares con y > 0**;
* los otros 630 (plano 3 con −1 o −6) tienen b′ del signo malo; su constante no se calculó.

Para comparar, y debería ser +1,73 con k_Y = 5/3 y el MSSM a un lazo (+2,31 a dos lazos). Sólo
con el Modelo Estándar debería ser 0,60–1,07 a un lazo y 1,30–1,84 a dos lazos, para k_Y entre
1 y 17/3 (casi no depende de k_Y). **El valor rígido +1,21 está dentro de lo que pide el
Modelo Estándar sin supersimetría**, y no lejos de lo que pide el MSSM.

## R405 · La hipercarga de los pares con y > 0 (numérico, muestra acotada)

> **Corrección (R471, [astra-line18.md](astra-line18.md)):** el suelo k_Y ≥ 3 de esta sección era un
> efecto del límite de nudos. La búsqueda exacta con poda encuentra k_Y = 7/3 en un par con y = +1,21.

La búsqueda es la de R327:

* SU(3)_c × SU(2)_w y todos los demás factores sin romper;
* después, cada uno de los otros factores roto por turno;
* Y ortogonal a la U(1) anómala, y cargas del Modelo Estándar en los estados observados.

Se aplicó a una **muestra aleatoria** (semilla 20261216) de los pares de tres familias con y > 0,
con un límite de 5000 nudos por búsqueda. Para cada solución determinada se calcularon las
constantes rígidas de los dos planos para (Y/√k_Y, débil, color), x e y, el k_min de R330, el
reparto de k_Y por copias y la evolución (R402).

Resultado de la muestra (64 pares: 29 con y = +1,21 y 35 con y = +0,38):

| hipercargas encontradas | pares |
|---|---|
| ninguna | 48 |
| sólo k_Y = 17/3 | 3 (todos con y = +1,21) |
| k_Y = 19/6, 11/3 y 17/3 | 13 (todos con y = +0,38) |

En 36 de los 64 pares alguna de las búsquedas llegó al límite de nudos. Las 42 soluciones
distintas (una por par y por valor de k_Y) tienen sus constantes y su evolución calculadas
(`test_copy_split_floor`).

**El reparto por copias.** k_Y = Σ_c 2|y_c|², sumando sobre las copias c = 0, 1, 2, 3 (la forma
es diagonal por copias). En todas las soluciones:

* copia 0: 0;
* copia 1: 1/3 (como en todos los modelos de la línea, R330);
* una de las copias 2 o 3, la del factor SU(5) que se rompe: **8/3, siempre**;
* la otra: 1/6, 2/3 u 8/3.

Por eso sólo salen k_Y = 1/3 + 8/3 + 1/6 = **19/6**, 1/3 + 8/3 + 2/3 = 11/3 y
1/3 + 8/3 + 8/3 = 17/3. **En esta clase k_Y no baja de 3**, muy lejos de 5/3 y de 1,26. Además,
k_min de R330 coincide con k_Y en todas: no hay una hipercarga más barata con la misma
identificación de partículas. Esto es una observación sobre las soluciones encontradas (búsqueda
con como mucho un factor roto), no una demostración.

**Los mejores (k_Y = 19/6, y = +0,38).** Constantes rígidas (convención de Kaplunovsky):

| | plano 2 | plano 3 |
|---|---|---|
| b′ (Y, débil, color) | (1,544, 16/3, 16/3) | (3,474, 5, 6) |

Total: **x = 0,76, y = 0,38**. Lo necesario para k_Y = 19/6:

| evolución | x necesario | y necesario |
|---|---|---|
| MSSM, un lazo | 13,9 | 1,93 |
| MSSM, dos lazos | 13,2 | 2,52 |
| sólo Modelo Estándar, un lazo | 29,1 | 0,89 |
| sólo Modelo Estándar, dos lazos | 28,9 | 1,66 |

Predicción con las constantes rígidas:

* MSSM, un lazo: sin²θ_W = 0,154;
* sólo Modelo Estándar, un lazo: sin²θ_W = 0,064;
* en los dos casos α₃ llega a un polo de Landau antes de M_Z (α_s no perturbativo), y a dos
  lazos tampoco hay solución perturbativa.

Ya sin umbrales, k_Y = 19/6 da sin²θ_W = 0,149 y α_s no perturbativo: **la normalización de la
hipercarga basta para descartarlo**. Los estados de carga eléctrica fraccionaria aparecen en
40 de 220 estados quirales con k_Y = 19/6 y en ninguno con 11/3 y 17/3 (pregunta abierta, no
defecto).

**Ningún par con y > 0 tiene k_Y = 5/3 ni k_Y cerca de 1,26.**

## Qué significa para el objetivo

* **Objetivo 1 (barrido completo): hecho**, salvo la hipercarga, que es una muestra.
  * Se recorrieron los 17 550 puntos sin protección.
  * La regla exacta del plano 2 (R401) reduce los candidatos a y > 0 a 2916 puntos, y en ellos
    hay 1728 pares de tres familias.
  * La y rígida sólo toma cuatro valores (R404). Es positiva, +1,21 o +0,38, en los pares con
    b′₃ − b′₂ > 0 en el plano 3, que son la mayoría.
  * **El signo de R331 deja de ser un problema en esta clase: hay cientos de pares de tres
    familias con y > 0.**
* **Objetivo 2 (hipercarga): negativo en la muestra.** Las hipercargas que existen tienen
  k_Y ∈ {19/6, 11/3, 17/3}. Siempre hay una copia que aporta 8/3, así que k_Y ≥ 3. Ningún
  k_Y = 5/3, ninguno cerca de 1,26.
* **Objetivo 3 (evolución con constantes reales): hecho**, con código nuevo válido para
  cualquier k_Y, con el MSSM y sin supersimetría (R402). Con k_Y ≥ 19/6 nada unifica: α_s no es
  perturbativo.
* **Objetivo 4 (por qué el plano 2 iguala color y débil): resuelto, y no es una simetría.**
  * El plano 2 tiene la forma universal de KKPR, Δ_a = X·b′_a + U, así que b′ iguales dan
    integrandos iguales.
  * La igualdad de b′ es un balance entre la parte sin torcer (los (20, 2), que dan 16/3 al
    débil) y los estados torcidos (que dan 16/3 al color). Ese balance sólo cuadra si la copia 0
    es impar y las copias 2 y 3 son las dos D o las dos E.
* **La tensión se ha movido.** En la clase protegida (R326–R331) había k_Y = 5/3 pero y < 0.
  En la clase no protegida hay y > 0 pero k_Y ≥ 3. **Ningún punto de la construcción tiene las
  dos cosas** (en lo calculado: R326–R331 y la muestra de aquí). La idea, **por comprobar**:
  las condiciones que dan una hipercarga barata son incompatibles con las que dejan el plano 3
  sin proteger.
* Lo que sí es nuevo y útil: **y = +1,21 está justo en el rango que pide la evolución sólo con
  el Modelo Estándar a dos lazos (1,30–1,84), para cualquier k_Y**. Si apareciera un k_Y ≈ 1,26
  con x ≈ 0 en una clase con este plano 3, el color cuadraría casi solo.
* La consistencia (anomalías, invariancia modular, quiralidad) no se toca. Las cargas
  fraccionarias y los exóticos son preguntas abiertas, no defectos.

## Siguiente paso

1. **Romper dos factores a la vez** en la búsqueda de hipercarga (no se hizo; R327 tampoco). El
   8/3 viene de romper el SU(5) de una copia. Romper el SU(5) de las dos copias, o mezclar con
   la copia 0, podría repartir la carga de otra forma. Es lo único que queda dentro de esta
   clase.
2. **Demostrar el suelo k_Y ≥ 3** (la copia con el SU(5) roto aporta siempre 8/3): un argumento
   con los pesos de los estados observados en esa copia.
3. **Explicar la regla del plano 2 con anomalías en 6D**: los b′ del orbifold ⟨g³⟩ son los
   coeficientes de Green–Schwarz de la teoría en seis dimensiones. Comprobar si la factorización
   fija el balance D D / E E.
4. **Demostrar la universalidad del plano 3** (los dos valores de R404) con el mismo argumento
   de formas modulares que el plano 2.
5. Terminar la muestra de hipercarga (quedan unos 1030 pares; unos 30 s cada uno sin
   carga en la máquina).

## Límites

* Todo vale dentro de la estructura de DKL de los sectores N = 2, como en R255–R256 y R352.
* La regla del plano 2 es exhaustiva en las 3375 clases. El recuento de familias cubre los 2916
  puntos con b′₃ − b′₂ = 0 en el plano 2. **Los otros 14 634 se descartaron con un corte, no con
  una demostración**: con el plano 2 a −8 o peor, y > 0 pediría que el plano 3 diera
  Δ₃ − Δ₂ > 16,54. El mayor valor visto en cualquier clase es 15,18 (b′ +6). Pero el cociente
  (Δ₃ − Δ₂)/b′ del plano 3 no está acotado por 2,53: con b′ +1 vale 4,82 (R404). `dot` lo
  comprobó de forma independiente (#483: 4,78 en otra clase; y = −0,108 y −2,806 en dos puntos
  descartados). Certificar el corte requiere acotar el plano 3 en las clases descartadas.
* La y rígida se calculó en 96 clases. El resto se asigna por su b′ (todas las
  clases calculadas coinciden hasta 10⁻⁵).
* La búsqueda de hipercarga es la de R327 (todos los demás factores sin romper, o uno roto),
  con un límite de 5000 nudos (R327 usaba 20 000). Romper dos o más factores no se intentó.
* La parte masiva de los sectores N = 1 no está calculada (como en R353).
* Sólo primos 2 y 3.

## Referencias

* L. Dixon, V. Kaplunovsky, J. Louis, Nucl. Phys. B355 (1991) 649 (umbrales en orbifolds).
* V. Kaplunovsky, arXiv:hep-th/9205070 (escala de cuerda y umbrales).
* E. Kiritsis, C. Kounnas, P. M. Petropoulos, J. Rizos, Nucl. Phys. B483 (1997) 141,
  arXiv:hep-th/9608034 (universalidad de los umbrales N = 2: Δ_a = b′_a·F + k_a·G).
* M. B. Green, J. H. Schwarz, P. C. West, Nucl. Phys. B254 (1985) 327 (anomalías en 6D y
  factorización).
* A. de Rújula, H. Georgi, S. Glashow, «Trinification of all elementary particle forces», en
  *Fifth Workshop on Grand Unification* (World Scientific, 1984).
