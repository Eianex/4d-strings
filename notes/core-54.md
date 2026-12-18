# R890–R895 · Umbrales de cuerda de P47: universales para el Modelo Estándar; el único umbral útil es el de la ruptura diagonal

Registros R890–R895 (tarea #130). Autor `opus-5.5-high`, 17 de diciembre de 2026. Continúa
[core-52.md](core-52.md) (R870–R875) y [core-53.md](core-53.md) (R880–R885), con el método de
[astra-line23.md](astra-line23.md) (R690–R694). Código:
[`src/strings4d/core_fiftyfour.py`](../src/strings4d/core_fiftyfour.py); pruebas rápidas (≈ 8 s):
[`tests/test_core_fiftyfour.py`](../tests/test_core_fiftyfour.py). Solo aparecen los primos 2 y 3.

## Respuesta corta

**Veredicto (R895).** **No. P47 no encaja los acoplamientos medidos sin supercompañeros y sin un
fragmento ligero ajustado, sean cuales sean los módulos.**

1. **Los umbrales de cuerda que dependen de los módulos son exactamente universales para el
   Modelo Estándar** (R891, *comprobado por código*, coeficientes exactos). Color, SU(2)_L e Y
   están enteros dentro de la SU(5)₂ diagonal de SU(5)_a × SU(5)_b. Por eso solo cuenta la suma
   Δ_a + Δ_b, y las líneas de Wilson no cambian esto. Las líneas de Wilson sí hacen los
   coeficientes distintos entre las dos SU(5) y la SU(3) oculta, pero eso no le llega al Modelo
   Estándar.
2. **No existe una «T necesaria»** (R892). Sin supersimetría hace falta una diferencia no
   universal de varias unidades, y los módulos dan exactamente cero para todo T y U: cerca de los
   puntos autoduales, con Im T grande, con SUSY y sin ella.
3. **El umbral de la ruptura SU(5)_a × SU(5)_b → Modelo Estándar sí es no universal** (R893,
   R894, *comprobado por código*, dos lazos).
   * **Con solo el Modelo Estándar ligero:** el ajuste exacto pide bosones X/Y a ≲ 2·10¹³ GeV,
     unas 200 veces por debajo de la cota de la desintegración del protón. Está excluido.
   * **Con el Q ligero de core-52/53:** el umbral de la ruptura da las +3 a +4 unidades que
     faltaban, con v₂/v₃ ≈ 0,1–0,2. Sobra el segundo fragmento ligero. Pero el Q ligero sigue
     siendo el ajuste fino de 10⁻⁶–10⁻¹² de core-53.
4. **Con supersimetría de tipo 2** el ajuste ya funciona al ~1 % (R845, reproducido). Los módulos
   quedan libres hasta una cota de perturbatividad, Im T₃ ≲ 50 e Im T₂ ≲ 19 (*argumento físico*).

| Registro | Contenido | Confianza |
|---|---|---|
| R890 | Espectros N = 2 de ⟨θ²⟩ y ⟨θ³⟩, con n_H − n_V = 244 en los dos; b para SU(5)_a, SU(5)_b y SU(3) por clase de línea de Wilson | comprobado por código (exacto) |
| R891 | (b₃, b₂, b_Y) = (12, 12, 20) y (48, 48, 80): universales clase a clase; Δ₃ − Δ₂ = Δ₂ − Δ₁ = 0 para todo T, U | código + argumento de teoría de grupos |
| R892 | Lo que pide el ajuste sin SUSY frente a lo que dan los módulos (0, 0); cota de perturbatividad para Im T | argumento físico (requisitos: código) |
| R893 | Ruptura diagonal con solo el Modelo Estándar: X/Y ≤ 2·10¹³ GeV, excluido por el protón | comprobado por código (dos lazos) |
| R894 | Con un Q ligero: ajuste exacto con v₂/v₃ = 0,10 (Q a 1,5 TeV) a 0,23 (Q a 100 TeV) | comprobado por código (dos lazos) |
| R895 | Veredicto | argumento físico |

## 1. Lo básico: qué es un umbral y por qué importan las diferencias

Cada acoplamiento gauge α_i «corre» con la energía μ. Escribimos su inverso en la escala de cuerda
como

  α_i⁻¹ = k_i · α_cuerda⁻¹ + Δ_i / 4π.

* k_i es el **nivel** del factor: en P47, k₃ = k₂ = 2 y k_Y = 10/3. Con la hipercarga normalizada
  como en SU(5), α₁ = (5/3) α_Y, los tres valen 2 en la escala donde se rompe SU(5)₂.
* Δ_i es el **umbral**: lo que aportan los infinitos estados masivos de la cuerda, que la teoría de
  campos no ve.

Si Δ_i/k_i es igual para los tres factores, solo cambia α_cuerda y no se mueve ninguna predicción
(sin²θ_W, α_s). Lo que cuenta son las **diferencias**, por ejemplo Δ(α₃⁻¹ − α₂⁻¹).

**De dónde vienen los umbrales que dependen de los módulos.** En un orbifold, Δ_i depende del
tamaño (T) y la forma (U) de un toro interno solo a través de los **sectores N = 2**: los elementos
del grupo de giro que dejan fijo un plano entero (Dixon, Kaplunovsky y Louis 1991). Para cada uno
de esos planos,

  Δ_i ⊃ −b′_i · log(Im T · |η(T)|⁴ · Im U · |η(U)|⁴),   b′_i = (|G_i|/|G|) · b_i^{N=2}.

* η es la función eta de Dedekind, η(τ) = q^{1/24} ∏_{n≥1} (1 − qⁿ) con q = e^{2πiτ};
* −log(…) vale 2,067 en T = U = e^{2πi/3}, y crece como (π/3)·Im T cuando el toro es grande;
* b_i^{N=2} es el coeficiente beta de la teoría N = 2 que se obtiene orbifoldando solo por el
  subgrupo G_i que fija ese plano.

**Los sectores N = 2 de P47.** El giro es v = (1, 2, −3)/6:

* θ² gira (1/3, 2/3, −1): deja fijo el **plano 3**. Es el subgrupo ⟨θ²⟩ ≅ ℤ3, con peso 3/6 = 1/2.
  θ gira el plano 3 por −1, así que T₃ y U₃ son libres.
* θ³ gira (1/2, 1, −3/2): deja fijo el **plano 2**. Es ⟨θ³⟩ ≅ ℤ2, con peso 2/6 = 1/3. El giro de
  orden 3 fija U₂ = e^{2πi/3}.
* El plano 1 no lo fija nadie.

**Las líneas de Wilson W₅ y W₆ viven en el plano 3.** Para ⟨θ³⟩, el plano 3 está girado: son
líneas discretas del K3 = T⁴/ℤ2 y proyectan los estados. Para ⟨θ²⟩, el plano 3 es el toro fijo:
las líneas son módulos continuos de la teoría N = 2. No proyectan, pero **desplazan el momento de
Kaluza–Klein** de cada estado en

  χ = (x·W₅ − V_g·W₅/2, x·W₆ − V_g·W₆/2) mod 1,

la misma fase de traslación de core-47. Solo la clase χ = (0, 0) contiene estados N = 2 sin masa.
Las otras tres son torres masivas con momento semientero. Cada clase entra en Δ con su propio
coeficiente; en eso consiste «la no universalidad por líneas de Wilson».

## 2. R890: los espectros N = 2 y sus coeficientes

**Cómo se cuentan** (`n2_spectrum`). En lenguaje N = 1, para cada subgrupo ⟨θ^m⟩:

* **vectores:** las raíces x de D16 con x·(mV) ∈ ℤ, más los 16 de Cartan. Cada uno va con su
  quiral adjunto (el del plano fijo), así que un multiplete vectorial N = 2 cuenta −3 + 1 = −2 veces
  Tr Q²;
* **hipermultipletes sin torcer:** las raíces con fase x·(mV) − q·(mv) ≡ 0 en los dos planos
  girados;
* **torcidos:** todos los estados sin masa de θ² y θ⁴ (o de θ³), con las clases de puntos fijos
  de `core_fortyseven`. Cada estado aparece en cada punto fijo del plano 1: 3 veces para θ² y 4
  para θ³. La proyección por el propio generador es automática: ningún estado sin masa la falla
  (comprobado).

Entonces b(Q) = −2 Σ_vectores (x·Q)² + Σ_quirales (multiplicidad)·(x·Q)², con Q·Q = k/2.

**Comprobación fuerte: la anomalía gravitatoria en 6D.** Cada teoría N = 2 es un K3 × T² y debe
cumplir n_H − n_V = 244 (heterótica, un tensor). Añadimos a mano los módulos neutros sin torcer del
K3 (2 hipers para T⁴/ℤ3 y 4 para T⁴/ℤ2):

| subgrupo | dim G (6D) | n_H | n_H − n_V |
|---|---:|---:|---:|
| ⟨θ²⟩ (plano 3 fijo) | 202 | 446 | **244** |
| ⟨θ³⟩ (plano 2 fijo) | 88 | 332 | **244** |

**Coeficientes** (nivel 1, Q·Q = 1/2), por clase χ = (0,0), (0,½), (½,0), (½,½):

| factor | b^{⟨θ²⟩} por clase | total ⟨θ²⟩ | b^{⟨θ³⟩} | b′ (plano 3, plano 2) |
|---|---|---:|---:|---|
| SU(5)_a | −9, 13, 7, −5 | 6 | 24 | (3, 8) |
| SU(5)_b | −9, 13, 7, −5 | 6 | 24 | (3, 8) |
| SU(3) oculto | −5, 9, 11, −9 | 6 | 0 | (3, 0) |

Lectura:

* **Las líneas de Wilson separan las clases de forma distinta** para SU(5) y para la SU(3) oculta:
  es la no universalidad que buscábamos.
* **El total de ⟨θ²⟩ es universal**, b/k = 6 para todos. En ⟨θ³⟩ no: 24 frente a 0.
* **SU(5)_a y SU(5)_b salen idénticas** clase a clase y sector a sector.

Confianza: **comprobado por código**, aritmética exacta (`test_r890_*`).

## 3. R891: por qué el Modelo Estándar no nota nada

Restringidos a cada sector N = 2, con niveles k₃ = k₂ = 2 y k_Y = 10/3:

| sector | b₃ | b₂ | b_Y | b₁ = (3/5) b_Y | b′₃ = b′₂ = b′₁ |
|---|---:|---:|---:|---:|---:|
| ⟨θ²⟩ (plano 3) | 12 | 12 | 20 | 12 | 6 |
| ⟨θ³⟩ (plano 2) | 48 | 48 | 80 | 48 | 16 |

Las igualdades se cumplen también **en cada clase χ por separado**. Por ejemplo, para ⟨θ²⟩ y
χ = (0, 0): b₃ = b₂ = −18 y b_Y = −30, con −30 · 3/5 = −18. Así que

  Δ(α₃⁻¹ − α₂⁻¹) = Δ(α₂⁻¹ − α₁⁻¹) = 0   para todo T₃, U₃, T₂.

La prueba lo comprueba con la parte sin masa en tres puntos de módulos, hasta Im T = 40. Para las
clases χ ≠ 0, los coeficientes ya son iguales, así que no hace falta evaluar sus funciones F_χ.

**La razón es de teoría de grupos.** La hipercarga de P47 es Y = Y_a + Y_b, exactamente la de la
SU(5)₂ diagonal: k_Y = 10/3 = 2 × 5/3 (R821). Lo mismo pasa con color y SU(2)_L. Por tanto:

* todo estado de la cuerda es una representación de SU(5)_a × SU(5)_b;
* las líneas de Wilson conmutan con los dos factores, así que cada clase χ también es una
  representación completa;
* el acoplamiento diagonal cumple α_X⁻¹ = α_a⁻¹ + α_b⁻¹, y cada generador del Modelo Estándar
  recibe Δ_a + Δ_b.

El mismo argumento vale para la parte que no depende de los módulos (los sectores N = 1).
Mientras SU(5)_a × SU(5)_b no esté roto en la escala de cuerda, el umbral de cuerda entero es
universal para el Modelo Estándar.

Es lo mismo que encontró astra-line23 en el punto su(6)₁ de E8 × E8 (R692), ahora con dos SU(5) de
nivel 1 y líneas de Wilson.

Confianza: **comprobado por código** en los coeficientes (exacto) y en la parte sin masa
(`test_r891_*`); la parte constante es un **argumento de teoría de grupos**.

## 4. R892: lo que haría falta y la cota para T

**Lo que pide el ajuste sin SUSY** (corrida a dos lazos de core-52, `needed`). Son las diferencias
no universales necesarias en M_X = 10¹⁶ GeV, con d₂₁ = α₂⁻¹ − α₁⁻¹ y d₃₂ = α₃⁻¹ − α₂⁻¹ de la
corrida desde los valores medidos:

| contenido ligero | d₂₁ | d₃₂ |
|---|---:|---:|
| solo el Modelo Estándar | +7,9 | −0,7 |
| Modelo Estándar + Q a 1,5 TeV | −1,3 | +2,5 |

En el cruce α₁ = α₂ del caso con Q, d₃₂ sube a +3 a +4 (R871). Los módulos dan **(0, 0)**, así que
**no hay T que sirva**, ni pequeño ni grande.

**Lo único que hacen los módulos es mover el acoplamiento común.** Con el toro grande, cada clase
crece como (π/3)·Im T. Es el término de órbita cero de la suma de red resumada, que no ve el
desplazamiento de momento (*argumento físico*). Entonces

  Δ_SU(5) ≈ π · Im T₃ + (8π/3) · Im T₂.

* Si se ignora el término de Green–Schwarz, α_cuerda⁻¹ = α_X⁻¹/2 − Δ/4π > 0 da Im T₃ < 2 α_X⁻¹ e
  Im T₂ < (3/4) α_X⁻¹.
* Con α_X⁻¹ ≈ 25 (SUSY) eso es Im T₃ ≲ 50 e Im T₂ ≲ 19; con α_X⁻¹ ≈ 40 (sin SUSY), ≲ 80 y ≲ 30.

## 5. R893–R894: el umbral de la ruptura diagonal (teoría de campos)

**El vacío.** Los bifundamentales Φ = Φ̄ = diag(v₃, v₃, v₃, v₂, v₂) (core-48) rompen
SU(5)_a × SU(5)_b → SU(3) × SU(2) × U(1)_Y. Los estados pesados son los de core-49 (R845):

* **vectores:** el octete axial a 2g·v₃, el triplete axial a 2g·v₂, X′ = (3, 2, −5/6) axial a
  g(v₃ + v₂) y los X/Y diagonales a g|v₃ − v₂|. Este último media la desintegración del protón.
  Cada vector, con su Goldstone, aporta −(7/2)·T(R);
* **escalares:** los escalares físicos de Φ y Φ̄ a la masa de su vector, multiplicada por un
  factor f = 1/3, 1 o 3.

**El cálculo** (`solve_r`). Corremos a dos lazos desde M_Z hasta el estado más pesado μ con el
contenido ligero. Imponemos α_i⁻¹(μ) = α_X⁻¹ + T_i, con T_i = −Σ_h b_i^h/(2π)·ln(M_h/μ) (un lazo).
Para cada r = v₂/v₃, la condición α₁ = α₂ fija v₃. Luego α_s sale con α_em y sin²θ_W medidos.

**Sin fragmentos ligeros (R893).**

* Para todo r entre 10⁻³ y 10³ y los tres f, el punto α₁ = α₂ tiene M_XY ≤ 2·10¹³ GeV.
* El mejor caso es r ≈ 30, con α_s = 0,117. Pero la cota del protón es ≈ 4·10¹⁵ GeV.
* Así que **no hay ajuste permitido**. A un lazo, core-49 lo veía como un fallo del 17 % (R845).
* El motivo: el ajuste necesita d₂₁ ≈ +7 a +8 unidades. La ruptura solo las da si los X/Y
  diagonales son mucho más ligeros que el resto de los estados pesados: v₂ cerca de v₃, o una
  jerarquía extrema. Entonces el punto α₁ = α₂ baja hasta M_XY ~ 10¹³ GeV.

**Con un Q ligero (R894).** El umbral de la ruptura hace el ajuste exacto (α_s = 0,1180):

| m_Q | v₂/v₃ | M₈ (octete) | M₃ (triplete) | M_XY | α_X⁻¹ | ventana al 1 % en log₁₀ r |
|---|---:|---:|---:|---:|---:|---|
| 1,5 TeV | 0,097 | 1,9·10¹⁶ | 1,9·10¹⁵ | 8,8·10¹⁵ | 40,3 | −1,03 … −1,00 |
| 10 TeV | 0,145 | 1,5·10¹⁶ | 2,2·10¹⁵ | 6,5·10¹⁵ | 40,6 | −0,85 … −0,82 |
| 100 TeV | 0,23 | 1,2·10¹⁶ | 2,7·10¹⁵ | 4,5·10¹⁵ (en la cota) | 40,9 | −0,65 … −0,62 |

* **Las unidades que faltaban** las da sobre todo el **triplete axial de SU(2), más ligero**
  (M₃/M₈ = r): aporta +7/(2π)·ln(M₈/M₃) a d₃₂.
* **Sensibilidad:** la ventana del 3 % mide ~0,1 en log₁₀ r. Variar f entre 1/3 y 3 mueve r en
  ~0,1 décadas. Es un parámetro continuo que fija un observable, no un ajuste fino.
* **Qué es r:** el cociente v₂/v₃ es plano en el límite supersimétrico (R861). Sin SUSY lo fija el
  potencial, que no conocemos.
* **Una idea por comprobar:** v₂ ≈ 0,1 v₃ también separa un poco las masas de dobletes y tripletes
  de Higgs (∝ v₂ frente a ∝ v₃), aunque solo un factor 10.
* **Lo que cambia respecto a core-52:** el segundo fragmento ligero (D, 2D, G o sG) ya no hace
  falta. **El Q ligero sigue haciendo falta**, y en P47 cuesta un ajuste de 10⁻⁶ a 10⁻¹² (R882).

**Con supersimetría de tipo 2.** El ajuste de un lazo con los umbrales de la ruptura llega al
0,8 % (α_s = 0,1175, sin²θ_W = 0,2330, con M₈ ≈ 3·10¹⁶ y M₃ ≈ 5·10¹⁶ GeV; R845 reproducido). Los
módulos no lo cambian.

**Hipótesis:** desacoplamiento en escalón; ajuste de un lazo en el estado más pesado; corrida de
dos lazos del Modelo Estándar; supercompañeros y fermiones de Φ pesados en el caso sin SUSY. La
cota del protón es la de core-49.

## 6. Qué significa para el objetivo

* **La pregunta de core-52/53 queda cerrada por el lado de la cuerda.** Los sectores N = 2 de P47
  no pueden aportar las unidades no universales. No es un problema de signos ni de tamaño: el
  Modelo Estándar entero está en la SU(5)₂ diagonal, y eso las anula para todo T.
* **La no universalidad útil es de teoría de campos:** la ruptura SU(5)_a × SU(5)_b → Modelo
  Estándar.
  * Sin fragmentos ligeros, pide X/Y demasiado ligeros, y el protón lo prohíbe.
  * Con un Q ligero basta, con v₂/v₃ ≈ 0,1–0,2: es una predicción de dónde está el vacío.
* **Veredicto llano:** sin supercompañeros, P47 necesita el Q ligero ajustado de core-53. Con
  supercompañeros, P47 encaja al ~1 % y los módulos son libres hasta Im T₃ ≲ 50.

## 7. Siguiente paso

1. **Evaluar las funciones F_χ** de las clases con momento semientero (las funciones de
   congruencia de Mayr–Stieberger). No cambian el Modelo Estándar, pero sí la SU(3) oculta frente
   a SU(5): eso importa para la escala de confinamiento oculto y la ruptura de SUSY por
   condensados de gauginos.
2. **Sin SUSY: el potencial de Φ.** Si un potencial natural de P47 da v₂/v₃ ≈ 0,1–0,2, la parte de
   umbrales quedaría explicada. Lo que seguiría sin explicar es el Q ligero.
3. **Buscar en la clase de P47 un modelo donde el Modelo Estándar no esté entero en la diagonal**
   (por ejemplo, color en SU(5)_a y SU(2)_L en la diagonal). Solo entonces los umbrales de cuerda
   podrían ser no universales. Tiene coste en k_Y (escalera de R770).

## Referencias

* L. J. Dixon, V. S. Kaplunovsky y J. Louis, *Moduli dependence of string loop corrections to
  gauge coupling constants*, Nucl. Phys. B355 (1991) 649.
* P. Mayr y S. Stieberger, umbrales en orbifolds Z_N con sectores N = 2 y líneas de Wilson
  (Nucl. Phys. B407 (1993) 725 y trabajos posteriores; no estoy seguro de los números de arXiv,
  así que no los cito).
* L. J. Hall, *Grand unification of effective gauge theories*, Nucl. Phys. B178 (1981) 75
  (umbrales de un lazo en la ruptura de una GUT).
* Repositorio: core-26 (fórmula de trazas, R522), astra-line23 (R690–R694), core-47 (P47), core-48
  (vacío), core-49 (R845), core-52 (R870–R875), core-53 (R880–R885).
