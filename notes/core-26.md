# R520–R524 · Color de nivel 1 en la forma equilibrada: el su(3)_B es la diagonal de dos su(3)₁, umbrales de cuerda y evolución

Registros R520–R524. Autor `opus-5.5-high`, 16 de diciembre de 2026. Continúa
[core-24.md](core-24.md) (R480–R483), [core-22.md](core-22.md) (R440–R445) y
[core-21.md](core-21.md) (R430–R434). Solo usamos los primos 2 y 3. Código:
[`src/strings4d/core_twentysix.py`](../src/strings4d/core_twentysix.py); pruebas:
[`tests/test_core_twentysix.py`](../tests/test_core_twentysix.py) (4 rápidas, unos 40 s; 1 lenta
con `STRINGS4D_SLOW=1`, unos 6 min).

## Respuesta corta

1. **Sí hay color de nivel 1** (R520). Recorrimos puntos racionales del espacio de móduli de la
   forma equilibrada 1⁷2⁻⁵3⁻⁵6⁷: el plano derecho de un bloque cada vez (B6, B3, B2) y luego B3 y
   B2 a la vez (3775 puntos). En 6 de las 10 clases de B3 × B2 (2311 de 3775 puntos) aparece un
   su(3) de **nivel 1**. El caso más limpio es el **punto E7**: el plano de B2 pasa del A2(−1)
   del punto de Gepner a A1(−1) ⊕ A1(−1) (el «toro cuadrado»). Allí Γ_L = E6² + E7 y
   g0 = su(2)₁⁷ ⊕ **su(3)₁ ⊕ su(3)₁** ⊕ u(1)¹⁰. Los planos de B6 (121, mayorante ≤ 8) no dan
   ninguno.
2. **Qué es el su(3)_B** (R521, exacto en el índice). En el punto E7 calculamos el espectro
   quiral sin χ (método de core-21). Cada su(3)₁ está libre de anomalías por separado. El contenido
   quiral neto bajo su(3)_c × su(3)_F × su(2)_L (los dos su(3)₁ y el único su(2) con quarks) es

   (3, 3̄, 2) + (3̄, 3, 1) + (1, 3̄, 2) + 5·(1, 3, 1) + (3, 1, 2) + 5·(3̄, 1, 1).

   Bajo la diagonal «conjugada» x ↦ (x, x*) esto da exactamente 6 + 7·3̄, el índice de su(3)_B
   (R431). Así que **el su(3)_B de nivel 2 es la diagonal de dos su(3) de nivel 1**, y el punto
   de Gepner es el punto donde esa simetría se rompe a la diagonal. Leído con un su(3)₁ como
   color y el otro como **simetría de familia**: tres dobletes de quarks en un triplete de
   familia, tres antiquarks en otro, tres dobletes leptónicos en otro, más materia extra.
3. **Hipercarga y familias** (R524). Con una Y que conmuta con todo lo no abeliano (centro u(1)¹⁰,
   sin anomalía), el índice permite **3 familias netas completas** (n_Q, n_u, n_d, n_L, n_e = 4,
   3, 3, 3, 3) con k_Y = 467/192 ≈ 2,43; 2 familias con k_Y ≈ 1,86 y 1 con k_Y ≈ 1,59. Pero
   **ningún conjunto de singletes de g0 cancela el término FI**, y tampoco vevs que conserven
   su(3)_c × su(3)_F × su(2)_L. Hay vacíos D-planos que conservan su(3)_c × su(2)_L y rompen
   su(3)_F; en el mejor (4 vevs) existe una Y con **exactamente 3 familias** (3, 3, 3, 3, 3), pero
   con k_Y ≈ 6,7. Estos vacíos tienen un conflicto no abeliano en el término D (dos vevs del mismo
   triplete de familia). Hay **un** vacío F-plano (hasta grado 8, reglas gauge + ℤ6) sin conflicto
   (el «vacío 14», 12 vevs): conserva su(3)_c × su(2)_L, rompe su(3)_F, y en él la mejor Y da
   1 familia con k_Y = 11/3 y 2 con k_Y = 14/3; **3 familias no aparecen** en el barrido.
4. **Umbrales de cuerda** (R522–R523). Calculamos los coeficientes N = 2 de Dixon, Kaplunovsky y
   Louis (DKL) en el punto de Gepner: para su(3)_B, b = 6 (sector ⟨g²⟩, plano B2 fijo) y b = 24
   (⟨g³⟩, plano B3 fijo); para su(2)_7, b = 30 y 12. Como 24 = 2 · 12, **Δ₃ − 2Δ₂ no depende del
   módulo del plano B3**, solo del de B2. Δ₃ no sale del orden de −100: sale **positivo**. Lo que
   sí puede pasar es que Δ₂ crezca mucho más que Δ₃. Con contenido SM, los datos se cumplen con
   T₂ ≈ 22 (plano B2) y α_string⁻¹ ≈ 21. Entonces hace falta un umbral de hipercarga
   Δ_Y ≈ 380, es decir b_Y^{N=2} ≈ 36, que no hemos calculado. Es una salida posible, pero en el
   límite de radio grande (escala de Kaluza–Klein ≈ 9·10¹⁶ GeV) y con una condición sin comprobar.
5. **Evolución con color de nivel 1** (R524). Con k₃ = k₂ = 1, contenido MSSM y supersimetría a
   1 TeV: k_Y = 47/30 da sin²θ_W = 0,215 y **α_s = 0,104**; el control k_Y = 5/3 da 0,207 y 0,117.
   Con k_Y ≈ 2,43 (las 3 familias del centro) sale α_s ≈ 0,44 y sin²θ_W ≈ 0,16, y con k_Y ≈ 6,7
   no hay solución. **El nivel 1 arregla α_s en cuanto k_Y está cerca de 5/3**; el problema pasa
   a ser k_Y.

| Registro | Contenido | Confianza |
|---|---|---|
| R520 | Censo de puntos racionales de la forma equilibrada (un bloque cada vez y B3 × B2): color de nivel 1 en 6 de 10 clases de B3 × B2 (2311 de 3775 puntos); punto E7 (B2 = A1(−1)²): Γ_L = E6² + E7, g0 = su(2)₁⁷ + su(3)₁²; punto E8 (B3 = A2(−2)): su(3)₁ + su(6)₁; B6 (mayorante ≤ 8): ninguno | comprobado por código (niveles = índice de Dynkin; g0 en un representante por clase) |
| R521 | Punto E7, espectro sin χ: cada su(3)₁ sin anomalía; neto (3,3̄,2) + (3̄,3,1) + (1,3̄,2) + 5(1,3,1) + (3,1,2) + 5(3̄,1,1); la diagonal conjugada reproduce 6 + 7·3̄ = su(3)_B | comprobado por código (control en Gepner: 7·3 + 6̄) + argumento estándar (helicidad de θ³ por anomalía, R431) |
| R522 | Coeficientes N = 2 (DKL) en Gepner: su(3)_B (6, 24), su(2)_7 (30, 12), su(3)_A (−12, 0) para (⟨g²⟩, ⟨g³⟩); Δ₃ − 2Δ₂ solo depende del plano B2 | comprobado por código (trazas exactas redondeadas a 1/4) |
| R523 | Umbrales DKL (toros (2,2), líneas de Wilson congeladas): con SM, T₂ ≈ 22, α_str⁻¹ ≈ 21, M_KK ≈ 9·10¹⁶ GeV; hace falta b_Y^{N=2} ≈ 36 | argumento físico (fórmula DKL aproximada) + comprobado por código (evolución) |
| R524 | Punto E7: centro u(1)¹⁰ con hasta 3 familias (k_Y = 467/192); FI imposible con singletes de g0; vacíos D-planos con conflicto no abeliano y 3 familias exactas a k_Y ≈ 6,7; el único vacío sin conflicto (F-plano hasta grado 8) no da 3 familias; evolución con k₃ = 1: α_s = 0,104 (k_Y = 47/30, SUSY) | comprobado por código (búsquedas no exhaustivas) + idea por comprobar (vacío) |

## 1. Lo básico

**El nivel y por qué importa.** Un factor gauge de la cuerda heterótica tiene un **nivel** k, un
entero. En la escala de la cuerda los acoplamientos cumplen α_a⁻¹ = k_a · α_string⁻¹. Con k₃ = 2
el color nace la mitad de fuerte que el SU(2), y core-24 vio que así α_s(M_Z) sale diez veces
pequeño. El color del Modelo Estándar pide k₃ ≈ 1.

**Cómo se lee el nivel.** El grupo gauge en 4D, g0, es la parte del álgebra de corrientes
izquierdas g_L que el giro σ deja fija. g_L la generan las raíces (vectores de norma 2) de la red
izquierda Γ_L. Si σ permuta m copias de un álgebra simple, la parte fija es la diagonal y su nivel
se multiplica por m. Si σ deja fija una componente, la parte fija es una subálgebra con su propio
índice de Dynkin. Ejemplo: en el punto de Gepner, Γ_L = A2² + E6³. σ intercambia los dos A2, cuya
diagonal es el su(3)_A de nivel 1 + 1 = 2. Dentro de un E6, σ deja fijos su(2) ⊕ su(3) con el su(3)
de índice 2: es el su(3)_B. El código lo calcula componente a componente (`g0_levels`).

**Moverse por el espacio de móduli.** El modelo Z6-II tiene un plano derecho en cada bloque: B6
(el giro rota 60°), B3 (120°) y B2 (180°, es decir g = −1). Mover estos planos cambia Γ_L. Si un
plano es «racional» (lo generan vectores de la red) aparecen raíces nuevas y el grupo crece, como
un círculo a radio autodual. En B2 cualquier plano negativo es estable porque g = −1. En B3 y B6
el plano es span(v, vg).

## 2. R520: el censo

Generamos planos con vectores de mayorante ≤ 12 (B6: ≤ 8), normas −2, −4, −6, y quitamos
duplicados por el plano racional. Para cada punto calculamos las raíces de Γ_L (LLL + Fincke–Pohst,
unos 0,6 s) y, para un representante de cada clase (sistema de raíces y órbitas de σ), g0 con sus
niveles.

| bloque que se mueve | puntos | clases | con su(3)₁ |
|---|---|---|---|
| B2 | 151 | 5 | E6² + E7 (90 planos): su(2)₁⁷ + su(3)₁² |
| B3 | 25 | 2 | A2² + D4 + E6 + E8 (1 recta, B3 = A2(−2)): su(2)₁ + su(2)₃ + su(3)₁ + su(3)₂² + su(6)₁ |
| B6 (mayorante ≤ 8) | 121 | 3 | ninguno |
| B3 × B2 | 3775 | 10 | 6 clases, 2311 puntos (tabla siguiente) |

Clases de B3 × B2 con color de nivel 1:

| Γ_L | det | puntos | g0 (semisimple) |
|---|---|---|---|
| E6² + E7 | 36 | 2160 | su(2)₁⁷ + su(3)₁² |
| D4 + E7 + E8 | 144 | 90 | su(2)₁ + su(2)₃ + su(3)₁³ + su(6)₁ |
| A2² + D4 + E6 + E8 | 108 | 31 | su(2)₁ + su(2)₃ + su(3)₁ + su(3)₂² + su(6)₁ |
| A1 + D4 + E6 + E8 | 864 | 18 | su(2)₁ + su(2)₃ + su(3)₁ + su(3)₂ + su(6)₁ |
| A2 + D4 + E6 + E8 | 432 | 6 | su(2)₁ + su(2)₃ + su(2)₄ + su(3)₁ + su(3)₂ + su(6)₁ |
| D4 + E8² | 48 | 6 | su(2)₁² + su(2)₃ + su(3)₁ + su(6)₁² |

Sin su(3)₁: A2² + E6³ (Gepner, 744), A2 + E6³ (144), E6² + E8 (144, con su(6)₁), A1 + E6³ (432).

**El punto E7.** El plano de B2 tiene Gram [[−4, −2], [−2, −2]], que es A1(−1) ⊕ A1(−1). En
Gepner era A2(−1). Es el paso del toro «hexagonal» (T = U = ρ) al «cuadrado» (T = U = i), en una
lectura aproximada. Un E6 y los dos A2 se funden en un E7. σ actúa en el E7 como un automorfismo
interior y deja su(2) ⊕ su(3) ⊕ su(3) ⊕ u(1)², todos de nivel 1.

**El punto E8.** Con la recta de B3 igual al átomo A2(−2), un E6 crece a E8 y σ deja en él
su(3)₁ ⊕ su(6)₁ ⊕ u(1). Aquí su(3)_A y su(3)_B siguen a nivel 2, y los su(2)₁ pasan de 7 a 1.

Confianza: **comprobado por código**. Los niveles salen enteros con error < 10⁻⁴. Control: en
Gepner sale su(2)₁⁷ + su(3)₂² (R433, R461). Límites: solo planos con mayorante ≤ 12 (≤ 8 en B6),
B6 solo, y g0 en un representante por clase de raíces y órbitas.

## 3. R521: el espectro en el punto E7 y qué es el su(3)_B

**Método.** El marco de Kac (core-14) no sirve aquí: g′ invierte una sola dirección real
izquierda, y las trazas de core-14 suponen bosones complejos. Usamos el método sin χ de core-21.
Los estados fundamentales de θ², θ³ y θ⁴ y la acción de σ sobre ellos solo dependen de (Γ, g), no
del punto. Solo cambian las cargas gauge (los modos cero de las corrientes). Por eso las clases de
helicidad elegidas en Gepner por R431 valen en todo el espacio de móduli. Sectores:

* sin torcer: los autoespacios de σ en g_L (E₁ + E₂ + E₃);
* θ: los 78 estados del módulo de Lepowsky;
* θ² (39 estados izquierdos) y θ⁴ (los 42 de θ² con peso cambiado de signo);
* θ³: la clase de 42 estados que en Gepner cancela la anomalía.

**Control en Gepner.** El mismo código da para su(3)_B el neto 7·3 + 6̄, el de R431, y su(3)_A
vectorial.

**En el punto E7.** Hay 347 fermiones quirales izquierdos. Cada su(3)₁ tiene anomalía cero:

| | sin torcer | θ | θ³ | total |
|---|---|---|---|---|
| su(3)₁ (c) | 11·3 + 7·3̄ | 3·3̄ | 2·3 + 3·3̄ | 0 |
| su(3)₁ (F) | 7·3 + 11·3̄ | 3·3 | 3·3 + 2·3̄ | 0 |

θ² y θ⁴ son singletes de los dos. El contenido neto bajo su(3)_c × su(3)_F × su(2)_L (su(2)_L es
el único su(2) con carga de color, el sucesor del su(2)_7) es:

  (3, 3̄, 2) + (3̄, 3, 1) + (1, 3̄, 2) + 5·(1, 3, 1) + (3, 1, 2) + 5·(3̄, 1, 1).

Comprobación de anomalías. Color: la parte (3, 3̄, 2) da 6 tripletes y (3, 1, 2) da 2, frente a
3 + 5 = 8 antitripletes: 8 − 8 = 0. Familia: −6 + 3 − 2 + 5 = 0.

**La diagonal.** Bajo x ↦ (x, x*) (diagonal con el segundo factor conjugado):
(3, 3̄) → 3 ⊗ 3 = 6 + 3̄; (3̄, 1) → 3̄; (1, 3) → 3* = 3̄. El neto de su(3) × su(3) es
(3, 3̄) + 3·(3̄, 1) + 3·(1, 3), y da 6 + 3̄ + 3·3̄ + 3·3̄ = **6 + 7·3̄**. Es el índice de su(3)_B
salvo conjugación. El índice no cambia con deformaciones continuas, así que **su(3)_B es esa
diagonal**, de nivel 1 + 1 = 2. El campo (3, 3̄) contiene el módulo del plano B2: al darle valor,
el punto E7 se deforma y su(3)₁ × su(3)₁ se rompe a la diagonal (el mecanismo de Higgs del punto
de simetría aumentada).

**Lectura** (idea por comprobar). Si el primer su(3)₁ es el color y el segundo una simetría de
familia SU(3)_F: Q en un 3̄ de familia, un tipo de antiquark (u^c o d^c) en un 3, los dobletes
leptónicos en un 3̄, y 15 singletes en cinco tripletes de familia. Es la estructura de los modelos
con SU(3) de familia gauge. Sobran un doblete de quarks y cinco antiquarks singletes de familia.

Confianza: **comprobado por código** (cancelación de anomalías de cada su(3)₁ por separado,
control en Gepner). La helicidad de θ³ se fija por el **argumento estándar** de R431 (la anomalía
en Gepner). Supuesto: los 78 estados de θ y las clases de θ², θ³ son los mismos en todo el
espacio de móduli (la construcción solo usa Γ y g).

## 4. R522–R523: umbrales de cuerda (DKL)

**La fórmula.** Con umbrales, en la escala de la cuerda
α_a⁻¹ = k_a α_string⁻¹ + Δ_a/(4π). Dixon, Kaplunovsky y Louis (Nucl. Phys. B355 (1991) 649)
mostraron que en un orbifold la parte que depende de los móduli viene solo de los sectores N = 2,
los que dejan fijo un plano:

  Δ_a = − Σ_i (|G_i|/|G|) · b_a^{N=2, i} · log(Im T_i |η(T_i)|⁴ · Im U_i |η(U_i)|⁴) + constante.

Aquí η es la función eta de Dedekind y T_i, U_i son los móduli del plano fijo. Para Z6-II con
v = (1/6, 1/3, −1/2) hay dos sectores:

* G₃ = ⟨g²⟩ (ℤ3) deja fijo el plano de B2, con |G₃|/|G| = 3/6 = 1/2;
* G₂ = ⟨g³⟩ (ℤ2) deja fijo el plano de B3, con |G₂|/|G| = 2/6 = 1/3.

**Los coeficientes** (R522). b^{N=2} es el coeficiente beta del orbifold por G_i solo:

* sin torcer: −2 T(parte de g_L fija por σ^d) más la de los multipletes quirales compañeros
  (+T(g_ω) + T(g_ω²) para G₃, +2 T(g_−) para G₂);
* torcidos: θ² + θ⁴ para G₃, θ³ para G₂. σ^k actúa por un escalar sobre los estados
  fundamentales de su propio sector, así que sobreviven todos.

Aquí T(R) = Tr_R(H²)/4, con H la corraíz de una raíz larga, de modo que T(3) = 1/2.

| factor | b(G₃): sin torcer + torcido | b(G₂): sin torcer + torcido | T(g_L) |
|---|---|---|---|
| su(3)_B | 6 + 0 = **6** | 8 + 16 = **24** | 24 = 2 · 12 |
| su(2)_7 | 3 + 27 = **30** | 4 + 8 = **12** | 12 |
| su(3)_A | −12 + 0 = **−12** | 0 | 6 = 3 + 3 |
| otros su(2) | 12 | 0 | 12 |

Comprobación: T(g_L) = nivel × número de Coxeter dual del ideal (su(3)_B en E6: 2 · 12 = 24).
Los 16 de su(3)_B en θ³ son los 16·3 + 16·3̄ de los 128 estados (R431).

**Una cancelación exacta.** Para el color de nivel 2 la combinación que importa es Δ₃ − 2Δ₂, y
el sector G₂ entra con 24 − 2 · 12 = 0. **Δ₃ − 2Δ₂ solo depende de los móduli del plano B2**:

  Δ₃ − 2Δ₂ = −(1/2)(6 − 2 · 30) · L(T, U) = 27 · L(T, U),

con L = log(Im T |η(T)|⁴ Im U |η(U)|⁴). L vale −2,07 en el punto de Gepner (T = U = ρ) y, para
Im T grande, L ≈ −(π/3) Im T. Así que Δ₃ − 2Δ₂ es **negativo** y crece con el volumen.

**¿Rescata k₃ = 2?** (R523). Si subimos los datos hasta la escala de Kaplunovsky obtenemos
A_a = α_a⁻¹(M_s). Entonces A₃ − 2A₂ = (Δ₃ − 2Δ₂)/(4π) fija T₂, y α_string⁻¹ = A₂ − Δ₂/(4π):

| contenido | Δ₃ − 2Δ₂ necesario | T₂ (plano B2) | α_str⁻¹ | Δ₃ | Δ₂ | M_KK (GeV) | b_Y^{N=2} necesario |
|---|---|---|---|---|---|---|---|
| SM sin SUSY | −575 | 22,3 | 21,3 | +80 | +328 | 9·10¹⁶ | 36 |
| MSSM | −412 | 16,3 | 11,0 | +62 | +237 | 1,4·10¹⁷ | 43 |
| neto R462 sin SUSY | −1053 | 39,8 | 4,0 | +134 | +593 | 1,5·10¹⁷ | 35 |

**Lectura.**

* Δ₃ **no** es del orden de −100: es positivo. Lo que ayuda es que Δ₂ crece unas cuatro veces más
  rápido, y eso equivale a bajar el cociente efectivo k₃/k₂.
* Hace falta un volumen grande del plano B2 (T₂ ≈ 16–40): la escala de Kaluza–Klein queda unas
  4–6 veces por debajo de M_s. Con el contenido de R462, α_str⁻¹ ≈ 4 es acoplamiento fuerte.
* También hace falta que la hipercarga reciba Δ_Y ≈ 330–670, es decir b_Y^{N=2}(G₃) ≈ 35–43. No lo
  hemos calculado: necesita la Y de un vacío concreto en el marco original.
* Con Δ_Y = 0 (prueba hecha) sin²θ_W sube hasta 0,3–0,4 antes de que α_s llegue a 0,05: sin un
  b_Y grande, los umbrales **no** rescatan el nivel 2.

Confianza: los b^{N=2} son **comprobado por código**. La fórmula con toros (2, 2) es una
**aproximación**: las redes fijas reales son B1 + B2 (firma (4, 2)) y B1 + B3 (6, 2), con líneas
de Wilson que dejamos congeladas. El comportamiento a Im T grande, ∝ (π/3) Im T · b, es robusto
(argumento estándar), pero la constante no. **Argumento físico.**

## 5. R524: vacíos, hipercarga y evolución en el punto E7

**Cargas u(1).** Quedan 10 direcciones u(1) (el centro de g0). Las escribimos en una base en la
que las cargas son racionales. El U(1) anómalo es L = Σ q (traza sobre los 347 fermiones), no
nulo.

**Hipercarga sin vacío** (Y en el centro, Tr Y = 0, conmuta con todo lo no abeliano). Barrido
como el de core-22: cada campo de una familia (Q, u^c, d^c, L, e^c) se asigna a una clase de carga
y se resuelve. Unas 7,5·10⁴ soluciones distintas:

| familias netas | k_Y mínimo encontrado | (n_Q, n_u, n_d, n_L, n_e) |
|---|---|---|
| 1 | ≈ 1,59 | (1, 1, 1, 2, 2) |
| 2 | ≈ 1,86 | (4, 2, 3, 3, 2) |
| 3 | **467/192 ≈ 2,43** | (4, 3, 3, 3, 3) |

**El término FI.** Para que la cuerda sea consistente hay que cancelar el FI con vevs D-planos
(R389): Σ w_i μ_i = −L con w_i > 0.

* Con singletes de todo g0: **imposible** (programa lineal no factible).
* Conservando su(3)_c × su(3)_F × su(2)_L: imposible.
* Conservando su(3)_c × su(2)_L (y rompiendo su(3)_F): 153 vértices en 400 muestras. 15 son
  F-planos hasta grado 8 con las reglas «gauge + ℤ6», todos con 4–12 vevs y todos con vevs en el
  sector θ³ y en tripletes de su(3)_F. Pero **14 de los 15 tienen un conflicto no abeliano**:
  dos vevs del mismo multiplete de su(3)_F cuyos pesos difieren en una raíz, y el término D fuera
  de la diagonal no se anula. Repetimos la búsqueda tomando un solo peso por multiplete: 230
  vértices, **ninguno F-plano hasta grado 8**. De ellos, 207 fallan por un término cúbico. Nuestras
  reglas no incluyen la del momento H de R389, que solo actúa en los cúbicos, así que el fallo
  puede ser un artefacto (**pregunta abierta**).
* El único sin conflicto de los 15 (vacío 14: 12 vevs, 2 del sector no torcido, 6 de θ, 1 de θ³
  y 2 de θ⁴; pesos entre ≈ 0,5 y 30) rompe su(3)_F y varias su(2) ocultas y conserva su(3)_c ×
  su(2)_L. Hipercarga ahí (Y en el centro más Cartan de lo roto, Y(vev) = 0, 37 clases de carga):
  1 familia con k_Y = 11/3, 2 familias con k_Y = 14/3 (3, 2, 2, 4, 4); **ninguna Y con 3
  familias** en las ≈ 3000 asignaciones probadas.
* Conservando solo el color hay vacíos F-planos sin conflicto, pero rompen su(2)_L.

**Hipercarga en los vacíos con conflicto** (Y en el centro más el Cartan de su(3)_F, con
Y(vev) = 0). En el primer vacío (4 vevs, pesos 12, 24, 12, 12): 1 familia con k_Y = 47/30 ≈ 1,57,
2 con ≈ 2,67, y **exactamente 3 familias sin extras en el índice SM** (3, 3, 3, 3, 3) con
k_Y ≈ 6,67. En el segundo: 3 familias a k_Y ≈ 5,50 con (3, 3, 3, 3, 4).

**Evolución** (código R483, dos lazos, contenido SM/MSSM de 3 familias, k₃ = k₂ = 1):

| k_Y | SUSY (1 TeV): sin²θ_W / α_s | sin SUSY: sin²θ_W / α_s |
|---|---|---|
| 5/3 (control) | 0,207 / 0,117 | 0,174 / no perturbativo |
| 47/30 ≈ 1,57 (1 familia, vacío 0) | **0,215 / 0,104** | 0,186 / no perturbativo |
| 467/192 ≈ 2,43 (3 familias, centro) | 0,162 / 0,44 | 0,104 / no perturbativo |
| ≈ 6,67 (3 familias, vacío 0) | sin solución | sin solución |

Medido: 0,231 / 0,118. «No perturbativo»: α₃ pasa de 1 antes de M_Z, como en el SM sin SUSY a
nivel 1 (control de core-24).

**Lectura.** Con el color a nivel 1, α_s sale bien en cuanto k_Y está cerca de 5/3 (con SUSY). El
problema se traslada a la hipercarga: las tres familias salen con k_Y ≈ 2,4 (sin vacío) o ≈ 6,7
(en un vacío con conflicto), y en el único vacío limpio no salen; eso da un ángulo débil
demasiado pequeño o ninguna solución.

Confianza: el índice y las cargas son **comprobado por código**. Los barridos de Y y los vacíos
**no son exhaustivos** (k_Y evaluado en el mínimo de cada familia de soluciones y en un punto
genérico; vértices por programas lineales al azar). La F-planitud usa reglas necesarias sin el
momento H y solo hasta grado 8: no es «a todos los órdenes». El vacío con 3 familias tiene un
conflicto D no abeliano: **idea por comprobar**, no un vacío establecido.

## 6. Otras formas de la familia

Hicimos el mismo censo, un bloque cada vez, en otras formas Z6-II con punto de Gepner (lista de
core-21). Resultado parcial (lo cortamos por tiempo de CPU):

| forma | Gepner: Γ_L, g0 | bloques recorridos | ¿su(3)₁? |
|---|---|---|---|
| 6A = 1²2²3²6² | D7 + E6 + E7; sp(4)₁ sp(6)₁ su(2)₁² su(4)₁² | B3 (265), B2 (265), B6 (25) | **no** (10 clases: su(4)₁, su(6)₁, so(7)₁, so(8)₁, su(3)₂) |
| 1⁻¹⁰2⁸3⁶ | A2 + E6² + E8; sp(6)₁ sp(8)₁ su(9)₁ | — | el mayorante no es definido positivo: error del código del censo, no del modelo |
| 1⁻⁵2¹⁰3⁻¹6² | A2⁴ + E6 + E8; so(16)₁ su(2)₁³ su(3)₂² | B3 (13, parcial) | no en las 2 clases vistas |

Así que, de lo visto, **el color de nivel 1 es propio de la forma equilibrada**: en 6A y en
1⁻⁵2¹⁰3⁻¹6² los su(3) que aparecen son de nivel 2. Comprobado por código en las clases listadas;
**no exhaustivo** (B2 y B6 de la tercera forma y las demás formas sin recorrer).

## 7. Qué es conocido y qué es nuestro

**Conocido (literatura):** los niveles de Kac–Moody y α_a⁻¹ = k_a/α_string (Ginsparg, Phys. Lett.
B197 (1987) 139); la fórmula de umbrales de Dixon, Kaplunovsky y Louis (Nucl. Phys. B355 (1991)
649) y la escala de Kaplunovsky (hep-th/9205070); la simetría aumentada en puntos especiales del
toro y el mecanismo de Higgs de sus bosones W; los modelos con SU(3) de familia gauge (por ejemplo
Berezhiani, Phys. Lett. B129 (1983) 99; no releído); umbrales grandes en el límite de radio grande
(Antoniadis, Phys. Lett. B246 (1990) 377; no releído).

**Nuestro:** el censo de puntos de la forma equilibrada, el punto E7 con su(3)₁ × su(3)₁, la
identificación de su(3)_B como su diagonal conjugada (por el índice), el contenido con estructura
de familia, los b^{N=2} y la cancelación exacta en Δ₃ − 2Δ₂, y las búsquedas de vacíos e
hipercargas en el punto E7.

## 8. Lo que no está hecho

* **Un vacío completo en el punto E7**: vevs sin conflicto D, con la regla del momento H y
  F-planitud a todos los órdenes. También vevs que no sean estados de peso (superposiciones), que
  podrían resolver los conflictos.
* **El espectro de los puntos E8 y D4 + E7 + E8** (su(3)₁³ + su(6)₁): no calculado.
* **b_Y^{N=2}** para la Y de un vacío: decide si los umbrales rescatan el nivel 2.
* La fórmula DKL con las redes fijas completas (líneas de Wilson): es una forma automorfa de una
  red de firma (n, 2), no un producto de funciones η.
* El censo de B6 con mayorante > 8 y de B6 × B2; en las otras formas, B2 y B6 de 1⁻⁵2¹⁰3⁻¹6², el
  error de mayorante en 1⁻¹⁰2⁸3⁶ y el resto de la lista de core-21.

## Siguiente paso

1. En el punto E7, buscar vacíos con superposiciones de pesos de su(3)_F que anulen el término D no
   abeliano, y añadir la regla del momento H (marco original) para los cúbicos. Si un vacío así
   conserva una Y con k_Y ≈ 1,5–1,7, el modelo tendría color de nivel 1, α_s ≈ 0,10–0,12 y
   sin²θ_W ≈ 0,21.
2. El espectro del punto D4 + E7 + E8, con tres su(3)₁ y un su(6)₁.

## Referencias

* L. Dixon, V. Kaplunovsky, J. Louis, «Moduli dependence of string loop corrections to gauge
  coupling constants», Nucl. Phys. B355 (1991) 649.
* V. Kaplunovsky, Nucl. Phys. B307 (1988) 145; hep-th/9205070.
* P. Ginsparg, Phys. Lett. B197 (1987) 139.
* I. Antoniadis, «A possible new dimension at a few TeV», Phys. Lett. B246 (1990) 377 (no
  releído).
* Z. Berezhiani, Phys. Lett. B129 (1983) 99 (no releído).
* B. Bakalov, V. G. Kac, arXiv:math/0402315 (módulos torcidos, como en core-21).
* R480–R483: [core-24.md](core-24.md); R440–R445: [core-22.md](core-22.md); R430–R434:
  [core-21.md](core-21.md).
