# Frente B-41 · Un solo objeto, A₂(2), cuatro veces: la trialidad compartida, B − L forzado y niveles iguales

Registros R2020–R2027 (issue #606). Autor `opus-5.5-high`, 18 de diciembre de 2026. Código:
[`src/strings4d/front_b41.py`](../src/strings4d/front_b41.py); pruebas:
[`tests/test_front_b41.py`](../tests/test_front_b41.py) (las rápidas, unos 2 min; las lentas,
`STRINGS4D_SLOW=1`, unos 5 min, pasadas el 18 de diciembre). Sin Lean. Generaliza [front-b-40.md](front-b-40.md) (R2002–R2004,
el modelo M24) a cualquier red de rango 24.

## La idea en seis frases

1. **La red de cargas son tres copias del plano del espacio-tiempo (R2020).** Si las 27 cargas de
   familia tienen el patrón 3 × 3 × 3 y D₁ = 3, la red de cargas I* es exactamente la suma de las
   tres redes de raíces de las líneas, y la red gauge es I = A₂(2)³. Junto con el plano del
   espacio-tiempo K = A₂(2), el espacio fijo del giro contiene **cuatro copias iguales de A₂(2)**.
   *(Papel + código en las cinco redes conocidas y sus 8 desplazamientos quirales.)*
2. **La trialidad compartida es un teorema (R2021).** De ahí sale, sin mirar el espectro, que todo
   estado del sector k tiene trialidad k mód 3 en las tres líneas a la vez. Toda carga entera en los
   estados sin torcer tiene en el sector k la parte fraccionaria k · Z(h), un múltiplo de ⅓.
   *(Papel + motor exacto en cuatro modelos.)*
3. **B − L e Y están forzados, con dos lecturas posibles (R2022).** Una carga que conmuta con los
   dos SU(2) vive en un plano de dimensión 2 (las dos «λ₈» t₁, t₂), y dos asignaciones la fijan. Si
   la tercera línea es un sabor (lectura leptónica): B − L = (t₂ − t₁)/3, todo entero, como en M24.
   Si la tercera línea fuese el color (lectura de quarks): B − L = −(t₁ + t₂)/3 y Q ≡ 2k/3 (mód 1)
   en el sector k, la correlación exacta del Modelo Estándar. *(Papel + álgebra simbólica.)*
4. **k₃ = k₂ = 6, k_Y = 10, sin²θ_W = 3/8 (R2023).** Toda raíz que actúa sobre las familias es una
   raíz de una línea, de norma ⅓, y su nivel es 2/c² = 6: el color, si existe en una línea, tiene el
   mismo nivel que el isospín. k_Y/k₂ = 5/3 en las dos lecturas y para cualquier escala de las
   líneas. *(Papel + álgebra simbólica.)*
5. **El precio del nivel 6 (R2024).** Con niveles iguales las predicciones a un lazo son las de una
   GUT corriente (con supersimetría: M_U ≈ 2 × 10¹⁶ GeV, α_s ≈ 0,117); la diferencia es que
   α_cuerda = 6 α_U ≈ 0,25 y la escala de cuerda de Kaplunovsky sube a ≈ 9 × 10¹⁷ GeV, √6 veces más
   lejos de M_U que con nivel 1. *(Código + literatura.)*
6. **En los modelos abelianos B − L no está forzado (R2025).** En N(D₄⁶), N(A₂¹²) y Leech las
   familias son singletes: hay 54 maneras equivalentes de elegir el marco izquierda-derecha, todas
   con cargas enteras y k_Y/k_{T3} = 5/3, pero ninguna destacada. Sin un SU(2) no abeliano el ángulo
   de Weinberg no tiene sentido. *(Código.)*

| Registro | Contenido | Confianza |
|---|---|---|
| R2020 | patrón 3³ + D₁ = 3 ⇒ I* = R₁ ⊕ R₂ ⊕ R₃ e I ≅ A₂(2)³; comprobado en 5 redes × 8 desplazamientos | papel + código |
| R2021 | trialidad (k, k, k) en el sector k para todo estado; Z ≡ k Z(h) mód 1; motor en M24, N(D₄⁶), N(A₂¹²), Leech | papel + código (motor) |
| R2022 | B − L e Y únicos en las lecturas leptónica y de color; hipótesis de cada paso | papel + simbólico |
| R2023 | k₂ = k₃ = 6 para toda raíz que actúa sobre familias; k_Y = 10; 5/3 a cualquier escala | papel + simbólico |
| R2024 | acoplamientos a un lazo, α_cuerda ≈ 0,25, M_cuerda ≈ 9 × 10¹⁷ GeV, representaciones permitidas en nivel 6 | código + literatura |
| R2025 | modelos abelianos: 54 marcos equivalentes, ninguno forzado | código |
| R2026 | lectura de color: quarks en los sectores 1 y 4 (tripletes) y 2 (antitripletes), leptones en 0 y 3; sin singletes de color con carga fraccionaria, ni siquiera masivos | papel (idea por comprobar en un modelo con color) |
| R2027 | síntesis: qué hipótesis usa cada paso | argumento físico sobre piezas comprobadas |

## 1. Lo básico

* **El escenario.** La parte izquierda de la cuerda heterótica es una red N par y autodual de
  dimensión 24 (Leech o una de Niemeier). Un giro w con forma 6A (ciclos 1²2²3²6²) la gira; a la
  derecha va el giro Z6-II. El plano del espacio-tiempo K = A₂(2) (la red hexagonal con vectores
  mínimos de norma 4, sin raíces) está dentro del espacio fijo de w; I es la parte de N fija por w y
  perpendicular a K, de dimensión 6. Las cargas gauge U(1)⁶ de un estado son su momento proyectado
  sobre I ⊗ ℝ.
* **I* («I dual»).** Los vectores x de I ⊗ ℝ con x · v entero para todo v de I. Como N es
  autodual, la proyección de N sobre I ⊗ ℝ es exactamente I*: son las cargas de los estados sin
  torcer.
* **El sector k** (k = 0, …, 5) es el de la cuerda cerrada salvo el giro w^k. Sus cargas están en
  I* + k h, donde h es el desplazamiento (cualquier carga de familia sirve de representante).
* **D₁** es el número de copias de cada familia (los puntos fijos). En Z6-II con forma 6A,
  D₁² · det I = 15552 = 1296 · 12 (R1490), así que D₁ = 3 ⇔ det I = 15552/9 = 1728.
* **El patrón 3³ (R1422, observado en todos los modelos con D₁ = 3).** Las 27 cargas de familia del
  sector ⅙ (norma ⅓) son q = u₁ + u₂ + u₃, con u_i uno de los tres «pesos» de la línea i: tres
  vectores de norma 1/9 en un plano P_i, con u · u′ = −1/18 entre pesos distintos y u₁ + u₂ + u₃ = 0
  dentro de cada línea (un triángulo equilátero). Los tres planos son ortogonales. Ejemplo: 1/9 +
  1/9 + 1/9 = ⅓, la norma de una familia.
* **Raíces de una línea.** Las diferencias u − u′ de dos pesos de la misma línea: norma 1/9 + 1/9 +
  2 · 1/18 = ⅓. Son 6 por línea (las raíces de un SU(3)). Generan la red R_i, un A₂ con raíces de
  norma ⅓ en vez de 2.
* **Trialidad.** En cada línea, t_i(q) = −18 q · s_i, con s_i uno de los pesos (la «λ₈»: vale −2 en
  s_i y +1 en los otros dos). Sobre los pesos t_i ≡ 1 (mód 3); sobre las raíces t_i ∈ {0, ±3} ≡ 0.
  t_i mód 3 es la trialidad de la línea i: el centro ℤ₃ de su SU(3).

## 2. R2020: la red de cargas son tres copias del plano del espacio-tiempo

**Teorema.** Con el patrón 3³ y D₁ = 3: I* = R₁ ⊕ R₂ ⊕ R₃, y por tanto I ≅ A₂(2)³.

*Demostración.* (i) Dos familias que solo difieren en la línea i tienen diferencia u − u′; como las
dos están en I* + h, su diferencia está en I*. Así R = R₁ ⊕ R₂ ⊕ R₃ ⊆ I*. (ii) El determinante de
R_i: la matriz de Gram de A₂ es [[2, −1], [−1, 2]], determinante 3; con raíces de norma ⅓ en vez de 2
se multiplica por 1/6, y el determinante (2 × 2) por 1/36: 3/36 = 1/12. Los tres: det R = 1/12³ =
1/1728. (iii) det I* = 1/det I = 1/1728. Una subred del mismo rango y mismo determinante es la red
entera (el índice al cuadrado es el cociente de determinantes, 1). Luego I* = R. (iv) Dualizando,
I = R* = ⊕ R_i*; el dual de A₂ con raíces de norma ⅓ es A₂* escalado por 6, de norma mínima
(2/3) · 6 = 4 y determinante 12, que es A₂(2) (porque A₂* escalado por 3 es A₂). ∎

*Comprobación (código).* En las cinco redes con D₁ = 3 conocidas (Leech, M24 sobre N(A₁²⁴), N(D₄⁶),
N(A₂¹²) en sus dos clases) y en los 8 desplazamientos quirales de cada una: patrón 3³, det R_i =
1/12, y los invariantes de Smith de las diferencias de familias son todos 1 (índice 1 en I*).
R1422 lo había visto en Leech; ahora es general.

**Qué significa.** El espacio fijo de w contiene K ⊕ I = A₂(2)⁴: **el plano del espacio-tiempo y
las tres líneas de las familias son el mismo objeto cuatro veces.** Lo que distingue una de otra es
solo cómo las ve el lado derecho (el espacio-tiempo está en K; las cargas gauge en I).

## 3. R2021: la trialidad compartida

**Teorema.** Con las mismas hipótesis, todo estado del sector k (con o sin masa) tiene trialidad
(k, k, k) mód 3 en las tres líneas.

*Demostración.* Su carga está en I* + k h = R + k(u₁ + u₂ + u₃). La proyección sobre P_i está en
R_i + k u_i, y t_i(R_i) ≡ 0, t_i(u_i) ≡ 1. ∎

**Corolario (cuantización de la carga).** Si una carga Z es entera en I* (en los estados sin
torcer), en el sector k vale Z ≡ k · Z(h) (mód 1), y 3 Z(h) es entero (porque 3h ∈ R). Así las
partes fraccionarias solo pueden ser tercios, y las fija el número del sector mód 3.

*Motor exacto.* Todos los estados sin masa (las dos helicidades, los 6 sectores) de un
desplazamiento quiral de M24, N(D₄⁶), N(A₂¹²) y Leech dan exactamente (k mód 3, k mód 3, k mód 3).
En N(A₂¹²) los sectores 2 y 4 están vacíos.

## 4. R2022: B − L e Y están forzados (dos lecturas)

Ponemos SU(2)_L en la línea 1 (su raíz c_L es una raíz de la línea; s₁ el peso singlete) y SU(2)_R
en la línea 2. Una carga lineal Z = Z₁ + Z₂ + Z₃ (una parte por línea) que conmuta con SU(2)_L se
anula sobre c_L, así que Z₁ es proporcional a t₁ (en el plano P₁ solo queda la dirección ⊥ c_L).
Igual Z₂ ∝ t₂. La tercera línea:

* **lectura leptónica** (la línea 3 es un sabor): los leptones de los tres valores de la línea 3
  deben tener la misma carga, así que Z₃ es constante sobre los tres pesos; como suman 0, Z₃ = 0;
* **lectura de color** (la línea 3 lleva un SU(3) entero): Z₃ conmuta con sus seis raíces, que
  generan P₃, así que Z₃ = 0.

Quedan dos incógnitas: Z = β₁ t₁ + β₂ t₂. En un (2, 1) (doblete en la línea 1, singlete en la 2)
t₁ = 1, t₂ = −2: Z = β₁ − 2β₂. En un (1, 2): Z = −2β₁ + β₂.

* **Leptónica:** β₁ − 2β₂ = −1 (L) y −2β₁ + β₂ = +1 (L^c). Sumando: β₁ + β₂ = 0; con β₂ = −β₁
  la primera da 3β₁ = −1. Solución única β₁ = −⅓, β₂ = ⅓ (comprobación: −⅓ − ⅔ = −1 y
  ⅔ + ⅓ = 1): **B − L = (t₂ − t₁)/3.** El bidoblete
  (t₁ = t₂ = 1) y el singlete (t₁ = t₂ = −2) salen con 0 sin pedirlo.
* **Color:** el (3, 2, 1) es Q_L con B − L = ⅓ y el (3, 1, 2) es el doblete derecho (u, d) con
  B − L = ⅓ (en el sector 1 todo es triplete). β₁ − 2β₂ = ⅓ y −2β₁ + β₂ = ⅓ dan β₁ = β₂ = −⅓:
  **B − L = −(t₁ + t₂)/3** (la carga «oculta» X de M24, salvo el factor).

**La hipercarga** sale igual: una carga que conmuta con SU(2)_L es Z = α T3_R + β₁ t₁ + β₂ t₂; que
las dos componentes del doblete derecho difieran en 1 da α = 1 (α = −1 es la otra orientación), y
Y(L) = −½, Y(e^c, ν^c) = (1, 0) [o Y(Q_L) = ⅙, Y(u, d) = (⅔, −⅓)] fijan
**Y = T3_R + (B − L)/2** en las dos lecturas. *(Simbólico: `Reading.solve_bl`, `Reading.solve_y`,
para la escala 1, 7 y una escala simbólica λ.)*

Las cargas de las 27 (Q = T3_L + Y):

| multiplete | lectura leptónica: B − L; Q | lectura de color: B − L; Q |
|---|---|---|
| (2, 1) | −1; 0, −1 (L = ν, e) | ⅓; ⅔, −⅓ (Q_L = u, d) |
| (1, 2) | +1; +1, 0 (e^c, ν^c) | ⅓; ⅔, −⅓ (doblete derecho u, d) |
| (2, 2) | 0; +1, 0, 0, −1 (H_u, H_d) | −⅔; ⅔, −⅓, −⅓, −4/3 |
| (1, 1) | 0; 0 (N) | 4/3; ⅔ |

(En la lectura de color, el (3, 2, 2) se parte al romper SU(2)_R en (3, 2) de Y = ⅙ y (3, 2) de
Y = −5/6, la carga de los bosones X, Y de SU(5) pero aquí como materia; con mente abierta es una
pregunta, no un defecto.)

**Partes fraccionarias.** Lectura leptónica: B − L(h) ≡ Q(h) ≡ 0 ⇒ todo entero en todos los
sectores. Lectura de color: B − L(h) ≡ ⅓ y Q(h) ≡ ⅔ ⇒ Q ≡ 2k/3 (mód 1) en el sector k. Es la
regla del Modelo Estándar (Q ≡ 2τ_C/3 con τ_C la trialidad de color): u (⅔) y d (−⅓ ≡ ⅔) en el
sector 1, antiquarks en el 2, enteros en 0 y 3.

## 5. R2023: los niveles

El nivel de Kac–Moody k de una carga Z(q) = q · y es 2|y|² (así T3 de un SU(2) de nivel 1 tiene
k = 1). Las constantes a la escala de cuerda cumplen 1/g_a² = k_a/g²_cuerda (Ginsparg 1987).

* **Una raíz de una línea da nivel 6.** T3 = q · c/c², y = c/c², |y|² = 1/c², k = 2/c². Con
  c² = ⅓: k = 6. Es la escalera R1840 (órbita de ℓ = 6 raíces, c² = 2/ℓ, nivel ℓ). Como **solo las
  raíces de una línea pueden actuar sobre las 27 familias** (R2006), todo factor no abeliano que
  actúa sobre las familias tiene nivel 6: **SU(2)_L, SU(2)_R y un SU(3) de color en una línea,
  todos con k = 6.** k₃ = k₂ no hay que imponerlo: lo obliga el patrón 3³.
* **t_i:** y = −18 s_i, |y|² = 324 · (1/9) = 36, k = 72.
* **Y = T3_R + (t₂ ∓ t₁)/6:** los tres trozos son ortogonales: |y|² = 3 + (36 + 36)/36 = 5,
  **k_Y = 10**, en las dos lecturas.
* **El cociente no depende de la escala.** Si todas las normas se multiplican por λ, cada nivel se
  divide por λ: k_Y/k₂ = 5/3 y sin²θ_W = k₂/(k₂ + k_Y) = 6/16 = 3/8 siempre. *(Simbólico, con λ
  libre.)* Lo único que usa es la geometría de A₂ en las líneas 1 y 2 (pesos de norma ⅓ de la de las
  raíces) y que las dos líneas tengan la misma escala.

## 6. R2024: qué cuestan los niveles altos

**A un lazo, niveles iguales = condición de GUT.** Con k₃ = k₂ = 6 y k_Y = 10, a la escala de
cuerda α₃ = α₂ = (5/3) α_Y = α_cuerda/6. Es la misma condición de contorno que SU(5) o SO(10):
las predicciones a un lazo dependen solo del contenido de partículas ligeras, no del nivel. Con las
medidas en M_Z (α_em⁻¹ = 127,951, sin²θ_W = 0,23122, α_s = 0,1180) los inversos son α₁⁻¹ = 59,02
(normalización GUT, α₁ = (5/3) α_Y), α₂⁻¹ = 29,58 y α₃⁻¹ = 8,47, y cada uno corre como
α_i⁻¹(μ) = α_i⁻¹(M_Z) − (b_i/2π) ln(μ/M_Z):

| contenido ligero | b₁, b₂, b₃ | α₁ = α₂ en | α₂ = α₃ en | α_s(M_Z) predicho | α_U⁻¹ |
|---|---|---|---|---|---|
| Modelo Estándar (sin supersimetría) | 41/10, −19/6, −7 | 1,0 × 10¹³ GeV | 9,7 × 10¹⁶ GeV | 0,071 | — |
| MSSM (superpartículas en M_Z) | 33/5, 1, −3 | 2,0 × 10¹⁶ GeV | 2,3 × 10¹⁶ GeV | 0,117 | 24,3 |

Sin supersimetría las tres no se encuentran (como en SU(5) sin supersimetría); con el MSSM sí, a un
lazo y sin umbrales. **Nada de esto distingue nivel 6 de nivel 1.**

**Lo que sí cambia:**

* **El acoplamiento de cuerda.** α_cuerda = 6 α_U ≈ 6/24,3 ≈ 0,25, g_cuerda ≈ 1,76 (con nivel 1:
  0,041 y 0,72). Sigue siendo α < 1, pero es un régimen de acoplamiento moderadamente fuerte.
* **La escala de cuerda.** En la cuerda heterótica débilmente acoplada, M_cuerda ≈ g_cuerda ×
  5,27 × 10¹⁷ GeV (Kaplunovsky). Con nivel 6: ≈ 9,3 × 10¹⁷ GeV, unas 46 veces M_U; con nivel 1,
  3,8 × 10¹⁷ GeV (unas 19 veces). El nivel alto **empeora el desajuste en √6 ≈ 2,45**.
* **Materia extra ligera.** Cada generación completa extra suma 2 a cada b_i (no mueve M_U, sube
  α_U). Con el MSSM caben como mucho **2 generaciones completas extra a 1 TeV** sin que algún
  α_i⁻¹ se haga negativo antes de M_U; sin supersimetría, 5. Y con α_cuerda = 6 α_U, α_U no puede
  pasar de ~1/6. Así que 9 generaciones ligeras completas serían incompatibles con la unificación
  perturbativa; si las extra son pares vectoriales pesados no hay problema. *(Pregunta abierta.)*
* **Representaciones sin masa.** Un estado en la representación R de un grupo de nivel k cuesta un
  peso conforme h = C₂(R)/(k + h^∨) (C₂ el Casimir, h^∨ = 2 para SU(2), 3 para SU(3)), y hace falta
  h ≤ 1. Con nivel 1 solo caben 1 y 2 de SU(2), 1, 3 y 3̄ de SU(3). Con nivel 6: SU(2) hasta isospín
  2 (j(j + 1)/8 ≤ 1) y SU(3) los 1, 3, 6, 8, 10, 15, 24, 27 (el 15′ ya no: 28/27 > 1). Así que el
  nivel 6 **permite** exóticos (octetes, sextetes, quintupletes), como los cuadrupletes de M24
  (h = 15/32). Pero las familias de los puntos fijos son siempre minúsculas (R1841): los exóticos,
  si aparecen, están en otros sectores.

## 7. R2025: los modelos abelianos

En N(D₄⁶), N(A₂¹²) y Leech no sobrevive ninguna raíz que actúe sobre las familias (singletes). El
patrón 3³ y el teorema de la sección 2 siguen valiendo (las líneas existen), así que se pueden
definir T3_L, T3_R como U(1) a lo largo de una raíz de línea, t₁, t₂, B − L = (t_R − t_L)/3 e Y.
Hay **54 marcos** (6 pares ordenados de líneas × 3 pesos singlete en cada una), y en los tres
modelos *(código)*:

* los 54 dan B − L y Q enteros en todos los sectores (por la trialidad compartida);
* los 54 dan los mismos niveles (6, 6, 16, 10) y el mismo 5/3;
* los 54 B − L son distintos: **ninguno está destacado**.

Respuesta a la pregunta: **la estructura sigue ahí, pero no es una predicción.** Sin un SU(2) no
abeliano no hay dobletes que fijen B − L, ni un ángulo de Weinberg que medir (sin²θ_W necesita
g₂ de un SU(2)). El modelo M24 es especial porque su SU(2)² escoge uno de los 54 marcos.

## 8. R2026: la lectura de color, como idea por comprobar

Si una red diera un SU(3) entero en una línea (lo busca front-b-39; aquí no se repite), los teoremas
anteriores dicen, **sin calcular el espectro**:

* el color tiene nivel 6, igual que el SU(2) del isospín: k₃ = k₂;
* en el sector k la trialidad de color es k mód 3: los supercampos izquierdos de los sectores 1 y 4
  son tripletes (u otras representaciones de trialidad 1), los del sector 2 antitripletes, y los de
  los sectores 0 y 3 tienen trialidad 0 (singletes, octetes…). **Las familias de los puntos fijos
  serían quarks; los leptones vivirían en los sectores 0 y ½**;
* las cargas cumplen Q ≡ 2k/3 (mód 1): **no hay singletes de color con carga fraccionaria, ni
  siquiera entre los estados masivos.** El teorema de Schellekens (1990) dice que con grupo del
  Modelo Estándar de nivel 1 y k_Y = 5/3, sin GUT, siempre hay tales partículas; aquí los niveles son
  6 y no se aplica, y la trialidad compartida lo evita;
* los antiquarks u^c, d^c (antitripletes) solo pueden salir del sector ⅓; en M24 ese sector era
  vectorial. Si en un modelo con color lo es también, el modelo no tendrá quarks quirales: es la
  primera comprobación que hay que hacer.

## 9. R2027: qué hipótesis usa cada paso

| paso | usa | no usa |
|---|---|---|
| I* = R, I ≅ A₂(2)³ | patrón 3³; det I = 1728 (D₁ = 3, que a su vez usa forma 6A, Z6-II y el plano A₂(2)) | H1, la red concreta, la supersimetría |
| trialidad (k, k, k) | lo anterior + cargas del sector k en I* + kh | el grupo gauge |
| B − L, Y únicos | patrón 3³; qué línea lleva SU(2)_L, SU(2)_R; lectura de la línea 3 (sabor o color); dos asignaciones (L, L^c o Q_L, (u, d)) | D₁ = 3, la trialidad |
| cargas enteras / Q ≡ 2k/3 | B − L e Y + trialidad compartida | — |
| k₂ = k₃ = 6 | patrón 3³ (R2006: solo actúan raíces de una línea, norma ⅓); el Cartan del factor está en I | D₁ = 3 |
| k_Y/k₂ = 5/3 | geometría A₂ de las líneas 1 y 2 a la misma escala + Y forzada | la escala, D₁, la línea 3 |

## Callejones sin salida (aviso temprano)

* **B − L como predicción en los modelos abelianos:** no lo es (54 marcos equivalentes).
* **Un nivel menor que 6 para el color en una línea:** imposible; toda raíz que actúa sobre las
  familias tiene norma ⅓.
* **El nivel 6 como mejora del problema de la escala de cuerda:** al revés, lo empeora en √6.

## Qué queda abierto

* Construir un modelo con SU(3) entero en una línea (front-b-39) y comprobar R2026: ¿es quiral el
  sector ⅓ (antiquarks)? ¿están los leptones en los sectores 0 y ½?
* Demostrar el patrón 3³ a partir de D₁ = 3 (hoy es una observación en cinco redes; el teorema de
  la sección 2 da la dirección inversa: I ≅ A₂(2)³ y h de clase (1, 1, 1) ⇒ las 27 familias son
  los 27 vectores mínimos de I* + h).
* Umbrales: correcciones de umbral de cuerda con niveles altos y el desajuste M_cuerda/M_U.

## Siguiente paso más prometedor

**La lectura de color en cuanto front-b-39 dé un SU(3) entero en una línea**: con `Lines`
(`front_b41.py`) y `Frame`/`multiplets` (`front_b40.py`) se comprueba en minutos si los antiquarks
del sector ⅓ son quirales y si los leptones salen de los sectores 0 y ½, con k₃ = k₂ = 6 y
sin²θ_W = 3/8 ya garantizados.

## Referencias

* P. Ginsparg, *Gauge and gravitational couplings in four-dimensional string theories*, Phys. Lett.
  B 197 (1987) 139, doi:10.1016/0370-2693(87)90357-1 (1/g_a² = k_a/g², sin²θ_W = 3/8 con k_Y = 5/3).
* V. S. Kaplunovsky, *One-loop threshold effects in string unification*, Nucl. Phys. B 307 (1988)
  145; versión corregida arXiv:hep-th/9205070 (M_cuerda ≈ g_cuerda × 5,27 × 10¹⁷ GeV; citado de
  memoria).
* A. Font, L. E. Ibáñez, F. Quevedo, *Higher-level Kac–Moody string models and their
  phenomenological implications*, Nucl. Phys. B 345 (1990) 389 (representaciones permitidas a nivel
  k; citado de memoria).
* A. N. Schellekens, *Electric charge quantization in string theory*, Phys. Lett. B 237 (1990) 363
  (partículas de carga fraccionaria con nivel 1 sin GUT; citado de memoria).
* K. R. Dienes, A. E. Faraggi, J. March-Russell, *String unification, higher-level gauge
  symmetries, and exotic hypercharge normalizations*, Nucl. Phys. B 467 (1996) 44,
  arXiv:hep-th/9510223.
* K. R. Dienes, *String theory and the path to unification: a review of recent developments*,
  Phys. Rept. 287 (1997) 447, arXiv:hep-th/9602045.
* U. Amaldi, W. de Boer, H. Fürstenau, *Comparison of grand unified theories with electroweak and
  strong coupling constants measured at LEP*, Phys. Lett. B 260 (1991) 447 (unificación con el MSSM).
* Particle Data Group, *Review of Particle Physics* (2024) (α_em(M_Z), sin²θ_W, α_s).
* Notas previas: front-b-40 (R2002–R2006), front-b-37 (R1840, R1841), front-b-22/18 (R1422), R1490
  (D₁² det I = 15552).
