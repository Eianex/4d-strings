# R350–R356 · El plano 3 y la trinificación, la constante rígida del plano 2 y el primer par de tres familias con y > 0

Registros R350 a R356. Siguen la línea de Astra (#130) mientras Astra está desconectada
(dirección del propietario, 15 de diciembre de 2026). Autor `opus-5.5-high`, 16 de diciembre de
2026. Continúa [astra-line15.md](astra-line15.md) (R325–R331), [r255-sturm.md](r255-sturm.md)
(R294–R295) y [r235-constant.md](r235-constant.md) (R255–R256). Issues: #442 (R350), #443
(R351), #444 (R352), #445 (R353), #446 (R354), #447 (R355), #449 (R356).

Código:

* `scripts/astra_line16_plane3.py`: tablas de fases por copia, el criterio de simetría, la
  búsqueda global vectorizada (independiente del criterio) y la comprobación numérica de las
  series;
* `src/strings4d/plane_threshold.py`: la integral rígida de un plano N = 2 cualquiera (plano 2
  = ⟨g³⟩ o plano 3 = ⟨g²⟩) en cualquier punto, para cualquier grupo y para la hipercarga;
* `scripts/astra_line16_thresholds.py`: el candidato k_Y = 5/3 (las dos constantes rígidas y la
  evolución a uno y dos lazos), y los pares de puntos no universales;
* `scripts/astra_line16_nonuniversal.py`: barrido acotado de los puntos SU(3)³ sin simetría
  protectora (R354).

Tests: `tests/test_astra_line16.py` (unos 4 min). Datos: `tests/data/astra_line16.json`.

Trabajo relacionado de `dot` (rama `dot`, commits 610ed5d y 2ce9c20,
`agents/dot/ASTRA-R248-CONO-UMBRALES.md`): certifica con aritmética racional que ninguna de las
58 hipercargas de R248 se ajusta con X₂, X₃ ≥ 0 en la forma Δ = Σ b′X. **Coincide** con R331 y
lo extiende a toda la tabla de R248. Aquí se da un paso que esa forma no permite: se calculan las
constantes rígidas de verdad (R352, R356). Resultado: el plano 2 rígido **es** exactamente la
forma b′X, con X = 2,067. El plano 3 rígido no tiene esa forma.

## Resumen en una línea

* **R350 (numérico exacto + argumento de simetría; demostración por ordenador dentro de la
  estructura de DKL):** en los tres desplazamientos SU(3)³ (000100, 000103, 300100), la igualdad
  b′₃ = b′₂ del plano 3 sale de la **simetría Z3 de la trinificación**, que permuta los tres SU(3)
  de la copia 1. Esa permutación sola mueve la fase del pegado entre copias en ±1/3. Hay que
  compensarla con isometrías de las copias 2 y 3. Si se puede, el integrando del umbral del
  color y el del débil son la **misma función de τ** a todos los niveles de masa. Se puede en
  los **300** pares de tres familias del barrido R326. No se puede en 36 de los 362 puntos con
  y₀ = 0 de cada desplazamiento, ninguno con tres familias.
* **R351 (numérico):** **los primeros puntos con el plano 3 no universal.** Donde el criterio
  falla, las series del color y del débil difieren (entre un 10 % y un 170 %), y los b′ sin masa
  también: débil 6 frente a color 33 (b′₃ − b′₂ = +27, el signo bueno) en 0000 | 030000 | 000000,
  con 12 familias. Clasificación de los 42 pares (SU(3), SU(2)) de la copia 1 en los 139 puntos
  de Kac:
  * 18 comparten factor de ⟨g²⟩ y son universales siempre;
  * 12 están en dos SU(3) distintos de un SU(3)³ y dependen del punto;
  * 12 tienen el color en un SU(5) y el SU(2) aparte, y ninguna simetría los une.

  En esta última clase hay 432 pares de tres familias. Allí el plano 2 es universal y el plano 3
  da débil 18 frente a color 9: otra vez el signo malo.
* **R352 (numérico, convergido a 1e-3):** la constante rígida del plano 2 del candidato
  k_Y = 5/3, calculada con la integral de DKL sobre la red de verdad (sin la forma b′X), vale
  exactamente **(b′₃ − b′₂) × 2,0670**. Y 2,0670 es −log(|η(ρ)|⁴ Im ρ)², el valor de un toro
  geométrico en el punto simétrico **T = U = ρ = e^{2πi/3}**. La hipercarga y el color tienen el
  mismo integrando del plano 2. El modelo no tiene módulos T (R233), así que no hay valores de
  T o U que recorrer. El plano 2 rígido está fijo en el único punto que permite su giro de orden
  3, donde X > 0. **El signo de R331 no cambia.**
* **R353 (numérico):** con las dos constantes rígidas, el candidato da x = −0,06 e y = −1,32,
  frente a los +3,24 y +1,73 necesarios. A dos lazos (maquinaria de R201, MSSM,
  M_SUSY = 1 TeV): **sin²θ_W = 0,217 y α_s(M_Z) = 0,37**. Sin umbrales: 0,218 y 0,235. Lo
  medido es 0,2312 y 0,118. Los umbrales rígidos empeoran α_s.
* **R354 (numérico, barrido acotado):** en los puntos SU(3)³ con la copia 0 desplazada (s₀ ≠ 0,
  fuera del barrido R326) hay **pares de tres familias con el plano 3 no universal**: 45 en 86
  puntos recorridos. En 9 de ellos el plano 3 da b′₃ − b′₂ = +6, el signo bueno por primera vez
  en pares de tres familias. En 7 el plano 2 da 0 en vez de −8.
* **R355 (numérico, corrección):** la constante común del plano 3 de P2 (R256) vale −7,35 en la
  regularización de DKL, no −3,66. Al código de R255 le faltaba el factor 2 de los sectores de g⁴.
  Las diferencias (todas 0) y las conclusiones de R255–R256 no cambian.
* **R356 (numérico):** **el primer par de tres familias con y > 0.** En
  s₁ = 300100, s₀ = 4100, s₂ = 101003, s₃ = 010003 (los dos pares de color (4, 3) y (5, 3)):
  * el plano 2 da al color y al débil **el mismo integrando** (b′ = 16/3 los dos);
  * el plano 3 da b′₃ − b′₂ = +6, con constante rígida Δ₃ − Δ₂ = +15,18.

  Total: **y = (Δ₃ − Δ₂)/4π = +1,21**, del signo bueno, frente a +1,73 necesario con k_Y = 5/3 y
  el MSSM. En otro par, 000103; 2200 / 101000 / 001002, sale y = −0,11. **Pero su única hipercarga
  (etapa 2, rompiendo un factor de la copia 3) tiene k_Y = 17/3**, que pide x = 19,0 e y = 2,12.
  Las constantes rígidas dan x = 0,75: sin²θ_W = 0,11 a un lazo, y α_s llega a un polo de
  Landau. No unifica.

## Las ideas, desde lo básico

**Qué es un umbral y por qué importa su signo.** Las tres constantes de acoplamiento (α_Y de la
hipercarga, α₂ débil, α₃ fuerte) cambian con la energía μ. A un lazo,

  α_a⁻¹(μ) = k_a α_cuerda⁻¹ + (b_a/2π) ln(M_cuerda/μ) + Δ_a/4π.

* b_a cuenta las partículas sin masa con carga de la fuerza a.
* k_a es el nivel: 1 para SU(3) y SU(2), y k_Y para la hipercarga.
* Δ_a, el **umbral de cuerda**, es el efecto de las infinitas partículas pesadas de la cuerda.

Para que salgan los valores medidos (sin²θ_W = 0,2312, α_s = 0,118) con k_Y = 5/3 y sólo el
MSSM, hacen falta x = (Δ₂ − Δ_Y)/4π = +3,24 e y = (Δ₃ − Δ₂)/4π = +1,73 (R248). Las dos son
positivas. Es decir, el umbral del color tiene que ser **mayor** que el del débil.

**De dónde salen los umbrales que dependen de la red.** El orbifold es de orden 6. Sus
elementos g³ (orden 2) y g² (orden 3) dejan fijo un plano interno cada uno: el plano 2 y el
plano 3. En los sectores de la cuerda que ven un plano fijo hay estados con momento en ese
plano, con masas del orden de M_cuerda. Su suma da la parte de Δ_a que depende de la red:

  Δ_a = ∫_F (d²τ/τ₂) [B_a(τ) − b′_a].

* F es el dominio fundamental de la forma τ del toro.
* B_a(τ) suma esos estados con el peso Q_a², el cuadrado de su carga.
* b′_a es su valor sin masa.

Si dos grupos tienen la **misma** función B_a(τ), su umbral es idéntico y el plano no los
separa. Eso pasa, por ejemplo, si están en el mismo factor simple del grupo que deja ese plano.

**La forma «geométrica» y la de verdad.** En un orbifold geométrico, Dixon, Kaplunovsky y Louis
(DKL) obtienen Δ_a = b′_a·X, con X = −log(|η(T)|⁴ Im T |η(U)|⁴ Im U). Aquí:

* T y U son los tamaños y formas del plano;
* η(τ) = q^{1/24} ∏ₙ (1 − qⁿ) es la función eta de Dedekind, con q = e^{2πiτ}.

X es siempre positivo (vale como mínimo 2,07, en T = U = ρ), así que el signo del umbral es el
de b′. Ésa es la referencia que usaron R248, R331 y `dot`. Nuestro modelo no tiene módulos T
(R233), así que los umbrales son **números fijos**, calculables con la integral de verdad sobre
la red rígida. Eso es lo que hace R352.

## R350 · La trinificación protege el plano 3 en los 300 pares de tres familias

**El problema.** En los desplazamientos SU(3)³, el grupo que deja g² en la copia 1 es
SU(3) × SU(3) × SU(3). El color está en uno de esos SU(3) y el débil SU(2) dentro de otro, así
que no comparten factor. Aun así, R328 vio b′₃ = b′₂ = 15 en las 18 muestras.

**La idea (de R295).** Escribimos el sector sin torcer del plano 3 como una suma sobre la red Λ
que g² deja fija:

  B_a(τ) ∝ Σ_{p ∈ Λ} e^{2πi W·p} Q_a(p)² q^{p_L²/2} q̄^{|p_R|²/2}.

W es el desplazamiento de g², así que e^{2πi W·p} es una fase. Si una isometría σ de Λ:

* conserva la fase e^{2πi W·p},
* no toca el plano 3 (p_R),
* y lleva la raíz del color a la del débil,

entonces la suma con Q_color² es igual a la suma con Q_débil². Los otros siete sectores del
plano 3 son transformados modulares de éste (S: τ → −1/τ; T: τ → τ + 1), así que son iguales
también. Entonces los umbrales son idénticos a todos los niveles de masa, no sólo en b′.

**Qué es la simetría Z3 de la trinificación.** E6 contiene SU(3) × SU(3) × SU(3), y el 27 de E6
se parte en (3, 3̄, 1) + (1, 3, 3̄) + (3̄, 1, 3). La permutación cíclica de los tres SU(3) es una
simetría de E6: un elemento de orden 3 de su grupo de Weyl. Lleva el SU(3) del color al SU(3)
que contiene al débil (A. de Rújula, H. Georgi, S. Glashow, 1984).

**El obstáculo: el pegado.** Λ no es la suma de las cuatro copias de E6 por separado. Tiene 12
clases módulo M = copia 0 ⊕ copia 1 ⊕ copia 2 ⊕ copia 3 ⊕ plano 3: un Z2 × Z2 en la copia 0 y el
plano, por un **Z3 que pega las copias 1, 2 y 3 a la vez**. El vector de pegado g tiene, en cada
copia, la clase del peso ω₁ del 27: −ω₁, −ω₁ y +ω₁ (`test_glue_structure`). Esta estructura
**no depende del punto**: Λ sólo depende del giro, no del desplazamiento.

La permutación de la trinificación conserva la fase dentro de la copia 1. Pero en la clase de
pegado la multiplica por e^{±2πi/3}: la fase cambia en ±1/3 (`test_phase_tables_and_links`). Para
que la simetría sea de toda Λ hay que compensar ese ±1/3 con isometrías σ₂ y σ₃ de las copias 2
y 3 que conserven sus propias fases. Por tanto, el criterio sólo depende de las etiquetas de Kac
s₂ y s₃.

**Las tablas.** Para cada uno de los 139 puntos de Kac s, las isometrías de E6 que conservan la
fase 2V·z mueven la clase de pegado ω₁ en una fase que sale de una de estas listas:

* {0} en 120 puntos;
* {0, 1/3, 2/3} en 19 puntos.

Los elementos que además cambian ω₁ por −ω₁ (los «−W», con la conjugación de carga) dan:

* ninguno en 90 puntos;
* {0}, {1/3} o {2/3} en 10 puntos cada uno;
* las tres fases en 19 puntos.

El criterio pide que la suma con signos −φ₁ − φ₂ + φ₃ sea 0 módulo 1, con φ₁ la fase del
elemento de la copia 1 que lleva el color al débil.

**Comprobación independiente.** Una búsqueda directa entre las 103 680³ combinaciones
(1, σ₁, σ₂, σ₃, 1) sobre la red Λ de verdad, con aritmética exacta y vectorizada, coincide con
el criterio en los 12 pares probados (2 desplazamientos × 3 puntos × 2 pares). En el primer
punto de tres familias encuentra un σ₁ de **orden 3**: es la permutación de la trinificación.
Las series en coma flotante (p_L²/2, |p_R|²/2 ≤ 1,5) dan:

* diferencia color − débil ≤ 1,6·10⁻¹⁵ (relativa) donde hay simetría;
* entre 0,1 y 1,7 donde no la hay.

**Resultado** (`test_three_family_hits_are_universal`, `test_symmetry_found_and_failure_is_real`):

| | todos los (s₂, s₃) | puntos con ajuste de niveles | barrido R326 (y₀ = 0) | pares de tres familias |
|---|---|---|---|---|
| protegidos los dos pares | 4921 de 19 321 | 10 106 de 15 956 | 326 de 362 | **300 de 300** |
| sólo un par protegido | 600 | 3900 | 24 | – |
| ninguno | 13 800 | 1950 | 12 | – |

(Por desplazamiento; los tres dan los mismos números.) En el barrido R326 los 36 puntos sin
protección tienen s₂ y s₃ con todas las etiquetas múltiplos de 3. Es decir, g² actúa
trivialmente en las copias 2 y 3, y no queda nada que compense la fase.

**Teorema (dentro de la estructura de DKL de los sectores N = 2, como R255).** En cualquier
punto de un desplazamiento SU(3)³ que cumpla el criterio, el umbral del plano 3 del color y el
del débil son iguales a todos los niveles de masa. Por tanto, el plano 3 sólo cambia α_cuerda en
los 300 pares de tres familias de R326.

## R351 · Dónde falla, y qué clases de desplazamientos tienen el plano 3 universal

**Puntos no universales de verdad.** En 0000 | 000000 | 003000 (s₁ = 000100) el criterio falla
para el par (3, 1). La serie del color 3 menos la del débil vale hasta 9,2·10⁴, con un
coeficiente máximo del color de 9,5·10⁴. Los b′ del plano 3 de la copia 1 son:

* débil 33, color 2 = 33, color 3 = 6.

El color 2 conserva la igualdad (su par sí cumple el criterio). En 0000 | 030000 | 000000 son:

* débil 6, colores 33 y 33: **b′₃ − b′₂ = +27**, el signo que pedía R248.

Pero esos puntos tienen 12 familias netas, no 3. Siguiendo la regla de mente abierta, quedan
como pregunta abierta, no como defecto.

**Clasificación general.** Tomamos los 139 puntos de Kac de la copia 1 y cada par (SU(3), SU(2))
de su álgebra N = 1: son 42 pares (`test_class_table`). Una isometría que conserva la fase
lleva el álgebra de ⟨g²⟩ en sí misma, y cada factor simple a uno isomorfo. Por eso:

| clase | pares | plano 3 |
|---|---|---|
| color y débil en el mismo factor de ⟨g²⟩ | 18 | universal siempre (grupo de Weyl del factor) |
| en dos SU(3) de un SU(3)³ | 12 | depende del punto (criterio de R350) |
| color en un SU(5) y el SU(2) en el SU(2) aparte | 12 | ninguna simetría puede igualarlos |

La tercera clase aparece en los seis desplazamientos SU(5) × SU(2) de R325, con el **otro** SU(2)
de la copia 1. Ese SU(2) comparte con el color el SU(6) de ⟨g³⟩, así que ahí el plano 2 es
universal y el plano 3 puede separar. Es la situación opuesta a la de R331. En el barrido R326
hay **432 pares de tres familias** así (72 por desplazamiento). Los b′ exactos, en 6 muestras
(una por desplazamiento):

* plano 2: (débil, color) = (4, 4);
* plano 3: (débil, color) = (18, 9).

**b′₃ − b′₂ = −9: el signo malo otra vez.**

## R352 · La constante rígida del plano 2 del candidato k_Y = 5/3

**El cálculo.** `strings4d.plane_threshold` generaliza R255 al elemento g³ de orden 2.

* Λ₂ es la red que g³ deja fija: rango 24, determinante 4.
* Hay 9 clases sin torcer y 36 torcidas.
* El factor del lado derecho es c₃ = −4.
* La suma de Poisson da el factor de los sectores torcidos, κ = |c₃|/√4 = 2. Su signo se fija
  igualando el término sin masa a los b′ de `plane_betas`, y el código comprueba que es el mismo
  para los tres grupos.

El plano 2 tiene tres sectores: (1, g³), (g³, 1) y (g³, g³). El segundo y el tercero son
transformados T uno del otro. La integral se despliega en

  Δ_a = (1/6) ∫_F (d²τ/τ₂) [B^{(1,g³)} + B^{(g³,1)}(τ) + B^{(g³,1)}(τ + 1)] − (resta de b′),

con cuadratura de Gauss–Legendre por debajo de τ₂ = 1 y la integral exacta por encima, como en
R256. Se pasa a la convención de Kaplunovsky (M_cuerda = g·5,27·10¹⁷ GeV, la de la evolución)
sumando b′_a·C₀, con C₀ = log(8π e^{1−γ}/(3√3)) = 1,9991 (DKL).

**Resultado** (truncamiento p_L²/2, |p_R|²/2 ≤ 3; con ≤ 2 las diferencias cambian menos de
1,3·10⁻²). Orden (Y, débil, color):

| plano | b′ | Δ (convención de Kaplunovsky) |
|---|---|---|
| 2 | (4, 12, 4) | (6,059, 22,595, 6,059) |
| 3 | (17,1, 9, 9) | (26,212, 8,846, 8,846) |

* Plano 2: Δ₃ − Δ₂ = −16,536 = −8 × **2,0670**. El valor geométrico en T = U = ρ es
  2·(−log(|η(ρ)|⁴ Im ρ)) = 2,06704. El plano 2 rígido es un toro en su punto simétrico, lo
  único que permite un giro de orden 3 del plano. Lo mismo sale en otros dos puntos
  (R355: −16,53 = −8 × 2,067 y 66,13 = 32 × 2,066).
* Plano 2: Δ_Y = Δ₃ hasta el último decimal, el mismo integrando.
* Plano 3: color = débil, exacto (comparten el SU(5) de ⟨g²⟩). Y − débil = 17,37 = 8,1 × 2,144.
  No es exactamente b′X: no hay un único X.

**¿Puede cambiar el signo de R331? No.** El signo de Δ₃ − Δ₂ en el plano 2 es el de
b′₃ − b′₂ = −8, multiplicado por X = 2,067 > 0. No hay módulos T ni U (R233), así que no hay
valores que recorrer. Y aunque los hubiera, X ≥ 2,067 en todo el espacio de módulos de un toro:
ningún T, U cambia el signo.

## R353 · La evolución con las constantes rígidas (uno y dos lazos)

Sumando los dos planos (convención de Kaplunovsky), Δ = (32,27, 31,44, 14,90) para (Y, débil,
color). Es decir, x = −0,06 e y = −1,32, frente a los +3,24 y +1,73 necesarios. Con el contenido
del MSSM y M_SUSY = 1 TeV:

| | sin²θ_W | α_s(M_Z) | α_cuerda⁻¹ |
|---|---|---|---|
| un lazo, sin umbrales | 0,2155 | 0,210 | 23,4 |
| un lazo, umbrales rígidos | 0,2149 | 0,300 | 20,8 |
| dos lazos (R201), sin umbrales | 0,2178 | 0,235 | 22,4 |
| dos lazos (R201), umbrales rígidos | **0,2174** | **0,370** | 19,7 |
| medido | 0,2312 | 0,118 | – |

(Valores con truncamiento ≤ 2; con ≤ 3 cambian en la tercera cifra.) La parte masiva de los
sectores N = 1 (una constante por grupo) no está calculada. Los umbrales rígidos **empeoran**
α_s, como predecía R331.

## R354 · Pares de tres familias con el plano 3 no protegido (barrido acotado)

El criterio de R350 no depende de s₀. Fuera del barrido R326 (s₀ ≠ 0) fallan muchos más puntos:
1950 + 1950 + 1950 de los 15 956 de cada desplazamiento. `astra_line16_nonuniversal.py` los
recorre en orden aleatorio (semilla 20261216), por turnos entre los tres desplazamientos. Para
cada par de tres familias sin protección calcula los b′ exactos de los dos planos. Los datos
están en `nonuniversal` del JSON.

Resultado de la corrida acotada (`test_nonuniversal_sample`): 86 puntos recorridos y 45 pares
de tres familias sin protección. Número de pares según las diferencias b′₃ − b′₂ en cada plano:

| plano 2 \ plano 3 | −6 | −3 | −1 | +1 | +6 |
|---|---|---|---|---|---|
| −32 | 6 | 2 | – | – | 3 |
| −16 | – | – | 2 | 2 | 2 |
| −8 | 4 | – | 12 | 3 | 2 |
| **0** | – | – | – | 5 | **2** |

Por primera vez en pares de tres familias, **el plano 3 empuja en la dirección buena:
b′₃ − b′₂ = +6** en 9 de los 45. Además, en 7 pares el plano 2 tiene b′₃ = b′₂. Las dos cosas a
la vez ocurren en un solo punto, con sus dos pares de color: s₁ = 300100, s₀ = 4100,
s₂ = 101003, s₃ = 010003 (R356).

## R355 · Corrección de R256: la constante del plano 3 de P2 es −7,35

Al generalizar el cálculo a cualquier plano (`strings4d.plane_threshold`), el valor de P2 salió
el doble que en R256. La causa está en `r235_constant.plane3_thresholds`, que sumaba los
sectores de g² con un factor 1/6. Faltaban los de g⁴, que son sus conjugados y dan lo mismo. Con
ese factor el integrando tendía a b′/2 = 7,5 en vez de a b′ = 15, y la resta de DKL quitaba
sólo la mitad. Con el factor 1/3 = 2/6 correcto (ya en el código), el valor común del plano 3 de
P2 es

  Δ = −7,351 (truncamiento 3) y −7,31 (truncamiento 4), es decir, −0,585 en α⁻¹,

en la regularización de DKL. R256 daba −3,676 y −3,655. Las diferencias color − débil −
hipercarga siguen siendo 0 exactas (R255, R294), así que nada más cambia: sólo α_cuerda⁻¹, en
−0,29 más. El plano 2 de P2 sale también b′·X(ρ, ρ): Δ₂ − Δ_Y = −9,6 × 2,067
(`test_r256_factor_two`).

## R356 · Las constantes rígidas de los mejores pares no universales: el primer y > 0

`pair_thresholds` (truncamiento ≤ 2), en la convención de Kaplunovsky:

| punto (s₁; s₀ / s₂ / s₃) | par | plano 2: Δ₃ − Δ₂ | plano 3: Δ₃ − Δ₂ | y = (Δ₃ − Δ₂)/4π |
|---|---|---|---|---|
| 300100; 4100 / 101003 / 010003 | (5, 3) y (4, 3) | **0** (8,946 = 8,946) | +15,18 (= +6 × 2,53) | **+1,21** |
| 000103; 2200 / 101000 / 001002 | (5, 4) | −16,53 (= −8 × 2,067) | +15,18 (= +6 × 2,53) | −0,11 |
| 000103; 0140 / 020000 / 310000 | (5, 4) | −66,13 (= −32 × 2,066) | +15,18 | −4,05 |
| candidato k_Y = 5/3 (R352) | (3, 2) | −16,54 | 0 | −1,32 |

**Por qué el primero es distinto.** En el punto 300100; 4100 / 101003 / 010003, el color y el
débil están en factores distintos del grupo de ⟨g³⟩. Aun así, los b′ del plano 2 coinciden
(16/3) y los integrandos también, hasta el último decimal calculado. Así el plano 2, que en
todos los demás pares iba en contra (−8 o −32), aquí no estorba. Y el plano 3, no protegido,
aporta el signo bueno: +6 en b′ y X efectivo 2,53. Por qué coinciden en el plano 2 no está
demostrado: es una idea por comprobar (probablemente otra simetría del pegado, como R350 pero
para g³).

**Qué falta.** Para el ajuste completo hacen falta la hipercarga y su k_Y (etapa 2 de R327),
que dan x = (Δ₂ − Δ_Y)/4π. Se hizo en los tres mejores puntos (`astra_line15_stage2.stage2_point`,
límite de 20 000 nudos):

* en 300100; 4100 / 101003 / 010003, el par (5, 3) admite hipercarga sólo rompiendo un factor de
  la copia 3 (el 6 o el 7), y siempre con **k_Y = 17/3**. El par (4, 3) no admite ninguna (dos
  búsquedas llegaron al límite);
* en 000103; 2200 / 101000 / 001002 no hay hipercarga, ni con todo sin romper ni rompiendo un
  factor;
* el tercero (000100; 0220 / 310000 / 000111) no se terminó.

Constantes rígidas con la hipercarga de k_Y = 17/3 (`positive_y_point`):

| | plano 2 | plano 3 | total |
|---|---|---|---|
| b′ (Y, débil, color) | (−16/51, 16/3, 16/3) | (63/17, 3, 9) | |
| Δ, convención de Kaplunovsky | (−2,72, 8,95, 8,95) | (4,82, 2,54, 17,72) | |
| x = (Δ₂ − Δ_Y)/4π, y = (Δ₃ − Δ₂)/4π | | | x = 0,75, y = 1,21 |
| necesario para k_Y = 17/3 (un lazo, MSSM) | | | x = 18,97, y = 2,12 |

A un lazo da sin²θ_W = 0,110 (0,105 sin umbrales). α_s llega a un polo de Landau antes de M_Z,
así que α_cuerda⁻¹ = 8,9 no da un acoplamiento fuerte perturbativo. La evolución a dos lazos de
R201 supone k_Y = 5/3 y no se aplicó. **El signo de y ya es bueno, pero k_Y = 17/3 lo estropea
todo.** El problema vuelve a ser la normalización de la hipercarga, no los umbrales.

## Qué significa para el objetivo

* **Objetivo 1, cerrado.** La universalidad del plano 3 en los desplazamientos SU(3)³ es la
  simetría Z3 de la trinificación, completada por isometrías de las copias 2 y 3 que compensan
  la fase del pegado. Está demostrada a todos los niveles en los 300 pares de tres familias del
  barrido R326. **Falla** en una clase concreta de puntos (g² trivial en las copias 2 y 3, o
  s₀ ≠ 0 con fases incompatibles), y ahí el plano 3 deja de ser universal de verdad.
* **Objetivo 2, cerrado, negativo.** El plano 2 rígido es el toro geométrico en T = U = ρ, con
  X = 2,067 > 0. No hay módulos, y ningún valor de T, U cambiaría el signo. El obstáculo de R331
  es real en el candidato k_Y = 5/3: y = −1,32.
* **Objetivo 3.** En el candidato k_Y = 5/3 no hay cambio de signo. Aun así se calculó la
  evolución a dos lazos: sin²θ_W = 0,217 y α_s = 0,37 con los umbrales rígidos. En el par con
  y > 0 (k_Y = 17/3) sólo se pudo hacer a un lazo: sin²θ_W = 0,11, con α_s no perturbativo.
* **Objetivo 4 (opcional).** No se hizo: el tiempo se usó en R354–R356.
* **Puerta nueva.** Los puntos SU(3)³ sin protección con s₀ ≠ 0 son la primera clase con pares
  de tres familias **y** el plano 3 empujando en la dirección buena. Uno de ellos tiene ya
  **y = +1,21** (R356): el obstáculo de signo de R331 **no es universal**. Pero su hipercarga
  tiene k_Y = 17/3 y no unifica. Lo que falta ahora es un par con y > 0 **y** k_Y cerca de 5/3.
* La consistencia (anomalías, invariancia modular, quiralidad) no se toca. Las 12 familias de
  los puntos con b′₃ − b′₂ = +27 son una pregunta abierta, no un defecto.

## Siguiente paso

1. Terminar el barrido de los 5850 puntos SU(3)³ sin protección (s₀ ≠ 0; van 86): buscar pares
   de tres familias con b′₃ − b′₂ ≥ 0 en el plano 2 y +6 en el plano 3, y hacer la etapa 2 en
   todos ellos. La meta es un par con y > 0 **y** k_Y = 5/3.
2. Explicar por qué el plano 2 iguala color y débil en 300100; 4100 / 101003 / 010003, que
   están en factores distintos de ⟨g³⟩ (¿otra simetría de pegado, como R350, para g³?).
3. Demostrar que el plano 2 rígido es siempre b′ × X(ρ, ρ). Por ahora está comprobado en
   cuatro puntos (el candidato, dos de R356 y P2).
4. Hipercarga en los 629 pares que faltan de R327 (no se hizo en esta sesión).

## Límites

* Todo vale dentro de la estructura de DKL de los sectores N = 2 (el lado derecho es una
  constante por la theta del plano), como en R255–R256. El criterio de R350 es suficiente; que
  su fallo implique no universalidad está comprobado numéricamente en 12 pares, no demostrado.
* Constantes rígidas con truncamiento p_L²/2, |p_R|²/2 ≤ 2 o 3 (las diferencias cambian
  ≲ 2·10⁻²).
* La parte masiva de los sectores N = 1 no está calculada.
* La conversión a la convención de Kaplunovsky usa la constante de DKL, C₀ = 1,9991. Otra
  definición de M_cuerda movería Δ₃ − Δ₂ en (b′₃ − b′₂) × (cambio de C₀): una corrección pequeña
  frente a las diferencias de signo de esta nota.
* R354: barrido acotado y aleatorio, no exhaustivo.
* Sólo primos 2 y 3.

## Referencias

* L. Dixon, V. Kaplunovsky, J. Louis, Nucl. Phys. B355 (1991) 649 (umbrales en orbifolds).
* V. Kaplunovsky, arXiv:hep-th/9205070 (escala de cuerda y umbrales).
* E. Kiritsis, C. Kounnas, P. M. Petropoulos, J. Rizos, Nucl. Phys. B483 (1997) 141,
  arXiv:hep-th/9608034 (universalidad de umbrales N = 2).
* A. de Rújula, H. Georgi, S. Glashow, «Trinification of all elementary particle forces», en
  *Fifth Workshop on Grand Unification* (World Scientific, 1984) (trinificación SU(3)³ ⊂ E6).
* R. Slansky, Phys. Rept. 79 (1981) 1 (subgrupos maximales de E6).
