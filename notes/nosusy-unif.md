# R370–R374 · Unificación sin supercompañeros: ¿mejor o peor?

Registros R370 a R374. Autor `opus-5.5-high`, 16 de diciembre de 2026. Sigue la dirección del
propietario de ese día: la supersimetría de la hoja de mundo se queda; la supersimetría del
**espacio-tiempo** (los supercompañeros) no está medida, así que no debe condicionarnos.
Continúa [astra-line15.md](astra-line15.md) (R325–R331), [astra-line14.md](astra-line14.md)
(R245–R248), [astra-line13.md](astra-line13.md) (R240–R242) y [verify-unif.md](verify-unif.md)
(R280–R284).

Issues: #430 (R370), #431 (R371), #432 (R372), #433 (R373), #434 (R374).

Código: `src/strings4d/nosusy_unif.py`. Tests: `tests/test_nosusy_unif.py` (10 tests, unos 10 s).
Tablas: `scripts/nosusy_unif_table.py` (unos 16 min).

## En pocas palabras (divulgación)

Hay tres fuerzas en el Modelo Estándar: la fuerte (color, SU(3)), la débil (SU(2)) y la
hipercarga (U(1)). Cada una tiene una «constante de acoplamiento» α que mide su intensidad. Las
α no son fijas: cambian lentamente con la energía, porque las partículas virtuales las apantallan
o las refuerzan. La teoría de cuerdas dice que, a la **escala de cuerda** (unos 3·10¹⁷ GeV,
cien mil billones de veces la energía del LHC), las tres deben valer lo mismo, salvo dos
correcciones:

* un **nivel** k para cada fuerza: el número por el que se multiplica su α⁻¹. Para el color y el
  débil es 1. Para la hipercarga es k_Y, y en la GUT «de libro» k_Y = 5/3;
* unos **umbrales de cuerda** Δ: pequeñas correcciones que vienen de las infinitas partículas
  pesadas de la cuerda.

Hasta ahora la línea de Astra suponía supercompañeros a 1 TeV. Con ellos, a los modelos de tres
familias les falta un empujón x ≈ +3,2 en la diferencia débil–hipercarga y otro y ≈ +1,7 en la
diferencia fuerte–débil, y los umbrales de cuerda de esos modelos empujan **al revés** (R331).

Aquí quitamos los supercompañeros: el universo es sólo el Modelo Estándar hasta una escala M_S, y
la supersimetría (si existe) aparece por encima. Probamos M_S desde 1 TeV hasta la propia escala
de cuerda.

**Resultado.** Quitar la supersimetría reduce un poco el empujón fuerte–débil (y baja de 1,7 a
0,7 a un lazo, de 2,3 a 1,5 a dos lazos) pero **multiplica por casi cuatro** el empujón
débil–hipercarga (x sube de 3,2 a 11,9 con k_Y = 5/3). Los dos siguen siendo **positivos**: el
signo del obstáculo no cambia. Ningún modelo de la línea (P2, el nuevo k_Y = 5/3, los de R327 ni
las 58 filas de R248) se arregla para ninguna M_S. En conjunto, **sin supersimetría es peor**.

Lo que sí cambia: con sólo el Modelo Estándar, la hipercarga se encontraría con la fuerza débil
justo en la escala de cuerda si **k_Y ≈ 1,26** (casi 5/4) en vez de 5/3. Pero todos los modelos de
esta construcción tienen k_Y ≥ 5/3 (R330), así que ese número no está disponible.

Confianza: los números de la evolución están **comprobados con código** (un lazo exacto; dos
lazos con las fórmulas de libro). La parte sobre qué umbrales sobreviven sin supersimetría es un
**argumento físico**.

## Lo básico: la fórmula

A un lazo, para a = Y, 2, 3:

  α_a⁻¹(M_Z) = k_a·(α_cuerda⁻¹ + Δ_a/4π) + (b_a/2π)·ln(M_cuerda/M_Z).

* M_Z = 91,19 GeV es la masa del bosón Z, donde se miden las α:
  α_em⁻¹ = 127,95, sin²θ_W = 0,2312, α_s = 0,118 (PDG).
* b_a es el coeficiente de evolución: cuenta, con signo, las partículas que sienten la fuerza a.
  En el Modelo Estándar (b_Y, b_2, b_3) = (41/6, −19/6, −7). En el MSSM (11, 1, −3). Un signo
  negativo quiere decir que la fuerza se hace **más débil** al subir de energía (libertad
  asintótica).
* ln es el logaritmo natural. Entre M_Z y 3·10¹⁷ GeV, ln(3·10¹⁷/91) ≈ 35,7.
* M_cuerda = g_cuerda × 5,27·10¹⁷ GeV, con g² = 4π·α_cuerda (Kaplunovsky, hep-th/9205070).

Para comparar con R248 definimos los empujones necesarios con la hipercarga normalizada a nivel 1
(α_Y⁻¹/k_Y) y la convención Δ_Y = 0, que sólo fija α_cuerda:

  x = (Δ₂ − Δ_Y)/4π = α₂⁻¹ − α_Y⁻¹/k_Y e y = (Δ₃ − Δ₂)/4π = α₃⁻¹ − α₂⁻¹,

las dos en M_cuerda, subiendo desde M_Z los valores **medidos**.

**Ejemplo a mano (Modelo Estándar puro, un lazo).** En M_Z: α₂⁻¹ = 127,95 × 0,2312 = 29,58 y
α₃⁻¹ = 1/0,118 = 8,47. Al subir, α₂⁻¹ aumenta 19/6 ÷ 2π = 0,504 por unidad de logaritmo y α₃⁻¹
aumenta 7 ÷ 2π = 1,114. Las dos se cruzan cuando 29,58 + 0,504·L = 8,47 + 1,114·L, es decir
L = 21,11/0,610 = 34,6. Eso es μ = 91·e^34,6 ≈ 1·10¹⁷ GeV, con α⁻¹ ≈ 47. Con g² = 4π/47, la
escala de cuerda es g × 5,27·10¹⁷ ≈ 2,7·10¹⁷ GeV: un factor 2,7 por encima del cruce. Como
α₃⁻¹ crece más deprisa, en M_cuerda la fuerte ya es más débil que la débil, y la diferencia es
y ≈ 0,61 × ln 2,7 ≈ +0,6. Es positiva: el mismo signo que con supersimetría.

## Montaje del cálculo

* **Por debajo de M_S:** Modelo Estándar con un doblete de Higgs. De los exóticos ligeros sólo
  quedan sus **fermiones** (sus escalares cogen masas ~M_S). Un par vectorial de fermiones aporta
  2/3 de lo que aporta el supermultiplete.
* **Por encima de M_S:** MSSM, más los supermultipletes completos de los exóticos.
* **M_S ≥ M_cuerda:** Modelo Estándar puro hasta la escala de cuerda (la fila «sin SUSY»).
* Cambio de esquema MS-bar → DR-bar en M_S (o en M_cuerda si no hay supersimetría), α⁻¹ cambia
  en C(G)/12π.
* Dos lazos: Machacek–Vaughn (Modelo Estándar) y Martin–Vaughn (MSSM, hep-ph/9311340), Yukawa
  del top a un lazo dentro de su evolución, integrador RK4 de `strings4d.gauge_running`. Los
  exóticos entran sólo a un lazo.
* M_cuerda autoconsistente (punto fijo en α_cuerda).

Controles: con M_S = 1 TeV se reproducen R248 (x, y) = (3,2396, 1,7255) a un lazo y R283
(2,86, 2,31) a dos lazos, y el k_Y ≈ 1,458 de R242 (`test_reproduces_r248_and_r283`,
`test_ky_star`).

## R370 · Sin supercompañeros, y baja pero x sube mucho (numérico)

k_Y = 5/3. Empujones necesarios (x, y) y predicción sin umbrales (sin²θ_W, α_s) en función de M_S:

| M_S (GeV) | M_cuerda | x 1L | y 1L | x 2L | y 2L | sin²θ_W 1L | α_s 1L | sin²θ_W 2L | α_s 2L |
|---|---|---|---|---|---|---|---|---|---|
| 10³ | 3,97·10¹⁷ | 3,24 | 1,73 | 2,86 | 2,31 | 0,2155 | 0,210 | 0,2177 | 0,235 |
| 10⁴ | 3,89·10¹⁷ | 3,83 | 1,65 | 3,50 | 2,26 | 0,2126 | 0,224 | 0,2146 | 0,259 |
| 10⁶ | 3,74·10¹⁷ | 5,02 | 1,50 | 4,76 | 2,15 | 0,2069 | 0,258 | 0,2085 | 0,323 |
| 10⁸ | 3,61·10¹⁷ | 6,21 | 1,36 | 6,00 | 2,03 | 0,2011 | 0,304 | 0,2025 | 0,428 |
| 10¹⁰ | 3,49·10¹⁷ | 7,40 | 1,22 | 7,23 | 1,91 | 0,1953 | 0,372 | 0,1965 | 0,648 |
| 10¹² | 3,38·10¹⁷ | 8,59 | 1,07 | 8,46 | 1,79 | 0,1895 | 0,478 | 0,1906 | 1,63 |
| 10¹⁴ | 3,28·10¹⁷ | 9,79 | 0,93 | 9,68 | 1,67 | 0,1836 | 0,671 | — | — |
| 10¹⁶ | 3,19·10¹⁷ | 10,98 | 0,79 | 10,90 | 1,55 | 0,1778 | 1,13 | — | — |
| sin SUSY | 3,13·10¹⁷ | 11,88 | 0,69 | 11,81 | 1,46 | 0,1735 | 2,27 | — | — |

(«—»: sin solución perturbativa a dos lazos; la fuerza fuerte tendría un polo de Landau.)

* y baja al subir M_S, pero **nunca llega a cero**: su mínimo es el Modelo Estándar puro, +0,69
  a un lazo y +1,46 a dos lazos.
* x crece de forma monótona: de 3,24 a 11,88. La suma x + y, la combinación que controla el
  obstáculo de R331, pasa de 4,97 a 12,57.
* Sin umbrales, la predicción empeora en las dos magnitudes: sin²θ_W se aleja de 0,2312 y α_s se
  dispara.

**Por qué y nunca cambia de signo.** y(M_cuerda) = [α₃⁻¹ − α₂⁻¹](M_Z) + Σ (b₂ − b₃)/2π × (tramo
de logaritmo). La diferencia b₂ − b₃ vale 23/6 ≈ 3,83 en el Modelo Estándar y 4 en el MSSM: positiva
en los dos casos, y algo menor sin supersimetría. Por eso quitar los supercompañeros baja y, pero
para hacerlo ≤ 0 haría falta M_cuerda ≤ 1·10¹⁷ GeV (un lazo) o ≤ 3·10¹⁶ GeV (dos lazos), es decir
g_cuerda ≲ 0,19 (α_cuerda⁻¹ ≳ 350), o materia ligera nueva con color.

## R371 · Qué k_Y haría falta: unos 1,26 (numérico)

Para cada M_S buscamos el k_Y* que hace que α_Y⁻¹/k_Y y α₂⁻¹ coincidan exactamente en M_cuerda
(x = 0), y miramos cuánto se queda fuera el color.

| M_S (GeV) | k_Y* 1L | y que sobra 1L | α_s con k_Y* 1L | k_Y* 2L | y 2L | α_s 2L |
|---|---|---|---|---|---|---|
| 10³ | 1,458 | 1,68 | 0,147 | 1,475 | 2,27 | 0,163 |
| 10⁶ | 1,392 | 1,45 | 0,142 | 1,401 | 2,09 | 0,159 |
| 10¹⁰ | 1,330 | 1,14 | 0,136 | 1,333 | 1,84 | 0,153 |
| 10¹⁴ | 1,285 | 0,85 | 0,131 | 1,286 | 1,58 | 0,147 |
| 10¹⁶ | 1,267 | 0,70 | 0,129 | 1,267 | 1,46 | 0,144 |
| sin SUSY | **1,2555** | 0,60 | **0,127** | **1,2554** | 1,37 | **0,142** |

* **Con el Modelo Estándar puro, k_Y ≈ 1,26 (cerca de 5/4) hace que la hipercarga y la fuerza
  débil se encuentren en la escala de cuerda.** Entonces sin²θ_W sale bien y la predicción de α_s
  es 0,127 a un lazo y 0,142 a dos lazos (el valor medido es 0,118). Sin supersimetría y con
  k_Y* el desajuste del color es **menor** que en el MSSM con k_Y*: 0,142 frente a 0,163 a dos
  lazos.
* Si en vez de M_cuerda se pide que las tres se encuentren donde se cruzan α₂ y α₃: el cruce está
  en 1,0·10¹⁷ GeV (un lazo) o 3,0·10¹⁶ GeV (dos lazos), con k_Y = 1,29 o 1,34
  (`test_sm_crossing_below_string_scale`). Está por debajo de la escala de cuerda en un factor
  2,7 o 9.
* **Pero ningún modelo de esta construcción tiene k_Y < 5/3** (R242, R330: k_min ≥ 5/3 en los 43
  embebimientos). k_Y ≈ 1,26 queda como pregunta abierta: haría falta otra construcción, o una
  hipercarga distinta.

## R372 · Ningún modelo entra en el cono de umbrales, para ninguna M_S (numérico)

Forma de referencia (R233, R248): Δ_a = b′_a⁽²⁾X₂ + b′_a⁽³⁾X₃ más una parte universal. Con
X₂, X₃ ≥ 0, que es lo que da la referencia geométrica (X ≈ 2–16), (x, y) tiene que caer en el
cono que generan las columnas c_i = (b′₂ − b′_Y, b′₃ − b′₂)⁽ⁱ⁾.

| modelo | k_Y | M_S | x | y | X₂ | X₃ |
|---|---|---|---|---|---|---|
| P2 | 5/3 | 10³ / sin SUSY (1L) | 3,24 / 11,88 | 1,73 / 0,69 | −4,2 / −15,6 | (y imposible) |
| nuevo 5/3 | 5/3 | 10³ (1L) | 3,24 | 1,73 | −2,71 | −7,70 |
| nuevo 5/3 | 5/3 | 10¹⁰ (1L) | 7,40 | 1,22 | −1,91 | −13,37 |
| nuevo 5/3 | 5/3 | sin SUSY (1L) | 11,88 | 0,69 | −1,08 | −19,50 |
| nuevo 5/3 | 5/3 | sin SUSY (2L) | 11,81 | 1,46 | −2,29 | −20,58 |
| R327 | 19/9 | 10³ / sin SUSY (1L) | 7,98 / 19,51 | 1,80 / 0,76 | −2,8 / −1,2 | −34,0 / −67,9 |
| R327 | 8/3 | 10³ / sin SUSY (1L) | 11,66 / 25,48 | 1,88 / 0,83 | −3,0 / −1,3 | −90,4 / −191,3 |

* P2: ningún plano mueve y. El plano 2 tiene b′ = (48/5, 0, 0) y el plano 3 es universal
  (R294). Haría falta y = 0, y los datos piden y > 0 para toda M_S.
* Candidato k_Y = 5/3 nuevo: X₂ y X₃ son negativos para toda M_S. Sin supersimetría X₂ se acerca
  a 0 (porque y baja), pero |X₃| se multiplica por 2,5 (porque x + y crece).
* Las 58 filas de R248 quedan **todas** fuera del cono en M_S = 10³, 10⁶, 10¹⁰, 10¹⁴ GeV y sin
  SUSY, a un lazo (`test_no_model_enters_the_threshold_cone`).
* **El signo del obstáculo de R331 no cambia.** 4π(x + y) = (b′₂ − b′_Y)⁽³⁾X₃ sigue pidiendo
  X₃ < 0 en el candidato, y el caso Georgi–Glashow sigue siendo imposible para cualquier X.

## R373 · Qué parte de los umbrales sobrevive sin supersimetría (argumento físico)

El cálculo DKL (Dixon–Kaplunovsky–Louis) de los umbrales usa sectores con N ≥ 1 en cuatro
dimensiones: los sectores N = 1 no aportan nada que dependa de los módulos, y los N = 2 aportan
b′_a × (función de los módulos). Distinguimos dos regímenes.

1. **M_S ≪ M_cuerda** (ruptura «suave», por ejemplo por términos F de un sector oculto). Los
   estados de cuerda masivos siguen siendo casi supersimétricos: sus desdoblamientos son ~M_S,
   mucho menores que su masa. La fórmula de umbrales no cambia; sólo cambia la evolución por
   debajo, que es lo que calcula R370.
2. **M_S ≈ M_cuerda** (la propia construcción rompe la supersimetría, por ejemplo con un giro
   derecho sin gravitino sin masa, o un Scherk–Schwarz de radio de cuerda). Ahí la derivación DKL
   **deja de valer**: no hay sectores N = 1, los N = 2 pasan a ser N = 0 y el integrando ya no es
   la constante b′. Lo que sí sobrevive:
   * **Los ceros de teoría de grupos.** Si dos grupos están en el mismo factor simple del álgebra
     gauge de un sector, ese sector les da el mismo umbral, con o sin supersimetría. Así, el
     plano 2 de P2 (color y débil en un SO(10), R231/R284) y el plano 3 del candidato (los dos en
     un SU(5), R325) siguen sin separar el color del débil.
   * **La universalidad del plano 3 de P2 (R294)** es una identidad entre series theta de la red
     izquierda, coset a coset. Si la ruptura actúa sólo sobre los movedores derechos y no mezcla
     los cosets, cada coset se multiplica por un factor derecho distinto, pero el factor izquierdo
     sigue siendo cero. Es una idea por comprobar en un modelo concreto.
   * **El signo del plano 2 en el candidato.** Ahí el color está en SU(6) (C = 6) y el débil en
     SU(2) (C = 2). La parte vectorial de b′₃ − b′₂ es −2(6 − 2) = −8, que es **todo** el valor:
     los hipermultipletes se cancelan (`test_candidate_plane2_split_is_pure_vector`). Sin
     supersimetría el término de los bosones gauge es −11/3·C en vez de −2·C: más negativo. El
     signo malo se refuerza.
   * Aquí no hay módulos T (R233), así que los umbrales son constantes en los dos regímenes.

   Referencia del contexto, citada de memoria (comprobar): C. Angelantonj, I. Florakis,
   M. Tsulaia, arXiv:1407.8023, sobre la universalidad de los umbrales en vacíos heteróticos no
   supersimétricos.

**Conclusión de R373:** quitar la supersimetría no da ningún mecanismo que invierta el signo.
Donde el signo depende sólo de teoría de grupos o de la parte vectorial, se conserva o empeora.

## R374 · P2 con sus exóticos de verdad: peor (numérico, con las hipótesis de R226)

Añadimos los 125 estados vectoriales pesados del vacío de R175/R226 (masas tropicales,
normalización de cuerda, entre 1,2·10¹⁰ y ~3·10¹⁷ GeV). Por debajo de M_S sólo cuentan sus
fermiones.

* M_S ≤ 10⁶ GeV: al subir los valores medidos, algún α⁻¹ se hace negativo antes de M_cuerda.
  **No hay solución perturbativa**, como en R226.
* M_S = 10¹⁰ GeV: x = 7,9 e y = 7,4. Sin SUSY: x = 11,7 e y = 4,5. Sin SUSY y con el par Q a 1 TeV, x baja
  hasta 1,8 pero y sube a 8,1.
* Los 32 dobletes (1,2)₀ hacen que la débil sea más débil arriba, y eso aumenta el y necesario.
  P2 no tiene ningún plano que mueva y (`test_p2_real_exotics_make_it_worse`).
* Advertencia: el vacío de R175 se construyó con D-planitud y un término de Fayet–Iliopoulos
  supersimétricos. Si M_S ≈ M_cuerda, esas masas son sólo una estimación.

## Respuesta directa

1. **¿Ayuda quitar la supersimetría?** **No.** El empujón fuerte–débil (y) baja hasta un 60 % a
   un lazo y un 37 % a dos lazos, pero el empujón débil–hipercarga (x) se multiplica por 3,7 con
   k_Y = 5/3, y más con los k_Y mayores de R247/R327. La suma x + y pasa de 4,97 a 12,6.
2. **¿Cambia el signo del obstáculo?** **No.** y > 0 y x > 0 para toda M_S entre 1 TeV y la
   escala de cuerda, a uno y dos lazos. Los ceros de teoría de grupos y el signo vectorial del
   plano 2 del candidato no dependen de la supersimetría.
3. **¿Qué k_Y haría encontrarse el Modelo Estándar puro en M_cuerda?** **k_Y ≈ 1,26** (1,2555 a
   un lazo, 1,2554 a dos), cerca de 5/4. Entonces sin²θ_W sale exacto y α_s = 0,127 (un lazo) o
   0,142 (dos lazos), todavía por encima del 0,118 medido. Si las tres se encuentran en el cruce
   α₂ = α₃ (por debajo de M_cuerda), k_Y = 1,29–1,34. Los modelos de la construcción tienen
   k_Y ≥ 5/3, así que esto queda como pregunta abierta: buscar hipercargas con k_Y < 5/3 en otra
   construcción.

## Límites

* La línea sibling que calcula la constante de verdad del plano 2 (astra-line16) no había subido
  nada cuando se escribió esta nota. Si esa constante cambia el signo del plano 2, R372 hay que
  rehacerlo con el valor nuevo; R370 y R371 no dependen de ella.
* Exóticos ligeros: sólo para P2 (R226). En el candidato nuevo y en las filas de R248 no hay
  espectro de masas calculado, y suponemos todos los exóticos en M_cuerda.
* Todos los supercompañeros en una sola escala M_S. No se probó Split SUSY (gauginos y higgsinos
  ligeros).
* El 5,27·10¹⁷ de Kaplunovsky se deriva en DR-bar con supersimetría. En el régimen M_S ≈ M_cuerda
  su constante puede cambiar. Un factor 2 en M_cuerda mueve y en 0,61·ln 2 ≈ 0,4: no cambia el
  signo.
* La forma Δ = Σ b′X con X > 0 es la referencia geométrica, no un cálculo de las constantes.
* Sólo primos 2 y 3 en los modelos.

## Referencias

* V. Kaplunovsky, arXiv:hep-th/9205070 (escala de cuerda y umbrales).
* L. Dixon, V. Kaplunovsky, J. Louis, Nucl. Phys. B355 (1991) 649 (umbrales en orbifolds).
* S. P. Martin, M. T. Vaughn, Phys. Rev. D50 (1994) 2282, arXiv:hep-ph/9311340 (β a dos lazos).
* M. E. Machacek, M. T. Vaughn, Nucl. Phys. B222 (1983) 83; B236 (1984) 221 (β a dos lazos,
  Modelo Estándar).
* K. R. Dienes, Phys. Rept. 287 (1997) 447, arXiv:hep-th/9602045 (unificación en cuerdas, niveles
  no canónicos).
* C. Angelantonj, I. Florakis, M. Tsulaia, arXiv:1407.8023 (umbrales no supersimétricos; citado
  de memoria).
