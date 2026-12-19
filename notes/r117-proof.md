# R275–R277 · ¿Por qué s ≡ t (mod 3)? Obstrucciones a una demostración estructural

Registros R275, R276 y R277. Siguen la línea de Astra (#130) mientras Astra está desconectada
(dirección del propietario, 15 de diciembre de 2026). Autor `opus-5.5-high`, 16 de diciembre de
2026. Continúa [hidden-neutral-scan.md](hidden-neutral-scan.md) (R117) y
[astra-line13.md](astra-line13.md) (R240). Test: `tests/test_r117_proof.py` (unos 20 s).

**Resultado: no hay demostración.** Esta nota descarta tres rutas candidatas, cada una con el
contraejemplo más pequeño que encontramos. La regla sigue siendo un **resultado exhaustivo
comprobado por código** en los 389 puntos con y₀ = 0 (R117), no un teorema.

## La regla, desde lo básico

s es el número neto de dobletes de quarks del primer SU(2) visible, (3,2) menos (3̄,2), y t el
del segundo. Un bidoblete (3,2,2) cuenta 2 para cada uno. R117 vio que s − t es múltiplo de 3 en
los 389 puntos (y₂, y₃) con la copia 0 sin desplazar (y₀ = 0) y en sus tres imágenes minúsculas
(R240), y en ningún otro y₀.

El espectro quiral es una suma de cuatro sectores: el sector sin giro, g (con g⁵), g² (con g⁴) y
g³. Cada sector da su propio (s_k, t_k), y s = Σ s_k.

## R275 · La regla mezcla sectores de forma irreducible (numérico, exhaustivo en y₀ = 0)

* **El sector sin giro no cuenta.** Sus estados sin masa son raíces de E₆⁴, y solo las raíces de
  la copia 1 llevan carga visible. Su (s, t) vale siempre (−1, −1), sea cual sea el
  desplazamiento oculto (test `test_untwisted_sector_is_constant`). Toda la información está en
  los tres sectores con giro.
* **Restos por sector.** Sea r_k = (s_k − t_k) mod 3 para k = g, g², g³. En los 389 puntos
  salen los **nueve** tríos con r_g + r_{g²} + r_{g³} ≡ 0, y ningún otro:

  | (r_g, r_{g²}, r_{g³}) | puntos |
  |---|---|
  | (0, 0, 0) | 209 |
  | (1, 2, 0) y (2, 1, 0) | 42 + 42 |
  | (1, 0, 2) y (2, 0, 1) | 30 + 30 |
  | (0, 1, 2) y (0, 2, 1) | 12 + 12 |
  | (1, 1, 1) y (2, 2, 2) | 6 + 6 |

  La regla es por tanto **una sola relación lineal** entre los tres sectores con giro: cualquier
  pareja de sectores es libre. Un argumento sector por sector, o que use solo los sectores
  g y g³ (el Z₂) o solo g² (el Z₃), no puede funcionar.
* **El contraejemplo más pequeño** solo desplaza una copia oculta: y₀ = 0, y₂ = 0,
  y₃ = Kac (0,0,1,0,1,0). Por sector (s, t) = (−1,−1), (−2,0), (−3,1), (0,0); total (−6, 0).
  Restos (0, 1, 2, 0) (`test_minimal_sector_counterexample`).

Lectura (**heurística**): una demostración tiene que ver la función de partición entera, como
la invariancia modular (las trazas de g, g², g³ se relacionan por S y T de SL(2, ℤ)), no un
sector aislado.

## R276 · La trialidad de SO(8) de la copia 0 no es el mecanismo (numérico)

Con y₀ = 0 la copia 0 conserva SO(8) entero, y SO(8) tiene una simetría de orden 3, la
trialidad, que permuta sus tres representaciones de dimensión 8. Era la candidata natural a un
ℤ₃. No funciona:

* el desplazamiento y₀ = (0,3,0,0) está en el nodo central del diagrama de D₄, que la
  trialidad deja fijo, y **rompe la regla en 120 de sus 362 puntos**. El más pequeño:
  y₂ = (0,1,0,0,0,0), y₃ = (1,0,0,0,0,1), (s, t) = (−2, −10); todo el desajuste viene del
  sector g, (0, −8);
* y₀ = (0,0,0,2) (orden 3) la rompe en 204 de 431 puntos; el más pequeño: y₂ = (0,0,0,1,0,0),
  y₃ = (0,1,0,0,0,0), (s, t) = (−1, −2), solo con el sector g distinto de cero.

Los dos están en `test_minimal_copy0_failures`. Además, la trialidad actúa solo en la copia 0, y
s y t son visibles (copia 1): no podría relacionarlos sin mover también la copia 1.

**Lo que sí da la red (R240).** ω (las etiquetas 0006, 0060, 6000) está en el dual de Γ^g con
ω² = 1. Eso explica por qué esos tres y₀ dan el mismo (s, t) que y₀ = 0, pero no la regla
misma: reduce los cuatro y₀ buenos a uno solo. (0,3,0,0) no está en el dual, y por eso puede
cambiar el espectro.

## R277 · La identidad de Green–Schwarz reduce la regla a los leptones (argumento)

Para todo vector x que conmuta con SU(3) × SU(2)_s × SU(2)_t, las anomalías mixtas
A_s(x) = Σ n · T(2) · d_c · d_t · (x·p) y A_t(x) son iguales: las dos valen la contribución de
Green–Schwarz, o cero para un x no anómalo (para x en un Cartan oculto no abeliano son las dos
cero). Aquí n es la multiplicidad neta, T(2) = 1/2, y d_c, d_t son las dimensiones bajo color y
el otro SU(2).

Si existiera x con x·p ≡ ±1/3 (mod 1) en los tripletes y antitripletes de color (es decir,
e^{2πi x·H} igual al centro ℤ₃ del color, como hace la hipercarga con Y_Q = 1/6), entonces el
factor d_c = 3 daría 3·(x·p) ≡ ±1 (mod 3) y

  2A_s(x) ≡ s + L_s(x) (mod 3),

con L_s(x) = Σ n·d_t·(x·p) sobre los dobletes **sin color**. Igual para t. Entonces

  s − t ≡ L_t(x) − L_s(x) (mod 3).

La regla equivale a que los dobletes sin color cumplan su propia congruencia. Las cargas x·p de
los leptones son enteras, pero nada obliga a que sean múltiplos de 3. Este es el paso que falta.
Con las dos U(1) visibles ya falló en R117. Con las U(1) ocultas no lo hemos probado
(**idea por comprobar**).

## Qué falta

* Probar la ruta de R277 con todas las U(1) sin romper (22 cargas): resolver por punto el sistema
  de congruencias para x y medir L_s − L_t mod 3.
* Una ruta modular: escribir los tres sectores con giro como transformadas S/T de la traza con
  g insertado y buscar una identidad mod 3 de las funciones theta de E₆ (el discriminante de E₆
  es ℤ₃).

## Límites

* Solo el índice quiral neto, como en R117.
* Las tablas de restos usan datos de un barrido de trabajo (389 puntos con y₀ = 0 y 793 con
  y₀ = 0300, 0002), por el camino rápido de R114. Los contraejemplos están en el test.
* Primos 2 y 3 solamente.
