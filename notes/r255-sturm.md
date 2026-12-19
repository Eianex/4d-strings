# R294–R295 · Por qué el umbral del plano 3 es universal: cotas de Sturm y la simetría que lo explica

Registros R294 y R295 (issue #363). Autor `opus-5.5-high`, 16 de diciembre de 2026. Sigue
[r235-constant.md](r235-constant.md) (R255–R256), línea de Astra (#130).

Código: `src/strings4d/r255_sturm.py`. Test: `tests/test_r255_sturm.py` (unos 4–5 min; usa la
preparación de P2 de `tests/test_astra_line12.py`).

## Resumen

* **R294 (numérico exacto + teorema de Sturm):** la identidad de R255 vale **a todos los
  niveles de masa**, no sólo hasta p_L² ≤ 10. Clase a clase, el sector sin torcer (1, g²) es un
  producto de series theta cortas, una por copia de E6, con una fase. Cada pieza que hace falta
  es una forma modular de peso y nivel conocidos. Se anula exactamente hasta su cota de Sturm, así
  que se anula idénticamente. Vale para las dos diferencias, color − débil y débil − Y. Los otros
  siete sectores se obtienen por transformaciones modulares (S y T), así que también son 0.
* **R295 (numérico exacto):** la simetría que intercambia Q_c² y Q_w² existe y es explícita. Es
  un automorfismo de la red Λ que actúa **a la vez sobre las copias 1, 2 y 3** de E6 (sin
  permutarlas) y deja fijos la copia 0 y el plano 3. En la copia 1 es una involución que **no está
  en el grupo de Weyl de E6**: es −1 por un elemento de Weyl, es decir, incluye la conjugación de
  carga de E6 (27 ↔ 27̄). Por eso R235, que buscó sólo en el grupo de Weyl, no la encontró. Para
  débil − Y **no puede existir** un automorfismo así, porque la normalización de Y es irracional.
  Allí la anulación es una identidad entre productos de formas modulares de copias distintas,
  demostrada por Sturm.

## Las ideas, desde lo básico

**Qué hay que demostrar.** En el sector (1, g²) el integrando del umbral es

  B_a(τ) = c · η(τ)⁻²⁴ · Σ_{p ∈ Λ} e^{2πi W·p} Q_a(p)² q^{p_L²/2} q̄^{|p_R|²/2} (+ el término 1/τ₂),

con q = e^{2πiτ}, Λ la red de 24 dimensiones que g² deja fija y W el desplazamiento de g² (ver
[r235-constant.md](r235-constant.md)). Queremos probar que B_color = B_débil y que
B_débil = B_Y para **todo** τ, es decir, que la serie con la inserción
P = Q_c² − Q_w² (o P = Q_w²/4 − Q_Y²/k_Y, con k_Y = 5/3) es idénticamente 0.

**Paso 1: partir la red en trozos.** Λ contiene la red
M = L₀ ⊕ L₁ ⊕ L₂ ⊕ L₃ ⊕ (plano 3), donde L_j son los vectores de Λ que viven sólo en la copia j.
L₁, L₂ y L₃ son redes E6 completas (rango 6, determinante 3). L₀ tiene rango 4 y determinante 4.
Λ es la unión de 12 clases δ + M. En cada clase la suma se factoriza:

  Σ_{p ∈ δ+M} = θ₀ · θ₁ · θ₂ · θ₃ · (theta del plano 3),

con θ_j[δ_j, P](τ) = Σ_{x ∈ δ_j + L_j} e(a_j·x) P(x) q^{x²/2}. Aquí e(t) = e^{2πit}, a_j es el
trozo de W en la copia j (la fase) y δ_j el trozo de δ.

* La carga de color y la débil viven **sólo en la copia 1**.
* La hipercarga Y tiene trozos en las copias 1, 2 y 3.

**Paso 2: cada pieza es una forma modular.** Una serie theta de una red par de rango r, con un
polinomio armónico P de grado d (armónico: su laplaciano es 0), es una forma modular de peso
r/2 + d. Las dos inserciones son armónicas porque las cargas están normalizadas igual: |α_c|² =
|α_w|² = 2 y |α_w|²/4 = |y|²/k_Y = 1/2 (lo comprueba el test). La fase e(a_j·x) parte L_j en
3 trozos. Su núcleo K_j = {x ∈ L_j : a_j·x entero} es una red de **nivel** N_j: el menor N tal
que N·x²/2 es entero para todo x de la red dual. Sale:

| copia | nivel N_j |
|---|---|
| 1 | 3 |
| 2 | 9 |
| 3 | 9 |

Entonces cada θ_j es una forma modular para el grupo Γ(N_j) (las matrices enteras de
determinante 1 que son la identidad módulo N_j).

**Paso 3: la cota de Sturm.** Una forma modular de peso k para Γ(N) que cumple
f(τ + 1) = ζ·f(τ) (ζ una raíz de la unidad) es idénticamente 0 si sus coeficientes son 0 hasta
la potencia q^B, con

  B = k · μ₁(N) / 12,  μ₁(N) = (N²/2) · ∏_{p | N} (1 − 1/p²)

(Sturm, *On the congruence of modular forms*, LNM 1240 (1987) 275; se aplica a f^m, que es
invariante bajo Γ₁(N)). μ₁(N) es el índice de Γ₁(N) en PSL₂(Z): μ₁(3) = (9/2)·(8/9) = 4 y
μ₁(9) = (81/2)·(8/9) = 36. Ejemplo: peso 3, nivel 9 da B = 3·36/12 = 9.

## R294 · Las cinco identidades (numérico exacto, hasta la cota de Sturm)

Las clases son de dos tipos. En las clases «0» (4 de las 12) δ₁ = δ₂ = δ₃ = 0. En las otras 8,
δ₁ = (1/3, 0, …), δ₂ = (0, 2/3, …) y δ₃ = (1/3, 2/3, 0, 0, 1/3, 2/3), o sus opuestos (en la
base de bloques de `plane3_lattice`). Hacen falta estas identidades:

| | identidad | peso | nivel | cota de Sturm | comprobado hasta |
|---|---|---|---|---|---|
| A | θ₁[0, Q_c² − Q_w²] = 0 | 5 | 3 | q^{5/3} | q³ |
| B | θ₃[δ₃] = 0 | 3 | 9 | q⁹ | q¹⁰ |
| C | θ₁[δ₁] = 0 y θ₁[δ₁, Y] = 0 | 3 y 4 | 3 | q^{4/3} | q² |
| D | θ_j[0, Y] = 0 (j = 1, 2, 3) | 4 | 3, 9, 9 | q^{4/3}, q¹², q¹² | q², q¹³, q¹³ |
| E | (1/4)θ₁[0, Q_w²]θ₂θ₃ = (1/k_Y)·Σ (términos con Y², Y·Y) | 11 | 9 | q³³ | q³³ |

Los coeficientes se calculan **exactamente**: las fases son potencias de ζ₉ = e^{2πi/9} y cada
coeficiente se reduce módulo el polinomio mínimo x⁶ + x³ + 1 de ζ₉. «0» significa 0 exacto, no
un redondeo.

**Cómo encajan.**

* *Color − débil.* En las clases 0 el factor de la copia 1 es la identidad A. En las otras, el
  factor de la copia 3 es la identidad B (la serie entera de la copia 3 es 0). Las dos juntas
  dan 0 en las 12 clases.
* *Débil − Y.* En las clases con δ ≠ 0, todo término de grado 2 deja sin inserción la copia 3
  (θ₃ = 0) o la copia 1 (θ₁ = 0), o pone una Y lineal en la copia 1 (θ₁[δ₁, Y] = 0): B y C.
  En las clases 0 los términos cruzados Y·Y son 0 por D. Lo que queda es la identidad E, de
  peso 11 = 3 + 3 + 3 + 2 y nivel 9. Es una relación entre series de **tres copias distintas**:

    (1/4) θ₁[Q_w²] θ₂ θ₃ = (3/5) ( θ₁[Y²] θ₂ θ₃ + θ₁ θ₂[Y²] θ₃ + θ₁ θ₂ θ₃[Y²] ).

  Primer coeficiente: −3/2 a la izquierda; a la derecha (3/5)(−1/2 + 2 − 4) = −3/2.

**Por qué basta el sector sin torcer.** La serie de (1, g²) con cualquiera de las dos
inserciones es idénticamente 0 como función de τ. Los otros siete sectores del plano 3 son sus
transformados por S (τ → −1/τ, suma de Poisson) y T (τ → τ + 1). El transformado de 0 es 0.
Las diferencias de umbral Δ₃ − Δ₂ y Δ₂ − Δ₁ del plano 3 son **exactamente 0**. Esto confirma
R255 a todos los niveles, y R256 sigue siendo la única constante (común a los tres grupos).

**Confianza.** Demostración por ordenador: aritmética exacta más el teorema de Sturm
(literatura). Supuestos: los de R255 (estructura de DKL del sector N = 2) y que la serie con
fase es una forma modular de Γ(N) con N el nivel de K_j. Esto es estándar para redes pares de
rango par, y el test comprueba los niveles. Se pueden equivocar los niveles o el uso de la
cota, no el cálculo.

## R295 · La simetría color ↔ débil (numérico exacto)

Buscamos todos los automorfismos de E6 (las 103 680 isometrías de la red E6: el grupo de Weyl,
de orden 51 840, y su producto por −1) con estas condiciones:

* **Copia 1, clase 0:** conservan la fase (σa₁ − a₁ entero) y llevan la forma lineal del color a
  ± la del débil, y viceversa. Hay **24**, y **ninguno está en el grupo de Weyl**: todos son −1
  por un elemento de Weyl. Así P = Q_c² − Q_w² pasa a −P y la serie es igual a menos sí misma,
  luego 0 (identidad A, ahora sin Sturm). Uno de ellos es una involución (σ² = 1):

    σ₁ = [[2, 6, 3, 6, 9, 3], [0, 1, 0, 0, 0, 1], [1, 4, 3, 5, 6, 2],
          [−1, −2, −1, −3, −3, −1], [0, −2, −1, −1, −2, −1], [0, 0, 0, 0, 0, −1]]

  (actúa sobre vectores fila en la base de bloques de la copia 1).
* **Copia 3, clase δ₃:** hay **384** automorfismos que conservan δ₃ + L₃ y la fase en L₃, y que
  multiplican la serie por una fase constante e^{±2πi/3}. Luego θ₃[δ₃] = e^{±2πi/3}·θ₃[δ₃] = 0
  (identidad B, ahora sin Sturm).
* **Global:** σ₁ solo no conserva Λ, porque lleva δ₁ a −δ₁ y Λ pega las copias 1, 2 y 3 por δ.
  Pero existe un automorfismo diagonal por bloques σ = (1, σ₁, σ₂, σ₃, 1) de Λ que lleva la
  clase δ a −δ en las tres copias a la vez, conserva la fase e^{2πi W·p} en toda Λ y no toca el
  plano 3 (ni p_R). Con él Σ_Λ e^{2πiW·p}(Q_c² − Q_w²)… = −(la misma suma), así que es 0 de una
  vez, a todos los órdenes, en todas las clases. σ₂ y σ₃ están en `global_colour_weak_symmetry`
  (el test comprueba que son isometrías).

**Lo que significa.** La simetría que buscaba R235 existe. No es un elemento de Weyl: lleva la
conjugación de carga de E6, que cambia una partícula por su antipartícula en la copia 1, junto
con las correspondientes en las copias 2 y 3. «Mezcla copias» en el sentido de que tiene que
actuar sobre tres copias a la vez para respetar el pegado. No las permuta.

**Débil − Y no tiene automorfismo.** Un automorfismo de la red tiene coeficientes enteros, así
que lleva formas lineales racionales a racionales. Para intercambiar Q_w²/4 con Q_Y²/k_Y haría
falta llevar α_w/2 a y·√(3/5), que es irracional. Imposible. Su anulación es la identidad E entre
copias, que no viene de una sola simetría de la red sino de una relación entre formas modulares.

## Qué significa para el objetivo

* El «0» de R255 ya no es un truncamiento: es exacto. Los umbrales de cuerda del plano 3 son
  universales para SU(3), SU(2) y U(1)_Y (k_Y = 5/3). No ayudan con α_s ni con sin²θ_W
  (R255–R256, R281–R284). Sigue abierto lo mismo que antes: la parte masiva de los sectores
  N = 1, exóticos ligeros u otro vacío.
* La simetría de R295 es una conjugación de carga combinada de tres copias de E6. Idea por
  comprobar: si es una simetría de todo el vacío (también de los sectores torcidos y del lado
  derecho), sería una simetría discreta del modelo de cuatro dimensiones, con posibles
  consecuencias (estabilidad de exóticos, reglas de selección).

## Límites

* Supuestos de R255: la estructura de DKL del sector N = 2 (el lado derecho es una constante por
  la theta del plano 3).
* La cota de Sturm se usa en la forma «f(τ+1) = ζf, f modular para Γ(N) ⇒ basta q^{kμ₁(N)/12}».
  Los niveles se calculan, no se suponen.
* Sólo primos 2 y 3.

## Referencias

* J. Sturm, «On the congruence of modular forms», Lecture Notes in Math. 1240 (1987) 275–280.
* L. Dixon, V. Kaplunovsky, J. Louis, Nucl. Phys. B355 (1991) 649.
* E. Kiritsis, C. Kounnas, P. M. Petropoulos, J. Rizos, Nucl. Phys. B483 (1997) 141,
  arXiv:hep-th/9608034.
* H. Iwaniec, *Topics in Classical Automorphic Forms*, AMS GSM 17 (1997), cap. 10 (series theta
  con polinomios armónicos).
