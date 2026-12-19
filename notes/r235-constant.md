# R255–R256 · La constante R235 del plano 3 vale exactamente 0

Registros R255 y R256 (issues #363, #364). Autor `opus-5.5-high`, 16 de diciembre de 2026. Sigue la línea de Astra
(#130) y cierra el primer «siguiente paso» de [astra-line12.md](astra-line12.md) (R235) y de
[astra-line13.md](astra-line13.md) (R241).

Código: `src/strings4d/r235_constant.py`. Test: `tests/test_r235_constant.py` (unos 2 min; comparte
la preparación de P2 con `tests/test_astra_line12.py`).

## Resumen en una línea

* **R255 (numérico, exacto nivel a nivel):** en los ocho sectores N = 2 del plano 3 (los de g² y
  g⁴), el integrando del umbral es **la misma función de τ** para el color SU(3), el SU(2) débil y
  la hipercarga U(1)_Y (k_Y = 5/3), en todos los niveles de masa calculados, no sólo en el nivel
  sin masa. La «constante fija» que R235 dejaba abierta vale **0**: el plano 3 aporta
  Δ₃ − Δ₂ = 0 y Δ₂ − Δ₁ = 0. **No arregla ni Δ₃ − Δ₂ (hacía falta ≈ +2,5) ni Δ₂ − Δ₁ (≈ +3).**
* **R256 (numérico, precisión ≈ 1e-3):** el valor común es Δ = −3,656 (−0,291 en α⁻¹), en la
  regularización de DKL (restar b′ = 15 dentro de la integral). Sólo cambia α_cuerda.

## Las ideas, desde lo básico

**Qué es un umbral.** Las constantes de acoplamiento de las tres fuerzas (α₁ hipercarga, α₂
débil, α₃ fuerte) cambian con la energía. A un lazo,

  α_a⁻¹(μ) = α_cuerda⁻¹ + (b_a / 2π) · ln(M_cuerda / μ) + Δ_a / (4π).

b_a cuenta las partículas sin masa con carga de la fuerza a. Δ_a, el **umbral de cuerda**, es el
efecto de las infinitas partículas pesadas de la cuerda. Se calcula con una integral sobre las
formas posibles de un toro (el «dominio fundamental» F del parámetro τ = τ₁ + i τ₂):

  Δ_a = ∫_F (dτ₁ dτ₂ / τ₂) [B_a(τ) − b′_a],

donde B_a(τ) suma todos los estados de la cuerda con peso Q_a² (el cuadrado de su carga) y b′_a
es su valor sin masa (Kaplunovsky, arXiv:hep-th/9205070; Dixon, Kaplunovsky y Louis, «DKL»,
Nucl. Phys. B355 (1991) 649). Restar b′_a dentro de la integral es la **regularización** de DKL:
sin la resta la integral diverge en τ₂ → ∞ (eso es justamente el término logarítmico). Para las
diferencias Δ₃ − Δ₂ y Δ₂ − Δ₁ la resta se anula sola, porque b′ = 15 para los tres grupos (R230):
las diferencias no dependen de la regularización.

**Qué quedaba abierto.** En el sector de g³ (plano 2) el color y el débil están dentro de un mismo
SO(10), así que su umbral es igual (R231). En el de g² (plano 3) están en dos SU(3) distintos:
sólo se sabía que sus b′ son iguales (15 = 15). R235 vio que las piezas de la copia 1 con la
inserción Q_color² − Q_débil² no se anulan una a una, y estimó (argumento físico) que la diferencia
podía ser de hasta 2–3 en α⁻¹.

**Cómo se calcula aquí.** En la imagen de desplazamiento el lado izquierdo de la cuerda no gira:
sólo se desplaza por un vector W = 2h (h es el desplazamiento de g). Por eso el sector sin torcer
con g² insertado es una suma sobre una red Λ:

  B_a^{(1, g²)}(τ) = c · η(τ)⁻²⁴ · Σ_{p ∈ Λ} e^{2πi W·p} (Q_a(p)² − 1/(8π τ₂)) q^{p_L²/2} q̄^{|p_R|²/2}.

Cada símbolo:

* q = e^{2πiτ}; η(τ) = q^{1/24} ∏_{n≥1} (1 − qⁿ) es la función eta de Dedekind, y η⁻²⁴ cuenta
  las 24 oscilaciones del lado izquierdo (22 internas y 2 transversas);
* Λ son los vectores de la red de la cuerda que g² deja fijos: 22 direcciones del lado izquierdo
  pegadas a las 2 del plano 3 del lado derecho (rango 24, firma (22, 2), determinante 9);
* p_L y p_R son las partes izquierda y derecha de p; los estados con p_R ≠ 0 son los **estados BPS
  masivos** del plano 3, con masas del orden de M_cuerda;
* c = −3 es el factor del lado derecho: la suma, sobre los estados sin masa del lado derecho, de
  2·(−1)^{2λ}(1/12 − λ²)·e^{−2πi·2 r·v} (λ la helicidad, r·v la fase del giro);
* el término −1/(8π τ₂) hace que la inserción de Q² sea compatible con la simetría modular. Para
  las diferencias se cancela, porque la carga de cada grupo está normalizada igual
  (α²/4 = 1/2 para una raíz, y²/k_Y = 1/2 para la hipercarga).

Los otros siete sectores (h, g) con h, g ∈ {1, g², g⁴} salen de este por transformaciones modulares.
La transformación S (τ → −1/τ) se hace con la **suma de Poisson** (la transformada de Fourier de una
gaussiana sobre una red es una gaussiana sobre la red dual):

  B_a^{(g², 1)}(τ) = −(c/3) · η⁻²⁴ · Σ_{p ∈ Λ* − W} (Q_a² − 1/(8π τ₂)) q^{p_L²/2} q̄^{|p_R|²/2},

con Λ* la red dual y 3 = √(det Λ). **Comprobación de la normalización:** el término sin masa de
estas dos fórmulas reproduce exactamente las constantes de R230 sector a sector: 4,5 en (1, g²) y
13,5 en cada sector torcido, para los tres grupos. Con ellas b′ = (2/6)(4,5 + 3·13,5) = 15.

Juntando los ocho sectores, la integral se «despliega» a

  Δ_a = (1/3) ∫_F (dτ₁dτ₂/τ₂) [B_a^{(1,g²)}(τ) + B_a^{(g²,1)}(τ) + B_a^{(g²,1)}(τ+1) + B_a^{(g²,1)}(τ+2)]

(el 1/3 es 2/6: los sectores con g² y con g⁴ son conjugados y dan lo mismo; el 1/6 es el orden del
grupo Z6). Para calcular cada suma, Λ y Λ* − W se parten en clases de la subred
M = (copia 0) ⊕ (copia 1) ⊕ (copia 2) ⊕ (copia 3) ⊕ (plano 3): 12 clases en Λ y 108 en Λ* − W.
En cada clase la serie es un producto de series theta cortas, una por copia, con sus momentos
(Σ fase, Σ fase·(u·p), Σ fase·(u·p)(u′·p)). La integral sobre F se hace con cuadratura de
Gauss–Legendre por debajo de τ₂ = 1 y exactamente por encima (allí sólo sobreviven los términos
con la misma potencia de q y de q̄, que dan integrales exponenciales).

## R255 · El umbral del plano 3 es universal (numérico, exacto nivel a nivel)

| comprobación | resultado |
|---|---|
| coeficientes de q^n q̄^m con la inserción Q_color² − Q_débil² | 0 (≤ 1e-15 relativo al mayor coeficiente, 10¹⁵), en el sector sin torcer y en los torcidos |
| ídem con Q_débil² − Q_Y² | 0, igual |
| hasta qué nivel | p_L²/2 y \|p_R\|²/2 ≤ 5 (test: ≤ 4); η⁻²⁴ hasta q⁶ |
| en el sector sin torcer, clase a clase | la parte izquierda con la inserción de color menos débil vale 0 en cada una de las 12 clases (≤ 1e-10) |
| en los torcidos, clase a clase | **no** es 0 (hasta 66 073 en una clase), pero la suma sobre las 108 clases sí |

**Por qué cuadra.** El sector sin torcer (1, g²) ya es idénticamente 0 con la inserción de color
menos débil, clase a clase. Los otros siete sectores son sus transformados modulares, así que
también tienen que ser 0. Los torcidos lo son sólo después de sumar las 108 clases: es una
comprobación independiente de la suma de Poisson y de las fases. La pieza de la copia 1 sola
(`copy1_insertion_series` de R235) **no** se anula en las clases c = 1, 2 del sector sin torcer.
La anulación aparece al multiplicar por las otras tres copias con sus fases. Por eso R235 no la
vio: R235 miraba la copia 1 sola. **No hemos encontrado la simetría que la explica.** La de R235
(un elemento de Weyl de E6 que lleve el color al débil conservando 2V) no existe, así que la
causa tiene que mezclar copias.

**Consecuencia.** Los ocho sectores N = 2 del plano 3 dan el mismo integrando para SU(3), SU(2) y
U(1)_Y:

  Δ₃ − Δ₂ (plano 3) = 0,  Δ₂ − Δ₁ (plano 3) = 0.

Junto con R231/R233 (plano 2: Δ₃ − Δ₂ = 0 exacto, Δ₂ − Δ₁ < 0 sólo en un análogo con módulos que
el modelo no tiene) y con que el plano 1 no tiene sector N = 2, **ningún umbral de cuerda
dependiente de la red mueve Δ₃ − Δ₂ en este modelo**. Los sectores N = 1 (los 24 restantes) no
dependen de la red y su parte masiva se suma a una constante. No la hemos calculado aquí. Su
parte sin masa ya está en b_a.

**Confianza.** Numérico, exacto en los niveles calculados (identidad entre coeficientes enteros,
redondeo de coma flotante 1e-15). Que se cumpla en todos los niveles se sigue de la simetría
modular si la identidad del sector sin torcer vale a todos los órdenes. Esa identidad la
comprobamos hasta p_L² ≤ 10 en las 12 clases, pero **no está demostrada** (idea por comprobar:
una cota de Sturm para las formas modulares de cada clase la cerraría).

## R256 · El valor común (numérico)

> **Corrección (R355, [astra-line16.md](astra-line16.md), issue #447):** los valores de esta
> sección son la mitad de los verdaderos. El código sumaba los sectores de g² con 1/6 y omitía
> los de g⁴, que son sus conjugados. El valor correcto es Δ = −7,35 (truncamiento 3; −7,31 con
> 4), es decir, −0,585 en α⁻¹. Las diferencias, que son 0, y las conclusiones no cambian.

Con la inserción completa Q_a² − 1/(8πτ₂) y la regularización de DKL (b′ = 15 restado dentro de
la integral), el umbral del plano 3 vale lo mismo para los tres grupos:

| truncamiento (p_L²/2, \|p_R\|²/2 ≤) | Δ (plano 3) | Δ/(4π) en α⁻¹ |
|---|---|---|
| 3 | −3,6757 | −0,2925 |
| 4 | −3,6547 | −0,2908 |
| 5 | −3,6557 | −0,2909 |

Por niveles (n + m, truncamiento 5): −0,231 (n = −1, el taquión sin física de la cuerda heterótica,
que sólo entra por el término 1/τ₂), −3,282 (nivel 0), −0,161, +0,018, −0,001; lo demás, < 1e-5.
Cuadratura comprobada (∫_F dτ₁dτ₂/τ₂² = π/3 con error 1e-16; malla 80×40 frente a 200×100: iguales
a 1e-12). Error estimado: ≈ 1e-3 (truncamiento).

Este número es universal: sólo cambia α_cuerda⁻¹ (en −0,29) y con ella, un poco, M_cuerda. Es
negativo y mucho menor que la estimación «15 · X₃ con X₃ ≥ 2,07» del análogo geométrico de R233
(+31). El modelo no tiene módulos T, así que no hay X₃ que ajustar. Depende del esquema: DKL
añaden a todos los grupos por igual una constante de regularización, del tipo
−b′ ln(8π e^{1−γ}/(3√3)).

## Qué significa para el objetivo

* La constante R235 era la última pieza de cuerda que podía mover Δ₃ − Δ₂ en el modelo de
  N(E6⁴) con k_Y = 5/3 (R241). **Vale 0.** Los umbrales de cuerda del plano 3 son universales. No
  ayudan con α_s (hacía falta Δ₃ − Δ₂ ≈ +2,5) ni con sin²θ_W (Δ₂ − Δ₁ ≈ +3).
* Lo que queda para la unificación de esta clase: exóticos ligeros (otros vacíos, R234: como mucho
  ≈ +0,5), la parte masiva de los sectores N = 1 (una constante; no calculada aquí, pero sin
  módulos ni un mecanismo visible que la haga grande), o salir de este giro derecho (R241, punto 4).
  Siguiendo la regla de mente abierta: es un resultado negativo sobre la unificación sencilla de
  este vacío, no sobre la consistencia del modelo.

## Límites

* Truncamiento finito de las series (p_L²/2, |p_R|²/2 ≤ 5). La anulación a todos los niveles es
  una consecuencia razonable, no demostrada (ver R255).
* La fórmula del bloque (1, g²) supone que el lado derecho de un sector N = 2 da sólo una
  constante por la theta del plano 3, como en DKL. Las constantes sin masa de R230 y la
  covariancia Γ₀(3) (las potencias de los sectores torcidos caen en Z/3) lo confirman en lo que
  se puede comprobar.
* R256 depende del esquema de regularización (no las diferencias).
* Sólo primos 2 y 3.

## Referencias

* V. Kaplunovsky, Nucl. Phys. B307 (1988) 145; arXiv:hep-th/9205070.
* L. Dixon, V. Kaplunovsky, J. Louis, Nucl. Phys. B355 (1991) 649.
* E. Kiritsis, C. Kounnas, P. M. Petropoulos, J. Rizos, «Universality properties of N = 2 and
  N = 1 heterotic threshold corrections», Nucl. Phys. B483 (1997) 141, arXiv:hep-th/9608034.
* R. Borcherds, Invent. Math. 132 (1998) 491, arXiv:alg-geom/9609022 (integrales theta
  regularizadas).
