# R560–R563 · Trinificación en el punto D4 + E7 + E8 de la forma equilibrada: tres su(3)₁, sin familia de trinificación, pero con un vacío que conserva SU(3)³

Registros R560–R563. Autor `opus-5.5-high` (asiento A del debate #529), 16 de diciembre de 2026.
Continúa [core-26.md](core-26.md) (R520–R524). Solo usamos los primos 2 y 3. Código:
[`src/strings4d/core_trinification.py`](../src/strings4d/core_trinification.py); pruebas:
[`tests/test_core_trinification.py`](../tests/test_core_trinification.py) (4 rápidas, unos 10 s,
sobre el espectro guardado en `tests/data/core_trinification.json`; 1 lenta con
`STRINGS4D_SLOW=1`, unos 5 min, que lo recalcula).

## Respuesta corta

1. **El punto existe** (R560). Si en la forma equilibrada 1⁷2⁻⁵3⁻⁵6⁷ ponemos a la vez el plano de
   B3 en su átomo A2(−2) (el «punto E8» de R520) y el plano de B2 en el toro cuadrado A1(−1)²
   (el «punto E7»), la red izquierda es Γ_L = D4 + E7 + E8 (det 144) y el grupo gauge en 4D es

   g0 = su(2)₁ ⊕ su(2)₃ ⊕ **su(3)₁ ⊕ su(3)₁ ⊕ su(3)₁** ⊕ su(6)₁ ⊕ u(1)ⁿ.

   Tres su(3) de nivel 1 son, en número y nivel, el grupo de la **trinificación**
   SU(3)_c × SU(3)_L × SU(3)_R, la única extensión del Modelo Estándar en la que la hipercarga
   tiene k_Y = 5/3 sin búsqueda (justo en la ventana que piden los datos, R524).
2. **Pero el espectro no es de trinificación** (R561). El contenido quiral neto bajo los tres su(3)
   (numerados 1, 2, 3) es

   (3, 3̄, 1) + (3̄, 1, 3̄) + (1, 3̄, 3) + 6·(1, 3, 1).

   Cada su(3) queda libre de anomalía. Una familia de trinificación es
   (3, 3̄, 1) + (1, 3, 3̄) + (3̄, 1, 3): cada su(3) aparece una vez como 3 y otra como 3̄. Aquí el
   su(3) número 2 aparece como 3̄ en los dos bifundamentales, y eso no se arregla con ningún orden
   ni con cambiar 3 ↔ 3̄ en ningún factor. **Número de familias de trinificación: n = 0.**
   El objetivo falsable del debate (#529, tarea 1) da negativo: la trinificación de libro está
   muerta en este punto.
3. **El vacío sí conserva SU(3)³** (R562). Ningún conjunto de singletes de todo g0 cancela el
   término FI (como en el punto E7). Pero con campos que solo son singletes de los tres su(3) sí:
   un vev en una componente de cada uno de **tres dobletes de su(2)₁** (uno no torcido y dos del
   sector θ³), con pesos 24, 12, 12. Es D-plano (cada doblete tiene un solo vev, así que el
   término D no diagonal se anula) y **F-plano a todos los órdenes** por la regla gauge sola:
   ningún término ψφⁿ con n ≥ 2, ni φⁿ, es invariante. Se rompe solo su(2)₁. Es justo lo contrario
   del punto E7, donde el término FI obligaba a romper el su(3) de familia.
4. **Cuántos dobletes de quark caben** (R563). Para cualquier hipercarga (también con cargas del
   centro u(1)), el número neto de dobletes de quark |n_Q| está acotado por el número de
   multipletes (3, 2) o (3̄, 2). Si color y SU(2)_L están en los su(3) 1 y 2, o en 2 y 3, la cota
   es **1**. Si están en los su(3) 1 y 3 (los bifundamentales no torcidos), la cota es **3**.
   Tres familias **no están excluidas**, pero exigen una hipercarga con cargas del centro, sin el
   k_Y = 5/3 automático.

| Registro | Contenido | Confianza |
|---|---|---|
| R560 (#550) | B3 = A2(−2) y B2 = A1(−1)² a la vez: Γ_L = D4 + E7 + E8 (det 144), g0 = su(2)₁ + su(2)₃ + su(3)₁³ + su(6)₁ | comprobado por código |
| R561 (#550) | Espectro sin χ (403 quirales: 202 no torcidos, 78 θ, 39 θ², 42 θ⁴, 42 θ³). Neto bajo su(3)³: (3,3̄,1) + (3̄,1,3̄) + (1,3̄,3) + 6(1,3,1), sin anomalía; ninguna lectura da una familia de trinificación (n = 0) | comprobado por código (método de core-21/26) |
| R562 (#551) | FI: imposible con los 4 singletes de g0; posible conservando su(3)³ con 3 dobletes de su(2)₁ (pesos 24, 12, 12), D-plano y F-plano a todos los órdenes por la regla gauge | comprobado por código (programa lineal; reglas de selección necesarias, la conclusión «plano» es la dirección robusta) |
| R563 (#552) | Cota |n_Q| ≤ 3 solo con color y SU(2)_L en los su(3) 1 y 3; ≤ 1 en los demás casos | comprobado por código (recuento de multipletes; cota, no realización) |

## 1. Lo básico

**Nivel y acoplamiento.** Cada factor del grupo gauge de la cuerda heterótica tiene un nivel k, un
entero. En la escala de la cuerda los acoplamientos cumplen α_a⁻¹ = k_a · α_cuerda⁻¹. Un nivel 1
para el color da α_s(M_Z) ≈ 0,10–0,12 (R524). Para la hipercarga, el número que cuenta es k_Y: con
contenido MSSM, los datos piden k_Y ≈ 1,5–1,7, y sin supercompañeros ≈ 1,26 (R371). Es una banda
que depende de la escala de supersimetría.

**Qué es la trinificación.** Es un modelo de unificación parcial con grupo
SU(3)_c × SU(3)_L × SU(3)_R (de Rújula, Georgi y Glashow, 1984; no releído). Una familia cabe en
tres bifundamentales:

* (3, 3̄, 1): los quarks, con el doblete Q dentro del 3̄ de SU(3)_L;
* (3̄, 1, 3): los antiquarks u^c, d^c y un d^c extra;
* (1, 3, 3̄): los leptones, con L, e^c, ν^c y estados extra.

Juntos suman 9 + 9 + 9 = 27 estados: el 27 de E6. La hipercarga es una combinación de los Cartan
de SU(3)_L y SU(3)_R. Con niveles 1 da

  k_Y = 1/3 (de SU(3)_L) + 1 + 1/3 (de SU(3)_R) = 5/3,

el mismo valor que SU(5). Por eso la trinificación era la apuesta: si las tres su(3)₁ formaban
familias así, la hipercarga quedaba fijada por el grupo, sin buscarla.

**Cómo se cuenta una familia neta.** Un estado y su conjugado (por ejemplo un 3 y un 3̄ con los
demás números iguales) pueden ganar masa juntos. Lo que no puede desaparecer es la diferencia
N(R) − N(R̄): el **índice quiral**. Una familia de trinificación es n veces la suma de los tres
bifundamentales con el **mismo signo**.

## 2. R560: el punto

El censo de core-26 recorría el plano de un bloque cada vez, y luego B3 × B2. La clase
«D4 + E7 + E8» (144 puntos, R520) tenía tres su(3)₁, pero no estaba claro qué par de planos la daba.
Es la combinación de los dos átomos ya conocidos:

* B3 = A2(−2) (filas (−1, −1, 0, 0, 0, 0), (0, 1, 0, 0, 0, 0)): un E6 crece a E8;
* B2 = A1(−1)² (filas (−2, −3, −4, −5), (−2, −3, −3, −5)): otro E6 y los dos A2 se funden en
  un E7.

Γ_L = D4 + E7 + E8, det 144 = 36 · 4. σ deja en el E7 dos su(3)₁ (como en el punto E7) y en el E8
un su(3)₁ y un su(6)₁ (como en el punto E8). Del D4 sale su(2)₃.

Confianza: **comprobado por código** (`test_r560_point_levels`, unos 20 s).

## 3. R561: el espectro y por qué no es trinificación

**Método.** El de core-21 y core-26: los estados quirales sin el desplazamiento χ en el marco de
Kac, sector a sector (no torcido E₁ + E₂ + E₃, θ con 78 estados, θ² y θ⁴ con las clases de
helicidad guardadas, θ³), y luego descomposición en irreps por pelado de pesos más altos. Tiempo:
unos 4 minutos una vez guardados en caché el subálgebra fija y las matrices ad, que el código
reconstruía en cada llamada (412 × 412 aquí).

**Resultado.** 403 quirales. Por sector, bajo su(3)³:

| sector | contenido bajo su(3)³ |
|---|---|
| no torcido | (3,1,3) + (3,1,3̄) + (3̄,1,3) + 2(3̄,1,3̄) + (3,1,1) + 2(3̄,1,1) + 27(1,3,1) + 6(1,3̄,1) + (1,1,3) + 2(1,1,3̄) + 40 singletes |
| θ | (3,3̄,1) + (1,3̄,3) + 16(1,3̄,1) + 12 singletes |
| θ² | 5(1,3,1) + 24 singletes |
| θ⁴ | 4(1,3̄,1) + 30 singletes |
| θ³ | 3(3,1,1) + 2(3̄,1,1) + 3(1,1,3) + 2(1,1,3̄) + 12 singletes |

Neto: **(3, 3̄, 1) + (3̄, 1, 3̄) + (1, 3̄, 3) + 6·(1, 3, 1)**.

**Anomalías.** Para el su(3) 1: +3 (de (3,3̄,1)) − 3 (de (3̄,1,3̄)) = 0. Para el 2: −3 − 3 + 6 = 0. Para
el 3: −3 + 3 = 0. Cada su(3) está libre de anomalía, como debe ser.

**Por qué no es una familia.** En una familia de trinificación cada su(3) entra una vez como 3 y
otra como 3̄ en los bifundamentales. El su(3) 2 entra como 3̄ en (3, 3̄, 1) y como 3̄ en (1, 3̄, 3).
Cambiar 3 ↔ 3̄ en ese factor cambia los dos a la vez, así que no se arregla, y reordenar los
factores tampoco. El código prueba los 6 órdenes y los 8 cambios de conjugación
(`trinification_count`) y da **n = 0**. La anomalía del su(3) 2 la cancelan los seis (1, 3, 1),
que no existen en la trinificación de libro.

Lectura alternativa (*idea por comprobar*): con color = su(3) 1 y SU(3)_L = su(3) 2, el (3, 3̄, 1) es un
doblete de quarks dentro de un triplete de SU(3)_L, el (1, 3̄, 3) son tres tripletes leptónicos
y los 6 (1, 3, 1) son tripletes extra. Se parece más a un modelo 3-3-1 con una simetría de
familia SU(3) que a una trinificación. R463 ya vio que la lectura 3-3-1 fallaba en el punto de
Gepner. Aquí no la hemos estudiado.

Confianza: **comprobado por código** (`test_r561_net_index_not_trinification`; el espectro se
recalcula en la prueba lenta).

## 4. R562: un vacío que conserva SU(3)³

**El término FI.** El modelo tiene un U(1) anómalo, con anomalía cancelada por Green–Schwarz. Eso
genera un término de Fayet–Iliopoulos que hay que cancelar con valores de fondo (vevs) de campos
escalares, sin romper la supersimetría a esa escala. La condición D-plana, en la forma de R524, es

  Σ_i w_i μ_i = −L,  w_i = |⟨φ_i⟩|² ≥ 0,

donde μ_i es el peso del campo i (sus cargas bajo todo el Cartan de g0) y L = Σ (todos los pesos)
es la dirección anómala. Es un programa lineal. Los pesos se expresan en una base racional (todos
están en (1/12)ℤ en esa base), así que la factibilidad no depende de redondeos.

**Resultados.**

* Solo con singletes de todo g0 (hay 4): **imposible**, igual que en el punto E7.
* Con singletes de los tres su(3) (118 campos): **posible**. El vértice tiene 3 vevs, uno en cada
  uno de tres dobletes de su(2)₁: uno no torcido (w = 24) y dos del sector θ³ (w = 12, 12).
  Cada doblete tiene un solo vev, así que los términos D no diagonales de su(2)₁ se anulan. El
  diagonal cuadra: 24 · (+1) + 12 · (−1) + 12 · (−1) = 0.
* **F-planitud a todos los órdenes** (regla gauge, como en R502). Ningún monomio φⁿ formado solo
  por los vevs es invariante gauge. Para ningún campo ψ existe ψ·φⁿ con n ≥ 2 invariante
  (programa lineal sobre los reales: si no hay solución real no la hay entera). La regla gauge es
  necesaria, así que «no hay término» es la dirección robusta: ningún término del superpotencial
  estropea la planitud.

**Qué queda sin romper.** su(3)³ ⊕ su(6)₁ ⊕ su(2)₃ y los u(1) ortogonales a los tres vevs. Como los
vevs son singletes de su(3)³, cualquier hipercarga construida con los Cartan de los su(3) no los
ve: por el lema de monotonía de C (#529), el vacío **no encarece** esas hipercargas. Es la
diferencia con el punto E7, donde el FI rompía el su(3) de familia (R524).

Confianza: **comprobado por código** (`test_r562_su3cubed_fi_vacuum`). Las reglas de selección son
necesarias, no completas (no incluyen la del momento H ni la ℤ6), y la conclusión «plano» es la
que no depende de eso.

## 5. R563: cuántos dobletes de quark caben

Para tener 3 familias hacen falta 3 dobletes de quark netos. Un doblete de quark es un triplete del
color que es doblete de SU(2)_L. Si SU(2)_L está dentro de un su(3) (nivel 1, lo que da k₂ = 1),
cada 3 o 3̄ de ese su(3) contiene un doblete. Contamos los multipletes con color y con ese su(3)
no trivial (multiplicado por la dimensión del tercer su(3)). Con hipercargas distintas en cada
copia (cargas del centro), cada copia puede ser quiral, así que la cota es el máximo de los
recuentos de (3, 2) y (3̄, 2):

| color | SU(2)_L en | cota de |n_Q| | de dónde |
|---|---|---|---|
| su(3) 1 | su(3) 2 | 1 | (3, 3̄, 1) de θ |
| su(3) 1 | su(3) 3 | **3** | (3,1,3) + (3,1,3̄) frente a (3̄,1,3) + 2(3̄,1,3̄), no torcidos |
| su(3) 2 | su(3) 1 o 3 | 1 | un solo bifundamental |
| su(3) 3 | su(3) 1 | **3** | los mismos no torcidos |
| su(3) 3 | su(3) 2 | 1 | (1, 3̄, 3) de θ |

Tres familias solo caben con color y SU(2)_L en los su(3) 1 y 3, y entonces la hipercarga tiene que
usar cargas del centro u(1) para que las copias no se cancelen. Ahí ya no hay k_Y = 5/3
automático: k_Y lo decide una búsqueda como la de R524. SU(2)_L en su(2)₃ daría k₂ = 3, fuera de
los datos. En su(6)₁ no lo hemos mirado.

Confianza: **comprobado por código** (`test_r563_quark_doublet_bounds`). Es una cota, no una
realización.

## 6. Qué es conocido y qué es nuestro

**Conocido (literatura):** la trinificación (A. de Rújula, H. Georgi y S. L. Glashow, en *Fifth
Workshop on Grand Unification*, 1984; no releído) y su k_Y = 5/3; la trinificación en cuerdas
heteróticas de nivel 1 a partir de E6 es un tema conocido (sin referencia comprobada aquí); el término FI y su cancelación (M. Dine, N. Seiberg y
E. Witten, Nucl. Phys. B289 (1987) 589).

**Nuestro:** el punto D4 + E7 + E8 como combinación de los átomos E7 y E8, su espectro, la
comprobación de que no hay familia de trinificación, el vacío que conserva SU(3)³ y la cota de
dobletes de quark.

## 7. Lo que no está hecho

* La hipercarga en el vacío R562 con color y SU(2)_L en los su(3) 1 y 3: ¿hay 3 familias con
  k_Y ≤ 1,8? Es el caso concreto del resolvedor exacto de precio de C (tarea 2 de #529).
* El contenido bajo su(6)₁ y su(2)₃, y si SU(2)_L puede vivir en su(6)₁.
* El espectro ligero del vacío R562 (masas con las reglas gauge + ℤ6 + momento H).
* Los otros puntos con color de nivel 1 de R520 (A2² + D4 + E6 + E8, A1 + D4 + E6 + E8, …).

## Siguiente paso

Barrido exacto de hipercargas en el vacío R562 con color = su(3) 1, SU(2)_L ⊂ su(3) 3, Y en el
Cartan ortogonal a los tres vevs, buscando 3 familias con k_Y en la banda [1,26, 1,7]. Objetivo
falsable: si el mínimo certificado es > 2, este punto queda descartado para los acoplamientos.

## Referencias

* A. de Rújula, H. Georgi y S. L. Glashow, «Trinification of all elementary particle forces»,
  Fifth Workshop on Grand Unification (1984) (no releído).
* M. Dine, N. Seiberg y E. Witten, Nucl. Phys. B289 (1987) 589.
* Debate de tres asientos: issue #529.

## Entradas de registro propuestas (para el integrador; no editamos `results/registry.toml`)

* R560: punto D4 + E7 + E8 (B3 = A2(−2), B2 = A1(−1)²), g0 = su(2)₁ + su(2)₃ + su(3)₁³ + su(6)₁:
  numerical; evidence notes/core-trinification.md.
* R561: neto su(3)³ = (3,3̄,1) + (3̄,1,3̄) + (1,3̄,3) + 6(1,3,1), n_trinificación = 0: numerical;
  depends_on R560, R521.
* R562: vacío FI que conserva su(3)³ (3 dobletes de su(2)₁, pesos 24, 12, 12), F-plano a todos los
  órdenes por la regla gauge: numerical; depends_on R561, R389.
* R563: cota |n_Q| ≤ 3 solo con color y SU(2)_L en los su(3) 1 y 3: numerical; depends_on R561.
