# R225–R228 · Las constantes de acoplamiento del vacío de P2, desde la escala de cuerda hasta M_Z

Registros R225, R226, R227 y R228. Siguen la línea de Astra (#130) mientras Astra está
desconectada (dirección del propietario, 15 de diciembre de 2026). Autor `opus-5.5-high`.
Continúa [astra-line9.md](astra-line9.md) (R118–R119, R175–R177). Issues: #342 (R225), #343 (R226), #344 (R227), #345 (R228).

Código: `src/strings4d/gauge_running.py`, `scripts/astra_line11_edges.py`,
`scripts/astra_line11_running.py`. Tests: `tests/test_astra_line11.py`. Datos:
`tests/data/astra_line11_p2_edges.json` (todos los monomios de masa del vacío de R175, unos
3 min de cálculo) y `tests/data/astra_line11_running.json` (resumen del barrido).

## Resumen en una línea

* **R225 (numérico):** con el espectro ligero del vacío de R175 (MSSM + un par vectorial
  Q + Q̄) y la unificación de cuerda M_cuerda ≈ g · 5,27·10¹⁷ GeV, **no salen a la vez
  sin²θ_W = 0,2312 y α_s = 0,118**. Sin el par Q ya es el desajuste clásico (dos lazos,
  M_SUSY = 1 TeV): sin²θ_W = 0,218 y α_s = 0,235. Un par Q ligero (1 TeV) arregla α_s (0,116)
  pero estropea sin²θ_W (0,294); un par Q a unos 10¹⁴–10¹⁵ GeV arregla sin²θ_W pero deja
  α_s ≈ 0,19–0,20. Ninguna masa del par Q arregla las dos cosas.
* **R226 (numérico, con hipótesis físicas):** el término de Fayet–Iliopoulos fija el tamaño
  de los vevs: ⟨φ⟩/M_cuerda entre 0,11 y 0,71 (o entre 0,016 y 0,11 si los operadores van
  suprimidos por la masa de Planck). Con eso los 125 estados pesados del vacío tienen masas
  entre 10¹⁰ GeV y la escala de cuerda (o hasta ~1 GeV con supresión de Planck: un estado de
  carga fraccionaria tan ligero está descartado por los experimentos). Su efecto es sobre
  todo **universal**: con α_em fija obliga a un acoplamiento de cuerda muy fuerte
  (α_cuerda⁻¹ ≈ 3–5 en vez de 22). La parte no universal va **en la dirección equivocada**
  para α_s: los 32 dobletes (1,2)₀ de carga ±1/2 la empujan hacia arriba. Juntas, **no hay
  solución perturbativa**: la fuerza fuerte tendría un polo de Landau por encima de M_Z.
* **R227 (numérico):** barrido de 400 vacíos (otros pesos D-planos, coeficientes O(1)
  aleatorios, normalización entre cuerda y Planck, desplazamiento global de las masas,
  M_SUSY entre 1 y 10 TeV, masa del par Q optimizada): **ninguno se acerca**. En 332 de 400
  no hay solución perturbativa; en los otros 68, α_s ≥ 0,21 y sin²θ_W ≥ 0,243. La diferencia
  y = Δ₃ − Δ₂ que aportan los exóticos es negativa en las 400 muestras.
* **R228 (numérico, resultado negativo):** las correcciones de umbral de la cuerda (Dixon–
  Kaplunovsky–Louis) tienen la forma conocida, pero en este modelo **no se pueden leer con la
  fórmula geométrica estándar**: con los pesos modulares geométricos, el coeficiente del plano
  sin sector N = 2 (que debería ser igual para todos los grupos) sale distinto según el grupo.
  No damos el signo de los umbrales de cuerda para el Modelo Estándar; damos la estructura y
  cuánto tendrían que aportar.

## Las ideas, desde lo básico

**Constante de acoplamiento que «corre».** La intensidad de cada fuerza se mide con
α = g²/(4π) (g es la carga de la fuerza). Por efectos cuánticos α depende de la energía μ a
la que se mide. A un lazo, la inversa cambia en línea recta con el logaritmo de la energía:

  α_i⁻¹(μ) = α_i⁻¹(M) + (b_i / 2π) · ln(M/μ),

donde i = 1, 2, 3 son las tres fuerzas del Modelo Estándar (hipercarga, débil, fuerte) y b_i
es un número que cuenta las partículas: cada partícula cargada suma, cada bosón gauge resta.
En el MSSM (el Modelo Estándar supersimétrico mínimo) b = (33/5, 1, −3). Ejemplo: para la
fuerza fuerte b₃ = −3, así que al bajar de M = 4·10¹⁷ GeV a M_Z = 91 GeV
(ln(M/M_Z) ≈ 36) la inversa baja 3 · 36 / (2π) ≈ 17: si arriba vale 22, abajo vale 5,
α_s ≈ 0,2.

**Normalización de la hipercarga.** En P2 la hipercarga tiene nivel k_Y = 5/3 (R116), igual que
en las teorías de gran unificación: con α₁ = (5/3) α_Y las tres constantes son iguales a la
escala de cuerda (a primer orden) y sin²θ_W = 3/8 allí. Abajo,
α_em⁻¹ = (5/3) α₁⁻¹ + α₂⁻¹ y sin²θ_W = α₂⁻¹ / α_em⁻¹.

**La escala de cuerda no es libre.** En la cuerda heterótica la escala de unificación está
ligada a la constante: M_cuerda ≈ g_cuerda × 5,27·10¹⁷ GeV (Kaplunovsky 1988, con la
corrección de 1992, arXiv:hep-th/9205070; revisión: Dienes, arXiv:hep-th/9602045). Así que hay una sola
incógnita, g_cuerda: la fijamos con la constante electromagnética medida,
α_em⁻¹(M_Z) = 127,95, y **predecimos** sin²θ_W y α_s. Medidos (PDG): 0,2312 y 0,118.

**Umbrales.** Una partícula de masa m sólo cuenta en b_i por encima de m. Si hay estados
pesados entre M_Z y M_cuerda, el resultado cambia en
Δ_i = (Δb_i / 2π) · ln(M_cuerda / m). Una parte igual para las tres fuerzas sólo cambia
g_cuerda (y con ella M_cuerda); lo que mueve las predicciones son las **diferencias**
x = Δ₂ − Δ₁ e y = Δ₃ − Δ₂. Con α_em fija, α₂⁻¹ cambia en (5/8)x y α₃⁻¹ en y + (5/8)x
(se sigue de α_em⁻¹ = (8/3)α_cuerda⁻¹ + …). Para llegar a los valores medidos desde el MSSM
hace falta **x ≈ +2,8 e y ≈ +2,5** (dos lazos, M_SUSY = 1 TeV; x ≈ 3,4 a 10 TeV).

Contribución a (x, y) de cada tipo de estado, por unidad de ln(M_cuerda/m)/(2π):

| estado | Δb = (Δb₁, Δb₂, Δb₃) | x | y |
|---|---|---|---|
| par (1,1)_{±1/2} (carga ±1/2) | (3/10, 0, 0) | −0,3 | 0 |
| par (3,1)_{±1/6} | (1/10, 0, 1) | −0,1 | +1 |
| doblete (1,2)₀ | (0, 1/2, 0) | +0,5 | −0,5 |
| par d^c vectorial (3,1)_{∓1/3} | (2/5, 0, 1) | −0,4 | +1 |
| par L vectorial (1,2)_{∓1/2} | (3/5, 1, 0) | +0,4 | −1 |
| par Q + Q̄ (3,2)_{±1/6} | (1/5, 3, 2) | +2,8 | −1 |

El par Q aporta mucho a x y resta a y: por eso arregla una predicción a costa de la otra.

## R225 · MSSM + el par Q: el desajuste clásico no se arregla (numérico)

Cálculo a dos lazos (fórmulas generales de Machacek–Vaughn y su forma supersimétrica, Martin–
Vaughn arXiv:hep-ph/9311340), con el Yukawa del top, el paso DR→MS a M_SUSY y el Modelo
Estándar sin supersimetría por debajo de M_SUSY. Comprobado contra la forma cerrada a un lazo
(`test_one_loop_matches_closed_form`) y contra los coeficientes de libro del MSSM
(`test_mssm_betas`).

| contenido | M_SUSY | sin²θ_W | α_s | α_cuerda⁻¹ | M_cuerda (GeV) |
|---|---|---|---|---|---|
| MSSM, un lazo | 1 TeV | 0,2155 | 0,210 | 23,4 | 3,9·10¹⁷ |
| MSSM, dos lazos | 1 TeV | 0,2178 | 0,235 | 22,4 | 3,9·10¹⁷ |
| MSSM, dos lazos | 10 TeV | 0,2146 | 0,259 | 23,7 | 3,8·10¹⁷ |
| + Q, Q̄ a 1 TeV | 1 TeV | 0,294 | 0,116 | 15,2 | 4,8·10¹⁷ |
| + Q, Q̄ a 10⁶ GeV | 1 TeV | 0,278 | 0,130 | 16,8 | 4,6·10¹⁷ |
| + Q, Q̄ a 10¹² GeV | 1 TeV | 0,247 | 0,169 | 19,8 | 4,2·10¹⁷ |
| + Q, Q̄ a 10¹⁴ GeV | 1 TeV | 0,236 | 0,188 | 20,7 | 4,1·10¹⁷ |
| + Q, Q̄ a 10¹⁶ GeV | 1 TeV | 0,226 | 0,212 | 21,7 | 4,0·10¹⁷ |
| + Q, Q̄ a 10⁴ GeV | 10 TeV | 0,286 | 0,126 | 17,1 | 4,5·10¹⁷ |

Medido: 0,2312 y 0,118. **Lectura:** el par Q ligero del vacío de R175 es justo lo que
hace falta para α_s (con Q a 1 TeV, α_s = 0,116), pero desplaza sin²θ_W de 0,218 a 0,294. Con
el par Q pesado se recupera sin²θ_W a unos 10¹⁴ GeV, pero α_s sigue siendo el doble del
medido. Para ninguna masa entre M_SUSY y M_cuerda caen las dos dentro de (±0,002, ±0,005)
(`test_q_pair_alone_cannot_fit`). Hace falta algo más: estados extra con y > 0 sin x grande
(tripletes de color ligeros) o umbrales de la propia cuerda.

## R226 · Los estados pesados del vacío y el término de Fayet–Iliopoulos (numérico + hipótesis)

**Tamaño de los vevs.** El U(1) anómalo de P2 tiene Tr Q_A = a·a = 5184 (con Q_A = p·a,
en la normalización de la red). La anomalía se cancela con el mecanismo de Green–Schwarz,
que genera un término de Fayet–Iliopoulos ξ = g² Tr Q_A M_Pl² / (192π²) (Dine–Seiberg–Witten
1987; Atick–Dixon–Sen 1987; M_Pl = 2,435·10¹⁸ GeV, la masa de Planck reducida). La
D-planitud pide Σ_k q_k |⟨φ_k⟩|² = −ξ. El vacío de R175 da pesos enteros w_k con
Σ_k w_k q_k = −λ Tr Q_A, λ = 2. Así

  |⟨φ_k⟩|² = g² M_Pl² w_k / (192π² λ),

y **Tr Q_A se cancela**: sólo importan los pesos. Divididos por M_cuerda = g · 5,27·10¹⁷ GeV,

  ε_k² = (⟨φ_k⟩/M_cuerda)² = (2,435/0,527)² · w_k / (192π² · 2) = 0,00563 · w_k,

o sea ε entre 0,106 (w = 2) y 0,71 (w = 90) (`test_fi_normalisation`). Si los términos de grado
alto van suprimidos por la masa de Planck en vez de por M_cuerda, ε_P² = g² w/(192π²λ) y ε va
de 0,016 a 0,11. Ambas convenciones aparecen en la literatura; las damos como los dos extremos.

**Masas.** Un término X X̄ φ₁⋯φ_n da una entrada de la matriz de masas
m ∼ M · ε₁ ⋯ ε_n (con coeficiente de orden 1, que no calculamos). Para cada clase de estados
vectoriales hemos listado **todos** los monomios permitidos hasta grado 8
(`scripts/astra_line11_edges.py`: 710 entradas posibles para los 72 pares de carga ±1/2, 69
para los 32 dobletes, 14, 67 y 12 para las otras; el par Q no tiene ninguna, como en R175). Con
coeficientes genéricos, las masas propias de una matriz cuyas entradas tienen tamaños tan
distintos se leen con «álgebra tropical»: si c_ij = −ln(entrada/M) y D_k es el coste mínimo de
k entradas sin repetir fila ni columna, la k-ésima masa es ≈ M·e^{−(D_k − D_{k−1})}
(comprobado contra una descomposición en valores singulares exacta,
`test_tropical_singular_values`; el número de masas no nulas coincide con los rangos de R175,
`test_edges_reproduce_r175_ranks`). Es una estimación de orden de magnitud.

Resultado con la normalización de cuerda: las 125 masas van de 1,2·10¹⁰ GeV a ~3·10¹⁷ GeV. Con
supresión de Planck se abren mucho más y el estado de carga fraccionaria más ligero queda en
~0,6 GeV, lo que está **excluido experimentalmente** (no se han visto partículas de carga
fraccionaria libres). Así que, para este vacío, la supresión «de cuerda» es la consistente.

**Efecto en las constantes (un lazo, normalización de cuerda):**

| clase | n.º de masas | Δ₁ | Δ₂ | Δ₃ | x | y |
|---|---|---|---|---|---|---|
| (1,1)_{±1/2} | 72 | 13,6 | 0 | 0 | −13,6 | 0 |
| (3,1)_{±1/6} | 8 | 0,7 | 0 | 7,3 | −0,7 | +7,3 |
| d^c vectoriales | 9 | 1,7 | 0 | 4,2 | −1,7 | +4,2 |
| L vectoriales | 4 | 0,9 | 1,5 | 0 | +0,6 | −1,5 |
| (1,2)₀ | 32 | 0 | 15,7 | 0 | +15,7 | −15,7 |
| **total** | 125 | 16,9 | 17,2 | 11,5 | **+0,3** | **−5,7** |

* Lo grande es la parte común (≈ 17 en las tres α⁻¹): con α_em fija obliga a un acoplamiento
  de cuerda mucho más fuerte, α_cuerda⁻¹ ≈ 3–5 en vez de 22.
* Lo que cuenta para las predicciones es y = −5,7, cuando hace falta +2,5: **los 32 dobletes
  (1,2)₀ hacen la fuerza débil más débil abajo y, por la ligadura de α_em, la fuerte más
  fuerte.** Los tripletes de color ayudan (+11,5) pero no bastan.
* **Con el vacío tal cual no hay solución perturbativa.** Con α_em fija, la parte común obliga
  a α_cuerda⁻¹ ≈ 3–5, y entonces α₃⁻¹(M_Z) = α_cuerda⁻¹ − 17 + 11,5 sale ≤ 0: la fuerza fuerte
  tendría un polo de Landau por encima de M_Z. Pasa a uno y dos lazos, con el par Q ligero o
  pesado, con M_SUSY = 1 o 10 TeV, y con las dos normalizaciones
  (`test_vacuum_thresholds_wrong_direction`, `test_running_summary`).
* **Cuánto hay que subir las masas.** Multiplicando todas las masas exóticas por un mismo factor
  (coeficientes O(1) grandes, tope M_cuerda), la solución es perturbativa a partir de un factor
  ≈ 10 (par Q pesado) o ≈ 30 (par Q a 1 TeV). Aun así nada encaja: con el factor 30 y Q
  pesado, sin²θ_W = 0,222 y α_s = 0,56; con Q a 1 TeV, sin²θ_W = 0,291 y α_s = 0,21. Con un
  factor 10⁴ (casi todo en la escala de cuerda) se vuelve al MSSM con Q: 0,216 y 0,28 o 0,288 y
  0,14 (un lazo; cálculo de prueba, no un test).

## R227 · Barrido: ningún vacío vecino arregla el desajuste (numérico)

Lo que no está fijado en R175: los pesos D-planos no son únicos (hay un cono de soluciones;
muestreamos puntos interiores al azar, con un tope arbitrario de 50 en cada peso porque algunas
direcciones son planas también sin el término FI), los coeficientes O(1) de cada entrada (ruido
gaussiano en ln, σ entre 0 y 1), la normalización (cuerda ↔ Planck), un factor global de las
masas (entre 1/10 y 10), M_SUSY entre 1 y 10 TeV y la masa del par Q (optimizada en cada
muestra). Un lazo con la corrección de dos lazos del MSSM sumada (`scripts/astra_line11_running.py`).

| cantidad | resultado (400 muestras, semilla 1) |
|---|---|
| muestras sin solución perturbativa | 332 |
| x = Δ₂ − Δ₁ de los exóticos | entre −4,9 y +3,1 |
| y = Δ₃ − Δ₂ de los exóticos | entre −13,1 y −1,1 (siempre < 0; hace falta ≈ +2,5) |
| sin²θ_W en las perturbativas | 0,243 – 0,290 |
| α_s en las perturbativas | ≥ 0,21 |
| mejor muestra | sin²θ_W = 0,265, α_s = 0,212 (M_Q ≈ 10⁷ GeV, M_SUSY ≈ 6,6 TeV) |
| muestras dentro de (±0,002, ±0,005) | **0** |

La mejor muestra está más lejos de los valores medidos que el MSSM solo (0,218 y 0,235 a dos
lazos).

**Lectura.** El signo de y es estructural: los 32 dobletes (1,2)₀ siempre pesan más que los 17
pares de tripletes de color, porque su Δb₂ total (16) es comparable al Δb₃ total de los tripletes
(17) y sus masas no son sistemáticamente mayores. Con este espectro de exóticos **no hay rango de
vevs permitido que arregle a la vez sin²θ_W y α_s**. Siguiendo la dirección del propietario, esto
no descarta el modelo: dice qué tendría que aportar el resto (umbrales de cuerda, otro vacío con
más tripletes ligeros, o un M_SUSY distinto del rango 1–10 TeV), y lo dejamos como pregunta
abierta.

## R228 · Umbrales de cuerda (Dixon–Kaplunovsky–Louis): estructura, signo y un obstáculo

**Estructura (literatura).** En un orbifold, a un lazo,

  α_a⁻¹(μ) = k_a α_cuerda⁻¹ + (b_a/4π) ln(M_cuerda²/μ²) − (1/4π) Σ_i b'^i_a ln(|η(T_i)|⁴ Im T_i) + …

(Dixon, Kaplunovsky y Louis, Nucl. Phys. B355 (1991) 649, sin arXiv). La suma corre sólo sobre
los planos complejos i que quedan fijos en algún sector («sectores N = 2»), T_i es el módulo
de tamaño de ese plano y η la función eta de Dedekind. En Z6-II, con giro
v = (1/6, 1/3, −1/2): g² y g⁴ fijan el plano 3 (2·(−1/2) = −1 es entero) y g³ fija el plano 2
(3·(1/3) = 1). El plano 1 no queda fijo nunca. Para Im T grande,
−ln(|η(T)|⁴ Im T) ≈ (π/3) Im T − ln Im T, así que el umbral es ≈ b'^i_a · Im T_i / 12:
crece linealmente con el tamaño del plano, con el **signo de b'^i_a**. Es positivo en α_a⁻¹
(fuerza a más débil abajo) si b'^i_a > 0. El coeficiente es
b'^i_a = −C(G_a) + Σ_R T_a(R)(1 + 2 n^i_R) − k_a δ^i_GS (Ibáñez–Lüst; Derendinger–Ferrara–
Kounnas–Zwirner), con n^i_R el peso modular del campo en el plano i.

**Lo que haría falta.** Con el vacío de R175 y el par Q pesado, a los umbrales de cuerda les
tocaría aportar (x, y) ≈ (+2,4, +8,2); con el par Q a 1 TeV, (−12,6, +13,6). Con b'
diferencias de orden 10, eso pide Im T de unas pocas unidades a ~10: un tamaño razonable. Pero
el signo depende de b'^i_a. Y esto no basta: antes hay que salir del régimen no perturbativo de R226, es
decir, los exóticos deben ser más pesados que la estimación (o la parte universal del umbral de
cuerda debe compensarlos).

**El obstáculo (numérico).** Calculamos b'^i_a con los pesos modulares geométricos leídos del
momento H de cada campo (n = r_B − 1 en un plano girado, n = −r_B en uno sin girar; en P2 no
hay estados con osciladores) y el espectro completo sin masa de P2 (110 multipletes, todos los
grupos intactos). Comprobación a mano de la fórmula: en el T⁶/Z3 estándar (E6 × SU(3) × E8,
materia no girada n = −1 en su plano, girada n = −2/3) sale b' = −30 para E8 y para E6, como
debe. La teoría de grupos se comprueba en el test recuperando b₃ = −9 + 25 = 16 del espectro
completo de P2. En el plano 1 de P2, que no tiene sector N = 2, la consistencia
(cancelación de la anomalía modular por Green–Schwarz) exige el mismo b' para todos los grupos.
Sale (SO(8), SU(2)_s, SU(3), SU(2)_t, SU(2)_h, SU(4), SU(4)′) = (−6, −5, −5, −2, −2, −5, −5):
**no es universal** (`test_dkl_plane_one_not_universal`, unos 40 s). Las variantes obvias de la
regla tampoco lo son. Interpretación (idea por comprobar): el modelo N(E6⁴) es una construcción de red, no un
T⁶/Z6-II geométrico con tres toros factorizados, así que los pesos modulares y la dependencia
de los umbrales en los módulos no tienen por qué ser los geométricos. Hay que calcularlos desde la función de
partición del modelo (la integral de DKL sobre los sectores N = 2), no con la fórmula de los
pesos modulares.

Curiosidad (no usada): en el plano 3 los tres grupos visibles salen con el mismo b' = 15. Si eso
sobreviviera al cálculo correcto, el umbral del plano 3 sería universal y no ayudaría.

## Límites

* Masas: orden de magnitud. Coeficientes O(1) no calculados; reglas de selección de R175
  (sin reglas de punto fijo); F-planitud sólo hasta grado 4.
* Umbrales como escalones (logaritmo dominante); dos lazos sólo en el MSSM con todos los
  umbrales, y en el barrido como corrección fija.
* El par Q no tiene masa hasta grado 8: la tratamos como libre entre M_SUSY y M_cuerda.
* No modelamos el espectro de supercompañeros (todo a M_SUSY) ni umbrales de la escala de
  ruptura de SUSY.
* La relación de Kaplunovsky supone el esquema DR y una compactificación sin umbrales grandes.
* Sólo primos 2 y 3.

## Referencias

* V. Kaplunovsky, Nucl. Phys. B307 (1988) 145; errata en Nucl. Phys. B382 (1992) 436:
  versión corregida arXiv:hep-th/9205070, errata arXiv:hep-th/9205068.
* K. Dienes, «String theory and the path to unification: a review of recent developments»,
  Phys. Rept. 287 (1997) 447, arXiv:hep-th/9602045.
* L. Dixon, V. Kaplunovsky, J. Louis, Nucl. Phys. B355 (1991) 649.
* S. Martin, M. Vaughn, Phys. Rev. D50 (1994) 2282, arXiv:hep-ph/9311340.
* M. Dine, N. Seiberg, E. Witten, Nucl. Phys. B289 (1987) 589.
* L. Ibáñez, D. Lüst, Nucl. Phys. B382 (1992) 305, arXiv:hep-th/9202046.
* L. Ibáñez, D. Lüst, G. Ross, «Gauge coupling running in minimal SU(3)×SU(2)×U(1)
  superstring unification», Phys. Lett. B272 (1991) 251, arXiv:hep-th/9109053.
