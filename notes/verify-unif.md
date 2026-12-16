# R280–R284 · Verificación independiente de la unificación en P2

Registros R280, R281, R282, R283 y R284. Verificador independiente de opus-5.5-high
(2026-12-16). Revisa las afirmaciones de [astra-line11.md](astra-line11.md) (R225),
[astra-line12.md](astra-line12.md) (R230–R233) y [astra-line13.md](astra-line13.md) (R240–R242).
Issues: #342, #352–#361.

Código: `src/strings4d/verify_unif.py`, escrito desde cero. **No usa** `gauge_running` (ni para
los coeficientes ni para la integración) ni la teoría de grupos de `string_thresholds`. Del
repositorio sólo toma los datos de P2: los 110 multipletes sin masa, las 240 raíces de la red
izquierda y el vector de desplazamiento. La única excepción es la regla de suma (R281), que por
definición compara con `string_thresholds.sector_betas`. Tests: `tests/test_verify_unif.py`
(unos 2–3 min; casi todo es cargar P2 y los 35 sectores).

## Veredicto

| # | afirmación | veredicto |
|---|---|---|
| 1 | MSSM + un par Q no da a la vez sin²θ_W = 0,2312 y α_s = 0,118 con M_cuerda = g·5,27·10¹⁷ GeV | **CONFIRMADO** (R280) |
| 2 | b = (16, 24, 176/5); b′ plano 2 = (0, 0, 48/5), b′ plano 3 = (15, 15, 15) | **CONFIRMADO** (R281) |
| 3 | SU(3) y SU(2) están en un mismo SO(10) del sector de g³ | **CONFIRMADO** (R282, R284) |
| 4 | hace falta Δ₂ − Δ₁ ≈ +3 y Δ₃ − Δ₂ ≈ +2,5 | **CONFIRMADO**, con una precisión de convenio (R283) |

Ninguna discrepancia. Sólo una matización en el punto 4: el +2,5 vale para desplazamientos de
α⁻¹ medidos en M_Z. Si los desplazamientos se ponen en M_cuerda, que es donde actúan los umbrales
de cuerda, a dos lazos sale Δ₃ − Δ₂ ≈ +2,3. La conclusión no cambia.

## Lo básico

La intensidad de cada fuerza se mide con α = g²/(4π). Su inversa α⁻¹ cambia con la energía μ.
Con t = ln μ,

  dα_i⁻¹/dt = −b_i/(2π) − Σ_j b_ij α_j/(8π²) + c_i y_t²/(32π³).

El primer término es el de un lazo: b_i cuenta las partículas. El segundo es la corrección de dos
lazos, con una matriz b_ij. El tercero es el efecto del quark top, con su acoplamiento de Yukawa
y_t. Los índices i = 1, 2, 3 son la hipercarga (normalizada con el factor 5/3 de gran
unificación, que en P2 es el nivel k_Y = 5/3), la fuerza débil SU(2) y la fuerte SU(3).

Coeficientes, sacados de los libros y no del repositorio:

* **Modelo Estándar** (por debajo de M_SUSY; Machacek–Vaughn 1983–84, y Arason et al., Phys. Rev.
  D46 (1992) 3945): b = (41/10, −19/6, −7), b_ij = ((199/50, 27/10, 44/5), (9/10, 35/6, 12),
  (11/10, 9/2, −26)), c_t = (17/10, 3/2, 2).
* **Supersimetría** (Martin–Vaughn, arXiv:hep-ph/9311340): para supercampos quirales en
  representaciones R, b_i = Σ S_i(R) − 3C(G_i) y
  b_ij = 4 Σ S_i(R) C_j(R) + δ_ij (2 C(G_i) Σ S_i(R) − 6 C(G_i)²). Aquí S es el índice de Dynkin
  (1/2 para un triplete o un doblete) y C el Casimir (4/3 para el triplete, 3/4 para el doblete,
  3 para el gluino de SU(3), 2 para el de SU(2)). Para el MSSM la fórmula da
  b = (33/5, 1, −3) y b_ij = ((199/25, 27/5, 88/5), (9/5, 25, 24), (11/5, 9, 14)), que son los
  valores de los libros (test `test_textbook_coefficients`). Ejemplo de b₃: cada familia aporta
  4 tripletes (Q cuenta doble por ser doblete, más u^c y d^c), así que 3 familias dan
  12 × 1/2 = 6, y el gluino resta 3 × 3 = 9: b₃ = 6 − 9 = −3.
* **El par Q + Q̄** (3,2)_{±1/6} suma Δb = (1/5, 3, 2): en SU(3), 2 tripletes por cada uno
  (dos estados de SU(2)), así que 4 × 1/2 = 2; en SU(2), 3 dobletes cada uno, 6 × 1/2 = 3; en
  hipercarga, (3/5) × (1/6)² × 6 × 2 = 1/5.
* En M_SUSY se pasa del esquema MS al DR: α_DR⁻¹ = α_MS⁻¹ − C(G)/(12π). Top: y_t(M_Z) = 0,97,
  tan β = 10.
* **Escala de cuerda heterótica** (Kaplunovsky, arXiv:hep-th/9205070):
  M_cuerda = g_cuerda × 5,27·10¹⁷ GeV, con g_cuerda² = 4π α_cuerda.

**Método.** Se fija α_em⁻¹(M_Z) = 127,95. Con un par (sin²θ_W, α_s) a la escala M_Z se sube hasta
la escala de cuerda que le corresponde a su propio acoplamiento. Las predicciones son el par que
hace que las tres constantes se encuentren allí: tres ecuaciones (α₁ = α₂, α₂ = α₃,
M = g·5,27·10¹⁷) para tres incógnitas. Esto es distinto del código de R225, que baja desde la
cuerda. Llegar al mismo número por los dos caminos es parte de la comprobación.

## R280 · Afirmación 1: el par Q no arregla las dos cosas (numérico; CONFIRMADO)

| contenido | M_SUSY | sin²θ_W | α_s | M_cuerda (GeV) | R225 decía |
|---|---|---|---|---|---|
| MSSM, un lazo | 1 TeV | 0,2155 | 0,210 | 3,9·10¹⁷ | 0,2155 · 0,210 |
| MSSM, dos lazos | 1 TeV | 0,2177 | 0,235 | 3,9·10¹⁷ | 0,2178 · 0,235 |
| MSSM, dos lazos | 10 TeV | 0,2146 | 0,259 | 3,8·10¹⁷ | 0,2146 · 0,259 |
| + Q, Q̄ a 1 TeV | 1 TeV | 0,2944 | 0,116 | | 0,294 · 0,116 |
| + Q, Q̄ a 10⁶ GeV | 1 TeV | 0,2783 | 0,130 | | 0,278 · 0,130 |
| + Q, Q̄ a 10¹² GeV | 1 TeV | 0,2467 | 0,169 | | 0,247 · 0,169 |
| + Q, Q̄ a 10¹⁴ GeV | 1 TeV | 0,2363 | 0,188 | | 0,236 · 0,188 |
| + Q, Q̄ a 10¹⁵ GeV | 1 TeV | 0,2311 | 0,199 | | |
| + Q, Q̄ a 10¹⁶ GeV | 1 TeV | 0,2260 | 0,212 | | 0,226 · 0,212 |

Medido: 0,2312 y 0,118. Al subir la masa del par Q, sin²θ_W baja y α_s sube, siempre en ese sentido
(lo comprueba el test). α_s sólo entra en su margen (±0,005) con el par Q cerca de 1 TeV, y entonces
sin²θ_W = 0,294. sin²θ_W sólo entra en el suyo (±0,002) hacia 10¹⁵ GeV, y entonces α_s ≈ 0,20.
**Ninguna masa vale para las dos cosas**: se confirma R225 hasta la tercera cifra (test
`test_q_pair_cannot_fit`).

## R281 · Afirmación 2: b y b′ (numérico, exacto; CONFIRMADO)

**b desde el espectro.** Para cada factor, b_a = −3C(G_a) + Σ T_a(R) × (número de copias por los
otros factores), sumado sobre los 110 multipletes sin masa de P2. Los índices T(R) los he puesto a
mano según la dimensión: 1/2 para el fundamental de SU(N), 1 para el 6 de SU(4) y para los 8 de
SO(8). Los Casimir C(G) son N para SU(N) y 6 para SO(8). Para la hipercarga,
b_Y = Σ Y² × dim / k_Y, con k_Y = 5/3. Resultado:

  (SO(8), SU(2)_s, SU(3), SU(2)_t, SU(2)_h, SU(4), SU(4)′, Y) = (−15, 24, 16, 22, 22, 11, 11, 176/5).

Los visibles son b₃ = 16, b₂ = 24 y b_Y = 176/5, como se afirmaba. Ejemplo para el color:
−3 × 3 = −9 de los gluinos y +25 de los tripletes, así que b₃ = 16.

**Regla de suma.** Un sexto de la suma de las supertrazas de los 35 sectores (h, g) ≠ (0, 0) da
exactamente el mismo vector, en los 8 factores. He comprobado aparte qué sectores dejan fijo cada
plano para el giro v = (1/6, 1/3, −1/2): un sector (h, g) fija el plano i si h·v_i y g·v_i son
enteros. Ningún sector fija el plano 1. El plano 2 lo fijan (0,3), (3,0) y (3,3), los de g³. El
plano 3 lo fijan los 8 sectores con h, g ∈ {0, 2, 4}, los de g² y g⁴. Con esa selección, hecha por
mi cuenta, b′ del plano 2 = (0, 0, 0, 0, 0, 0, 0, 48/5) y b′ del plano 3 =
(−6, 15, 15, 15, 6, 6, 6, 15). Para los visibles, ordenados (SU(3), SU(2), Y), eso es
(0, 0, 48/5) en el plano 2 y (15, 15, 15) en el plano 3.

**Límite.** Las supertrazas de cada sector vienen de `string_thresholds.sector_betas`; no las he
recalculado. Lo independiente es el b del espectro (con mis índices), la identificación de los
sectores N = 2 y la regla de suma que los une.

## R282 · Afirmación 3: el SO(10) del sector de g³ (numérico, exacto; CONFIRMADO)

Con código propio (unión de raíces no ortogonales en componentes, raíces simples con una
funcional genérica, matriz de Cartan y clasificación) sobre las 240 raíces de la red izquierda:

* raíces con V·α entera (el grupo N = 1): D4 + A2 + A1 + A1 + A1 + A3 + A3, es decir,
  SO(8) × SU(3) × SU(2)³ × SU(4)², los siete factores de P2. Es el control;
* raíces con 3V·α entera (la teoría del orbifold sólo por g³, que es la del plano 2):
  **D4 + D5 + D5 + D5**. El color SU(3), el SU(2)_s débil y el SU(2)_t están, **con todas sus
  raíces**, dentro de un mismo D5 = SO(10) (40 raíces, 45 generadores). Ese SO(10) lleva 1/6 del
  k_Y = 5/3 de la hipercarga;
* control extra: con 2V·α entera (plano 3) el color y el débil quedan en factores A2 distintos,
  como dice R231, y con 6V·α entera sale el grupo entero sin romper, D4 + E6³.

## R284 · Por qué el resultado de R282 es robusto (argumento físico)

R231 supone que la teoría de g³ no tiene bosones gauge de los sectores torcidos. No lo he
comprobado. Pero no hace falta para la conclusión: los bosones gauge extra sólo pueden **juntar**
factores simples, nunca separar los que ya están juntos. Si los hubiera, el color y el débil
seguirían en un mismo factor simple (uno que contiene al SO(10)), y la contribución del plano 2 a
Δ₃ − Δ₂ seguiría siendo 0 exactamente.

## R283 · Afirmación 4: los desplazamientos necesarios (numérico; CONFIRMADO)

Lo que haría falta para llegar a los valores medidos desde el MSSM (M_SUSY = 1 TeV), con
x = Δ₂ − Δ₁ e y = Δ₃ − Δ₂:

| convenio | lazos | x | y | afirmado |
|---|---|---|---|---|
| desplazamiento de α⁻¹(M_Z), medido − predicho | 1 | +3,21 | +1,71 | +3,2 · +1,7 |
| desplazamiento de α⁻¹(M_Z), medido − predicho | 2 | +2,75 | +2,50 | +2,8 · +2,5 |
| desplazamiento de α⁻¹(M_cuerda) | 2 | +2,86 | +2,31 | |
| igual, M_SUSY = 10 TeV, en M_Z | 2 | +3,39 | +2,49 | x ≈ 3,4 |

En el convenio de las notas (en M_Z) coinciden las dos cifras. **Matiz:** un umbral de cuerda
actúa en M_cuerda. Allí, a dos lazos, hace falta y ≈ +2,3 y no +2,5. La razón es que la corrección
de dos lazos de α₃ crece al bajar. La diferencia es menor del 10 % y no cambia la conclusión de
R233/R241: el plano 2 aporta y = 0 (R282) y el plano 3 aporta y = 0 en el nivel sin masa
(15 − 15 = 0, R281), así que nada de eso se acerca a +2,3.

## Lo que no he comprobado

* R226, R227 (masas de los exóticos), R232 (fórmula geométrica), R233 (ausencia de módulos T),
  R234 (búsqueda de vacíos), R235 (constante del plano 3), R240 (los 48 puntos son una sola
  clase) y R242 (otros k_Y): fuera de este encargo.
* Las supertrazas sector a sector (R281 usa las del repositorio).
* Ausencia de bosones gauge torcidos en la teoría de g³ (R284 explica por qué no importa).
* Incertidumbres: y_t(M_Z) ± 3 % y tan β cambian sin²θ_W y α_s en menos de 10⁻³. Los umbrales del
  MSSM son escalones (todos los supercompañeros en M_SUSY). Sólo primos 2 y 3.

## Referencias

* M. Machacek, M. Vaughn, Nucl. Phys. B222 (1983) 83; B236 (1984) 221.
* H. Arason et al., Phys. Rev. D46 (1992) 3945.
* S. Martin, M. Vaughn, Phys. Rev. D50 (1994) 2282, arXiv:hep-ph/9311340; Phys. Lett. B318
  (1993) 331, arXiv:hep-ph/9308222 (paso DR–MS).
* V. Kaplunovsky, Nucl. Phys. B307 (1988) 145; arXiv:hep-th/9205070.
* L. Dixon, V. Kaplunovsky, J. Louis, Nucl. Phys. B355 (1991) 649.
