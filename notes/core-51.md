# R860–R866 · El superpotencial de P47 más allá de la planitud término a término

Registros R860–R866 (tarea #130). Autor `opus-5.5-high`, 17 de diciembre de 2026. Continúa
[core-48.md](core-48.md) (R830–R835). Código:
[`src/strings4d/core_fiftyone.py`](../src/strings4d/core_fiftyone.py); pruebas rápidas (≈ 10 s):
[`tests/test_core_fiftyone.py`](../tests/test_core_fiftyone.py). Datos intermedios (no versionados):
`local/core51/`. Solo aparecen los primos 2 y 3.

## Respuesta corta

**Veredicto (R866).** **Ir más allá de la planitud término a término no rescata a P47.**

* **Hay una simetría R accidental exacta.** La carga R del plano 2 (el «momento H» del plano 2:
  1/3 para los singletes de θ, 0 para todo lo demás, incluido Φ) suma exactamente 1 en **todos**
  los términos permitidos del superpotencial de singletes y Φ, hasta grado 9 en singletes
  (*comprobado por código*, R860).
* **Consecuencia:** para coeficientes genéricos, un vacío supersimétrico con vevs controlados
  (≲ 0,3 M_cuerda) **no puede equilibrar términos**: todo monomio de vevs se anula por separado
  (argumento de Nelson–Seiberg, *literatura* + *comprobado por código* en 85 000 soportes, R863).
  Es exactamente la planitud término a término de core-48, pero ahora **forzada**, no supuesta.
  * el adjunto (8, 1) + (1, 3) sigue sin masa;
  * la dirección 24 (el cociente v₂/v₃) sigue plana;
  * la separación doblete-triplete sigue exigiendo un ajuste (R864).
* **El sector de Φ tiene su propia obstrucción** (*simbólico*, R861). Romper SU(5)₂ → SU(3) ×
  SU(2) × U(1) con el adjunto masivo exige términos Tr(ΦΦ̄)³ × (monomio de grado 5): orden ≥ 11.
  Por debajo, una masa del adjunto obliga a v₃ = v₂ (SU(5)₂ sin romper).
* **Escapatorias, todas fuera de control:** la simetría R se rompe a grado 10 (el cuadrado de un
  invariante de grado 5) o con vevs del triplete oculto de U2 (grado 7). Equilibrar esos términos
  pone los vevs a la escala de la cuerda.
* **Unificación** (*comprobado por código*, un lazo, R865): con supersimetría a 1 TeV, el adjunto
  ligero **ayuda**: α_s(M_Z) = 0,118 pide m_A ≈ 3,5 · 10¹³ GeV, con unificación en
  M_X ≈ 2,3 · 10¹⁷ GeV. **No** 6 · 10¹⁵ GeV: esa cifra de core-48 no se reproduce (con el adjunto
  a 6 · 10¹⁵ sale α_s = 0,111). Sin supersimetría el adjunto no ayuda (falla un 8–9 %).
* **En resumen:** el tamaño natural de la masa del adjunto, ε⁵ M_cuerda ≈ 10¹³–10¹⁴ GeV, cae justo
  en la ventana que haría falta. Pero ningún vacío supersimétrico controlado de P47 la realiza: la
  simetría R la anula. **No existe genéricamente; solo con ajuste fino o con vevs del orden de
  M_cuerda.**

## 1. El superpotencial explícito (R860)

**Variables.** Los candidatos a vev son:

* los 43 singletes de SU(5)_a × SU(5)_b × SU(3): el de U1 (#1), 21 de θ y 21 de θ³
  (`core_fortyeight.singlet_candidates`);
* opcionalmente, las componentes de los tripletes ocultos de SU(3) (U2 #3 y θ³ #70, #73, #80,
  #81, #93): 61 variables en total;
* los bifundamentales Φ = (5, 5̄) y Φ̄ = (5̄, 5) de U3.

**Cómo entra Φ.** Sin tensores ε (det Φ aparece solo a orden 11, junto con seis singletes), todo
invariante de SU(5)_a × SU(5)_b hecho con Φ y Φ̄ es un polinomio en las sumas de potencias
p_k = Tr(ΦΦ̄)^k. Con vevs diagonales φᵢ = φ̄ᵢ (planitud D) queda p_k = Σᵢ aᵢ^k, con aᵢ = φᵢφ̄ᵢ.
En la dirección 24, a₁ = a₂ = a₃ = A y a₄ = a₅ = B.

**El superpotencial.**

W = Σ_M M(s) · [c₀ + c₁ p₁ + c₂ p₂ + c₂′ p₁² + c₃ p₃ + c₃′ p₁p₂ + c₃″ p₁³],

sumando sobre los monomios de singletes M que pasan **todas** las reglas de selección de core-48
(gauge, Z6, momento H, γ, grupo espacial), con hasta 3 pares ΦΦ̄. Los coeficientes son correladores
de la cuerda que no conocemos. Se toman aleatorios complejos de tamaño 1, con semillas fijas; es el
sustituto habitual.

**El catálogo** (*comprobado por código*: `catalogue`, `catalogue_summary`):

| grado en singletes | 3 | 5 | 6 | 7 | 8 | 9 | 10 (≥ 6 θ) |
|---|---|---|---|---|---|---|---|
| términos (solo singletes) | 0 | 54 | 1467 | 342 | 11 142 | 6660 | 73 080 |
| términos (con tripletes) | 9 | 54 | 1953 | 396 | — | — | — |
| suma de R₂ | — | 1 | 1 | 1 (54 con 2 si hay triplete) | 1 | 1 | **2** |

* **No hay ningún término de vevs por debajo de grado 5.** Los 54 de grado 5 son todos
  U1 · S0 · θθθ: el singlete de U1, el singlete FI S0 (copia o o n) y tres singletes de θ con la
  regla Z3 de los puntos fijos del plano 2. Por ejemplo (1, 8, 10, 16, 82).
* **Todo monomio permitido admite Tr(ΦΦ̄)^p para p = 0, 1, 2, 3, y al revés.** Esto confirma lo
  que core-48 vio a menor orden.
* **Los 9 cúbicos con tripletes** son 3 (U2) · 3̄ (θ³) · singlete de θ³ (por ejemplo (3, 80, 82)).
  No admiten Φ (solo p = 0): no sirven para el adjunto.

**La simetría R** (*comprobado por código*: `plane2_r_sums`, `r_symmetry`):

* la suma de R₂ vale **exactamente 1** en todos los términos hasta grado 9. La razón es que todo
  término lleva exactamente tres singletes de θ (R₂ = 1/3 cada uno) y el resto tiene R₂ = 0;
* por tanto W tiene una simetría R exacta: bajo θ → λ^{1/3} θ, W → λ W;
* se rompe por primera vez a grado 10, con 73 080 términos de seis θ (suma 2), como el cuadrado
  (1, 1, 8, 8, 10, 10, 16, 16, 82, 82) de un invariante de grado 5;
* con tripletes se rompe antes, a grado 7: 54 términos con el triplete de U2 y tres θ, como
  (3, 8, 11, 11, 60, 73, 89), suman 2;
* el sistema lineal N r = 1 (un vector r con carga 1 en cada término) tiene solución exacta para
  los 43 singletes hasta grado 8 (residuo 4 · 10⁻¹⁴) y no la tiene con tripletes (residuo 0,87).

## 2. El sector de Φ (R861, R862)

**La ecuación F de Φ** (*simbólico*). Con vevs diagonales,

F_{φᵢ} = φ̄ᵢ · Q(aᵢ), donde Q(x) = Σ_k k · (∂W/∂p_k) · x^{k−1}.

Q es el mismo polinomio para todo i: los autovalores aᵢ no nulos son raíces de Q.

* **Hasta p₂ (orden ≤ 10, porque M tiene grado ≥ 5), Q es lineal.** Si el adjunto tiene masa, Q
  no es constante, así que A = B: SU(5)₂ queda sin romper. Base de Gröbner de
  {Q(A), Q(B), (A − B)t − 1}: {1}, sin solución (`phi_sector_groebner(2)`).
* **Con p₃** (Tr(ΦΦ̄)³ · M₅, orden 11) Q es cuadrático y aparecen dos soluciones con A ≠ B
  (`phi_sector_groebner(3)`).
* **Conclusión:** la dirección 24 con el adjunto masivo exige orden ≥ 11. A ese orden entra también
  det Φ · M₆, que no está incluido.

**La masa del adjunto** (*simbólico* la fórmula, *heurístico* el tamaño). Dentro de un bloque de
autovalores iguales a, la parte fuera de la diagonal del hessiano de W(a₁, …, a₅) es Q′(a), y en
campos canónicos

m₈ = 2 |A · Q′(A)|, m₃ = 2 |B · Q′(B)|.

* En un vacío SU(3) × SU(2) × U(1), Q = 3f₃(x − A)(x − B). Entonces m₈ = 6|f₃||A||A − B| y
  m₈/m₃ = |A/B|.
* Los bosones X e Y tienen M_X = √2 g |√A − √B| M_cuerda. Con |A| ≈ |B| ≈ v² y M_X fijo,
  m₈ ≈ 8,5 |f₃| v³ M_X / g.
* El tamaño de f₃ viene de la suma de los invariantes de grado 5: f₃ ~ ε⁵.

| v = ε (unidades de M_cuerda) | m₈ con un término | m₈ con √54 términos |
|---|---|---|
| 0,1 | 2 · 10⁹ GeV | 2 · 10¹⁰ GeV |
| 0,2 | 6 · 10¹¹ GeV | 5 · 10¹² GeV |
| 0,3 | 2 · 10¹³ GeV | 1 · 10¹⁴ GeV |

(M_X = 2 · 10¹⁶ GeV, g = 0,7, M_cuerda = 5 · 10¹⁷ GeV; `adjoint_mass_bound`.)

## 3. ¿Hay vacíos que equilibren términos? (R863)

**El argumento** (*literatura* + *comprobado por código*). Sea m_t = c_t M_t(s) el valor de cada
término en el vacío. La planitud F con todos los vevs del soporte no nulos dice dos cosas:

* N^T m = 0, donde N es la matriz de exponentes (s_v ∂_v W = Σ_t N_tv m_t);
* m_t/c_t = exp(N_t · log s).

Es un sistema de Gale. Si existe r con N r = 1 (la simetría R de §1), los vectores z del núcleo
cumplen Σ z_t = 0. Entonces la escala global de m desaparece de las ecuaciones Π (m_t/c_t)^{z_t} = 1,
y queda una ecuación más que incógnitas. Para coeficientes genéricos no hay solución con algún
término no nulo: es el teorema de Nelson–Seiberg (hep-ph/9309299). La única salida es que todos los
monomios de vevs se anulen por separado (planitud término a término).

**La búsqueda numérica** (*comprobado por código*). Se minimiza Σ|F|² + Σ D², con el término FI,
en coordenadas logarítmicas:

* cada ecuación F se normaliza por la raíz de la suma de los cuadrados de sus términos, de modo que
  solo se anula por cancelación y no por hacer pequeños los vevs;
* jacobiano analítico (comprobado contra diferencias finitas hasta 10⁻⁸), Levenberg–Marquardt,
  4 semillas por soporte;
* control positivo: W = c₁xy + c₂(xy)², sin simetría R, converge a xy = −c₁/(2c₂) con residuo
  10⁻¹⁶.

**Lo que sale:**

* **todo el sistema con Φ** (43 singletes, A, B; 18 630 términos): no converge en 400 iteraciones
  (residuo 5 · 10⁻³) y acaba con A, B ≈ 1,2–1,5 y vevs de hasta 0,8. En el soporte central con Φ,
  A y B se escapan a 6–10⁵. Es el síntoma de la §2: las raíces de Q son de orden 1 o mayores;
* **el soporte central** (U1, S0 o y n, los 18 θ de los invariantes de grado 5): sin Φ, el residuo
  se queda en 0,12–0,49 en 5 semillas;
* **52 000 soportes aleatorios** con U1, S0 y θ, cribados por cuatro condiciones:
  * Gale: ningún término es un colazo;
  * conteo: rango de N más las ecuaciones F_X lineales ≤ dimensión del toro de invariantes;
  * planitud D con el FI;
  * la prueba de simetría R.

  **Todos los que pasan el conteo (293 de una muestra) tienen simetría R.** En los 24 en que se
  lanzó el minimizador, el residuo F normalizado queda entre 0,6 y 1,2;
* **33 000 uniones de términos con tripletes ocultos:** 24 129 tienen colazos, 7125 tienen un X
  con un solo término lineal, 1569 fallan el conteo y los 9 que quedan tienen simetría R. Ninguno
  llega al minimizador. Esta parte **no es exhaustiva**.

**Conclusión:** a vevs controlados, los vacíos supersimétricos de P47 son planos término a término.
El adjunto no tiene masa (todos los f_p = Σ c M se anulan) y la dirección 24 es plana.

**Las escapatorias** (*argumento físico*):

* **grado 10:** W ≈ Σ c₅ M₅ + Σ c₁₀ M₅M₅′ + …, y F = 0 da |M₅| ~ |c₅/c₁₀| = O(1). Un producto de
  cinco vevs de orden 1 significa vevs ~ M_cuerda, donde todos los órdenes cuentan igual;
* **tripletes ocultos:** rompen la simetría a grado 7, pero no se encontró ningún soporte que pase
  las condiciones necesarias.

## 4. Doblete-triplete (R864)

* **Por debajo de orden 11** el adjunto masivo fuerza A = B (R861). Entonces las matrices de
  doblete y de triplete son idénticas: no hay separación posible.
* **A orden ≥ 11** son el mismo polinomio evaluado en A y en B (un coeficiente por término, común
  a todas las componentes de SU(5)₂, como en R833). Tienen el mismo rango genérico.
* **Un par de Higgs ligero** exige que la matriz de dobletes 5–5̄ (23 × 20, con 3 cincos quirales)
  baje de rango. La codimensión de esa condición en sus entradas es σ + 1, donde σ es el excedente
  de Hall del patrón de entradas no nulas: **4 para una matriz llena** (`hall_surplus`, prueba
  exacta con copias de columnas).
* **No hay ningún mecanismo que lo haga natural:** el cociente A/B lo fijan las raíces de Q, y no
  hay representaciones 50 ni 75 para un compañero ausente.
* El patrón real de V9 y V12 con `pair_mass_matrices` no se completó: la enumeración en Python es
  demasiado lenta y se interrumpió. No se usa en ninguna conclusión; es un paso pendiente.

*Estado:* heurístico.

## 5. Unificación (R865)

Un lazo con las constantes medidas de `core_fortynine` y supersimetría a 1 TeV. El adjunto físico
(8, 1) + (1, 3) corre por encima de m_A (b₃ + 3, b₂ + 2):

| m_A (GeV) | M_X (α₁ = α₂, GeV) | α_GUT⁻¹ | α_s(M_Z) |
|---|---|---|---|
| en M_X | 9,9 · 10¹⁵ | 26,0 | 0,110 |
| 6 · 10¹⁵ | 1,3 · 10¹⁶ | 25,7 | 0,111 |
| 10¹⁴ | 1,3 · 10¹⁷ | 23,3 | 0,117 |
| **3,5 · 10¹³** | **2,3 · 10¹⁷** | 22,7 | **0,118** |
| 10¹³ | 4,5 · 10¹⁷ | 22,0 | 0,120 |

* **El adjunto ligero sube α_s y lleva la unificación hacia la escala de la cuerda.** Es el
  mecanismo conocido de los modelos de nivel 2 (Bachas, Fabre y Yanagida, hep-th/9510094; recordado,
  no releído en esta sesión).
* **La cifra M_A ≈ 6 · 10¹⁵ de core-48 no se reproduce:** con este cálculo da α_s = 0,111.
* **Pero ese escenario pide vevs a la escala de la cuerda:** M_X ≈ 2,3 · 10¹⁷ GeV exige
  |√A − √B| ≈ 0,46 en unidades de la cuerda, que es un vev de Φ ~ M_cuerda.
* **Sin supersimetría** (SM + fermiones y escalares del adjunto, `core_fortynine.predict`): el
  ajuste conjunto falla un 8,2–8,7 % para cualquier m_A entre 10³ y 10¹⁴ GeV. El adjunto no basta;
  core-49 ya mostró que haría falta un Q vectorial ligero.

## 6. Veredicto y confianza (R866)

**¿Existe un vacío supersimétrico de P47 que cumpla las tres cosas?**

1. el adjunto 24 con masa ~ε^k M_cuerda;
2. todos los pares (10 + 1̄0) y (5 + 5̄) pesados;
3. un solo par de Higgs ligero.

**No genéricamente.**

* A vevs controlados, la simetría R del plano 2 obliga a la planitud término a término, y con ella
  vuelven todos los problemas de core-48;
* con ajuste fino de los coeficientes, o con vevs ~ M_cuerda (donde la expansión no vale), no se
  puede excluir.

**Confianza:**

* **alta** en el catálogo y en la simetría R hasta grado 9: es aritmética exacta sobre las reglas
  de selección;
* **alta** en la obstrucción del sector de Φ: es simbólica;
* **media-alta** en «no hay vacíos de equilibrio»: argumento general más búsqueda numérica amplia,
  pero los tripletes ocultos no se exploraron de forma exhaustiva;
* **media** en las cifras de unificación: un lazo;
* **heurística** en las escalas de masa: conteo de potencias con coeficientes de tamaño 1.

**Lo nuevo y útil:** la escala ε⁵ M_cuerda ≈ 10¹³ GeV que dan los invariantes de grado 5 es justo
la que pide la unificación con adjunto ligero (3,5 · 10¹³ GeV). La coincidencia es *idea por
comprobar*. Lo que la impide en P47 es una sola simetría, la carga R del plano 2.

**Siguiente paso:**

* buscar en el barrido de core-47/core-50 modelos de tres familias donde algún singlete con
  R₂ ∉ {0, 1/3} rompa esa simetría a grado bajo (un criterio nuevo y barato: `plane2_r_sums`);
* o estudiar en P47 los vevs de los tripletes ocultos de forma exhaustiva (la única ruptura a
  grado 7).

## Referencias

* A. E. Nelson, N. Seiberg, *R-symmetry breaking versus supersymmetry breaking*, hep-ph/9309299:
  con una simetría R y W genérico, no hay vacío supersimétrico con la simetría R rota.
* T. Kobayashi, S. L. Parameswaran, S. Ramos-Sánchez, I. Zavala, arXiv:1107.2137: la regla del
  momento H (ya en `core_twentyeight`).
* C. Bachas, C. Fabre, T. Yanagida, hep-th/9510094: unificación a la escala de la cuerda con
  adjuntos ligeros. Recordado, no releído en esta sesión; se cita solo por el mecanismo.
* G. Aldazabal, A. Font, L. E. Ibáñez, A. M. Uranga, hep-th/9508033: el adjunto ligero de los GUT
  de nivel 2 (como en core-48).
