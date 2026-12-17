# R700–R704 · Espectro completo en el punto su(6)₁ con k_Y = 5/3, pares vectoriales y unificación a dos lazos

Registros R700 a R704. Línea de Astra (#130), mientras Astra está desconectada. Autor
`opus-5.5-high`, 17 de diciembre de 2026. Continúa [astra-line23.md](astra-line23.md) (R694: con
SUSY, romper su(6) a ~1,5·10¹⁶ GeV encaja a un lazo). Sólo usamos los primos 2 y 3.

Código: [`scripts/astra_line24.py`](../scripts/astra_line24.py). Con `--rebuild` reconstruye el
punto y guarda los pesos de **todas** las clases σ de los sectores torcidos θ² y θ³ (~2–10 min).
Sin opciones hace el análisis (~15 min, casi todo es la evolución a dos lazos) y lo guarda en
`tests/data/astra_line24.json`. Pruebas: [`tests/test_astra_line24.py`](../tests/test_astra_line24.py)
(5 rápidas).

## Respuesta corta

1. **R700 · El espectro sin masa queda fijado por las anomalías (comprobado por código, exacto).**
   El método sin χ fija la acción de σ sobre los estados fundamentales torcidos T₂ y T₃ sólo
   salvo un escalar. Por eso, qué clase de σ es la de helicidad izquierda era una hipótesis
   traída del punto de Gepner (la duda de R555). Aquí guardamos las clases no vacías: en T₂
   (dimensión 81) las clases 2 y 5, con 39 y 42 estados; en T₃ (dimensión 128) las clases 1, 3
   y 5, con 44, 42 y 42. Probamos las 12 asignaciones posibles. **Sólo una cancela todas las
   anomalías**, con un único axión de Green y Schwarz y la condición gravitacional. Es justo el
   espectro congelado de 403 estados de core-30. En θ³, la clase derecha (5) es la conjugada
   CPT de la izquierda (3), y la clase 1, autoconjugada, se proyecta.
2. **R701 · Los 403 estados ya son el espectro completo, con los pares vectoriales dentro
   (comprobado por código).** La lista contiene todos los multipletes quirales sin masa, no sólo
   el neto. El contenido de su(6) es **7×6 + 13×6̄ + 3×15 + 20**, más 218 singletes. Los pares
   bajo su(6) son 7×(6 + 6̄) y el 20, que es real. El neto es 6×6̄ + 3×15: las tres familias.
   Bajo todo g0 no abeliano hay 65 multipletes: 24 pares (o reales) y 34 netos. Contando también
   todas las cargas U(1), sólo **3 copias de (6 + 6̄)** son vectoriales de verdad (36 de los 185
   estados con su(6)). El resto de los pares vectoriales del Modelo Estándar son quirales bajo
   los grupos ocultos o las U(1), y sólo pueden ganar masa cuando esos grupos se rompan.
   *De paso:* la «su(6) anómala» de R555 es un artefacto. Allí se tomó como conjugación la
   inversión del orden de los índices de Dynkin, pero en esta base la cadena de su(6) es
   4‑1‑0‑2‑3. Con esa conjugación equivocada sale exactamente el «6 + 10» de R555.
3. **R702 · Coeficientes beta (comprobado por código, exacto).** Con el espectro completo,
   b₆ = −18 + 19 = **+1** (no cambia respecto a R694, que ya usaba los 403 estados). Si sólo se
   contara el neto, b₆ = −9. Los factores ocultos dan b = 23, 4, 4 (los tres su(3)₁), 19 (su(2)₁)
   y 19 (su(2)₃): ninguno es asintóticamente libre, así que nada confina por encima de v. El
   coeficiente a dos lazos es b₆₆ = 911/3. En el Modelo Estándar, todo el contenido cargado suma
   b = (19, 13, 10), es decir 19 universal más la parte gauge. Los extras (todo menos 3 familias
   y un par de Higgs) son **(10 + 10̄) + 9×(5 + 5̄) + el par de tripletes de color del Higgs**,
   con Δb = (12,4; 12; 13).
4. **R703 · A dos lazos el ajuste con SUSY sobrevive (comprobado por código, dos lazos).** Por
   debajo de v corre el MSSM a dos lazos (con el Yukawa del top), con SUSY a 1 TeV y el Modelo
   Estándar debajo.
   * Si se ajusta sin²θ_W exacto: v = 1,57·10¹⁶ GeV y α_s = 0,121 (+2,5 %).
   * Si se ajusta α_s exacto: v = 1,32·10¹⁶ GeV y sin²θ_W = 0,2319 (+0,3 %).
   * **Ventana al 3 %: v = 1,1–1,6·10¹⁶ GeV.** Al 10 %: 0,75–2,4·10¹⁶. A un lazo eran 1,4–2,0·10¹⁶.

   Por encima de v corren los seis factores a dos lazos con el espectro completo (extras en v).
   Sale **α_cuerda⁻¹ = 23,9** y M_cuerda = 3,8·10¹⁷ GeV, con v/M_cuerda = 0,041. Si los extras
   estuvieran en M_cuerda, b₆ = −8, α_cuerda⁻¹ = 29,0 y M_cuerda = 3,5·10¹⁷ GeV. La predicción a
   baja energía es la misma en los dos casos. **Perturbatividad:** b₆ podría llegar a ~26 (con
   α_cuerda⁻¹ ≥ 10) o a ~32 (polo de Landau) antes de romper nada, así que b₆ = 1 está muy lejos.
   Lo que sí estropea el ajuste es que los extras sean **ligeros**: por debajo de ~10¹¹ GeV
   llevan α_u a un polo de Landau. Tienen que estar a ≳ 10¹⁴–10¹⁵ GeV.
5. **R704 · Sin SUSY sigue sin haber ajuste (comprobado por código, dos lazos).** Con el Modelo
   Estándar por debajo de v no hay ventana del 5 % ni del 3 %. Si se ajusta sin²θ_W, v = 1,1·10¹³
   GeV y α_s = 0,074. La ventana del 10 % es 2,4–5,6·10¹⁴ GeV.

**Veredicto: el ajuste del 3 % sobrevive**, y a dos lazos mejora un poco: α_s y sin²θ_W caen a
la vez a menos del 0,5 % en v ≈ 1,3·10¹⁶ GeV. Hay una condición nueva: los extras vectoriales
(Δb ≈ 12–13) tienen que ser pesados, ≳ 10¹⁴ GeV, idealmente a la escala de ruptura v.

| Registro | Contenido | Confianza |
|---|---|---|
| R700 | De las 12 asignaciones de helicidad en θ²/θ³, sólo una es libre de anomalías (GS + gravedad, exacto); es el espectro congelado de 403 estados | comprobado por código (exacto) |
| R701 | su(6): 7×6 + 13×6̄ + 3×15 + 20; pares 7×(6+6̄) + 20, neto 6×6̄ + 3×15; g0: 24 pares / 34 netos; vectoriales con todas las U(1): sólo 3×(6+6̄); R555 era un artefacto de conjugación | comprobado por código (exacto) |
| R702 | b = (1, 23, 4, 4, 19, 19) con el espectro completo; b₆ neto = −9; extras SM = (10+10̄) + 9(5+5̄) + tripletes del Higgs, Δb = (12,4; 12; 13) | comprobado por código (exacto) |
| R703 | Dos lazos con SUSY: ventana al 3 % de 1,1–1,6·10¹⁶ GeV; α_cuerda⁻¹ = 23,9; perturbativo hasta b₆ ~ 26–32; extras ≳ 10¹⁴ GeV | comprobado por código (dos lazos) + hipótesis |
| R704 | Sin SUSY, ninguna ventana al 5 % (a uno y dos lazos) | comprobado por código (dos lazos) |

## 1. Lo básico

**Qué es un par vectorial.** Una partícula de materia es un fermión de Weyl con una
quiralidad. Si para un estado de cargas R también existe, sin masa, otro con las cargas
conjugadas R̄, los dos pueden juntarse en un fermión de Dirac con masa, como el electrón con
su positrón. Eso es un **par vectorial**, y nada lo protege de tener masa. Lo que sobrevive a
baja energía es el **índice neto**, N(R) − N(R̄). Las tres familias del Modelo Estándar son
netas: no tienen pareja.

**Por qué importa para la unificación.** Un acoplamiento gauge α corre con la escala μ como

  α⁻¹(μ) = α⁻¹(μ₀) + (b/2π)·ln(μ₀/μ),

con b = −3·C(G) + Σ T(R). Aquí C(G) es el número del grupo (6 para su(6), 3 para su(3), 2 para
su(2)), y T(R) el índice de cada multiplete quiral (½ para un 6 de su(6), 2 para un 15, 3 para
un 20). Un par vectorial suma a b aunque no sume al índice. Por eso hace falta el espectro
completo, no sólo el neto. Ejemplo: 7 sextetes y 13 antisextetes dan 20×½ = 10; tres 15 dan 6;
un 20 da 3. En total Σ T = 19, y b₆ = −3·6 + 19 = +1.

**Qué son las «clases de helicidad».** En un orbifold Z6-II el giro θ actúa en los sectores
torcidos θ² y θ³. Los estados fundamentales a la izquierda (T₂ y T₃) se separan en clases según
la fase de σ, que es la acción de θ sobre ellos. Cada estado sin masa combina una clase izquierda
con un estado derecho de helicidad fija. En θ², las dos helicidades difieren en la fase
e^{2πi·(−1/2)}, así que las clases van de 3 en 3: (2, 5). En θ³ difieren en e^{2πi/3}, así que
van de 2 en 2: (3, 5). El método sin χ fija σ sólo salvo un escalar global, y por tanto no sabe
cuál de las clases es la izquierda. Ésa era la duda de R555.

**Cómo se decide: anomalías.** Una teoría consistente no puede tener anomalías gauge. En la
cuerda heterótica sí se permite una U(1) «anómala», cancelada por el mecanismo de Green y
Schwarz. Pero entonces todas las anomalías tienen que factorizar de una forma fija. Para
cualquier dirección x del álgebra de Cartan,

  Σ_estados (q·x)³ = (1/8)·(t·x)·(x·K·x),

donde t = Σ q es la dirección anómala y K la forma invariante (en esta base, K vale 1 sobre la
media co-raíz de un factor de nivel 1). Con x en un factor no abeliano, el lado derecho es cero
(t es ortogonal a los factores simples), y queda la anomalía cúbica de ese factor. Con x mixto,
salen las condiciones de universalidad Tr(Q_A T_a²) = k_a·Tr(Q_A)/24, la de Green–Schwarz con
gravedad. Es una identidad exacta entre polinomios cúbicos en 19 variables. La comprobamos
término a término en racionales (`gs_exact`).

## 2. R700: el escaneo de helicidades

| θ² izquierda | θ⁴ (CPT de θ² derecha) | θ³ izquierda | estados | ¿anomalías canceladas? |
|---|---|---|---:|---|
| 2 | 5 | 3 | 403 | **sí (exacto)** |
| las otras 11 combinaciones | | | 400–408 | no: la razón varía entre −0,02 y 0,31 |

Además, la clase 5 de T₃ es exactamente la conjugada (−q) de la clase 3, como debe ser para el
par de helicidades de un sector autoconjugado (θ³ = θ⁻³). La clase 1 (44 estados) es
autoconjugada y no tiene compañera a distancia 2, así que se proyecta. Las dimensiones
81 = 39 + 42 y 128 = 44 + 42 + 42 incluyen la degeneración de puntos fijos: T_k es el módulo de
estados fundamentales del retículo, de dimensión √|K_k/(1 − θ^k)Γ|.

Confianza: **comprobado por código**. Hipótesis: el método sin χ (sectores sin torcer, θ de
Lepowsky, T₂ y T₃ en momento 0) y que la única ambigüedad es el escalar de σ en cada T_k.

## 3. R701: el espectro completo, sector por sector

Contenido de su(6) por sector (multiplicidad incluyendo las dimensiones ocultas):

| sector | 6 | 6̄ | 15 | 20 | singletes |
|---|---:|---:|---:|---:|---:|
| sin torcer (E₁ + E₂ + E₃, 202 estados) | 3 | 6 | 3 | 1 | 83 |
| θ (78) | 0 | 2 | 0 | 0 | 66 |
| θ² (39) | 4 | 0 | 0 | 0 | 15 |
| θ³ (42) | 0 | 0 | 0 | 0 | 42 |
| θ⁴ (42) | 0 | 5 | 0 | 0 | 12 |
| **total** | **7** | **13** | **3** | **1** | **218** |

Los multipletes con su(6) y sus cargas ocultas:

| su(6) | su(3)₁ [f1] | su(2)₁ | su(2)₃ | copias |
|---|---|---|---|---:|
| 15 | 3 | · | · | 1 (las tres familias: un triplete de familia) |
| 6̄ | 3 | · | · | 2 |
| 6̄ | · | · | · | 3 |
| 6̄ | · | 2 | 2 | 1 |
| 6 | 3̄ | · | · | 1 |
| 6 | · | 2 | · | 1 |
| 6 | · | · | 2 | 1 |
| 20 | · | · | · | 1 |

Comprobación: la anomalía de su(6) es 7·(+1) + 13·(−1) + 3·(+2) + 1·0 = 0. Con SU(5) ⊂ SU(6)
(6 = 5 + 1, 15 = 10 + 5, 20 = 10 + 10̄), el contenido del Modelo Estándar es 4×10 + 1×10̄ + 10×5
+ 13×5̄. **Neto: 3×(10 + 5̄)**, las tres familias (R682). **Pares:** (10 + 10̄) y 10×(5 + 5̄).

**Cuántos son vectoriales de verdad.** Contamos estados cuyo peso opuesto exacto, con todas las
cargas (Cartan de los no abelianos y las seis U(1)), también está en el espectro. De los 185
estados con su(6), sólo 36 lo cumplen: 3 copias de (6 + 6̄). Los demás pares del Modelo
Estándar (el 20, los otros (5 + 5̄)) llevan cargas ocultas o U(1) distintas. Un término de masa
para ellos necesita vevs que rompan esos grupos (FI, ruptura de su(6), ruptura del su(3) de
familia). Esto es lo que justifica la pregunta de abajo: **¿a qué escala están los extras?**

**R555 corregido.** En la base de core-30 la cadena de Dynkin de su(6) es 4‑1‑0‑2‑3. La
conjugación de verdad intercambia los índices 4↔3 y 1↔2. Si se toma, como en
`scripts/core28_d4e7e8.py`, la inversión (a₀…a₄) → (a₄…a₀) como conjugación, el 6̄ se empareja
con el 15 y el 6 con el 20. Sale «neto» 10 y 6, exactamente el «6·6̄ + 10·15̄» y la anomalía −26
de R555. Así que R555 era un artefacto de convenio, no un fallo del método. (Comprobado por
código para el espectro de core-30; que core-28 usara el mismo orden de raíces es muy probable,
porque las dos salen de `g0_factors`, pero no lo hemos vuelto a ejecutar.)

## 4. R702: los coeficientes beta

**Un lazo, N = 1, espectro completo** (b = −3C(G) + Σ T(R), con T(fund) = ½ en cada factor):

| factor | su(6)₁ | su(3)₁ [f1] | su(3)₁ [f2] | su(3)₁ [f3] | su(2)₁ | su(2)₃ |
|---|---:|---:|---:|---:|---:|---:|
| b | **+1** | +23 | +4 | +4 | +19 | +19 |

Si sólo se cuenta el neto (6×6̄ + 3×15), b₆ = −18 + 3 + 6 = −9. Con sólo las compleciones
su(6) del MSSM (3×15 + 7×6̄ + 1×6), b₆ = −8. Dos lazos (convenio de `gauge_running`:
dα_a⁻¹/dt = −b_a/2π − Σ_b b_ab α_b/8π²): b₆₆ = 911/3, b₆,f1 = 56, b₆,su(2) = 9, 9. La matriz entera
está en el JSON.

**Modelo Estándar** (Y normalizada como en GUT, que aquí es k_Y = 5/3):
* todo el contenido cargado: b = (19; 13; 10) = 19 − 3·(0, 2, 3). Universal, porque todo está
  dentro de su(6);
* MSSM: (6,6; 1; −3);
* extras = todo menos 3 familias y un par de Higgs:
  2×(3,1)_{2/3} [un par], 20×(3,1)_{1/3} [10 pares], 2×(3,2)_{1/6} [un par], 2×(1,1)_1 [un par],
  18×(1,2)_{1/2} [9 pares]. Es decir, (10 + 10̄) + 9×(5 + 5̄) + el par de tripletes de color
  compañeros del Higgs. **Δb = (12,4; 12; 13)**: 13 universal menos el par de dobletes del Higgs
  (0,6; 1; 0). La parte no universal (0,4; 0; 1) es el famoso problema de separar dobletes y
  tripletes, igual que en SU(5).

## 5. R703: unificación a dos lazos

**Cómo se calcula.** En la escala v donde su(6) se rompe, α₁⁻¹ = α₂⁻¹ = α₃⁻¹ = α_u⁻¹ (con k_Y = 5/3,
R691). Bajamos con el MSSM a dos lazos y el Yukawa del top (`gauge_running.run_down`) hasta
M_SUSY = 1 TeV. Allí pasamos de DR a MS y seguimos con el Modelo Estándar a dos lazos hasta M_Z.
α_u se fija con α_em(M_Z) e y_t(v) con y_t(M_Z) = 0,95. Predecimos sin²θ_W y α_s (medidos:
0,23121 y 0,1180).

| v (GeV) | sin²θ_W (1 lazo) | α_s (1 lazo) | sin²θ_W (2 lazos) | α_s (2 lazos) | α_u⁻¹ (2 lazos) |
|---|---:|---:|---:|---:|---:|
| 1,0·10¹⁶ | 0,2314 | 0,110 | 0,2331 | 0,113 | 25,4 |
| 1,5·10¹⁶ | 0,2296 | 0,116 | 0,2314 | 0,120 | 25,1 |
| 2,0·10¹⁶ | 0,2284 | 0,121 | 0,2302 | 0,126 | 24,8 |
| 3,0·10¹⁶ | 0,2266 | 0,128 | 0,2285 | 0,134 | 24,5 |

* **Ventanas (sin²θ_W y α_s a la vez):** al 3 %, 1,1–1,6·10¹⁶ GeV (a un lazo 1,4–2,0); al 5 %,
  1,0–1,8·10¹⁶; al 10 %, 0,75–2,4·10¹⁶.
* Con sin²θ_W exacto: v = 1,57·10¹⁶, α_s = 0,121. Con α_s exacto: v = 1,32·10¹⁶,
  sin²θ_W = 0,2319. El MSSM a dos lazos sube α_s unas 0,005 (como se esperaba en astra-line23),
  y eso baja un poco la v preferida.

**Por encima de v** (dos lazos, los seis factores, α_a⁻¹(M_cuerda) = k_a·α_cuerda⁻¹, con
M_cuerda = g·5,27·10¹⁷ GeV; Yukawas desconocidos, no incluidos):

| contenido entre v y M_cuerda | b₆ | α_cuerda⁻¹ | M_cuerda (GeV) | v/M_cuerda |
|---|---:|---:|---:|---:|
| espectro completo (extras en v), 2 lazos | +1 | 23,9 | 3,8·10¹⁷ | 0,041 |
| ídem, 1 lazo | +1 | 24,5 | 3,8·10¹⁷ | 0,041 |
| sólo compleciones del MSSM (extras en M_cuerda) | −8 | 29,0 | 3,5·10¹⁷ | 0,045 |

* **Perturbatividad:** α_su(6)⁻¹(v) = 25,0. Para que α_cuerda⁻¹ no baje de 10, b₆ tendría que
  ser ≤ 26; para no tocar el polo, ≤ 32. b₆ = +1 está muy lejos. Ningún factor oculto se acerca
  al régimen fuerte: el menor α⁻¹ en el camino es 23,9.
* **Los extras por debajo de v** (todos a una masa común M_X, Δb = (12,4; 12; 13), dos lazos,
  v fijo en 1,57·10¹⁶):

  | M_X (GeV) | α_u⁻¹(v) | sin²θ_W | α_s |
  |---|---:|---:|---:|
  | 10³, 10⁶, 10⁹ | polo de Landau | — | — |
  | 10¹² | 5,4 | 0,2307 | 0,097 |
  | 10¹⁴ | 14,9 | 0,2304 | 0,109 |
  | 10¹⁵ | 19,6 | 0,2307 | 0,114 |
  | 3·10¹⁵ | 21,8 | 0,2309 | 0,117 |
  | v | 25,0 | 0,2312 | 0,121 |

  Los extras ligeros no cambian sin²θ_W (son casi SU(5) completos), pero bajan α_s a través del
  par de tripletes del Higgs, y por debajo de ~10¹¹ GeV no hay teoría perturbativa. Cerca de
  10¹⁵ GeV ayudan un poco: α_s pasa de 0,121 a 0,114–0,117.

**Hipótesis.** Una sola escala de ruptura v (los umbrales de la ruptura de su(6) son de teoría de
campos y dependen del vacío de core-32: no están incluidos), SUSY a 1 TeV, Yukawas por encima
de v despreciados, umbrales de cuerda universales (R692) y un solo par de Higgs ligero.

Confianza: **comprobado por código a dos lazos**. Que la ruptura de su(6) y las masas de los
extras estén a esas escalas es una **idea por comprobar** (core-32).

## 6. R704: sin SUSY de espacio-tiempo

El propietario no exige SUSY de espacio-tiempo, así que también la calculamos sin ella. Con el
Modelo Estándar (un doblete de Higgs) entre M_Z y v, a dos lazos:

| v (GeV) | sin²θ_W | α_s |
|---|---:|---:|
| 1,0·10¹⁵ | 0,2058 | 0,138 |
| 1,5·10¹⁶ | 0,1906 | 0,298 |
| 1,1·10¹³ (sin²θ_W exacto) | 0,2312 | 0,074 |

No hay ventana al 3 % ni al 5 %. Al 10 %, 2,4–5,6·10¹⁴ GeV, a dos lazos (a un lazo 4,2–5,6·10¹⁴).
Por encima de v, sin SUSY y con sólo fermiones de Weyl, b₆ = −22 + (2/3)·19 = −9,3, o −3 con
todos los escalares. Los dos son asintóticamente libres, así que no hay problema de
perturbatividad: con fermiones solos, α_cuerda⁻¹ = 57. El problema es de baja energía: el
Modelo Estándar solo no unifica en un punto. Para encajar sin SUSY harían falta estados ligeros
que no sean SU(5) completos, a escalas intermedias. Pregunta abierta.

## 7. Veredicto y qué significa para el objetivo

* **El ajuste del 3 % sobrevive a los dos lazos y al espectro completo.** b₆ = +1 no era un
  artefacto del índice neto: el espectro completo ya estaba en los datos, y ahora sabemos que es
  el único con anomalías consistentes (R700). A dos lazos, sin²θ_W y α_s encajan a la vez a
  menos del 0,5 % con v ≈ 1,3·10¹⁶ GeV ≈ 0,035·M_cuerda, y α_cuerda⁻¹ ≈ 24.
* **Condición nueva:** los extras, (10 + 10̄) + 9×(5 + 5̄) más los tripletes del Higgs (Δb ≈ 12–13), tienen que ser pesados,
  ≳ 10¹⁴ GeV, y lo natural es que sea en v. La mayoría son quirales bajo los grupos ocultos y las
  U(1), así que su masa viene de las mismas vevs que rompen esos grupos: es un requisito para el
  vacío de core-32, no un fallo.
* **Sin SUSY** este punto no encaja sólo con el contenido del Modelo Estándar (R704).

## 8. Siguiente paso

1. **core-32 (dueño del vacío):** comprobar que el vacío D/F-plano que rompe su(6) da masa a
   (10 + 10̄) + 9×(5 + 5̄) a ~v y deja ligero un solo par de dobletes (separación
   doblete‑triplete). Con su espectro pesado, calcular los umbrales de la ruptura de su(6), que
   son la incertidumbre que queda (del orden de 1 % en α_s).
2. Volver a ejecutar `scripts/core28_d4e7e8.py` con la conjugación correcta, para cerrar R555
   formalmente.
3. Sin SUSY: buscar en este espectro estados no SU(5)‑completos que puedan quedarse a escalas
   intermedias y hacer que el Modelo Estándar unifique.

## Referencias

* Coeficientes beta a dos lazos con supersimetría: S. P. Martin y M. T. Vaughn, Phys. Rev. D 50
  (1994) 2282, arXiv:hep-ph/9311340 (tal como los implementa `gauge_running.susy_betas`).
* Sin supersimetría: M. E. Machacek y M. T. Vaughn, Nucl. Phys. B222 (1983) 83; B236 (1984) 221.
* Cancelación de anomalías de Green y Schwarz con una U(1) anómala en 4D: M. Dine, N. Seiberg y
  E. Witten, Nucl. Phys. B289 (1987) 589.
* Relación M_cuerda = g·5,27·10¹⁷ GeV: V. S. Kaplunovsky, Nucl. Phys. B307 (1988) 145.
