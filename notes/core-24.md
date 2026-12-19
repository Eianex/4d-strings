# R480–R483 · El paisaje de vacíos que conservan su(3)_B × su(2)_7, sus hipercargas y la evolución de los acoplamientos

Registros R480–R483. Autor `opus-5.5-high`, 16 de diciembre de 2026. Continúa
[core-23.md](core-23.md) (R460–R463), [core-21.md](core-21.md) (R430–R434) y
[core-19.md](core-19.md). Solo usamos los primos 2 y 3. Código:
[`src/strings4d/core_twentyfour.py`](../src/strings4d/core_twentyfour.py); pruebas:
[`tests/test_core_twentyfour.py`](../tests/test_core_twentyfour.py) (4 rápidas, unos 20 s; 3
lentas con `STRINGS4D_SLOW=1`, unos 6 min).

## Respuesta corta

1. **El paisaje** (R480). Buscamos todos los vacíos D-planos con el término de Fayet–Iliopoulos
   (FI) cuyos vevs son singletes de su(3)_B y de su(2)_7. Hasta 4 vevs la búsqueda es exhaustiva.
   No hay ninguno con 1, 2 o 3 vevs. Con 4 vevs hay exactamente **24**, R432 incluido, y los 24
   son F-planos a todos los órdenes. Para soportes mayores tomamos 400 vértices al azar del
   politopo D-plano: salen 343 soportes distintos, de 4 a 13 vevs. Solo **35** son F-planos a
   todos los órdenes: los 24 de 4 vevs y **11 de 6 vevs**. Los otros 308 tienen un término F a
   orden cúbico (304) o cuártico (4). Todos los vacíos planos dan uno de dos grupos:
   su(2)⁵ ⊕ su(3)_A ⊕ su(3)_B ⊕ u(1)⁵ (4 vevs) o su(2)⁴ ⊕ su(3)_A ⊕ su(3)_B ⊕ u(1)⁴ (6 vevs).
2. **Lo que fija el contenido neto** (R481, exacto). Un término de masa empareja R con R̄ del
   grupo que no se rompe. Por eso **el contenido neto bajo SU(3) × SU(2) × U(1)_Y depende solo
   de la Y elegida, no de qué campos ganan masa**. Además, el (3̄, 2) de R432 no tiene conjugado
   en todo el espectro. Así que **en cualquier vacío de esta familia hay exactamente un doblete de
   quarks neto: como mucho una familia completa**. Y la condición FI hace que toda Y que deje
   intactos los vevs sea automáticamente libre de la anomalía del U(1)_A.
3. **Hipercargas en cada vacío** (R481). Con la condición de R461 (todos los tripletes de color
   ligeros con carga de quark singlete) salen dos resultados:
   * **4 vevs**: k_Y = 7/3, como en R432, en los 24 vacíos;
   * **6 vevs**: **k_Y = 4/3**, el primer valor por debajo del de SU(5) (5/3) en esta línea. El
     contenido neto es el mismo de R462: Q + 9 d^c + (6, 2) + (6̄, 1) + H_u + e^c + 16 singletes
     de carga ½.

   Sin esa condición, en cada vacío existe una Y con **una familia neta completa** (Q, u^c, d^c,
   L, e^c). Pero solo con k_Y grande, **k_Y ≥ 79/12 ≈ 6,6** (4 vevs) o **≥ 73/3** (6 vevs), y
   siempre con tripletes de color de carga exótica (4/3, 7/3, −5/3).
4. **Evolución de los acoplamientos** (R483). La usamos con los niveles reales (k₃ = 2, k₂ = 1)
   y el contenido neto, a uno y dos lazos, con y sin supercompañeros.
   * **sin²θ_W(M_Z)**: sale 0,09–0,14 con k_Y = 7/3 y **0,206–0,219 con k_Y = 4/3**. El valor
     medido es 0,231, así que el vacío de 6 vevs se acerca mucho.
   * **α_s(M_Z)**: sale **0,011–0,019 en todos los casos**, diez veces menos que el medido
     (0,118). El nivel 2 de su(3)_B y los sextetes, obligados por el índice, debilitan demasiado
     el color.
   * **Espectro ligero completo** (los 96–97 campos): α_em(M_Z) no se alcanza con ningún valor de
     α_string. La mayoría de esos estados tendrían que ser pesados.
5. **No hecho**: la fase de σ en θ³ con la traza modular (objetivo 3).

| Registro | Contenido | Confianza |
|---|---|---|
| R480 | Censo: 0 soportes D-planos con ≤ 3 vevs, 24 con 4 (exhaustivo); 343 vértices de 4–13 vevs (400 LP); 35 F-planos a todos los órdenes (24 de 4 vevs y 11 de 6), 304 con término F cúbico y 4 cuártico; dos grupos no rotos | comprobado por código (reglas de selección necesarias; muestreo LP no exhaustivo por encima de 4 vevs) |
| R481 | Contenido neto = función solo de Y; Q neto = 1 en todo vacío (≤ 1 familia); k_Y de R461: 7/3 (4 vevs) y 4/3 (6 vevs), mismo neto que R462; familia neta completa posible con k_Y ≥ 79/12 (4 vevs) y ≥ 73/3 (6 vevs), con tripletes exóticos | exacto (índice y R461) + comprobado por código (búsqueda de Y en coma flotante, rehecha en exacto para los mejores puntos) |
| R482 | Vacío de 6 vevs: 149 campos, 12 comidos, 55 términos de masa permitidos, 40 masivos, 97 ligeros (242 estados); sin anomalías; Yukawa cúbicos «down» (3) y «up» (1, con u^c vectorial) | comprobado por código (reglas necesarias: cota inferior de lo ligero) |
| R483 | Evolución con k₃ = 2: α_s(M_Z) = 0,011–0,019; sin²θ_W = 0,09–0,14 (k_Y = 7/3) o 0,206–0,219 (k_Y = 4/3); el espectro ligero completo no alcanza α_em; los datos piden k₃ ≈ 1,03–1,11 y k_Y ≈ 1,25–1,48 con contenido SM/MSSM | comprobado por código (lazos 1 y 2, solo gauge) + argumento físico (umbrales en escalones, escala de Kaplunovsky) |

## 1. Lo básico

**Qué es un vacío aquí.** La forma equilibrada 1⁷2⁻⁵3⁻⁵6⁷, en el punto de Gepner, tiene un U(1)
anómalo. Su término de Fayet–Iliopoulos obliga a encender valores esperados (vevs) de algunos
escalares. Llamamos μ_i a la carga (el peso) del estado i bajo el Cartan del grupo g0 (un vector
de 18 números) y t_A a la dirección anómala. La condición D es

  Σ_i w_i μ_i = −t_A,  con w_i = |φ_i|² > 0.

Es decir, −t_A tiene que ser una combinación con coeficientes positivos de los pesos con vev.
Los **soportes mínimos** (los vértices del politopo de soluciones) son los vacíos con menos
vevs. Rompen lo mínimo del grupo gauge.

**La condición F.** Un término del superpotencial ψ·φ₁·φ₂··· con todos los φ con vev da F_ψ ≠ 0
y rompe la supersimetría. Lo permiten las reglas de R389: suma de cargas cero, suma de sectores
torcidos 0 módulo 6 y, si es cúbico, momentos H que suman (1, 1, 1). Un vacío es «F-plano a
todos los órdenes» si no hay ningún término así hasta un grado D. Por encima de D ya es imposible
sumar carga cero (cota de `all_orders_bound`). Las reglas son **necesarias**: con más reglas
habría menos términos, así que «F-plano» es robusto.

**Qué conservamos.** Solo vevs de estados singletes de su(3)_B y de su(2)_7 (141 de 263 clases),
para que esos dos factores, color y SU(2)_L en la lectura de R432, sigan intactos.

**Normalización de la hipercarga.** Es la de core-23: k_Y = 2|y|². Para la hipercarga de SU(5),
Tr Y² sobre el 5 vale 3·(1/3)² + 2·(1/2)² = 5/6, y k_Y = 2 · 5/6 = 5/3. En la escala de la
cuerda, sin²θ_W = k₂/(k₂ + k_Y). Con k₂ = 1 y k_Y = 5/3 sale 1/(1 + 5/3) = 3/8 = 0,375. Con
k_Y = 4/3 sale 1/(1 + 4/3) = 3/7 ≈ 0,43, y con k_Y = 7/3, 3/10 = 0,30. Y α₃ = α_string/k₃: con
k₃ = 2, el color empieza la mitad de fuerte que el SU(2).

## 2. R480: el censo de vacíos

**Exhaustivo hasta 4 vevs** (`small_supports`). Para cada subconjunto de k candidatos resolvemos
las ecuaciones normales G·w = −b, con G_ij = μ_i·μ_j y b_i = μ_i·t_A. Nos quedamos con los que dan
residuo cero y todos los w_i > 0, y rehacemos los pesos en aritmética exacta. Son
C(141, 4) ≈ 1,6·10⁷ subconjuntos para k = 4.

| vevs | soportes D-planos |
|---|---|
| 1, 2, 3 | 0 |
| 4 | 24 |

Los 24 tienen pesos w = 24 en cada vev (λ = 1), son F-planos a todos los órdenes (cota 7) y no
tienen conflictos no abelianos. Rompen dos su(2) y dejan u(1)⁵. Según el par de su(2) roto hay
tres patrones, con 8 vacíos cada uno: {1, 4} (el de R432), {0, 2} y {3, 5}, en los índices de
`core_fourteen`.

**Vértices mayores** (`lp_vertices`, 400 semillas). Minimizamos un coste lineal al azar sobre el
politopo y quitamos un estado de cada par en conflicto (misma clase, pesos que difieren en una
raíz). Salen 343 soportes distintos:

| vevs | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 | 13 |
|---|---|---|---|---|---|---|---|---|---|---|
| soportes | 24 | 58 | 93 | 88 | 34 | 18 | 14 | 10 | 2 | 2 |
| F-planos a todos los órdenes | 24 | 0 | 11 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |

Los 308 que fallan tienen una fuente F de grado 3 (304) o 4 (4). La F-planitud es, por tanto, un
filtro muy fuerte. Los 11 planos de 6 vevs tienen pesos 12 en cada vev y cota 6. Sus vevs están
en θ⁴ y en el sector sin torcer E₁. Rompen tres su(2): {0, 3, 4} o {1, 2, 5}. Queda
su(2)⁴ ⊕ su(3)_A ⊕ su(3)_B ⊕ u(1)⁴, de dimensión 32.

Confianza: **comprobado por código**. Hasta 4 vevs, exhaustivo. Por encima, muestreo: puede
haber más vértices planos que no hemos visto.

## 3. R481: hipercargas y contenido neto en cada vacío

**Por qué basta con Y.** Un término de masa X·Y·Πφ empareja una representación con su conjugada
bajo el grupo que no se rompe, y por tanto con hipercarga opuesta. Al contar N(R) − N(R̄) por
valor de (SU(3), SU(2), Y), los pares masivos se cancelan. El contenido neto es el del espectro
sin masa completo y **solo depende de Y**. La masa decide qué pares vectoriales quedan ligeros,
no el contenido neto.

**Por qué hay un solo Q neto.** El (3̄, 2) de R432 es el único bifundamental de su(3)_B × su(2)_7
y no tiene conjugado (R432). En cualquier vacío de esta familia el número neto de dobletes de
quarks es exactamente 1. **Como mucho, una familia completa.** Es un resultado exacto, para
cualquier Y.

**Anomalía.** Si Y deja intactos los vevs, Y·μ_i = 0 para cada vev. Como −t_A = Σ w_i μ_i, sale
Y·t_A = 0. La hipercarga no se mezcla con el U(1) anómalo: lo garantiza el propio término FI.

**Búsqueda de Y** (`hypercharge_scan`). Escribimos Y = Σ y_k q_k sobre los u(1)^n que quedan
(n = 5 con 4 vevs, n = 4 con 6) y fijamos Y(Q) = 1/6. Cada clase de campos da «hiperplanos
objetivo»:

* tripletes de color: Y = −2/3 (u^c) o 1/3 (d^c);
* dobletes sin color: Y = ±1/2 (L o H);
* singletes sin color: Y = ±1 (e^c).

Recorremos todas las elecciones de hasta n − 1 hiperplanos. Son 134 objetivos y unos 5·10⁶
puntos en R432. Para cada familia que queda evaluamos su punto de k_Y mínimo y un punto genérico.
Puntuamos el contenido neto y rehacemos en exacto los mejores puntos.

**Resultados** (todos los vacíos de un mismo tamaño dan lo mismo: 9 de los 24 de 4 vevs, de los
patrones {1, 4} y {0, 2}, y los 11 de 6 vevs; el patrón {3, 5} no está calculado, ver §7):

| | 4 vevs (R432 y los otros) | 6 vevs |
|---|---|---|
| k_Y con la condición de R461 (tripletes ligeros = quarks) | **7/3** (dos patrones, 7/3 y 7/3) | **4/3** (dos patrones, 4/3 y 13/3) |
| contenido neto en ese mínimo | Q + 9 d^c + (6, 2)_{−1/6} + (6̄, 1)_{−1/3} + H_u + e^c + 16 (1, 1)_{−1/2} | el mismo |
| k_Y mínimo absoluto con Y(Q) = 1/6 | 49/39 ≈ 1,26 | 17/15 ≈ 1,13 |
| k_Y mínimo con algún u^c neto | 23/6 ≈ 3,8 | 16/3 ≈ 5,3 |
| k_Y mínimo con algún L neto | 4/3 (con 3 L y 7 d^c, sin u^c ni e^c) | 17/15 |
| k_Y mínimo con una familia neta completa | **79/12 ≈ 6,6** | **73/3 ≈ 24,3** |

**El vacío de 6 vevs y k_Y = 4/3.** Con 6 vevs más campos ganan masa, así que quedan menos
tripletes ligeros a los que imponer carga de quark. Por eso k_Y baja de 7/3 a 4/3. En la escala de
la cuerda daría sin²θ_W = 3/7 ≈ 0,43, más que el 3/8 de las GUT.

**Las familias completas.** Existen en todos los vacíos, pero siempre con un precio:

* **4 vevs, k_Y = 79/12**: Q + 2 u^c + 5 d^c + 4 L + 5 e^c, más 2 tripletes de carga 4/3, los
  sextetes y 52 estados sin color de carga fraccionaria (1/8, 3/8, …);
* **6 vevs, k_Y = 73/3**: Q + 2 u^c + d^c + 12 L + 13 e^c, más 6 tripletes de cargas 4/3, 7/3 y
  −5/3, los sextetes y **ningún** estado sin color de carga fraccionaria.

Con k_Y tan grande, sin²θ_W en la escala de la cuerda vale 0,13 (79/12) o 0,04 (73/3). Siguiendo
la indicación del propietario, los estados exóticos son una pregunta abierta. Pero el valor de
k_Y es un problema medible: lo veremos en la evolución (R483).

Confianza: el índice y la independencia de la masa son **exactos**. Los valores de k_Y con la
condición de R461 son **comprobado por código** (exacto en racionales). Los mínimos del barrido
son **comprobado por código**: barrido en coma flotante con tolerancia 10⁻⁷, y rehechos en exacto
los mejores puntos (79/12, 73/3). Que no haya mínimos más bajos entre familias de dimensión
positiva solo está comprobado en su punto de k mínimo y en un punto genérico.

## 4. R482: el espectro ligero del vacío de 6 vevs

Usamos el método de R460 (`core_twentythree.light_spectrum`) con los 6 vevs
(6, 166, 190, 219, 224, 241) de `core_eighteen.classes`:

* 149 campos quirales; se comen 12, uno por generador roto: 9 de los tres su(2) rotos (3 cada
  uno) y 3 de las direcciones u(1) rotas (de u(1)⁷ quedan u(1)⁴);
* 55 términos de masa permitidos, 40 campos masivos;
* **97 campos ligeros, 242 estados**;
* sin anomalías: cúbicas y mixtas de u(1)⁴, gravedad, su(3)_A, su(3)_B y Witten;
* bajo su(3)_B: 13·3 + 6·3̄ + 2·6̄ + 6 + 8 (igual que R460). su(3)_A solo tiene un octete;
* Yukawa cúbicos permitidos: 3 de tipo «down», Q d^c H_d, y 1 de tipo «up», con un u^c que tiene
  pareja vectorial;
* 80 estados incumplen la regla de cuantización Q_el = 2t/3 mód 1. Antes eran 56: es una pregunta
  abierta, no un defecto.

Confianza: **comprobado por código** (las reglas necesarias dan una cota inferior de lo ligero).

## 5. R483: la evolución de los acoplamientos

**Cómo se calcula.** En la escala de la cuerda M_s = g_string · 5,27·10¹⁷ GeV (Kaplunovsky,
hep-th/9205070) los acoplamientos valen α_a⁻¹ = k_a · α_string⁻¹. Para bajar a M_Z usamos

  dα_a⁻¹/d ln μ = −b_a/(2π) − Σ_b b_ab α_b/(8π²).

Los coeficientes de un lazo son b_a = −11/3 C(G) + 2/3 Σ_fermiones S(R) + 1/3 Σ_escalares S(R)
sin supersimetría, y b_a = −3 C(G) + Σ_quirales S(R) con ella. S(R) es el índice de Dynkin:
½ para el 3, 5/2 para el 6 y 3 para el 8. Los de dos lazos salen de las fórmulas generales de
Machacek–Vaughn y Martin–Vaughn (hep-ph/9311340). El código reproduce exactamente las tablas del
Modelo Estándar y del MSSM (prueba `test_r483_betas_reproduce_sm_and_mssm`). Fijamos α_string
con α_em(M_Z)⁻¹ = 127,951 y predecimos sin²θ_W y α_s. Los acoplamientos de Yukawa no entran: el
contenido neto no tiene u^c, así que no hay Yukawa del top.

**Un ejemplo de los coeficientes.** Con el contenido neto de R462 y sin supersimetría,
b₃ = −11 + 2/3 · [Q: 2 · ½ + 9 d^c · ½ + (6, 2): 2 · 5/2 + (6̄, 1): 5/2] = −11 + 2/3 · 13 = −7/3.
En el Modelo Estándar, b₃ = −7. Con supersimetría, b₃ = −9 + 13 = +4. El color casi no crece
hacia energías bajas, y con supercompañeros se debilita.

**Resultados** (M_SUSY = 1 TeV con supercompañeros; sin ellos, solo los fermiones y un doblete de
Higgs):

| contenido, niveles (k₃, k₂, k_Y) | SUSY 1 lazo | SUSY 2 lazos | sin SUSY 1 lazo | sin SUSY 2 lazos |
|---|---|---|---|---|
| MSSM / SM, (1, 1, 5/3) (control) | 0,216 / 0,219 | 0,218 / 0,248 | 0,173 / — | 0,174 / — |
| MSSM / SM, (2, 1, 7/3) | 0,179 / 0,055 | 0,183 / 0,057 | 0,110 / 0,041 | 0,111 / 0,042 |
| neto R462, (2, 1, 7/3) (R432) | 0,136 / 0,0145 | 0,138 / 0,0143 | 0,092 / 0,0185 | 0,092 / 0,0183 |
| MSSM / SM, (2, 1, 4/3) | 0,242 / 0,029 | 0,243 / 0,030 | 0,218 / 0,019 | 0,218 / 0,019 |
| **neto R462, (2, 1, 4/3) (6 vevs)** | **0,218 / 0,0112** | **0,219 / 0,0111** | **0,206 / 0,0121** | **0,206 / 0,0120** |
| espectro ligero completo (R460 o R482) | sin solución | sin solución | sin solución | sin solución |

Cada casilla es sin²θ_W(M_Z) / α_s(M_Z). Medido: 0,231 / 0,118. «—»: α₃ pasa de 1 antes de M_Z
(no perturbativo). En el control, M_s ≈ 3–4·10¹⁷ GeV y α_string⁻¹ ≈ 22–40, como en
`ky_running` (R402). Con el espectro ligero completo, α_em⁻¹(M_Z) ≥ 178 incluso con
α_string⁻¹ = 3: hay demasiados estados con hipercarga y el electromagnetismo sale demasiado débil.

**Qué niveles piden los datos** (`needed_levels`, de abajo arriba hasta la escala de
Kaplunovsky):

| contenido | k₃ pedido | k_Y pedido |
|---|---|---|
| SM, sin SUSY | 1,03 | 1,25 |
| MSSM, SUSY | 1,11 | 1,48 |
| neto R462, sin SUSY | 0,36 | 1,20 |
| neto R462, SUSY | polo de Landau de α₃ antes de M_s | 1,25 |

**Lectura.**

* **El ángulo débil puede salir.** Con k_Y = 4/3 (6 vevs) sale sin²θ_W(M_Z) = 0,206–0,219,
  frente a 0,231. Los datos piden k_Y ≈ 1,2–1,5, y 4/3 = 1,33 cae dentro. Es la primera vez en
  esta línea que el ángulo débil sale cerca del medido. Curiosidad: el mínimo absoluto de R461,
  49/39 ≈ 1,256, coincide con el 1,25 que piden los datos sin SUSY, pero sin condición sobre los
  tripletes (**idea por comprobar**).
* **El color no sale.** k₃ = 2 divide α₃ por dos en la escala de la cuerda, y el contenido de
  color (sextetes obligados por el índice, 9 d^c) hace que α₃ casi no crezca al bajar. Resultado:
  α_s(M_Z) ≈ 0,011–0,019, unas diez veces menos que lo medido. Los datos piden k₃ ≈ 1, o 0,36
  con este contenido, y un nivel tiene que ser un entero ≥ 1. Con estas hipótesis (umbrales en
  escalón, sin escalas intermedias, contenido neto ligero), **su(3)_B a nivel 2 no puede ser el
  color de la QCD**.
* **Qué podría cambiarlo** (ideas por comprobar): umbrales de la cuerda grandes (Δ₃ del orden de
  −100), mucha materia de color que se desacople justo en M_s, o un color diagonal que no esté en
  g0.

Confianza: **comprobado por código** (dos lazos solo gauge, control con SM y MSSM). La
conclusión sobre el color es un **argumento físico**: depende de las hipótesis de arriba.

## 6. Qué es conocido y qué es nuestro

**Conocido (literatura):**

* la condición D con término FI, los vértices del politopo y las reglas de selección de los
  orbifolds (método estándar, como en R389 y R432);
* sin²θ_W = k₂/(k₂ + k_Y) y α_a⁻¹ = k_a/α_string en la escala de la cuerda (Ginsparg, Phys.
  Lett. B197 (1987) 139; no releído);
* M_s = g_string · 5,27·10¹⁷ GeV (Kaplunovsky, Nucl. Phys. B307 (1988) 145; hep-th/9205070);
* las funciones β de uno y dos lazos (Machacek y Vaughn, Nucl. Phys. B222 (1983) 83; Martin y
  Vaughn, hep-ph/9311340);
* que un nivel k₃ > 1 y la materia exótica empeoran la unificación en la cuerda (Dienes,
  hep-th/9602045, es un repaso; no releído).

**Nuestro:** el censo, la observación de que en esta familia de vacíos el Q neto es 1 y el
contenido neto solo depende de Y, el vacío de 6 vevs con k_Y = 4/3, el barrido de hipercargas con
familias completas a k_Y ≥ 79/12 y la evolución con k₃ = 2 y este contenido.

## 7. Lo que no está hecho

* **Fase de σ en θ³** (objetivo 3). No empezado. El plan es el de core-23 §7: la traza modular
  Z(θ³, σ) con fugacidad en el Cartan de su(3)_B.
* **El barrido de hipercargas en todos los vacíos de 4 vevs.** Al cerrar esta nota estaba hecho
  en los 11 de 6 vevs y en 9 de los 24 de 4 vevs (patrones {1, 4} y {0, 2}; falta el {3, 5}). Todos
  daban exactamente lo mismo dentro de cada tamaño. Los demás son probablemente imágenes por simetría (**idea por comprobar**).
* Vértices con más de 4 vevs: solo muestreados (400 LP). Un muestreo más largo podría encontrar
  más vacíos planos.
* Vacíos no mínimos (uniones de vértices): rompen más, pero podrían cambiar la Y posible.
* Umbrales de la cuerda (Δ_a) y masas reales de los pares vectoriales en la evolución.

## Siguiente paso

1. Buscar un color con k₃ = 1. En g0 no hay ninguno: los dos su(3) están a nivel 2 (R461), y un
   su(3) diagonal de su(3)_A × su(3)_B tendría nivel 2 + 2 = 4. Habría que buscarlo en otro punto
   del espacio de móduli o en otra forma de la familia. Si no aparece, la lectura
   «su(3)_B = color» queda descartada por los datos, salvo umbrales enormes (punto 2).
2. Umbrales Δ_a de la forma equilibrada (método DKL de `gauge_running`) para ver si un Δ₃ grande
   puede compensar k₃ = 2.
3. La fase de σ en θ³ (objetivo 3).

## Referencias

* P. Ginsparg, «Gauge and gravitational couplings in four-dimensional string theories», Phys.
  Lett. B197 (1987) 139.
* V. Kaplunovsky, «One-loop threshold effects in string unification», Nucl. Phys. B307 (1988)
  145; hep-th/9205070.
* M. E. Machacek, M. T. Vaughn, Nucl. Phys. B222 (1983) 83.
* S. P. Martin, M. T. Vaughn, «Two-loop renormalization group equations in a general quantum
  field theory», Phys. Rev. D50 (1994) 2282, hep-ph/9311340.
* K. R. Dienes, «String theory and the path to unification: a review of recent developments»,
  Phys. Rept. 287 (1997) 447, hep-th/9602045.
* R460–R463: [core-23.md](core-23.md); R430–R434: [core-21.md](core-21.md); R402:
  [astra-line17.md](astra-line17.md).
