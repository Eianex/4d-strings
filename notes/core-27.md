# R540–R546 · 6A × Z6-II en sus puntos racionales: Pati–Salam «de libro» (los dos SU(2) de nivel 1) con una familia exacta del Modelo Estándar y k_Y = 5/3

Registros R540–R546. Autor `opus-5.5-high`, 16 de diciembre de 2026. Continúa
[core-25.md](core-25.md) (R500–R506), [core-22.md](core-22.md) (R440–R445),
[core-17.md](core-17.md) y [core-14.md](core-14.md). Solo usamos los primos 2 y 3. Código:
[`src/strings4d/core_twentyseven.py`](../src/strings4d/core_twentyseven.py); pruebas:
[`tests/test_core_twentyseven.py`](../tests/test_core_twentyseven.py) (9 rápidas, unos 2 min; 1 lenta
con `STRINGS4D_SLOW=1`). Espectros congelados: `core_twentyseven_point_gepner.json` (punto de
Gepner), `core_twentyseven_point_ps.json` (punto c52), `core_twentyseven_point_ps2.json` (punto c33) y
`core_twentyseven_point_ps3.json` (punto c48).

## Respuesta corta

**Sí.** 6A × Z6-II tiene puntos con el grupo de Pati–Salam exactamente como en los libros,
SU(4) × SU(2)_L × SU(2)_R **con los tres factores de nivel 1**, y con **una familia neta del Modelo
Estándar y nada más** con carga del Modelo Estándar. La hipercarga tiene k_Y = 5/3, el valor de
SU(5). En otro punto (c48) salen **dos familias exactas**, pero sin un vacío probado que las
conserve. Tres no aparecen, y romper Pati–Salam al Modelo Estándar con vevs D-planos está
obstruido en todos estos puntos.

1. **La maquinaria, para Z6-II** (R540). La forma «red + desplazamiento» de core-17 funciona igual
   para Z6-II. Hacían falta dos cosas nuevas. (a) Un bosón izquierdo **real** girado por −1:
   aparece cuando el giro actúa en un D_n con n impar por su automorfismo exterior, y el código
   de core-17 solo sabía emparejarlos en bosones complejos. (b) Un cálculo de g0 y de sus niveles
   componente a componente, unas 10 veces más rápido. Control: en el punto de Gepner de Z6-II el
   marco nuevo reproduce core-14 sector por sector (136 + 64 + 32 + 144 + 58 = 434 quirales).
2. **Censo** (R541). Planos derechos racionales de Z6-II: una recta A2(−k) en B6, otra en B3 y un
   plano negativo cualquiera en B2. Con las cotas de core-22 son 97 × 265 × 265 ≈ 6,8 millones de
   puntos, que caen en 110 clases de sistemas de raíces. **su(4) de nivel 1 aparece en 68
   clases** (1,5 millones de puntos), en 54 de ellas con al menos dos su(2) de nivel 1 (en Z6-I solo salía en un plano, y con su(2)_R
   de nivel 3).
3. **Pati–Salam de libro con una familia** (R542–R544). En tres puntos (c52, c33 y c26) el contenido
   quiral neto tiene exactamente una familia de Pati–Salam (4, 2, 1) + (4̄, 1, 2) con SU(2)_L y
   SU(2)_R de nivel 1. En c52 y c33 el índice de verdad del Modelo Estándar, con
   Y = T3_R + (B − L)/2, es **n_Q, n_u, n_d, n_L, n_e = 1, 1, 1, 1, 1 y ningún otro estado neto**
   con carga del Modelo Estándar. k_Y = 5/3. Un vacío de tres singletes, D-plano y F-plano a todos
   los órdenes, lo conserva todo. En c33 el contenido neto bajo la parte semisimple es **solo**
   esa familia.
4. **La ruptura de Pati–Salam está obstruida** (R543). El único singlete del Modelo Estándar con
   B − L ≠ 0 es el ν^c de la propia familia: no hay ningún estado con B − L de signo contrario, así
   que su vev no puede ser D-plano. Es una pregunta abierta, no un veredicto.
5. **Acoplamientos** (R545). Con k_Y = 5/3 la evolución de R402 da sin²θ_W = 0,216 (MSSM, un lazo) y
   0,218 (dos lazos), con α_s = 0,21–0,24 (medido: 0,231 y 0,118). Es el desfase de siempre entre
   la escala de cuerdas (4 · 10¹⁷ GeV) y la de unificación del MSSM, del 7 %. Con k_Y = 11/3 (core-25)
   salía 0,137 y α_s no perturbativo. Sin supersimetría: 0,174 y α_s no perturbativo.
6. **Tres familias** (R546). No las hemos encontrado. El máximo es **dos familias exactas** en el
   punto c48, también con SU(4) × SU(2)_L × SU(2)_R de nivel 1 y k_Y = 5/3: índice con signo
   2, 2, 2, 2, 2 y nada más con carga del Modelo Estándar. Pero en c48 no hemos encontrado un
   vacío que las conserve y sea F-plano a todos los órdenes.
7. **Z6-I fuera de las cotas** (sin registro: incompleto). Con cotas más amplias hay 9841 planos
   en B6 (antes 1777) y 163 rectas en B3 (antes 49), que se reducen a 225 × 25 firmas. Calcular sus
   sistemas de raíces llevaría unas 3 horas y lo paramos: queda pendiente.

| Registro | Contenido | Confianza |
|---|---|---|
| R540 | Marco de core-17 para Z6-II (copia de core_twelve con los planos del punto); bosón real girado por −1 (constantes de S y T fijadas en τ = i; sus cuadrados son las fases complejas de core_twelve); g0 por órbitas de componentes (reproduce core-22 en el punto B y core-14 en Gepner); en Gepner, 434 quirales sector a sector como R332, sin familia de Pati–Salam | comprobado por código |
| R541 | Censo Z6-II (rectas A2(−k ≤ 3) en B6 y B3, planos de normas −2, −4 en B2, mayorante ≤ 12): 6 811 825 puntos, 775 clases de firma, 110 clases de sistema de raíces; g0 con niveles en cada una; su(4)₁ en 68 clases (54 con ≥ 2 su(2)₁), so(10)₁ en 5 | comprobado por código (un representante por clase) |
| R542 | Punto c52 (raíces A1 + A2 + D6 + D8): g0 = su(4)₁² + su(2)₁³ + u(1)¹⁰, 345 quirales, Green–Schwarz κ = 1/4; una familia de Pati–Salam de nivel 1; índice del Modelo Estándar 1, 1, 1, 1, 1 sin más estados netos; k_Y = 5/3 | comprobado por código |
| R543 | c52: vacío de 3 singletes (pesos 12, 12, 36), D-plano exacto, F-plano a todos los órdenes, u(1) sin anomalías, conserva todo lo semisimple; ruptura PS → SM obstruida (un solo singlete con B − L ≠ 0) | comprobado por código (vevs en estados de peso) |
| R544 | Punto c33 (A1³ + A2² + A5 + D7): g0 = su(4)₁ + su(2)₁⁶ + su(2)₃ + u(1)⁸, 302 quirales; contenido neto semisimple = solo (4,2,1) + (4̄,1,2); índice SM 1, 1, 1, 1, 1; vacío de 3 singletes; la misma obstrucción. Punto c26 (A1 + A2 + D4 + D6 + D8): su(4)₁² + su(2)₁⁶, también una familia de Pati–Salam | comprobado por código |
| R545 | Evolución con k_Y = 5/3: sin² = 0,216 / 0,218 (MSSM), α_s = 0,21 / 0,24; solo SM 0,174 | comprobado por código (sin umbrales) |
| R546 | Punto c48 (A2² + A5 + D4 + E7): g0 = su(4)₁ + su(2)₁⁶ + su(2)₂ + su(3)₂ + u(1)⁶, 332 quirales; Pati–Salam de nivel 1 con n_L = n_R = 2; índice del Modelo Estándar 2, 2, 2, 2, 2 sin más estados netos, k_Y = 5/3; ningún vacío de singletes completos; 75 vacíos D-planos que conservan Pati–Salam, ninguno probado F-plano a todos los órdenes; paisaje: máximo 2 familias, nunca 3 | comprobado por código (búsqueda de familias con tiempo límite) |

## 1. Lo básico

**Qué es Pati–Salam.** El grupo del Modelo Estándar es SU(3) × SU(2)_L × U(1)_Y: color, isospín
débil e hipercarga. Pati y Salam (1974) propusieron uno más grande, SU(4) × SU(2)_L × SU(2)_R. El
SU(4) trata al leptón como un «cuarto color»: el 4 de SU(4) son los tres quarks de un color cada uno
y un leptón. SU(2)_R es la versión «derecha» del isospín. Una familia entera (15 fermiones más el
neutrino derecho, 16) cabe en solo dos piezas:

  (4, 2, 1) = quarks y leptones dobletes (Q y L),  (4̄, 1, 2) = u^c, d^c, e^c y ν^c.

Por ejemplo, el (4̄, 1, 2) tiene 4 × 2 = 8 estados: 3 u^c + 3 d^c (los dos componentes del doblete
de SU(2)_R, en tres colores) y e^c + ν^c (el «cuarto color»). La hipercarga sale de dentro:

  Y = T3_R + (B − L)/2,

donde T3_R = ±½ es la carga del doblete de SU(2)_R, y B − L vale 1/3 en los quarks y −1 en los
leptones. Ejemplo: u^c tiene T3_R = −½ y B − L = −1/3 (antiquark), así que Y = −½ − 1/6 = −2/3, que
es la hipercarga de u^c en el Modelo Estándar.

**El nivel.** En cuerdas, cada factor del grupo gauge tiene un «nivel» k (un entero). El nivel
fija la normalización de la constante de acoplamiento en la escala de cuerdas: α_a⁻¹ = k_a α⁻¹. Para
la hipercarga sale k_Y = k_R + (2/3) k_4, porque Y mezcla T3_R (peso 1 × k_R) y (B − L)/2 (peso
2/3 × k_4). Con todos los niveles 1: k_Y = 1 + 2/3 = 5/3, el mismo número que da SU(5) y el que
necesita la unificación del MSSM. En el punto de core-22/25 (Z6-I), SU(2)_R tenía nivel 3:
k_Y = 3 + 2/3 = 11/3, y los acoplamientos no salían (R504).

**El índice.** Lo que sobrevive a bajas energías es la diferencia N(R) − N(R̄): cada par R + R̄
puede ganar masa. Desde R501 contamos siempre esa diferencia con su signo bajo el grupo del Modelo
Estándar solo (no solo las clases positivas).

## 2. R540: la maquinaria de core-17 para Z6-II

**Por qué hacía falta.** core-17 escribió el giro σ en los puntos especiales como «isometría de red
Φ + desplazamiento b». Así el peso de cada estado torcido bajo el grupo gauge g0 es la proyección de
su momento. Todo estaba escrito para 6A × Z6-I: ángulos v = (1/6, 1/6, −1/3), B2 rígido.

**Lo que cambia en Z6-II.** Los ángulos son v = (1/6, 1/3, −1/2). Hay un plano derecho en cada
bloque: B6 (giro de 60°), B3 (120°) y B2 (giro de 180°, es decir g = −1). B1 es el único bloque
rígido. El módulo `core_twelve` ya era Z6-II, así que la generalización mínima es una copia de
`core_twelve` con los planos derechos del punto, servida a core-17 con el mismo nombre de punto
(los nombres que empiezan por «II»). El resto de core-17 y core-22 funciona sin tocarlo, salvo
`left_fermions`, que leía los ángulos de Z6-I (ahora los lee del punto).

**El bosón real.** Φ tiene en la parte izquierda autovalores que son raíces sextas de la unidad.
Los que no son ±1 vienen en pares conjugados y forman bosones complejos. Los −1 también se
emparejaban, pero en Z6-II aparecen puntos con un número **impar** de autovalores −1. Pasa cuando
el giro actúa sobre un D_n con n impar (D7, por ejemplo) por su simetría exterior del diagrama, que
invierte una sola dirección del Cartan. Un bosón real girado por −1 tiene función de partición

  R = √(η / θ[½ + α, ½ + β]),

la raíz cuadrada de la de un bosón complejo (η es la función eta de Dedekind y θ una función theta
con características α, β ∈ {0, ½}). Lo llevamos junto a los complejos. Las constantes que recoge
bajo S (τ → −1/τ) y T (τ → τ ± 1) las fijamos numéricamente en τ = i: c_nueva = c_vieja ·
R_vieja(τ′) / R_nueva(i). Comprobación: sus cuadrados son exactamente las fases que core_twelve usa
para un bosón complejo (`test_r540_real_boson_phases`). Además, en los puntos con un bosón real
pasan todas las comprobaciones internas del cálculo: relaciones T, cuentas invariantes enteras,
CPT entre θ^k y θ^{6−k} y Green–Schwarz con κ = 1/4.

**g0 componente a componente.** Para saber g0 y el nivel de cada factor, core-22 construía el álgebra
de corrientes entera (dimensión hasta 400). Ahora tratamos cada órbita de componentes simples de
g_L por separado: si σ permuta m copias, la parte fija es la de σ^m en una copia, con el nivel
multiplicado por m (la diagonal cuenta m veces). Reproduce core-22 en el punto B de Z6-I y en el
punto de Gepner de Z6-II (`test_r540_gepner_levels_component_wise`).

**Control en el punto de Gepner.** El punto de Gepner de Z6-II (tres A2(−1)) ya estaba calculado en
core-14 con otro método (forma de Kac). Con la maquinaria nueva: g0 = su(4)₁² ⊕ sp(4)₁ ⊕ sp(6)₁ ⊕
su(2)₁² ⊕ u(1)⁵. Hay 8 marcos con ajuste de niveles (uno por elección de diagrama) y dos de ellos
dan el mismo contenido neto. Por sectores salen 136 + 64 + 32 + 144 + 58 = 434 quirales, como
R332, y Green–Schwarz con κ = 1/4 y |t_A|² = 5760, como R333. **Todos los factores son de nivel 1**,
pero no hay familia de Pati–Salam: con cualquier elección de su(4), SU(2)_L y SU(2)_R,
n_L · n_R = 0. El contenido neto tiene un (4, 2, 2) (un «bidoblete») y 4 sueltos, no la forma
(4, 2, 1) + (4̄, 1, 2).

Confianza: **comprobado por código**.

## 3. R541: el censo de Z6-II

**Los planos.** En B6 (signatura (4, 2)) el plano derecho es una recta A2(−k) = span(u, ug), con
u² = −2k y u · ug = −k (giro de 60°: cos 60° = ½). En B3 igual, con u · ug = +k (cos 120° = −½).
En B2 el giro es −1, así que **cualquier** plano negativo es estable: span(a, b) con a² y b² en
{−2, −4}. Con las cotas de core-22 (k ≤ 3, mayorante ≤ 12):

| bloque | planos | por tipo |
|---|---|---|
| B6 | 97 | 24 A2(−1), 48 A2(−2), 25 A2(−3) |
| B3 | 265 | 114 A2(−1), 132 A2(−2), 19 A2(−3) |
| B2 | 265 | 192 A2(−1), 72 A1(−1)², 1 A2(−2) |

En total 97 × 265 × 265 = 6 811 825 puntos.

**Cómo reducirlos (nuevo).** Una raíz de Γ_L es un vector x de Γ con x² = 2 y perpendicular a los
tres planos. Se parte en trozos, uno por bloque, y cada trozo es positivo (la parte negativa de
cada bloque es justo su plano). Así que x² = 2 = x₁² + x₂² + x₃² + x₆², con todos los términos ≥ 0.
Basta saber, en cada bloque y para cada clase de pegado, qué vectores cortos (norma ≤ 2) son
perpendiculares a su plano. A eso lo llamamos la **firma** del plano. Dos puntos con las mismas
tres firmas tienen el mismo número de raíces, clase de pegado por clase de pegado. Las firmas
reducen los puntos a 5 × 31 × 5 = 775 clases, y en cada una calculamos el sistema de raíces de un
representante. Salen **110 clases** de (sistema de raíces, det Γ_L). Que dos puntos con la misma
firma tengan el mismo g0 es lo esperable, pero solo lo calculamos en un representante (como en
core-22).

**g0 en cada clase.** Resumen (puntos contados con su peso):

| propiedad de g0 | clases | puntos |
|---|---|---|
| todas | 110 | 6 811 825 |
| contiene su(4)₁ | 68 | 1 487 419 |
| su(4)₁ y al menos dos su(2)₁ (candidato a Pati–Salam de libro) | 54 | 439 099 |
| todos los factores de nivel 1 | 27 | 519 733 |
| contiene so(10)₁ (siempre con su(6)₁ y cinco su(2)₁; raíces D13 + D4 + …) | 5 | 582 |

Los puntos que estudiamos a fondo:

| clase | raíces de Γ_L | det | puntos | g0 (sin los u(1)) | u(1) |
|---|---|---|---|---|---|
| c14 | A2 + A5 + D7 + E6 | 27 | 198 144 | su(4)₁ + sp(4)₁ + sp(6)₁ + su(2)₁ + su(2)₂ | 5 |
| c26 | A1 + A2 + D4 + D6 + D8 | 36 | 74 304 | su(4)₁² + su(2)₁⁶ | 9 |
| c33 | A1³ + A2² + A5 + D7 | 432 | 29 376 | su(4)₁ + su(2)₁⁶ + su(2)₃ | 8 |
| c48 | A2² + A5 + D4 + E7 | 27 | 13 824 | su(4)₁ + su(2)₁⁶ + su(2)₂ + su(3)₂ | 6 |
| c52 | A1 + A2 + D6 + D8 | 324 | 10 368 | su(4)₁² + su(2)₁³ | 10 |
| c58 (Gepner) | D7 + E6 + E7 | 27 | 8 256 | su(4)₁² + sp(4)₁ + sp(6)₁ + su(2)₁² | 5 |
| c90 | A2 + D13 + D4 | 432 | 144 | so(10)₁ + su(6)₁ + su(2)₁⁵ | 4 |

Los datos de las 110 clases (representante, g0, niveles, número de puntos) se recalculan con
`rotation_lines`, `b2_planes`, `signature_classes`, `root_type` y `g0_fast` de `core_twentyseven`
(unos 50 min); no los congelamos en el repositorio.

Confianza: **comprobado por código** (`test_r541_census_blocks_and_signatures`; el censo completo
tarda unos 50 min).

## 4. R542–R544: Pati–Salam de libro con una familia

**El punto c52.** Planos: A2(−1) en B6, A2(−3) en B3 y A1(−1)² en B2. Raíces de Γ_L: A1 + A2 + D6
+ D8. El giro actúa sobre D6 y D8 por su simetría exterior, y hay un solo autovalor −1 (un bosón
real). El grupo:

  g0 = su(4)₁ ⊕ su(4)₁ ⊕ su(2)₁ ⊕ su(2)₁ ⊕ su(2)₁ ⊕ u(1)¹⁰.

Espectro: 89 + 64 + 35 + 96 + 61 = 345 quirales (sin torcer, θ, θ², θ³, θ⁴; θ⁵ está en θ por CPT).
Las anomalías se cancelan por Green–Schwarz con κ = 1/4 (|t_A|² = 1120, Tr Q_A = 280 con el
generador primitivo de norma 70). Contenido quiral neto bajo la parte semisimple (su(4), su(4)′,
su(2)_a, su(2)_b, su(2)_c):

> (4, 1; 2, 1, 1) + (4̄, 1; 1, 1, 2) + (6, 4′) + 2 · (1, 4′) + 2 · (1, 4′; 1, 2, 1)

Con SU(4) = el primero, SU(2)_L = su(2)_a y SU(2)_R = su(2)_c, las dos primeras piezas son **una
familia de Pati–Salam**. Comprobación de la anomalía del primer su(4) (A(4) = 1, A(4̄) = −1, el 6 es
real): 2 · (+1) + 2 · (−1) + 0 = 0. El resto lleva el segundo su(4) (un «SU(4) oculto»), que no
tiene color.

**El Modelo Estándar.** SU(3)_c ⊂ SU(4) (4 = 3 + 1), SU(2)_L y Y = T3_R + (B − L)/2. El índice de
verdad bajo SU(3) × SU(2) × U(1)_Y solo:

  n_Q, n_u, n_d, n_L, n_e = 1, 1, 1, 1, 1,

**y ninguna otra representación neta con carga del Modelo Estándar** (el (6, 4′) da tripletes y
antitripletes por igual). Es una familia exacta, con k_Y = 2|Y|² = 5/3. Lo comprobamos con las cuatro
formas de meter SU(3) en SU(4) y los dos signos de B − L. Las que no dan 1, 1, 1, 1, 1 dan 0 (son
la misma familia leída con otro leptón).

**El vacío** (R543). De las 344 clases de estados, 72 son singletes de todo g0. Buscando vértices
del cono D-plano (core-20) sale un vacío de **tres singletes**, S = {150, 151, 174}, con pesos 12,
12, 36:

  12 μ₁₅₀ + 12 μ₁₅₁ + 36 μ₁₇₄ + t_A = 0 (exacto).

* D-plano exacto: ningún par de vevs difiere en una raíz.
* F-plano a todos los órdenes: las reglas de selección (gauge, ℤ6, momento H) no dejan ninguna
  fuente de F hasta grado 6. La cota de programación lineal de R502 da que ningún ψφⁿ con n ≥ 3 es
  invariante gauge, así que no hace falta mirar más allá.
* Grupo no roto: todo lo semisimple (su(4)² ⊕ su(2)³) más 7 u(1) sin anomalías.
* Tamaño: ⟨φ⟩/M_P ≈ 0,056, 0,056 y 0,097 (con g² = ½).

Como no rompe nada no abeliano, **la familia sobrevive en este vacío**.

**La ruptura de Pati–Salam está obstruida.** Para llegar al Modelo Estándar hay que dar vev al
componente ν^c (B − L = +1, T3_R = −½, Y = 0) de un (4̄, 1, 2). Pero B − L es una dirección sin
anomalía del Cartan de su(4), así que su término D tiene que anularse por sí solo: hace falta otro
singlete del Modelo Estándar con B − L negativo. Lo buscamos en todas las clases (sin la
condición de conflictos): **hay uno solo con B − L ≠ 0, el ν^c de la propia familia** (sector θ).
No hay ningún (4, 1, 2). Así que ningún vacío D-plano con vevs de estados de peso rompe
SU(4) × SU(2)_R al Modelo Estándar (la búsqueda de vértices lo confirma: cero). Ideas abiertas, sin
comprobar: vevs de superposiciones, moverse un poco del punto (vevs de los módulos sin torcer),
efectos no perturbativos, o un vacío sin supersimetría (el propietario no exige supersimetría en
el espacio-tiempo: una energía D positiva no está prohibida, pero habría que estudiar la
estabilidad).

**El punto c33** (R544). Planos A2(−2), A2(−1), A2(−2); raíces A1³ + A2² + A5 + D7. g0 = su(4)₁ ⊕
su(2)₁⁶ ⊕ su(2)₃ ⊕ u(1)⁸ y 68 + 64 + 32 + 80 + 58 = 302 quirales, Green–Schwarz. Aquí el contenido
quiral neto bajo **toda** la parte semisimple es solo

> (4; 2, 1, …) + (4̄; 1, 2, …),

una familia de Pati–Salam y nada más. El índice del Modelo Estándar vuelve a ser 1, 1, 1, 1, 1 con
k_Y = 5/3. Hay un vacío de tres singletes F-plano a todos los órdenes (pesos 12, 36, 36), y la misma
obstrucción: un solo singlete con B − L ≠ 0.

**El punto c26.** Raíces A1 + A2 + D4 + D6 + D8; g0 = su(4)₁² ⊕ su(2)₁⁶ ⊕ u(1)⁹, 401 quirales
(97 + 64 + 35 + 144 + 61). El contenido neto tiene la misma forma que el de c52: una familia de
Pati–Salam de nivel 1 más estados del SU(4) oculto. No congelamos su espectro ni buscamos su vacío.

**Otros puntos con su(4)₁ que calculamos** (contenido neto, mejor índice de Pati–Salam):
* c14 (A2 + A5 + D7 + E6): 389 quirales; ninguna familia de Pati–Salam (mejor n_L · n_R = 0).
* c58, el punto de Gepner: 434 quirales (R540); tampoco.
* c48: dos familias (sección 6).
* c49: el primer marco con ajuste de niveles da una cuenta no entera en θ³ (2/3). No es el caso
  del bosón real (el número de −1 es par); probablemente hay que elegir otro marco. **No
  calculado.**
* c19, c27 y c51: no calculados (los paramos por la carga de la máquina).
* Las 5 clases con so(10)₁: no calculadas. Son el siguiente objetivo natural (SO(10) de nivel 1
  con el 16 como familia).

Confianza: **comprobado por código** (`test_r542_pati_salam_point`,
`test_r543_pati_salam_vacuum_and_obstruction`, `test_r544_second_pati_salam_point`; lenta
`test_r542_pati_salam_point_from_scratch`). Supuestos: un marco por punto (el primero con ajuste de
niveles; en Gepner comprobamos que dos marcos coinciden); vevs en estados de peso; reglas de
selección necesarias, no completas.

## 5. R545: los acoplamientos con k_Y = 5/3

La evolución de R402 (`ky_running.both`), sin umbrales, desde M_cuerda = g · 5,27 · 10¹⁷ GeV
(Kaplunovsky):

| espectro debajo de M_cuerda | sin²θ_W(M_Z) | α_s(M_Z) | M_cuerda |
|---|---|---|---|
| MSSM (un lazo) | 0,216 | 0,21 | 3,9 · 10¹⁷ GeV |
| MSSM (dos lazos) | 0,218 | 0,24 | 3,9 · 10¹⁷ GeV |
| solo SM (un lazo) | 0,174 | no perturbativo | 2,9 · 10¹⁷ GeV |
| medido | 0,2312 | 0,118 | — |

Con k_Y = 11/3 (core-25) salían 0,137 y α_s no perturbativo incluso con supersimetría. Ahora,
con supersimetría, estamos al 7 % en sin²θ_W, que es el desfase clásico de las cuerdas heteróticas:
el MSSM unifica a 2 · 10¹⁶ GeV y la cuerda está a ~4 · 10¹⁷ GeV. Lo podrían cerrar los umbrales de
cuerdas Δ_a (de eso se ocupa core-26 en paralelo; no lo duplicamos). No hemos añadido una etapa
intermedia de Pati–Salam porque no sabemos romperla (R543).

Confianza: **comprobado por código** (`test_r545_running_ky_five_thirds`), sin umbrales.

## 6. R546: ¿tres familias? Dos, en el punto c48

**El punto c48.** Planos A2(−3) en B6, A2(−1) en B3 y A2(−1) en B2. Raíces de Γ_L: A2² + A5 + D4 +
E7 (det 27). Φ tiene cuatro autovalores −1 (par, sin bosón real). Marco (0, 0). El grupo:

  g0 = su(2)₂ ⊕ su(2)₁ ⊕ su(4)₁ ⊕ su(2)₁⁵ ⊕ su(3)₂ ⊕ u(1)⁶

(en este orden: factores 0 a 8). Espectro: 98 + 64 + 32 + 80 + 58 = 332 quirales, Green–Schwarz con
κ = 1/4 (|t_A|² = 3648, Tr Q_A = 912 con h² = 228).

**Dos familias.** Con SU(4) = factor 2, SU(2)_L = factor 1 y SU(2)_R = factor 5, el contenido de
Pati–Salam es n_L = n_R = 2: dos (4, 2, 1) y dos (4̄, 1, 2). Las dos copias forman dobletes de
**otros** SU(2) del grupo (una simetría de familia «horizontal»: las dos familias izquierdas son un
doblete de un su(2), las derechas de otro). El índice con signo bajo SU(3) × SU(2) × U(1)_Y solo,
con Y = T3_R + (B − L)/2:

  n_Q, n_u, n_d, n_L, n_e = −2, −2, −2, −2, −2,

y ningún otro estado neto con carga del Modelo Estándar. El signo menos solo dice que con esa
orientación leemos las antifamilias (los conjugados CP de los mismos estados): son **dos familias
exactas**, con k_Y = 5/3.

**El vacío.** Los 6 singletes de todo g0 no pueden cancelar el término FI (el cono está vacío):
cualquier vacío tiene que romper algo. Entre los singletes del Modelo Estándar que también lo son de
Pati–Salam (cargados solo bajo los otros factores) hay 75 vértices D-planos que conservan
SU(4) × SU(2)_L × SU(2)_R y la hipercarga. Ejemplo: S = {54, 91, 92, 199}, pesos 96, 12, 12, 96,
vevs 0,16, 0,06, 0,06, 0,16 M_P; deja su(2)⁴ ⊕ su(3) ⊕ su(4) + 5 u(1) sin anomalías. Pero sus
reglas de selección solo prohíben fuentes de F hasta grado 3, y la cota de programación lineal pide
llegar a grado 5. **Ninguno de los 75 queda probado F-plano a todos los órdenes.** No sabemos si las
dos familias sobreviven en algún vacío supersimétrico: es una pregunta abierta. Y de nuevo romper
Pati–Salam está obstruido: hay dos singletes con B − L ≠ 0 (clases 27 y 192), pero los dos con el
mismo signo.

**¿Tres?** En c48 recorrimos todas las formas regulares de meter SU(3) en el su(4) y SU(2)_L en una
raíz (16 combinaciones con cota ≥ 2, 60 s cada una, cuentas con signo de R501). Una de ellas
termina la búsqueda y da exactamente 2. Las otras no terminan dentro del tiempo y encuentran 0 o 1,
con cotas de hasta 5 (la cota no mira signos ni realizabilidad). Una pasada rápida con SU(2)_L
diagonal (2 s por caso) da ≤ 1. En c52, c33 y c26 el máximo es 1, y en c14 y Gepner 0. **No hemos
encontrado 3 familias en ningún punto.** Como la búsqueda tiene tiempo límite, no es una prueba de
que no existan.

Confianza: **comprobado por código** (`test_r546_two_family_point`, espectro congelado en
`core_twentyseven_point_ps3.json`); la ausencia de 3 familias es una búsqueda con tiempo límite.

## 7. Z6-I fuera de las cotas de core-22 (incompleto, sin registro)

Ampliamos el censo de Z6-I (R440) con planos de B6 generados por vectores de norma −2, −4 y −6
(antes −2, −4) y rectas A2(−k) de B3 con k ≤ 4 y mayorante ≤ 16 (antes k ≤ 3, ≤ 12). Salen
**9841 planos** en B6 (antes 1777) y **163 rectas** en B3 (antes 49: 132 con k = 1, 24 con k = 2, 6
con k = 3 y 1 con k = 4). Las firmas los reducen a 225 clases en B6 y 25 en B3. Pero cada sistema de
raíces tarda ~1,8 s y hay 225 × 25 = 5625 pares: unas 3 horas con la máquina compartida. Lo paramos
para no cargarla. **No sabemos todavía si aparecen puntos nuevos con su(4)₁ o con familias.**
Siguiente paso: calcular solo los pares con alguna firma nueva (las que no salen con las cotas de
core-22).

## 8. Qué es conocido y qué es nuestro

**Conocido (literatura):** Pati–Salam y su hipercarga (Pati y Salam, Phys. Rev. D 10 (1974) 275);
Pati–Salam de nivel 1 en cuerdas de fermiones libres (Antoniadis, Leontaris y Rizos, Phys. Lett.
B245 (1990) 161); k_Y y el desfase de la escala de cuerdas (Kaplunovsky, arXiv:hep-th/9205070;
Dienes, arXiv:hep-th/9602045); el término FI (Dine, Seiberg y Witten, Nucl. Phys. B289 (1987)
589); la forma de Kac de un automorfismo de orden finito (Kac, *Infinite dimensional Lie algebras*,
cap. 8). No releídos.

**Nuestro** (sin búsqueda en la literatura): el censo de 6A × Z6-II, el bosón real en el marco de
core-17, los puntos c52, c33, c26 y c48 y su análisis.

## Siguiente paso

1. Romper Pati–Salam en c52 o c33: superposiciones, módulos sin torcer (moverse del punto) o un
   vacío no supersimétrico. Sin eso, la familia de nivel 1 no llega al Modelo Estándar.
2. Umbrales Δ_a en c52/c33 (con core-26): ¿cierran el 7 % de sin²θ_W?
3. c48: buscar un vacío F-plano a todos los órdenes que conserve las dos familias (vevs con más
   estados, o grados superiores de las reglas de selección).
4. Espectros del resto de los puntos con su(4)₁ y de las 5 clases con so(10)₁, buscando 3 familias.
5. Terminar la ampliación de Z6-I (sección 7) solo con las firmas nuevas.

## Referencias

* J. C. Pati y A. Salam, Phys. Rev. D 10 (1974) 275 (no releído).
* I. Antoniadis, G. K. Leontaris y J. Rizos, Phys. Lett. B245 (1990) 161 (no releído).
* V. Kaplunovsky, arXiv:hep-th/9205070 (no releído).
* K. R. Dienes, Phys. Rept. 287 (1997) 447, arXiv:hep-th/9602045 (no releído).
* M. Dine, N. Seiberg y E. Witten, Nucl. Phys. B289 (1987) 589 (no releído).
* V. G. Kac, *Infinite dimensional Lie algebras*, 3.ª ed., Cambridge (1990), cap. 8 (no releído).
* [core-25.md](core-25.md), [core-22.md](core-22.md), [core-17.md](core-17.md), [core-14.md](core-14.md).
