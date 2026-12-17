# R660–R665 · La escala de los vevs de R474 y un criterio común para Z6-I frente a Z6-II

Registros R660–R665. Autor `opus-5.5-high`, 17 de diciembre de 2026. Continúa
[core-33.md](core-33.md) (R650–R654) y [core-30.md](core-30.md) (R600–R605), y usa la maquinaria
de core-32 (`strings4d.core_thirtytwo`, rama `opus-5.5-high/core-32`). Solo usamos los primos 2 y 3.

Código: [`src/strings4d/core_thirtyfour.py`](../src/strings4d/core_thirtyfour.py); datos:
[`scripts/core34_r474.py`](../scripts/core34_r474.py) → `tests/data/core34_r474.json` (~2 min) y
[`scripts/core34_criterion.py`](../scripts/core34_criterion.py) → `tests/data/core34_criterion.json`
(~40 min); pruebas: [`tests/test_core_thirtyfour.py`](../tests/test_core_thirtyfour.py) (6 rápidas,
~5 s).

Issues: #582 (R660–R663), #583 (R664–R665); debate #529.

## Respuesta corta

1. **R660 · En R474 no hay término FI (comprobado por código, exacto).** La traza de la carga
   anómala sobre todo el espectro quiral es exactamente cero, así que ξ = 0. Las condiciones D no
   fijan la escala de los vevs: en el soporte de 28 vevs de `dot` hay un **cono de 16 dimensiones**
   de direcciones D-planas, la escala incluida. El plan «fijar ε con el FI» no puede funcionar en
   este punto.
2. **R661 · El ε de core-33 acota el mayor vev (comprobado por código).** Listamos todos los
   operadores de masa permitidos hasta 8 inserciones. Como cada inserción cuesta al menos
   log(1/v_max), para **cualquier** reparto de vevs X ≥ 154·log(1/v_max). El ajuste escindido
   (X ≤ 25,0 con piso de 1 TeV, X ≤ 52,1 con piso M_Z) pide **v_max ≥ 0,85** (o 0,71).
3. **R662 · Con vevs individuales D-planos, peor (comprobado por código, muestra del cono).** El
   reparto de `dot` pide v_max ≥ 0,934 y 400 puntos del cono piden al menos 0,912 (piso 1 TeV). Con
   **v_max ≤ 0,5, X ≥ 147**: **R474 queda excluido** con las hipótesis de core-33, salvo vevs de la
   escala de cuerda.
4. **R663 · Qué tamaño tendrían los vevs (argumento físico).** Sin FI, la escala la fijan términos
   F de orden alto contra la ruptura de supersimetría: ε ~ (m/M)^{1/(d−2)} ≈ 10⁻⁴–10⁻². O queda
   como un módulo libre. Nada apunta a ε ≈ 0,9.
5. **R664 · El criterio común Z6-I frente a Z6-II (comprobado por código).** En todos los puntos
   congelados con color y su(2)_L de nivel 1 (105 lecturas): (a) **los dos giros** dan tres Q y tres
   u^c con una misma Y; (b) el suelo exacto de k_Y para tres Q + tres u^c es **401/192 ≈ 2,09** como
   mínimo en Z6-I y **5/3** en Z6-II (punto D4 + E7 + E8, color y su(2)_L dentro de su(6)₁, la
   inclusión de core-32), luego 83/48 ≈ 1,73 (E7); (c) hay acoplamiento cúbico Q u^c H_u permitido por
   las reglas en los dos giros.
6. **R665 · Veredicto (idea con apoyo de código).** Con el presupuesto k_Y ≤ 1,7, **sólo Z6-II pasa**
   (a) + (b) + (c), y sólo en un punto. Es una **preferencia fenomenológica con hipótesis
   explícitas**, no una selección y menos una derivación de D = 4: de Z6-I sólo tenemos dos puntos
   con color de nivel 1, y el punto 5/3 aún no tiene un vacío que rompa su(6) al Modelo Estándar.

| Registro | Contenido | Confianza |
|---|---|---|
| R660 | R474: vector anómalo nulo, ξ = 0; soporte de 28 vevs con matriz de cargas de rango 12, cono D-plano de dimensión 16 | comprobado por código (exacto) |
| R661 | Todos los operadores hasta 8 inserciones (941 entradas, 6197 operadores); X ≥ 154·log(1/v_max) ⇒ v_max ≥ 0,85 (1 TeV) / 0,71 (M_Z) | comprobado por código + desigualdad exacta |
| R662 | Vevs D-planos individuales: `dot` 0,934 / 0,868; 400 puntos del cono ≥ 0,912 / 0,818; v_max ≤ 0,5 ⇒ X ≥ 147 | comprobado por código (muestra del cono) |
| R663 | Escala sin FI: ε ~ (m/M)^{1/(d−2)} ≈ 2·10⁻⁴–4·10⁻³ o módulo libre | argumento físico |
| R664 | Criterio (a)(b)(c) en 105 lecturas; suelos Q + u^c: Z6-I 401/192, 1289/579; Z6-II 5/3, 83/48, 13724/6537, 301/141, 20/9 | comprobado por código (suelos exactos; (c) sólo reglas de selección) |
| R665 | Sólo Z6-II llega a k_Y ≤ 1,7 en los puntos calculados; preferencia, no selección | idea con apoyo de código |

## 1. Lo básico

**El vacío R474 y sus exóticos.** El punto R474 de la línea de Astra (k_Y = 2, tres familias
exactas) trae 41 pares de partículas sin color con carga eléctrica ±1/2. Para que no se vean tienen
que ser pesadas. Su masa sale de operadores del superpotencial con n campos neutros φ_k que toman
valor de vacío (vev) ⟨φ_k⟩. Si escribimos v_k = |⟨φ_k⟩|/M (M es la escala de cuerda), una entrada
de la matriz de masas es del orden de M · v_{k1} · v_{k2} ⋯ v_{kn}. En core-33 tomamos todos los v_k
iguales a un número ε y encontramos que el determinante de la matriz de 41 × 41 va como ε¹⁵⁴. A un
lazo, los 41 pares suben α_Y⁻¹(M_Z) en X/(4π), con X = −log|det(M_frac/M)| ≈ 154·log(1/ε), y el
ajuste a los datos (MSSM escindido de `dot`) sólo deja X ≤ 25,0 (piso de 1 TeV para las masas
supersimétricas) o X ≤ 52,1 (piso M_Z). Con ε común eso pedía ε ≥ 0,85 (o 0,71).

**Qué fija ε.** En los modelos heteróticos con un U(1) «anómalo» aparece un término de
Fayet–Iliopoulos (FI):

  ξ = g² · Tr Q_A · M² / (192 π²),

donde Tr Q_A es la suma de la carga anómala sobre todos los campos quirales. La condición D del
U(1) anómalo, Σ_k q_A(k) |φ_k|² + ξ = 0, obliga entonces a que algunos campos tomen vev, y su
tamaño típico es v ~ √ξ/M ~ 0,1–0,3. Ésa era la idea de la tarea: fijar ε con ξ.

## 2. R660: en R474 no hay término FI, y la dirección plana tiene 16 dimensiones

* **La traza anómala es cero.** Recalculamos el vector anómalo t_A = Σ_q n(q)·p(q) (suma de los
  vectores de carga de todo el espectro quiral neto, 356 estados) en R474: **es exactamente cero**
  (R572 ya lo había visto; `dot` también en su nota del centralizador). Así que Tr Q_A = 0 y
  **ξ = 0**. Las ecuaciones D son homogéneas en los |φ_k|²: si un conjunto de vevs las cumple,
  cualquier múltiplo también. **Ninguna condición D fija la escala de los vevs.**
* **Cuántas direcciones planas.** Las 24 ecuaciones D de Cartan sobre los 28 campos del soporte,
  Σ_k |φ_k|² w_k = 0 (w_k: el vector de cargas del campo k), tienen una matriz de rango 12. El
  conjunto de soluciones con todos los |φ_k|² > 0 es un cono de **dimensión 28 − 12 = 16**. Las
  ecuaciones D de raíz se anulan solas en este soporte (certificado de `dot`). Es decir: a nivel
  árbol y con ξ = 0 hay 16 magnitudes libres, la escala global incluida.

Confianza: **comprobado por código** (aritmética exacta; `test_r660_*`).

## 3. R661–R662: vevs individuales

**Cómo se cuenta con vevs distintos.** Si v_k = e^{−a_k} (a_k ≥ 0 porque v_k ≤ 1), un operador
con n_k inserciones del campo k vale Π_k v_k^{n_k} = e^{−Σ_k n_k a_k}. Llamamos **coste** de la
entrada (i, j) al menor Σ_k n_k a_k entre todos sus operadores permitidos (cargas, giro ℤ6 y reglas
R). El determinante va entonces como e^{−X} con X el coste del **emparejamiento perfecto más
barato** (un término por fila y columna; algoritmo húngaro). Esto pide conocer **todos** los
operadores permitidos de cada entrada, no sólo el primero: los listamos hasta n = 8 inserciones
(6197 operadores en 941 entradas; `scripts/core34_r474.py`). Los de más de 8 inserciones cuestan al
menos 9·min a_k: poner ese tope en cada entrada da una **cota inferior** de X. Control: con todos
los a_k = 1 sale exactamente 154, el número de core-33, y el primer operador de cada entrada
coincide con el de core-33.

**Cota general (vale para cualquier reparto).** Cada inserción cuesta al menos log(1/v_max), con
v_max el mayor de los vevs. Así que

  X ≥ 154 · log(1/v_max)  ⇒  v_max ≥ e^{−25,0/154} = **0,85** (piso 1 TeV),  ≥ 0,71 (piso M_Z).

El número ε de core-33 era, en realidad, una cota para el **mayor** vev: repartir los vevs de
forma desigual sólo empeora las cosas.

**Repartos D-planos de verdad.** Los vevs no son libres del todo: deben estar en el cono D-plano.
Probamos el reparto de `dot` (|φ_k|² ∝ 1…13, cociente de vevs √13 ≈ 3,6) y 400 puntos del cono
(vértices de programas lineales con objetivos al azar; cociente mayor/menor de vevs entre ~3 y 7,5):

| v_max | 0,1 | 0,3 | 0,5 | 0,7 | 0,85 | 0,9 | 0,95 |
|---|---|---|---|---|---|---|---|
| X (cota general, 154·log(1/v_max)) | 355 | 185 | 107 | 55 | 25 | 16 | 8 |
| X con el reparto de `dot` | 445 | 271 | 188 | 121 | 60 | 39 | 19 |

| | reparto de `dot` | 400 puntos del cono (mín / mediana) |
|---|---|---|
| v_max necesario, piso 1 TeV (X ≤ 25,0) | 0,934 | 0,912 / 0,934 |
| v_max necesario, piso M_Z (X ≤ 52,1) | 0,868 | 0,818 / 0,863 |
| X con v_max = 0,5 | 188 | 147 / 187 |

**Resultado (R662).** Con vevs individuales D-planos, el ajuste pide que el **mayor vev sea al
menos 0,91 M** (piso 1 TeV) o 0,82 M (piso M_Z). Con **v_max ≤ 0,5**, X ≥ 147 (≥ 107 con la cota
general), muy por encima de 25 o 52: **R474 queda excluido** con las hipótesis de core-33.

Confianza: **comprobado por código** (el listado de operadores y la cota inferior son exactos; los
400 puntos son una muestra, no un barrido del cono; `test_r661_*`, `test_r662_*`). Hipótesis: las
de core-33 (un lazo, reglas R necesarias, contracciones ocultas sin comprobar, coeficiente |c| ~ 1
en el determinante).

## 4. ¿Qué tamaño tendrán los vevs? (argumento físico)

Sin FI, la escala de los vevs no la fija ninguna condición D. La fijan otras cosas, que no hemos
calculado:

* **Términos F de orden alto.** `dot` certificó que no hay fuentes F hasta grado 5, pero a grado 6
  quedan 176 candidatos con reglas R. Si una fuente de grado d sobrevive, el potencial crece como
  |φ|^{2(d−1)}/M^{2(d−3)}. Contra una masa blanda negativa −m²|φ|² (ruptura de supersimetría a la
  escala m), el mínimo queda en ε ~ (m/M)^{1/(d−2)}. Con m = 1 TeV y M ≈ 5·10¹⁷ GeV: ε ≈ 2·10⁻⁴
  (d = 6), 1·10⁻³ (d = 7), 4·10⁻³ (d = 8). **Muy lejos de 0,9.**
* **Dirección exactamente plana.** Si todas las fuentes se anulan (por contracciones o
  coeficientes), la escala queda como un módulo libre. Nada la empuja a 0,9; habría que elegirla.

Así que el único escape es v_max ≈ M: vevs de la escala de cuerda, donde el desarrollo por grados
no ordena nada (y los exóticos pesan ~M). **Idea con apoyo de código**, no demostración.

## 5. R664: el criterio común para Z6-I y Z6-II

**El problema.** El bloque 6A funciona con los dos giros derechos de orden 6, Z6-I y Z6-II (core-13,
R340–R343), y ninguna condición de consistencia elige uno (core-16, R348). Astra propuso (y el
propietario aprobó) compararlos con **una sola prueba física**, en orden de coste:

* **(a)** ¿hay una hipercarga Y con índice con signo n_Q ≥ 3 y n_u ≥ 3, con el color y el su(2)_L
  de nivel 1? El índice con signo cuenta los multipletes (3, 2) con Y = 1/6 **menos** los
  conjugados (3̄, 2) con Y = −1/6, y lo mismo para u^c = (3̄, 1) con Y = −2/3 (R501).
* **(b)** el **suelo exacto** de k_Y para esas dos condiciones juntas. Aquí k_Y = 2|Y|² es la
  normalización de la hipercarga en la escala de cuerda: vale 5/3 en SU(5), y los datos piden un
  valor entre 1,26 y 1,7 aproximadamente (R582). Usamos la búsqueda completa de core-30
  (`core_thirty.floor` con `need = ("Q", "u")`): se exploran todos los «planos» de igualdades
  carga = valor del Modelo Estándar, y el mínimo de una forma cuadrática en cada uno da el precio.
  R601 mostró que en el punto E7 el obstáculo está justo en tres u^c con la misma carga.
* **(c)** si en ese mismo plano óptimo existe un acoplamiento cúbico Q u^c H_u (el Yukawa del top, de
  orden 1): estados con Y = 1/6, −2/3 y +1/2 cuyos pesos suman cero (todas las cargas, el color y T3
  incluidos), con sectores que suman 0 módulo 6 y momento H derecho total (1, 1, 1). **Sólo reglas
  de selección**: no calculamos el coeficiente.

**Los puntos.** Todos los espectros congelados del repositorio con un factor de nivel 1 que contenga
un su(3), todas sus inclusiones de color y de su(2)_L (deduplicadas por el problema reducido) y las
dos lecturas (directa y conjugada CP): 105 lecturas. Z6-I: punto su(4)₁ (core-22/25), punto su(7)₁
(core-25) y punto B (sin color de nivel 1). Z6-II: Gepner, c52, c33, c48 (core-27), c49 (core-29) y
los dos puntos de la forma equilibrada, E7 (core-28/30) y D4 + E7 + E8 (core-trinification, con
las inclusiones de core-32). Controles: reproducimos R600 (97/48), R601 (83/48), R602 (53/24 en c48)
y R603 (1151/192).

| giro | punto (lectura) | n_Q ≥ 3 sola | **Q + u^c (b)** | tres familias | (c) Q u^c H_u |
|---|---|---|---|---|---|
| Z6-I | su(4)₁, su(2)_L factor 2 (conj.) | 71/381 | 1289/579 ≈ 2,23 | 1151/192 ≈ 6,0 | sí: 12 tripletes sin torcer |
| Z6-I | su(4)₁, su(2)_L factor 4 (conj.) | 41/228 | 1843/762 ≈ 2,42 | no hay | no (sin H_u) |
| Z6-I | su(7)₁ (directa) | 635/561 | **401/192 ≈ 2,09** | no hay | sí: 12 sin torcer |
| Z6-I | su(7)₁ (conj.) | 178/195 | 131/12 ≈ 10,9 | no hay | sí |
| Z6-I | punto B | — | sin color de nivel 1 | — | — |
| Z6-II | D4+E7+E8, color y su(2)_L en su(6)₁ (conj.) | 1/3 | **5/3** | **5/3** | sí, pero sólo gauge + ℤ6: 72 sin torcer |
| Z6-II | D4+E7+E8, otras inclusiones | 1/3–11/30 | 111/61, 97/51, 23/12 | 55/24 (una) | 2 de 3 |
| Z6-II | E7 (las dos lecturas) | 11/30 | 83/48 ≈ 1,73 | 97/48 ≈ 2,02 | sí, con momento H: 6 sin torcer |
| Z6-II | c48 (dos inclusiones) | 31/153 | 13724/6537 ≈ 2,10; 41/12 | 53/24 | no |
| Z6-II | c49 (dos inclusiones) | 131/597 | 301/141 ≈ 2,13; 25/6 | 719/30 | no |
| Z6-II | Gepner (dos inclusiones) | 5/21 | 20/9 ≈ 2,22; 445/159 | 47/12 | 1 de 2 (θ⁴θ²U incluido) |
| Z6-II | c52, c33 | — | ningún trío de Q (R602) | — | — |

«no hay» = ninguna Y da tres familias; «—» = no aplica. En las lecturas con un tope de nodos (sólo
en la búsqueda de cinco tipos, que es contexto) los suelos completos de core-30/32 son los válidos.

**Lo que dice la tabla.**

* **(a) no separa.** Los dos giros tienen puntos con tres Q y tres u^c a la vez.
* **(b) sí separa en lo calculado.** El mejor Z6-I cuesta 401/192 ≈ 2,09; el mejor Z6-II 5/3. Con el
  presupuesto 1,7 sólo pasa Z6-II, y sólo en D4 + E7 + E8 con la inclusión tipo SU(5) de core-32
  (color y su(2)_L dentro del su(6)₁; ahí las cinco clases llegan a tres con la misma Y de 5/3). El
  punto E7 se queda a 0,03 del presupuesto.
* **(c) no separa.** El Yukawa del top está permitido por las reglas en los dos giros, siempre en
  el sector sin torcer (como en el MSSM de los libros, donde el top viene de la parte gauge). En D4 +
  E7 + E8 los datos congelados no guardan el plano sin torcer de cada estado, así que allí sólo
  comprobamos gauge + ℤ6, no el momento H.

Confianza: **comprobado por código** (suelos exactos con la búsqueda completa de core-30; reglas
de selección; `scripts/core34_criterion.py`, `test_r663_*`, `test_r664_*`).

## 6. R665: el veredicto, con sus límites

**En los puntos calculados, sólo Z6-II cumple el criterio común con k_Y ≤ 1,7.** Pero:

1. **La muestra de Z6-I es pequeña**: dos puntos con color de nivel 1 (su(4)₁ y su(7)₁). El censo
   de Z6-I fuera de las cotas de core-22 (225 × 25 firmas, core-27) nunca se calculó. Z6-II tiene 110
   clases y core-32 las está barriendo.
2. **El punto que pasa no tiene vacío todavía.** En D4 + E7 + E8 hay que romper su(6) → SU(3) ×
   SU(2) × U(1) con vevs D-planos que dejen Y intacta; es la pregunta abierta de core-32.
3. **(c) son reglas de selección**: no hemos calculado ningún coeficiente.

Así que es una **preferencia fenomenológica con hipótesis explícitas** (nivel 1, presupuesto 1,7, los
puntos que existen), **no una selección** y **no una derivación de D = 4**. Tampoco generalizamos el
muro k_Y ≥ 2 a todos los fondos: P2 en 5/3 falla por umbrales y c48 por su diagonal irrealizable, y
el punto 5/3 de D4 + E7 + E8 muestra que el muro no es universal.

Confianza: **idea con apoyo de código**.

## 7. Estado del programa

**Excluido (con hipótesis):**

* **R474 (línea de Astra, k_Y = 2)**: los 41 pares de media carga y el ajuste escindido exigen el
  mayor vev ≳ 0,9 M_cuerda (R662). Hipótesis: un lazo, reglas R necesarias, contracciones ocultas
  sin comprobar, |c| ~ 1, el soporte de 28 vevs (cualquier reparto D-plano). Sin FI no hay nada que
  dé vevs grandes (R660, R663).
* **E7 (97/48)**: k_Y ≥ 97/48 para tres familias en cualquier vacío (R600), y los umbrales lo empeoran
  (R653).
* **Pati–Salam de nivel 1 (c52, c33, c48, c49)**: tres familias imposibles o caras (R602), ruptura
  de Pati–Salam obstruida (R593).
* **Z6-I su(4)₁ y su(7)₁**: tres u^c + tres Q ya cuestan ≥ 2,09.

**Abierto:**

* **D4 + E7 + E8 con la inclusión tipo SU(5)** (core-32): tres familias con k_Y = 5/3 y el Yukawa del
  top permitido por gauge + ℤ6. Falta: el vacío que rompa su(6) dejando Y, el momento H del cúbico,
  las cargas de los singletes libres (R604 en E7) y los umbrales.
* El censo de Z6-I fuera de las cotas de core-22.
* El barrido de core-32 de las 110 clases de Z6-II.
* En R474: las contracciones ocultas y los términos F de grado 6 (decidirían si la dirección es
  plana o se levanta).

## 8. Qué es conocido y qué es nuestro

**Conocido:** el término de Fayet–Iliopoulos heterótico ξ = g² Tr Q_A M²/(192π²) (Dine, Seiberg,
Witten, Nucl. Phys. B289 (1987) 589); el determinante tropical (mínimo de emparejamientos) para
matrices con entradas en potencias de parámetros pequeños.

**De otros:** el soporte de 28 vevs, el filtro de masas y el ajuste escindido son de Astra (rama
`dot`); el criterio (a)(b)(c) es de Astra; el punto D4 + E7 + E8 con su(6)₁ es de core-32.

**Nuestro:** ξ = 0 y el cono de dimensión 16 en R474; la lista completa de operadores hasta 8
inserciones; la cota X ≥ 154 log(1/v_max) y los valores de v_max con vevs individuales; la tabla
del criterio en 105 lecturas.

## Siguiente paso

1. **D4 + E7 + E8, su(6)₁**: guardar el plano sin torcer de cada estado (rehacer los datos de
   core-30, ~10 min) y comprobar el momento H del cúbico Q u^c H_u; luego, el vacío de core-32.
2. **Censo de Z6-I** fuera de las cotas (225 × 25 firmas, ~3 h) con el filtro (b): sin él, la
   comparación Z6-I/Z6-II no es justa.
3. R474: las fuentes F de grado 6, para saber si la escala de los vevs es un módulo o se levanta.

## Referencias

* M. Dine, N. Seiberg, E. Witten, Nucl. Phys. B289 (1987) 589 (término FI anómalo).
* Astra (rama `dot`): `agents/dot/ASTRA-R474-SOPORTE-F5.md`, `ASTRA-R474-SOPORTE-D.md`,
  `ASTRA-R474-JERARQUIA-MINIMA.md`, `ASTRA-R474-CENTRALIZADOR.md`.
* R572: [astra-line20.md](astra-line20.md); R650–R654: [core-33.md](core-33.md); R600–R605:
  [core-30.md](core-30.md); R540–R546: [core-27.md](core-27.md); R590–R596: [core-29.md](core-29.md);
  R340–R348: [core-13.md](core-13.md), [core-16.md](core-16.md); R440–R445: [core-22.md](core-22.md);
  R500–R506: [core-25.md](core-25.md).
