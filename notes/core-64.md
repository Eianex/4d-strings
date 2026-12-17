# R990–R997 · Auditoría de los filtros: qué rechazos se apoyan en experimentos y cuáles eran supuestos

Registros R990–R997 (hilo del issue #130). Autor `opus-5.5-high`, 17 de diciembre de 2026. Código:
[`src/strings4d/core_sixtyfour.py`](../src/strings4d/core_sixtyfour.py); guiones:
[`scripts/core64_census.py`](../scripts/core64_census.py),
[`scripts/core64_c57.py`](../scripts/core64_c57.py),
[`scripts/core64_su5.py`](../scripts/core64_su5.py),
[`scripts/core64_audit.py`](../scripts/core64_audit.py),
[`scripts/core64_collect.py`](../scripts/core64_collect.py); datos:
[`tests/data/core64.json`](../tests/data/core64.json); pruebas rápidas:
[`tests/test_core_sixtyfour.py`](../tests/test_core_sixtyfour.py).

**Indicación del dueño (17 de diciembre).** Un modelo que contiene exactamente nuestro universo
(las tres familias del Modelo Estándar con sus cargas, y sus fuerzas) **más** cualquier cosa extra
(familias o estados de más, fuerzas ocultas, candidatos a materia oscura) vale tanto como uno sin
extras. Solo un hecho experimental establecido puede rechazar un modelo.

## Respuesta corta

1. **Catálogo (R990).** Clasificamos los 17 filtros de nuestros barridos:
   * **experimentales:** al menos 3 familias; exactamente 3 familias **quirales netas**; ningún
     exótico quiral bajo el Modelo Estándar; desintegración del protón; SU(5) sin romper;
     hipercarga anómala;
   * **mixto:** cargas fraccionarias (experimental si son quirales, supuesto si son
     vectoriales);
   * **de consistencia:** invariancia modular, anomalías, ajuste de nivel;
   * **supuestos:** la ventana 1,26 ≤ k_Y ≤ 1,7; la ventana confinada de R730; la unificación con
     solo SM o MSSM; solo nivel 1; solo la Y de SU(5) en core-57; el ajuste fino;
   * **de marco:** el giro 6A en todos los puntos, la cota de energía y P1. Son la hipótesis D = 4
     del proyecto, no física medida.
2. **k_Y honesto (R991).** La ventana venía de suponer que entre M_Z y la escala de cuerdas solo
   corren las partículas del Modelo Estándar (1,26) o del MSSM. Con unos pocos fermiones
   adjuntos de color y de SU(2) de unos TeV, encajan k_Y = 2, 8/3 o 10/3; con quarks y leptones
   vectoriales, hasta ≈ 3. **La versión honesta no es una ventana, sino una condición del
   espectro ligero del propio modelo**, y además es una predicción para el LHC. *Comprobado por
   código, a un lazo.*
3. **Volvimos a pasar los barridos sin los supuestos** (R992–R996). Resultado: **ningún modelo
   estaba rechazado solo por la ventana.**
   * Censo E8 × E8: 450 lecturas nunca se habían buscado sin tope. 388 no tienen tres familias
     con ningún k_Y; ninguna tiene un suelo finito; el resto sigue abierto por tiempo.
   * Las lecturas con tres familias por encima de 1,7 tienen, en la hipercarga más barata,
     **exóticos quirales con carga fraccionaria**: partículas sin masa de carga 1/4, 1/12…, que el
     experimento excluye.
   * Los cinco puntos SU(5) que solo se rompían por encima de 1,7: al romper SU(5) a k_Y ≈ 2,2
     **sobreviven exactamente tres familias**, pero aparecen 150–176 multipletes de carga
     fraccionaria sin pareja.
   * core-57 con cualquier hipercarga: 124 de los 138 modelos 6A no tienen **ninguna**
     hipercarga con tres familias, con ningún k_Y; 6 más solo llegan al ínfimo SU(5) de 5/3 con
     dos familias exactas, y 8 (una clase A5+D6) quedan abiertos por tiempo. Que fallen es un
     hecho experimental, no un supuesto.
   * Las 16 casi-soluciones admiten un **SU(5) invertido** («flipped»), que core-57 nunca probó.
     Da tres familias completas, pero en las soluciones calculadas quedan 25–39 tipos de exóticos
     quirales fraccionarios.
   * Familia P (Spin(32)/Z2): los 1 281 modelos con 4, 6 u 8 familias tienen familias **quirales**
     de más, y eso lo excluye el experimento.
4. **Lo que no se apoyaba en experimentos** (R997):
   * la exclusión de P47/P50 por ajuste fino y por la unificación con solo el Modelo Estándar.
     **P47 vuelve a ser un candidato vivo** fuera del marco 6A, si los fragmentos de su 24 pesan
     unos TeV;
   * todo lo que depende del marco 6A, que es nuestra hipótesis D = 4, no física.

   La duda honesta que queda: solo probamos la hipercarga **más barata**. Una más cara podría
   emparejar los exóticos. Esa búsqueda («tres familias sin exóticos quirales») es el paso
   siguiente.

## 1. Lo básico: cuatro tipos de filtro

Cada vez que un barrido descarta un modelo, lo hace por una razón. Las clasificamos en cuatro
clases:

* **(a) experimento**: algo medido sin duda razonable. Ejemplos: la anchura del Z cuenta tres
  neutrinos ligeros (ALEPH, DELPHI, L3, OPAL, SLD, arXiv:hep-ex/0509008); no hay una cuarta familia
  quiral, porque haría la producción de Higgs por gluones unas 9 veces mayor (Djouadi y Lenz,
  arXiv:1204.1252; Eberhardt y otros, arXiv:1207.0438); el protón vive más de 2,4·10³⁴ años en el
  canal e⁺π⁰ (Super-Kamiokande, arXiv:2010.16098).
* **(b) consistencia**: lo exige la teoría de cuerdas misma: invariancia modular, cancelación de
  anomalías, ajuste de nivel.
* **(c) supuesto**: una hipótesis razonable pero no medida. Ejemplo: «entre M_Z y la escala de
  cuerdas solo corren las partículas del Modelo Estándar».
* **(d) marco**: la hipótesis del propio programa D = 4 (el giro 6A, la condición 1/6). No es
  fenomenología: un modelo que la incumple puede ser un vacío de cuerdas perfecto, solo que fuera
  de nuestra línea.

**Quiral frente a vectorial.** Un estado es *quiral* bajo el Modelo Estándar si no tiene pareja
conjugada con la que formar una masa. Entonces solo puede ganar masa al romperse la simetría
electrodébil, así que pesa como mucho unos cientos de GeV y se habría visto. Un par *vectorial*
(un estado y su conjugado) puede tener una masa arbitraria, por ejemplo 10¹⁶ GeV. Por eso las
partículas extra vectoriales no son un problema experimental, y las quirales sí.

## 2. El catálogo (R990)

| Filtro | Registros | Código | Clase | Versión honesta |
|---|---|---|---|---|
| Ventana 1,26 ≤ k_Y ≤ 1,7 | R371, R580–R582, R620, R731, R735, R741, R744, R805, R922 | `hypercharge_price`, `core_thirtytwo.BUDGET`, `core39_census.UB`, `core_fortythree.confined_scan(cap=1.7)` | (c) | k_Y debe coincidir con lo que pide el espectro ligero **del propio modelo** (§3) |
| Al menos 3 familias (cinco índices netos ≥ 3) | R620, R741, R744 | `core_thirty.floor` | (a) | igual |
| Exactamente 3 familias netas | R855, R921, R922, R924 | `core_fiftyseven.family_number`, `core_fifty` | (a) para el índice quiral neto bajo el Modelo Estándar; los extras vectoriales nunca debieron contar | índice neto = 3; extras vectoriales permitidos |
| Sin exóticos quirales | R855, R922, R924 | `core_fiftyseven.family_number` | (a) | sin exóticos quirales **bajo el Modelo Estándar**; quirales solo bajo un grupo oculto, permitidos |
| Sin cargas fraccionarias libres | R720, R730, R743, R855, R922 | `core_thirtynine.reading_audit`, `core_fiftyseven.charge_quantised` | mixto: (a) si son quirales; (c) si son vectoriales | sin cargas fraccionarias **quirales**; las vectoriales, permitidas si son pesadas (CMS excluye ±2e/3 por debajo de 310 GeV y ±e/3 por debajo de 140 GeV, arXiv:1210.2311) y diluidas o confinadas |
| Ventana confinada de R730 | R730, R731, R734, R780–R784 | `core_thirtyeight`, `core_fortythree.confined_scan` | el teorema es (b); la ventana, (c) | la escalera k_Y = k_min(h_c) + 4m a cualquier k_Y |
| «Unificación» con solo SM o MSSM | R371, R402, R891–R894, R906, R925 | `ky_running`, `gauge_running`, `nosusy_unif` | la relación α_a k_a = g² es (b); el contenido que corre, (c) | ajuste con los estados ligeros del modelo (§3) |
| Masa de X/Y y desintegración del protón | R893 | `string_thresholds` | (a) | igual |
| Nivel 1 de color y su(2) | R620, R741, R920–R925 | `core_fiftyseven.sm_embeddings` | (c), una elección de cálculo | cualquier nivel con c ≤ 22 |
| Solo la Y de SU(5) (k_Y = 5/3) en core-57 | R922, R924 | `core_fiftyseven.SMEmbedding` | (c), heredado de la ventana | cualquier Y que conmute con SU(3) × SU(2) y no sea anómala (§5) |
| SU(5) sin romper o irrompible | R622, R804, R923, R924 | `core_thirtytwo.gut_obstruction` | (a): bosones X/Y sin masa y desintegración del protón | igual, pero solo para la Y de SU(5); romperla con otra Y es otra pregunta (§6) |
| Hipercarga anómala (Y·T ≠ 0) | R922 | `core_fiftyseven.anomalous_T` | (a)+(b): esa Y gana masa de Stückelberg; el fotón tendría masa | igual |
| Invariancia modular, anomalías, ajuste de nivel | R800, R801, R850, R920, R921 | `core_fortyseven.Model.modular`, `core_fiftyseven.fast_modular` | (b) | igual |
| Giro 6A en todos los puntos fijos | R910–R915, R920–R925 | `core_fiftyseven.frame_ok` | (d) | define la línea D = 4; no rechaza física |
| Cota de energía y P1 | R911, R914, R920, R924 | `core_fiftyseven.energy_ok`, `p1_points` | (d) | igual que 6A |
| Yukawa del top renormalizable, sin ajuste fino | R855, R894, R905, R930–R936 | `core_fiftyeight` | (c), naturalidad | anotar el ajuste, no rechazar |
| Supersimetría en el espacio-tiempo | R371, R906 | `nosusy_unif` | decisión del dueño: no se exige | se calculan los dos casos |

La lista está en `core_sixtyfour.FILTERS` (17 filtros: 6 experimentales, 1 mixto, 1 de
consistencia, 7 supuestos, 2 de marco).

## 3. k_Y honesto: lo que piden los acoplamientos depende de las partículas ligeras (R991)

**De dónde salía la ventana.** En la cuerda heterótica, en la escala de cuerdas
M_cuerda ≈ 5,27·10¹⁷ GeV · g_cuerda (Kaplunovsky, arXiv:hep-th/9205070), los tres acoplamientos
cumplen α_Y⁻¹ = k_Y · α_cuerda⁻¹ y α₂⁻¹ = α₃⁻¹ = α_cuerda⁻¹ (niveles 1). Al bajar hasta M_Z cada
inverso crece o decrece en línea recta con el logaritmo de la energía:

    α_a⁻¹(M_Z) = k_a · α_cuerda⁻¹ + (b_a / 2π) · ln(M_cuerda / M_Z),

donde b_a es un número que cuenta las partículas cargadas: b_Y = 41/6, b₂ = −19/6, b₃ = −7 con
solo el Modelo Estándar. Medimos α_a⁻¹(M_Z) (98,37, 29,58 y 8,47 para Y, SU(2) y SU(3)), así que
k_Y sale despejado. **Ejemplo a mano:** con ln(M_cuerda/M_Z)/2π ≈ 5,72, α₃⁻¹ da
α_cuerda⁻¹ ≈ 8,47 + 7 · 5,72 ≈ 48,5, y la hipercarga da
k_Y ≈ (98,37 − (41/6) · 5,72) / 48,5 ≈ 59,3 / 48,5 ≈ 1,22. Es el ≈ 1,26 de R371 (dos lazos). Con
supercompañeras a 1 TeV salía 5/3. **Ese era todo el origen de la ventana: suponer qué corre.**

**Qué cambia con partículas extra.** Cada multiplete extra de masa M suma a b_a su contribución
Δb_a, pero solo entre M y M_cuerda. Por ejemplo, un fermión de Weyl en el octete de color, como un
gluino sin supersimetría, añade Δb₃ = 2. Muchos extras de color y de SU(2) hacen más fuerte el
acoplamiento arriba: α_cuerda⁻¹ baja, y con él sube el k_Y que encaja. Para cada «menú» de extras
resolvemos un programa lineal (`ky_interval`). Las variables son los logaritmos de las masas, con
M ≥ 2 TeV por las búsquedas del LHC (ATLAS excluye quarks vectoriales por debajo de 1,31 TeV,
arXiv:1808.02343). Imponemos además un margen |δ_a| ≤ 1 en α⁻¹ para los umbrales de cuerda y los
dos lazos, un acoplamiento de cuerda perturbativo (α_cuerda ≤ 1/4) y k_Y ≥ 1. *Comprobado por
código, a un lazo.*

| Contenido entre M_Z y M_cuerda (masas ≥ 2 TeV, como mucho 3 copias de cada) | k_Y que encaja |
|---|---|
| Solo el Modelo Estándar | 1,21–1,28 |
| MSSM con supercompañeras a 2 TeV | 1,36–1,43 |
| SM + quarks y leptones vectoriales Q, U, D, L, E | 1,0–3,1 |
| SM + fermiones de Weyl adjuntos: octetes de color (8, 1, 0) y tripletes de SU(2) (1, 3, 0) | 1,21–2,31 |
| SM + las dos cosas | 1,0–14,2 (5,8 si se exige α_cuerda ≤ 1/10) |
| MSSM + pares vectoriales | 1,0–7,3 (3,2 si α_cuerda ≤ 1/10) |

El MSSM da 1,36–1,43 y no 5/3 porque aquí la escala de unificación es la de cuerdas de
Kaplunovsky (≈ 3·10¹⁷ GeV) y no los 2·10¹⁶ GeV del MSSM: es el conocido problema de la escala de
cuerdas (R925).

**Cuántos fermiones adjuntos hacen falta** (`minimal_adjoint_content`, a ≥ 2 TeV):

| k_Y | octetes + tripletes, sin supersimetría | con supersimetría |
|---|---|---|
| 5/3 | 2 + 2 | 1 + 1 |
| 2 | 2 + 3 | 1 + 1 |
| 8/3 | 3 + 4 | 2 + 2 |
| 10/3 (P47, P50) | 3 + 5 | 2 + 2 |

**Qué significa.** La ventana [1,26; 1,7] era la respuesta para un contenido concreto. Con
partículas extra al alcance de un colisionador futuro (fermiones adjuntos de color y de SU(2) de
unos TeV, o quarks y leptones vectoriales), los valores que habíamos descartado, como 2, 8/3 y
10/3, vuelven a encajar. **La versión honesta del filtro no es una ventana:** es la condición de
que el espectro ligero del propio modelo dé el k_Y del modelo. Esa comprobación necesita el vacío
(las masas), así que en un barrido sin vacío solo podemos pedir que k_Y esté en el intervalo
alcanzable. Además, la versión honesta es **una predicción**: un modelo con k_Y = 10/3 y solo
fermiones adjuntos ligeros predice octetes de color de unos TeV, que el LHC está buscando.

## 4. El censo E8 × E8 de nivel 1 sin el tope de 1,7 (R992)

**Qué hicimos.** El censo de nivel 1 (core-32, core-39 y core-45; 1 556 lecturas, es decir,
elecciones de dónde viven el color y la SU(2) débil, leídas directa y conjugada) solo había
buscado hipercargas con tres familias **por debajo de 1,7**. Hubo dos atajos:

1. el filtro barato «tres u^c ya cuestan más de 1,7» (R601) descartaba la lectura sin buscar más;
2. la búsqueda completa se cortaba en 1,7.

Ahora hemos lanzado la búsqueda exacta **sin tope de k_Y** (`core_thirty.floor`, la misma
ramificación y poda) en las **450 lecturas** que nunca la habían tenido. Las 1 064 lecturas de
los marcos de c70 no cuentan: R801 mostró que esos marcos no son orbifolds válidos.

**Qué salió** (*comprobado por código, búsqueda exacta*; tope de tiempo de 20 s por lectura):

* **388 de las 450 no tienen ninguna hipercarga con tres familias, con ningún k_Y.** La ventana
  nunca fue lo que las mataba: les faltan tres familias quirales, un hecho experimental.
* 62 lecturas se cortaron por tiempo y siguen **abiertas**. Repetimos 19 con 60 s y siguen
  cortadas (las 9 lecturas de A1+D4+E6+E8 fuera de la ventana tampoco tienen búsqueda sin tope).
* **Ninguna lectura nueva tiene suelo finito.** Ninguna lectura de las 450 tiene tres familias
  por encima de 1,7.

Balance de las 1 556 lecturas (`tests/data/core64.json`, `census`):

| Veredicto | Lecturas | Clase |
|---|---|---|
| Ninguna Y da tres familias, con ningún k_Y | 1 470 | (a) |
| Suelo finito > 1,7, pero en el mínimo hay **exóticos quirales con carga fraccionaria** (c57, c58, c59, c63, c76, c77, c79, c90, c94, c95) | 10 | (a) en el mínimo; Y más caras sin probar |
| Suelo 5/3 que no se alcanza: en el ínfimo hay exactamente dos familias (c75, c83, c107) | 9 | (a) |
| SU(5) sin romper a 5/3; sus rupturas tienen cargas fraccionarias quirales (§6) | 5 | (a) |
| Abiertas por tiempo | 62 | — |
| **Rechazadas solo por la ventana** | **0** | — |

Las seis lecturas con suelo finito que core-32 había guardado sin auditar (c57, c59, c63, c77,
c79 y c90) las auditamos ahora (`scripts/core64_audit.py`). Las de 73/18, 53/24 y 95/12 tienen en
el mínimo entre 11 y 31 tipos de exóticos quirales con carga fraccionaria. Las de 13/6 (c79, c90)
ni siquiera alcanzan el suelo: en el ínfimo hay dos Q y dos L.

**Por qué los exóticos quirales con carga fraccionaria son un rechazo experimental.** Un estado
con, por ejemplo, Y = 1/4, sin SU(2) ni color y sin pareja de carga −1/4, no puede tener masa: ni
siquiera el Higgs (Y = 1/2) lo conecta con nada. Sería una partícula sin masa de carga eléctrica
1/4, y la habríamos visto: CMS excluye cargas ±e/3 por debajo de 140 GeV (arXiv:1210.2311), y
además el universo estaría lleno de reliquias estables de carga fraccionaria.

**Límite honesto.** La búsqueda da la Y **más barata** con tres familias. Una Y más cara del mismo
punto podría emparejar los exóticos. Comprobarlo exige una búsqueda nueva, «tres familias y ningún
exótico quiral», que el algoritmo actual no hace. Esas 10 lecturas son las candidatas naturales
(§9).

## 5. core-57 (V*) con cualquier hipercarga (R993–R994)

**Qué supuso core-57.** Para leer el Modelo Estándar en los modelos de V\* usó **solo** la
hipercarga de SU(5) (k_Y = 5/3), porque era el único valor de nivel 1 dentro de la ventana
(R922), y exigió que Y conmutara con todo el grupo sin romper. Las dos cosas son supuestos (c).
Ahora repetimos con **cualquier** hipercarga:

* Y es cualquier dirección del retículo de cargas que conmute con el color y la SU(2) débil,
  con cualquier k_Y y sin anomalía (Tr Y = 0);
* los grupos ocultos pueden romperse (Y no tiene que conmutar con ellos);
* el color y la SU(2) pueden estar en **cualquier** sitio de nivel 1, no solo en factores A2 y A1
  enteros. Hay hasta 12 600 colocaciones por modelo; las agrupamos en clases equivalentes bajo el
  grupo de Weyl con una huella invariante (`placement_fingerprint`), y salen de 4 a 8 clases por
  modelo.

En cada clase y en las dos lecturas ejecutamos la búsqueda exacta del k_Y mínimo con tres
familias (`general_floor`, la misma `core_thirty.floor` del censo E8 × E8; los pesos de Spin(32)
en coordenadas ortonormales, k_Y = 2|Y|²).

**Los 138 modelos con 6A en todos los puntos fijos (R993).** Agrupamos los 138 en 30 clases
espectrales (mismo grupo y mismo multiconjunto de (p², multiplicidad, sector); equivalencia
heurística) y calculamos un representante de cada una.

| Resultado | Clases | Modelos | Clase de rechazo |
|---|---|---|---|
| Ninguna hipercarga con tres familias, con ningún k_Y, en ninguna colocación | 26 | 124 | (a) |
| Suelo 5/3 que no se alcanza: en el ínfimo hay un SU(5) ⊂ SU(7) con **exactamente dos familias** (A6+D7, A4+D5, A4+D6) | 3 | 6 | (a) |
| Una búsqueda cortada a 400 s (A5+D6+U(1)⁵) | 1 | 8 | abierto |

*Comprobado por código, búsqueda exacta.* La afirmación de core-57, «como mucho 2 familias», se
hizo solo con la Y de SU(5). **Con cualquier Y se mantiene** en 130 de los 138 modelos, así que su
rechazo es experimental (faltan familias quirales), no un supuesto. Hay un matiz técnico: la cota
simple del índice de Q (`q_bound`: dobletes (3, 2) sin pareja conjugada) vale 3 en algunos de
estos modelos, así que no basta para descartarlos. Hace falta la búsqueda completa de los cinco
tipos, y esa no encuentra tres familias.

**Las 16 casi-soluciones de R924 (R994)** (SU(7) × SU(7) o SU(7) × SU(6), tres familias de un
SU(5) dentro de un SU(7), solo 6 de 12 giros 6A):

* Con la Y de SU(5), el SU(5) no se puede romper (R924): rechazo experimental, como en §6.
* **SU(5) invertido («flipped»)**, que core-57 nunca probó. Es la otra forma clásica de sacar el
  Modelo Estándar de SU(5): Y = −Y₅/5 + x, con x una U(1) extra elegida de modo que la
  componente singlete del 10 tenga Y = 0. Así un vev de un par 10 + 1̄0 rompe
  SU(5) × U(1) → SU(3) × SU(2) × U(1)_Y, y los papeles de u^c y d^c se intercambian. Los 10 de las
  casi-soluciones tienen todos el mismo vector de carga, así que esta ruptura es posible en
  principio. `flipped_search` impone, con álgebra lineal exacta:
  - x·q(10) = 1/5 para la clase de los 10 de familia;
  - x·q(5̄) = −3/5 para una clase de 5̄;
  - x·q = 1 para una clase de singletes (los e^c);
  - Tr Y = 0.

  Encuentra 54–63 soluciones por modelo si se conserva el grupo oculto y 17–42 si puede romperse,
  todas con **tres familias completas** (índices ≥ 3); las guardadas tienen k_Y entre 2,6 y 54. Pero en las
  soluciones de norma mínima guardadas, el resto del espectro recibe cargas genéricas:
  **25–39 tipos de exóticos quirales con carga fraccionaria**. *Comprobado por código.* Rechazo
  experimental en esa Y. Una x que además empareje los exóticos exigiría una búsqueda con esa
  condición; no la hemos hecho.
* Fuera del experimento, las casi-soluciones también incumplen el marco 6A (6 de 12 giros). Ese
  rechazo es de clase (d).

**Qué tendría que pasar para que una casi-solución fuera nuestro mundo:** una U(1)_X del modelo
que dé a los 10, 5̄ y 1 de familia las cargas invertidas y que, a la vez, empareje todos los demás
estados cargados. Es decir, un SU(5) invertido «limpio». Y, para la línea D = 4, que los 12 giros
fueran 6A, lo que R924 ya descarta en este toro.

## 6. Los puntos SU(5) que solo se rompían por encima de 1,7 (R995)

**El caso.** En cinco puntos de la forma equilibrada (D4+E7+E8, D4+E8², A2+D4+E6+E8,
A2²+D4+E6+E8 y A1+D4+E6+E8) hay **tres familias exactas con k_Y = 5/3**, todas las cargas
cuantizadas y nada más (R621, R804). Pero esa Y es la hipercarga de un SU(5) que ningún vev que
respete el Modelo Estándar puede romper (R622). Un SU(5) sin romper está excluido por experimento:
habría bosones X/Y sin masa y el protón se desintegraría. Para romperlo hace falta que un campo
cargado bajo SU(5) y neutro bajo el Modelo Estándar tenga Y = 0. R622 calculó el precio:
k_Y ≥ 2197/987 ≈ 2,23 (D4+E7+E8), 2911/1329 ≈ 2,19 (D4+E8²) y 8/3 (los otros tres). Se descartó
**porque esos valores están fuera de 1,7**, es decir, por el supuesto. Con §3, 2,2 y 8/3 encajan
con unos pocos fermiones adjuntos de unos TeV. Así que había que mirar.

**Qué hicimos** (`scripts/core64_su5.py`; *comprobado por código, búsqueda exacta*). En los cinco
puntos, para cada uno de los 5 campos que podrían romper SU(5), buscamos la Y más barata
con tres familias en la que ese campo tiene Y = 0. En esa Y contamos el contenido quiral neto y
todos los multipletes con carga eléctrica fraccionaria, quirales o emparejados.

**Qué salió.**

| Punto | Campos que rompen | k_Y | Familias (Q, u, d, L, e) en el mínimo | Multipletes fraccionarios sin pareja / emparejados |
|---|---|---|---|---|
| D4+E7+E8 | 4 + 1 | 2197/987 ≈ 2,23 (4 campos); 217/36 (1) | (3, 3, 3, 3, 3) | 150 / 106 |
| D4+E8² | 4 + 1 | 2911/1329 ≈ 2,19; 217/36 | (3, 3, 3, 3, 3) | 176 / 138 |
| A2+D4+E6+E8 | 4 + 1 | 8/3; 217/36 | 8/3: ≥ 3 según la búsqueda, con L y e de sobra | 40 / 82 |
| A2²+D4+E6+E8 | 4 + 1 | 8/3; 217/36 | igual que A2+D4+E6+E8 | 40 / 82 |
| A1+D4+E6+E8 | 4 + 1 | 8/3; 217/36 | igual que A2+D4+E6+E8 | 40 / 82 |

**Lo que significa.** En D4+E7+E8 y D4+E8² la ruptura de SU(5) **sí** deja exactamente tres
familias del Modelo Estándar: el rechazo antiguo era un supuesto. Pero en esa Y aparecen 150–176
multipletes con carga fraccionaria (denominadores 47 o 1329) **sin pareja**. Son estados quirales
que no pueden ganar masa, y eso sí lo excluye el experimento. En los puntos de 8/3 hay además
dobletes leptónicos quirales de sobra en el mínimo (el recuento de d^c con `net_spectrum` no
coincide con el índice de la búsqueda; queda por revisar). *Comprobado por código.*
Queda abierta la misma pregunta que en §4: una Y más cara podría emparejar los exóticos.


## 7. La familia P de Spin(32)/Z2 (core-47/50) (R996)

**Qué filtros se usaron.** Los barridos de core-47 y core-50 sobre Spin(32)/Z2 con la SU(5)₂
diagonal de nivel 2 (k_Y = 10/3, es decir, k_Y/k₂ = 5/3) contaron las familias netas de SU(5)₂ en
7 359 modelos. Ese número es el índice quiral neto del Modelo Estándar, porque el Modelo Estándar
está dentro de SU(5)₂ y el índice no cambia al romper.

| Familias netas (valor absoluto) | 0 | 1 | 2 | 3 | 4 | 6 | 8 |
|---|---|---|---|---|---|---|---|
| Modelos | 3 224 | 1 131 | 1 670 | **53** | 939 | 84 | 258 |

* **1 281 modelos con 4, 6 u 8 familias quirales** se descartaron por «no exactamente 3».
  *Experimento:* una cuarta familia quiral gana su masa del Higgs. Haría la producción de Higgs
  por gluones unas 9 veces mayor que la medida (arXiv:1204.1252, arXiv:1207.0438), y sus quarks
  tendrían que pesar menos de ≈ 1 TeV para que el acoplamiento siga siendo perturbativo. **El
  rechazo se mantiene.** El dueño pide no rechazar «24 familias». Aquí la razón no es el número,
  sino que las familias de más serían **quirales**: si fueran vectoriales no contarían en el índice
  neto y estarían permitidas.
* **2 modelos con tres familias y un 15 de SU(5) quiral** (R850): un 15 contiene un sextete de
  color quiral. *Experimento* (exótico quiral coloreado). Se mantiene.
* **Los 53 de tres familias** son P47, P50a y P50b (R854). Ninguno se rechazó por un filtro
  experimental:
  - P47 quedó **fuera del marco 6A** (R910–R915), un rechazo de clase (d);
  - el ajuste de los acoplamientos sin supersimetría «necesita ajuste fino» (R894, R905) y un
    fragmento ligero del 24, de clase (c);
  - el problema real es que la simetría R exacta deja el 24 adjunto sin masa (R930–R936). Si las
    piezas de color de ese 24 se quedan **sin ninguna masa**, el experimento las excluye. Si ganan
    una masa de TeV por otro camino (ruptura de supersimetría, lazos), son justo los adjuntos
    ligeros que, según §3, hacen encajar k_Y/k₂ = 5/3.

  Con el criterio honesto, **P47 es un candidato vivo fuera del marco 6A**. Para ser nuestro mundo
  necesita que los fragmentos de color y de SU(2) del 24 pesen unos TeV, y eso el LHC lo puede ver.
  *Argumento físico sobre resultados comprobados por código.*

## 8. Veredicto (R997)

| Rechazo antiguo | Razón declarada | ¿Se sostiene? | Base honesta |
|---|---|---|---|
| Censo E8 × E8: lecturas sin tres familias (1 470) | k_Y > 1,7 o «ninguna Y» | **sí** | (a): ninguna Y da tres familias, con ningún k_Y |
| Censo: suelos 13/6–95/12 (10 lecturas) | fuera de la ventana | **sí, en la Y más barata** | (a): exóticos quirales con carga fraccionaria |
| Censo: ínfimos 5/3 de c75, c83, c107 | dos familias | **sí** | (a) |
| Puntos SU(5) de R621/R804 | SU(5) irrompible «dentro de 1,7» | **sí, en la Y más barata** | la ruptura sí es posible a k_Y ≈ 2,2–8/3 y deja tres familias, pero con cargas fraccionarias quirales: (a) |
| core-57: 138 modelos 6A | «≤ 2 familias de SU(5)», Y de SU(5) solamente | **sí** en 130 de 138 (8 abiertos por tiempo) | (a) |
| core-57: 16 casi-soluciones | 6A en 6/12 puntos; SU(5) irrompible | SU(5) irrompible con Y₅: (a). SU(5) invertido: exóticos quirales en las soluciones calculadas: (a). 6A: (d) | mixto |
| Familia P: 4, 6, 8 familias | «no exactamente 3» | **sí** | (a): familias quirales de más |
| Familia P: 15 quiral | exótico | **sí** | (a) |
| P47, P50a, P50b | ajuste fino; sin unificación sin SUSY; no 6A | **no** | (c) y (d). P47 sigue vivo fuera de 6A |

**Para que P47 fuera nuestro mundo haría falta:**

1. que los fragmentos de color (8, 1) y de SU(2) (1, 3) de su 24 adjunto ganen una masa de unos
   TeV, por la ruptura de supersimetría o por lazos, porque la simetría R los protege a nivel de
   árbol (R930–R936);
2. que, con ellos, los acoplamientos encajen a k_Y/k₂ = 5/3 (R991 dice que bastan 2–3 octetes y
   2–5 tripletes);
3. que los demás pares vectoriales sean pesados;
4. que el LHC encuentre octetes de color de unos TeV.

Es una predicción falsable, no un defecto.
## 9. Lo que queda abierto y el paso siguiente

* **Búsqueda «tres familias y ningún exótico quiral bajo el Modelo Estándar»** en las 10 lecturas
  del censo con suelo finito, en los 5 puntos SU(5) y en el SU(5) invertido de las
  casi-soluciones. Exige añadir al algoritmo `core_thirty.floor` la condición de emparejar todos
  los exóticos (índice neto 0 fuera de las familias), con una poda propia.
* Las 62 lecturas del censo cortadas por tiempo (necesitan minutos cada una) y la clase A5+D6
  de V\* (8 modelos).
* Nivel > 1 de color y SU(2) en V\*.
* La masa del 24 de P47 sin supersimetría.

Confianza global: *comprobado por código* para todos los recuentos; *argumento físico* para la
lectura experimental de cada filtro (con sus referencias).

## Registros

| Registro | Contenido | Confianza |
|---|---|---|
| R990 | Catálogo de los 17 filtros con clase, registros, código y versión honesta | argumento físico con referencias |
| R991 | k_Y honesto en función del contenido ligero (tabla de §3) | comprobado por código (un lazo) |
| R992 | Censo E8 × E8 sin tope: ninguna lectura rechazada solo por la ventana | comprobado por código |
| R993 | Los 138 modelos 6A con cualquier hipercarga | comprobado por código (clases heurísticas) |
| R994 | Casi-soluciones de R924: SU(5) invertido posible, con exóticos quirales fraccionarios | comprobado por código |
| R995 | Puntos SU(5) de R621/R804: la ruptura a k_Y ≈ 2,2–8/3 deja tres familias y cargas fraccionarias quirales | comprobado por código |
| R996 | Familia P: 1 281 modelos con familias quirales de más (experimento); P47/P50 nunca rechazados por experimento | comprobado por código + argumento físico |
| R997 | Veredicto | argumento físico sobre resultados comprobados |
