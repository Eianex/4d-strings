# R460–R463 · El vacío R432: espectro ligero, una hipercarga para el (3̄, 2) y otra vez el 3-3-1

Registros R460–R463. Autor `opus-5.5-high`, 16 de diciembre de 2026. Continúa
[core-21.md](core-21.md) (R430–R434), [core-19.md](core-19.md) (R410–R413) y
[core-18.md](core-18.md) (R385–R389). Solo usamos los primos 2 y 3. Código:
[`src/strings4d/core_twentythree.py`](../src/strings4d/core_twentythree.py); pruebas:
[`tests/test_core_twentythree.py`](../tests/test_core_twentythree.py) (2 rápidas, unos 15 s; 5
lentas, unos 75 s en total, con `STRINGS4D_SLOW=1`).

## Respuesta corta

1. **Espectro ligero del vacío R432** (R460). El vacío de 4 vevs de R432 rompe dos su(2) (los
   factores 1 y 4 de `core_fourteen`) y dos u(1). Quedan su(2)⁵ ⊕ su(3)_A ⊕ su(3)_B ⊕ u(1)⁵, con
   su(2)_7 y su(3)_B intactos. Hay 132 campos quirales. Ocho se los comen los vectoriales
   masivos. Las reglas de R389 permiten 33 términos de masa: 13 cúbicos, 15 cuárticos y 5 de
   grado 5. Con coeficientes genéricos, **28 campos ganan masa y quedan 96 ligeros (272
   estados)**. El espectro ligero **no tiene anomalías** bajo el grupo no roto, y el (3̄, 2) y el
   (6̄, 2) siguen ligeros.
2. **Una hipercarga para el (3̄, 2)** (R461). Buscamos Y entre las direcciones u(1)⁵ que quedan.
   Pedimos que el (3̄, 2) sea el doblete de quarks Q_L = (3, 2)_{1/6}, tras renombrar 3 ↔ 3̄ en
   su(3)_B. Pedimos también que todos los tripletes ligeros de color tengan la carga de un quark
   singlete. **Hay exactamente dos soluciones**, cada una con un parámetro libre. Las dos tienen
   el mismo mínimo de normalización, **k_Y = 7/3**. Además, **su(3)_B está a nivel 2** (k₃ = 2)
   y su(2)_7 a nivel 1 (k₂ = 1). Sin más condiciones que Q_L, el mínimo absoluto es
   k_Y = 49/39.
3. **Contenido neto bajo SU(3) × SU(2) × U(1)_Y** (R462). Las dos soluciones dan lo mismo:

   Q + 9 d^c + (6, 2)_{−1/6} + (6̄, 1)_{−1/3} + (1, 2)_{1/2} + e^c + 16 · (1, 1)_{−1/2}.

   Es decir: un doblete de quarks, nueve antiquarks de tipo «down», dos «diquarks» en sextetes
   de color, un doblete de tipo Higgs, un e^c (el antielectrón) y 16 singletes de carga ±½.
   **No hay u^c neto ni doblete leptónico neto.** Todas las anomalías del Modelo Estándar se
   cancelan, con los sextetes en lugar de los u^c que faltan. Las reglas de selección permiten un
   Yukawa cúbico de tipo «down», Q d^c H_d, en las dos soluciones. El de tipo «up», Q u^c H_u,
   solo en una de ellas, y con un u^c que tiene pareja vectorial.
4. **El 3-3-1 «flipped» también falla aquí** (R463). Ninguna dirección U(1)_X (u(1)⁵, con o sin
   T₃ de su(2)_7, en las dos orientaciones de su(3)_B) da las cargas X del modelo de Fonseca y
   Hirsch. Además, el su(3)_B sigue sin color.

| Registro | Contenido | Confianza |
|---|---|---|
| R460 | Vacío R432: 2 su(2) rotos, 8 comidos, 33 términos de masa permitidos, 28 masivos, 96 campos ligeros (272 estados); sin anomalías bajo su(2)⁵ ⊕ su(3)² ⊕ u(1)⁵; el (3̄, 2) y el (6̄, 2) quedan ligeros | comprobado por código (reglas de selección necesarias: cota inferior de lo ligero) |
| R461 | Y con Q_L = (3̄, 2)_{1/6} y quarks singletes para todos los tripletes: 2 patrones, k_min = 7/3 los dos; k₃ = 2, k₂ = 1; solo con Q_L, k_min = 49/39 | comprobado por código (exacto en racionales) |
| R462 | Contenido neto bajo SU(3)_B × SU(2)_7 × Y: Q + 9 d^c + (6, 2)_{−1/6} + (6̄, 1)_{−1/3} + H_u + e^c + 16 (1, 1)_{−1/2}; sin u^c ni L netos; Yukawa «down» cúbico permitido; 56 estados sin color de carga semientera | comprobado por código (exacto) + idea por comprobar (lectura como quarks) |
| R463 | Vacío R432: ninguna U(1)_X da las cargas del 3-3-1 flipped | comprobado por código (búsqueda exacta) + literatura (contenido del modelo) |

## 1. Lo básico

**Qué es un vacío y qué es «ligero».** En el punto de Gepner, la forma equilibrada
1⁷2⁻⁵3⁻⁵6⁷ tiene un U(1) anómalo. Su término de Fayet–Iliopoulos obliga a dar valor esperado
(vev) a algunos campos escalares. R432 encontró un vacío con 4 vevs que no rompe ni su(3)_B ni
su(2)_7. Al encender los vevs pasan dos cosas:

* **Higgs supersimétrico.** Cada generador roto del grupo gauge da masa a un vectorial, que se
  «come» un campo quiral. Aquí se rompen 8 generadores: los 3 de cada uno de dos su(2) y 2
  direcciones u(1). Por tanto se comen 8 campos.
* **Masas por el superpotencial.** Un término X·Y·φ₁^{a₁}···φ₄^{a₄} da masa a la pareja (X, Y)
  cuando los φ toman su vev. Es el mismo método de R412.

**Las reglas de selección** (las de R389). El término X·Y·Πφ^a está permitido si:

1. X e Y son conjugados bajo los factores no abelianos que no se rompen;
2. las cargas abelianas suman cero: q(X) + q(Y) + Σ aᵢ q(φᵢ) = 0. Como las 4 cargas de los vevs
   son independientes, esto fija los exponentes aᵢ;
3. los sectores torcidos suman 0 módulo 6 (el giro ℤ6);
4. si el término es cúbico, los momentos H bosónicos suman (1, 1, 1).

Son reglas **necesarias**: una regla más quitaría términos, nunca los añadiría. Así que el
espectro ligero que sale es una **cota inferior** de lo que queda ligero.

**Normalización de la hipercarga, k_Y.** Una corriente u(1) de la cuerda, J = y·∂X, tiene una
norma |y|² en la métrica de la red, donde las raíces miden 2. Definimos k_Y = 2|y|². Ejemplo:
para T₃ de un su(2) de nivel 1, y = α/2 y |y|² = 2/4 = ½, así que k = 1. Para la hipercarga de
SU(5), la traza de Y² sobre el 5 es 3·(1/3)² + 2·(1/2)² = 1/3 + 1/2 = 5/6, y k_Y = 2 · 5/6 = 5/3.
Con k₂ = 1, la cuerda da en la escala de unificación sin²θ_W = k₂/(k₂ + k_Y). Para 5/3 sale
1/(1 + 5/3) = 3/8, el valor de las GUT. El **nivel** de un factor no abeliano es k = 2/|α|², con
α una raíz larga (proyectada) de ese factor.

**Anomalía cúbica de su(3).** A(3) = 1, A(3̄) = −1, A(6) = 7, A(6̄) = −7, A(8) = 0. En
`su3_anomaly` la calculamos sumando el cubo de la primera coordenada ε sobre los pesos de la
irrep, dividida por la del triplete.

## 2. R460: el espectro ligero del vacío R432

**Paso 1: campos.** Agrupamos los 326 estados quirales por (sector, r_B) y los descomponemos en
irreps de su(2)⁵ ⊕ su(3)_A ⊕ su(3)_B. Guardamos como cargas abelianas las etiquetas de los dos
su(2) rotos y las 7 cargas u(1). Salen **132 campos**.

**Paso 2: los comidos.** Los 4 vevs tienen cargas independientes, así que los 4 campos con vev
se los comen las 4 direcciones de Cartan rotas. Para las raíces rotas, cada su(2) roto tiene un
vev con etiqueta +1 y otro con −1. Por eso E₋α y E₊α actúan sobre alguno, y se comen sus
compañeros de doblete. En total, 8 campos comidos, uno por generador roto.

Un detalle. El vev φ₂ (sector θ) tiene dos copias idénticas. El compañero de doblete de la
copia sin vev tiene un término de masa permitido. No es un problema: por invariancia de
su(2)_4, ese término es antisimétrico en las copias y empareja la copia **sin** vev, no la
dirección de Goldstone.

**Paso 3: términos de masa.** Pasan 33: 13 cúbicos, 15 cuárticos y 5 de grado 5.

**Paso 4: rango genérico** (matriz al azar con semilla fija, bloque a bloque). **28 campos
masivos, 96 ligeros, 272 estados.**

**Comprobaciones** (`light_checks`), todas exactas y todas cero:

* anomalías cúbicas de u(1)⁵ (los 125 coeficientes Σ q_a q_b q_c), u(1)–gravedad y mixtas
  T(R)·q_a con cada factor no abeliano;
* anomalía cúbica de su(3)_A y de su(3)_B;
* anomalía de Witten (número par de dobletes) de cada su(2).

**Contenido bajo su(3)_B** (etiquetas de Dynkin de `core_fourteen`, con «3» = (1, 0)):
13·3 + 6·3̄ + 2·6̄ + 1·6 + 8. Los 6·3̄ incluyen los dos del (3̄, 2), y los 2·6̄ son el (6̄, 2).
Anomalía: 13 − 6 − 14 + 7 = 0. **su(3)_A**: 4·3 + 4·3̄ + 8, vectorial. Aparte de su(3)_B, ningún
campo ligero con color B tiene carga de otro factor no abeliano: el (3̄, 2) y el (6̄, 2) siguen
siendo los únicos bifundamentales de su(3)_B × su(2)_7.

Confianza: **comprobado por código**. El número de ligeros es una cota inferior (reglas
necesarias, coeficientes genéricos no calculados).

## 3. R461: la hipercarga

**Qué buscamos.** Una hipercarga Y tiene que conmutar con el color (su(3)_B) y con el SU(2)_L
(su(2)_7), y no puede romperla el vacío. La tomamos en las 5 direcciones u(1) que quedan. Con
las cargas q_k de `light_spectrum`, Y = Σ y_k q_k. Usamos dos libertades de convención:

* el automorfismo externo 3 ↔ 3̄ de su(3)_B. Con él, el (3̄, 2) se lee como un (3, 2);
* el signo de Y.

Así, sin perder generalidad, **Y(3̄, 2) = +1/6**. Con este convenio, nuestro (0, 1) es el 3 del
Modelo Estándar y nuestro (1, 0) es su 3̄.

**Condiciones.** Cada triplete ligero que es singlete de todo lo demás debe tener la carga de un
quark singlete. Para nuestro (1, 0) (un 3̄ del Modelo Estándar) eso es d^c (+1/3) o u^c (−2/3).
Para nuestro (0, 1), sus conjugados (−1/3 o +2/3). Hay 8 clases distintas de tripletes, así que
2⁸ = 256 patrones de signos, más la condición del (3̄, 2). Cada patrón es un sistema lineal
exacto en 5 incógnitas.

**Resultado** (`hypercharge_search`):

| patrón | k_min | Y en el mínimo (base de `light_spectrum`) | libres |
|---|---|---|---|
| 1 | 7/3 | (0, −1/6, 0, −1/2, 0) | 1 |
| 2 | 7/3 | (0, −1/6, −1, −1/2, −1/2) | 1 |

Solo 2 de los 256 patrones tienen solución. En los dos, k_Y se minimiza exactamente sobre el
parámetro libre (fórmula de R330 restringida a la familia afín) y sale **7/3**. La dirección
libre, (−1/3, 0, −1, 0, 1), no cambia la carga de ningún campo con color.

**Niveles** (`levels`). Los siete su(2) de g0 están a nivel 1. **su(3)_A y su(3)_B están a nivel
2**: sus raíces proyectadas tienen norma 1. Así que, si su(3)_B es el color, k₃ = 2, k₂ = 1 y
k_Y ≥ 7/3. En la escala de la cuerda saldría sin²θ_W = 1/(1 + 7/3) = 3/10 = 0,30, entre el
valor GUT (3/8 = 0,375) y el medido a la escala del Z (0,231). Además α₃ = α₂/2 en esa escala.
Que esto sea compatible con los acoplamientos medidos depende de la evolución con la energía,
que no hemos calculado (**idea por comprobar**).

**Cota absoluta.** Sin más condición que Y(3̄, 2) = 1/6, el mínimo es k_Y = **49/39** ≈ 1,26.
Son las cargas de los tripletes las que suben el mínimo hasta 7/3.

Comprobamos además (`check_y_vector`) que el vector y construido da μ·y = Σ y_k q_k(μ) sobre los
pesos quirales.

Confianza: **comprobado por código** (exacto en racionales).

## 4. R462: el contenido neto, los Yukawa y las cargas

**Contenido neto** (`sm_net`). Contamos N(R) − N(R̄) bajo su(3)_B × su(2)_7 × Y; los demás
factores solo cuentan como multiplicidad. Usamos los nombres del Modelo Estándar, con nuestro
(0, 1) como 3. Los dos patrones dan exactamente lo mismo:

| campo | (SU(3), SU(2))_Y | número neto |
|---|---|---|
| Q (el (3̄, 2) de R432) | (3, 2)_{1/6} | 1 |
| d^c | (3̄, 1)_{1/3} | 9 |
| sextete doblete (el (6̄, 2)) | (6, 2)_{−1/6} | 1 |
| sextete singlete | (6̄, 1)_{−1/3} | 1 |
| doblete de tipo Higgs | (1, 2)_{1/2} | 1 |
| e^c | (1, 1)_{1} | 1 |
| singletes de carga semientera | (1, 1)_{−1/2} | 16 |

**Comprobación de anomalías a mano**, con T(3) = ½ y T(6) = 5/2:

* SU(3)³: Q aporta 2·1 = 2, los d^c 9·(−1) = −9, el (6, 2) 2·7 = 14 y el (6̄, 1) −7. Suma:
  2 − 9 + 14 − 7 = 0.
* SU(3)²·Y: 2·(1/6)·½ + 9·(1/3)·½ + 2·(−1/6)·(5/2) + (−1/3)·(5/2) =
  1/6 + 3/2 − 5/6 − 5/6 = 0.
* SU(2)²·Y: 3·(1/6) + 6·(−1/6) + 1/2 = 1/2 − 1 + 1/2 = 0.
* Y³ y gravedad–Y: 0 (`sm_net`).

**Lectura.** El Modelo Estándar cancela la anomalía de color dentro de cada familia: Q da dos 3
y u^c, d^c dan dos 3̄. Aquí el color es quiral. El Q y los 9 d^c dejan un exceso de 7 antitripletes
que se compensa con los sextetes: la anomalía neta de los sextetes es +7. En lugar de los u^c,
el modelo tiene «diquarks» en sextetes de color, con cargas eléctricas 1/3 y −2/3 como un par
ud o dd. Tampoco hay doblete leptónico neto: el único doblete sin color neto tiene Y = +½, como
un H_u. Siguiendo la indicación del propietario, todo esto es una **pregunta abierta**, no un
defecto. Es la primera vez en esta línea que aparece un Q de color con una hipercarga
consistente.

**Yukawa** (`yukawas`). Buscamos términos Q·X·H·Πφ^a con X un triplete singlete y H un doblete
sin color, con campos de clases que conservan un miembro ligero y las mismas reglas de R389:

* **«down» (Q d^c H_d, Y = 1/6 + 1/3 − 1/2 = 0)**: permitido en los dos patrones, ya a nivel
  **cúbico** (2 y 3 términos), además de otros de grado 4, 5 y 7;
* **«up» (Q u^c H_u)**: cúbico solo en el patrón 1, y con un u^c que tiene pareja vectorial ū^c
  ligera (con otras cargas u(1)⁵). En el patrón 2 no hay ninguno.

**Cuantización de la carga** (`quantisation`). La regla del Modelo Estándar es Q_el = 2t/3
módulo 1, con t la trialidad de color. La incumplen **56 estados sin color con carga ±½**. Ningún
valor del parámetro libre baja de 56 (rejilla t = a/b, b ≤ 12, |t| ≤ 3). Probamos si esos estados
son exactamente los dobletes de los su(2) ocultos, que podrían confinarlos en estados de carga
entera. **No lo son**: hay cargas semienteras con paridad oculta par e impar. Queda abierto
(cargas fraccionarias, de nuevo pregunta abierta).

Confianza: el contenido, las anomalías y los Yukawa permitidos son **comprobado por código**. Los
Yukawa usan reglas necesarias y coeficientes no calculados: un término permitido puede anularse.
La lectura «Q, d^c, diquarks» es **idea por comprobar**.

## 5. R463: el 3-3-1 flipped, en el vacío R432

R434 descartó la lectura 3-3-1 en el vacío R389. Aquí la repetimos en el vacío R432
(`flipped331_r432`). Ponemos su(3)_B = SU(3)_L y pedimos X(6) = −1/3 para un sextete, X = −2/3
para dos tripletes y X = +1/3 para nueve antitripletes (Fonseca y Hirsch, arXiv:1606.01109).
Probamos las dos orientaciones de su(3)_B, X en u(1)⁵ y también X en u(1)⁵ ⊕ T₃(su(2)_7), con
cada componente de doblete por separado. Recorremos todas las elecciones de clases de carga.
**No hay ninguna solución.**

La razón es la misma de R434. Si el sextete es el del (6̄, 2), su carga es solo la de la segunda
dirección u(1). Fijada esa, los tripletes de esa dirección tienen X ∈ {4/3, −2/3, 1/3}, y los
antitripletes que quedan piden valores incompatibles de y₃ + y₄ + y₅. No llegan a nueve. Con el
otro sextete, solo hay 6 antitripletes, y hacen falta 9. Además, como en R434, ningún campo de
su(3)_B tiene color de otro factor.

Confianza: **comprobado por código** (exacto); contenido del modelo: **literatura**.

## 6. Qué es conocido y qué es nuestro

**Conocido (literatura):**

* el mecanismo de Higgs supersimétrico y las masas por el superpotencial en orbifolds (método
  estándar, como en R412);
* la normalización k_Y y sin²θ_W = k₂/(k₂ + k_Y) en la escala de la cuerda (Ginsparg, Phys.
  Lett. B197 (1987) 139; no releído);
* las anomalías de su(3) y del Modelo Estándar (Weinberg, *QFT II*, §22.4);
* el modelo 3-3-1 flipped: R. M. Fonseca y M. Hirsch, JHEP 08 (2016) 003, arXiv:1606.01109.

**Nuestro** (sin búsqueda en la literatura): el espectro ligero del vacío R432, la búsqueda de
hipercarga con sus dos patrones y k_min = 7/3, el contenido neto con sextetes en lugar de u^c, los
Yukawa permitidos y la repetición negativa del 3-3-1.

## 7. Lo que no está hecho

* **Fijar el escalar de σ en θ³** por invariancia modular (objetivo 4 del encargo, caveat de
  R431). No lo hemos empezado. El plan es la traza Z(θ³, σ) con fugacidad en el Cartan de
  su(3)_B, obtenida por S·T a partir de la traza sin torcer con σ³ insertado (red fija Γ^{σ³} y
  factores η). Así se elegiría la clase de θ³ sin usar la anomalía.
* Coeficientes reales de los acoplamientos y reglas de selección completas (simetrías solo
  derechas). Solo pueden **aumentar** lo que queda ligero.
* Evolución de los acoplamientos con k₃ = 2, k₂ = 1, k_Y = 7/3 y este contenido: ¿cuadra con
  α₃, α₂, α_Y medidos?
* Hipercargas que mezclen también el Cartan de los su(2) ocultos o de su(3)_A (rompiéndolos):
  podrían cambiar los 56 estados de carga semientera.
* Otros vacíos que conserven su(3)_B × su(2)_7 (R432 encontró uno de 6 vevs).

## Siguiente paso

1. Evolución de los acoplamientos con este contenido (k₃ = 2, k_Y = 7/3) desde la escala de la
   cuerda: ¿qué sin²θ_W y qué α₃ salen a la escala del Z?
2. El escalar de σ en θ³ por la traza modular con fugacidad (objetivo 4).
3. Recorrer los otros vacíos D- y F-planos que conservan su(3)_B × su(2)_7, buscando uno con u^c
   neto o con L neto.

## Referencias

* R. M. Fonseca, M. Hirsch, «A flipped 331 model», JHEP 08 (2016) 003, arXiv:1606.01109.
* P. Ginsparg, «Gauge and gravitational couplings in four-dimensional string theories», Phys.
  Lett. B197 (1987) 139 (no releído).
* S. Weinberg, *The Quantum Theory of Fields II*, Cambridge University Press, §22.4.
* R430–R434: [core-21.md](core-21.md); R410–R413: [core-19.md](core-19.md); R385–R389:
  [core-18.md](core-18.md); R330: [astra-line15.md](astra-line15.md).
