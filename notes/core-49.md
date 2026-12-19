# R840–R846 · Las 160 variantes de tres familias de SU(5) de nivel 2: un solo modelo, y unificación sin supersimetría

Registros R840–R846 (tarea #130). Autor `opus-5.5-high`, 17 de diciembre de 2026. Continúa
[core-47.md](core-47.md) (R820–R826). Código:
[`src/strings4d/core_fortynine.py`](../src/strings4d/core_fortynine.py); informes de las 160
variantes: [`scripts/core49_rank.py`](../scripts/core49_rank.py); barridos de acoplamientos:
[`scripts/core49_unify.py`](../scripts/core49_unify.py); datos:
`tests/data/core49_{variants,reports,unification}.json`; pruebas rápidas (≈ 8 s):
[`tests/test_core_fortynine.py`](../tests/test_core_fortynine.py).

## Respuesta corta

1. **Las 160 variantes son un solo modelo** (R840, *comprobado por código*). Las 160 tienen la
   misma huella del espectro sin masa: los mismos multipletes, sector a sector, con los mismos
   osciladores, la misma parte abeliana y la misma carga anómala. Además caen en una única clase
   de equivalencia de la red, que admite:
   * permutar coordenadas y cambiarles el signo;
   * desplazamientos por el espinor;
   * cambiar el origen, V → V + n₅W₅ + n₆W₆;
   * cambiar la base de (W₅, W₆).

   Las 8 variantes con −3 familias son la copia conjugada (CP). **La clasificación es, por tanto,
   un empate a 160**: P47 es un representante fiel, y los «tres mejores» son P47 y dos
   reetiquetados suyos (§3).
2. **Los criterios (a)–(e) los pasa todo el modelo** (R841, *comprobado por código*):
   * (a) sin exóticos quirales, sin sextetes y sin pares 15 + 1̄5;
   * (b) 0 cargas fraccionarias libres;
   * (c) un 24 físico y una dirección hacia el Modelo Estándar compatible con el término FI;
   * (d) Yukawas del top y del down permitidos;
   * (e) contenido vectorial: 20 (5 + 5̄) + 3 (10 + 1̄0) + un 24.
3. **Masas cúbicas** (R842, *comprobado por código*, reglas de selección):
   * 11 de los 20 pares 5 + 5̄ ganan masa a orden cúbico con el vev bifundamental;
   * los 3 pares 10 + 1̄0 y el 24 físico no tienen masa cúbica.
4. **Unificación con supersimetría de tipo 2:** funciona, con desviación < 1 % (R843, R845).
5. **Unificación sin supersimetría** (R844, R845; *comprobado por código* con las masas como
   parámetros libres, *argumento físico* para las masas del vacío). Las ligaduras usadas son una
   variante de SU(5) de tipo P47 y la desintegración del protón:
   * **Sí se puede, numéricamente**, con fragmentos del propio modelo. Un solo doblete de quarks
     vectorial Q = (3, 2, 1/6) + c.c. a 1 TeV deja α_s y sin²θ_W a menos de un 3,4 %.
   * **Siempre hace falta romper los multipletes.** Con multipletes enteros cuyas piezas
     difieran como mucho en un factor 10 no hay ajuste al 5 %. El 5 % llega con un factor
     ≈ 30 y el 3 % con un factor 100, y en todos los casos con Q más ligero que U y E.
   * **Con las masas que da el vacío** (los vevs bifundamentales v₃ ≠ v₂ y los operadores de
     orden más bajo), el mejor punto sin supersimetría falla por un **17 %**.

**Veredicto llano:** la unificación sin supersimetría **no es natural** en esta familia. Solo es
posible si un doblete de quarks vectorial queda unas 100 veces más ligero que sus compañeros U y E,
y eso pide una cancelación ajustada.

## 1. Qué se ha hecho

**Partida.** El barrido de core-47 (etapa `w2sw2`; se rehace con `scripts/core47_scan.py`) tiene
160 modelos de 1735 con ±3 familias netas de SU(5)₂ y ningún 15:

* 152 con +3 y 8 con −3;
* 14 desplazamientos V distintos.

La lista está en `tests/data/core49_variants.json`. Para cada variante, `variant_report` calcula:

* la **huella** (`fingerprint`, R840);
* el **índice quiral** bajo SU(3) × SU(2) × U(1)_Y (`core_fortyseven.sm_index`): exóticos y
  sextetes;
* la **auditoría de cargas** de R641 (`charge_audit`);
* el **24 y el término FI**, en el vacío SU(5)₂ y en el del Modelo Estándar
  (`fi_cancellation`, con `sm_only`);
* los **Yukawas en la orientación de las familias** (`yukawa_oriented`): top 1̄0 1̄0 5̄ y down
  1̄0 5 5 para +3, o 10 10 5 y 10 5̄ 5̄ para −3;
* el **contenido vectorial** y los **acoplamientos cúbicos de masa** (`pair_masses`).

Con 2 procesos, las 160 variantes tardan unos 15 minutos (`scripts/core49_rank.py`).

**Una corrección menor a core-47.** La comprobación «mirror» de `core_fortyseven.top_yukawa` usa
10 · 10 · 5̄, que no es invariante bajo SU(5) (10 ⊗ 10 ⊃ 5̄, así que el invariante es 10 · 10 · 5).
Por eso salía vacía en todos los modelos. Aquí se usa la orientación correcta.

## 2. Las 160 son un modelo (R840)

**La huella.** Se agrupan los estados en multipletes de SU(5)_a × SU(5)_b × SU(3)_oculto. Para
cada multiplete se anotan:

* el sector, los movimientos derechos q y los osciladores;
* las dimensiones de los irreps, con el par de SU(5) sin orden;
* |parte abeliana|² y su producto con la dirección anómala T.

Las 160 huellas son idénticas. La de las variantes con −3 coincide porque se ignora la
conjugación.

**La clase de red** (condición necesaria, aritmética en unidades de 1/12). Se toman las columnas
(V_i, W₅,i, W₆,i) mod 1 y se identifican bajo:

* permutaciones;
* cambio de signo de cada coordenada;
* desplazamientos por el espinor (½)¹⁶;
* cambio de origen, V → V + n₅W₅ + n₆W₆;
* el grupo GL(2, ℤ₂) sobre las dos líneas.

Con todo esto queda **una sola clase**. Sin el cambio de origen y sin los espinores salen 16 clases;
sin el cambio de origen, 3.

**Todos los datos de la clasificación coinciden:**

* conteos de SU(5)₂;
* auditoría: 234 de 416 pesos fraccionarios, 0 libres;
* patrones de Yukawa;
* rangos de masa y FI.

**Lo que no se ha hecho:** construir el automorfismo explícito para cada par.

## 3. Los «tres mejores» y el espectro (R841)

Como hay empate, se dan tres representantes con desplazamientos distintos y familias +3:

| # | V | W₅ | W₆ |
|---|---|---|---|
| P47 (índice 35) | (1/6)(−1, 1⁸, 2⁵, 3, 0) | (1/4)(−1, 1⁴, −1, 3³, −1⁶, 3) | (1/2)(0⁶, 1³, 0⁵, −1, 2) |
| índice 8 | (1/6)(−1, 1⁴, 2⁹, 3, 0) | (1/4)(−1, 1⁴, −1⁵, 1⁴, −1, −1) | (1/2)(0¹¹, 1³, 2, 1) |
| índice 51 | (1/6)(1⁵, −2, 2⁸, 3, 0) | (1/4)(1⁶, −1⁴, 1⁴, −1, −1) | (1/2)(0¹¹, 1³, 2, 1) |

**El espectro común:**

* grupo SU(5) × SU(5) × SU(3) × U(1)⁶;
* bajo la diagonal SU(5)₂: 3 × (1̄0 + 5) netos;
* además: 3 pares 10 + 1̄0, 20 pares 5 + 5̄, dos 24 y 63 singletes;
* 3 + 3 tripletes y antitripletes del SU(3) oculto, que son singletes de SU(5)₂.

| criterio | resultado (los 160) |
|---|---|
| (a) exóticos quirales / sextetes | ninguno; índice del Modelo Estándar exactamente 3 × (Q, u^c, e^c, d^c, L) en lectura conjugada; 0 pares 15 + 1̄5, así que no hay ningún sextete |
| (b) cargas fraccionarias libres | 0 (234 fraccionarias, todas con color; 0 violaciones de trialidad); k_Y = 10/3 |
| (c) 24 y dirección de ruptura | 2 × 24, uno comido por SU(5)² → SU(5)₂ y uno físico; el FI se cancela a nivel de Cartan en el vacío SU(5)₂ (con un singlete de θ³) y en el del Modelo Estándar |
| (d) Yukawas (reglas de selección) | top: θθθ⁴ (405) y θ³θ³U2 (15); down: θθ²θ³ (360) |
| (e) contenido vectorial | 20 (5 + 5̄) + 3 (10 + 1̄0) + 24 (dimensión 284) |

**La dirección SU(5)₂ → Modelo Estándar** (*argumento físico*). Los vevs del par bifundamental
Φ = diag(v₃, v₃, v₃, v₂, v₂), junto con Φ̄ de mismos módulos, son D-planos para cualquier v₃, v₂.

* Con v₃ = v₂ queda SU(5)₂.
* Con v₃ ≠ v₂ queda el Modelo Estándar, con Y dentro de la diagonal.
* Los bosones X/Y de SU(5)₂ pesan g|v₃ − v₂|, porque el autovalor de masa del par (A_a, A_b)
  es (v_i ∓ v_j)².
* El 24 físico es justo este módulo relativo.

## 4. Masas cúbicas de los estados vectoriales (R842)

**Método.** Para cada par de multipletes (5, 5̄), (10, 1̄0) y ((5, 5̄), (5̄, 5)) se busca un cúbico
R · R̄ · φ, comprobando componente a componente (un peso de SU(5)₂ con el conjugado). Se aplican
las reglas de selección:

* gauge (el peso de 16 componentes suma 0);
* Z6;
* momento H exacto;
* grupo espacial (etiquetas y suma de γ).

El campo φ es o un peso del vev bifundamental (±x_i) o un singlete de SU(5)_a × SU(5)_b ×
SU(3)_oculto. El rango es el emparejamiento máximo.

**Resultados:**

* (5, 5̄): **rango 11**, todo a través de 5_a 5̄_b Φ (masa ~ v). Los singletes no añaden nada.
  Quedan sin masa cúbica 9 pares vectoriales, además de los 5 de las familias.
* (10, 1̄0): **rango 0**. Los 10 vectoriales están todos en θ³ (2 × 10_a y 1 × 10_b frente a
  1 × 1̄0_a y 2 × 1̄0_b). Su masa aparece, como pronto, a orden cuártico:
  * 10_a 1̄0_b ΦΦ, que da m_Q : m_U : m_E = v₃v₂ : v₃² : v₂²;
  * o 10_a 1̄0_a (S + ΦΦ†), que da m_Q = (m_U + m_E)/2.
* El 24 físico no tiene masa cúbica: es un módulo plano.

## 5. Unificación de acoplamientos

**Convenciones** (las de `gauge_running`):

* un lazo;
* datos en M_Z: α_em⁻¹ = 127,951, sin²θ_W = 0,23121, α_s = 0,118;
* k = 2 y k_Y = 10/3, así que la condición de contorno es la de SU(5) en la escala donde se
  rompe SU(5)₂.

**La métrica.** Con α_em exacta y un único parámetro libre, la escala, se mide
dev = máx(|δ sin²θ_W| / sin²θ_W, |δα_s| / α_s).

**La cota del protón** (*argumento físico*, orden de magnitud; p → e⁺π⁰ de Super-K, revisión
arXiv:hep-ph/0601023): M_X ≥ 4 · 10¹⁵ · √(40 α_X) GeV.

### 5.1 Referencias (R843)

| escenario | M_X (GeV) | sin²θ_W | α_s | dev |
|---|---|---|---|---|
| Modelo Estándar solo | 4 · 10¹⁴ | 0,211 | 0,108 | 8,8 % (y M_X por debajo de la cota del protón) |
| Modelo Estándar, con sin²θ_W exacto | 1,0 · 10¹³ | — | 0,071 | — |
| supersimetría a 1 TeV | 1,6 · 10¹⁶ | 0,229 | 0,118 | 0,9 % |
| supersimetría a 1 TeV, con sin²θ_W exacto | 1,0 · 10¹⁶ | — | 0,110 | — |

### 5.2 Fragmentos del propio modelo como parámetros libres (R844)

**Qué se permite** por debajo de M_X, en una rejilla de 10³ a 10¹⁴ GeV por décadas:

* el Modelo Estándar con un doblete de Higgs;
* fermiones de Dirac de los fragmentos de 5 + 5̄ (D, L, hasta 20) y de 10 + 1̄0 (Q, U, E, hasta 3);
* el fermión de Weyl del 24 físico, separado en octete G, triplete T y X = (3, 2, −5/6) + c.c.;
* escalares: octete, triplete y dobletes extra.

**Resultados:**

* **Un solo fragmento:** solo sirve Q.
  * 1 × Q a 1 TeV da dev = 3,4 % (M_X = 4,7 · 10¹⁵ GeV, α_X⁻¹ = 37);
  * 1 × Q a 10 TeV, 3,9 %;
  * 2 × Q a 10⁹ GeV, 4,2 %.
* **Dos tipos:** 917 configuraciones al 5 % y 502 al 3 %; 900 de ellas llevan un Q ligero.
  Ejemplos casi exactos:
  * D a 10⁵ con 2 × Q a 10⁹ (dev 0,02 %, M_X = 2,5 · 10¹⁶);
  * Q a 1 TeV con D a 10⁸ (0,09 %);
  * Q a 1 TeV con el octete G a 10¹³ (0,1 %).

**Multipletes enteros** (`unit_scan`). Las piezas de cada multiplete de SU(5)₂ se separan como
mucho s décadas, y la masa base es libre: a un lazo, un multiplete completo desplaza igual los tres
α⁻¹. El mejor ajuste con cada s:

| s (décadas) | mejor dev | ajustes ≤ 5 % | ajustes ≤ 3 % |
|---|---|---|---|
| 0 | 10,6 % | 0 | 0 |
| 0,5 | 8,9 % | 0 | 0 |
| 1 | 6,4 % | 0 | 0 |
| 1,5 | 3,9 % | 6 | 0 |
| 2 | 1,9 % | 51 | 8 |
| 3 | 0,03 % | 856 | 304 |

El mejor patrón es siempre el mismo:

* los tres 10 + 1̄0 con **Q más ligero que U y E**: Q a 10⁸ GeV, U y E a 10¹⁰ con s = 2;
* el escalar octete del 24 **más pesado** que el triplete: 10⁸ frente a 10⁶;
* el resultado es M_X ≈ 6 · 10¹⁵ GeV, justo por encima de la cota del protón, con
  α_X⁻¹ ≈ 25,5.

### 5.3 Masas atadas al vacío (R845)

**El modelo de umbrales** (*argumento físico* en la elección de operadores). Las masas las fijan
los módulos v₃ y v₂ del par bifundamental:

* vectores pesados: octete a 2gv₃, triplete a 2gv₂, X′ a g(v₃ + v₂) y X/Y a g|v₃ − v₂|; cada uno
  contribuye −(7/2) T(R) con su Goldstone;
* los escalares físicos de Φ y Φ̄ a la escala de su vector;
* los fermiones vectoriales con los operadores de orden más bajo:
  * 5_a 5̄_b ~ (v₃, v₂) para los 11 pares cúbicos;
  * 5_a 5̄_a ~ v²/M_s;
  * 10_a 1̄0_b ~ (v₃v₂, v₃², v₂²)/M_s;
  * el 24 fermiónico ~ v²/M_s.
* Los coeficientes son O(1) y g = 0,7.

**El barrido:**

* log₁₀ v₃ ∈ [14; 17,6] y log₁₀(v₃/v₂) ∈ [−3; 3];
* todos los números de pares;
* puntos físicos: X/Y por encima de la cota del protón y todo por debajo de M_s = 5 · 10¹⁷.

| escenario | mejor dev | detalle |
|---|---|---|
| **sin supersimetría**, masas atadas | **17,1 %** | sin²θ_W = 0,192, α_s = 0,137; v₃ ≈ 1,3 · 10¹⁵, v₂ ≈ 7 · 10¹⁵ |
| sin supersimetría, solo vectores del grupo producto | 17,3 % | con la cota del protón |
| ídem, sin cota del protón | 1,4 % | X/Y a 3 · 10¹³ GeV: protón inaceptable |
| **con supersimetría**, masas atadas | **0,13 %** | v₃ ≈ 4 · 10¹⁶, v₂ ≈ 2 · 10¹⁶, X/Y a 1,2 · 10¹⁶, con los 3 pares 10 + 1̄0 |
| con supersimetría, solo vectores | 0,76 % | X/Y a 9 · 10¹⁵ |

**Por qué fallan las masas atadas sin supersimetría:**

* con 10_a 1̄0_b ΦΦ, Q es la media geométrica de U y E, así que nunca es el más ligero;
* con 10_a 1̄0_a (S + ΦΦ†), Q es la media aritmética, y solo con una cancelación ajustada
  (m_U ≈ −m_E) queda Q unas 100 veces más ligero;
* los vectores pesados del grupo producto empujan en la dirección buena, pero solo si X/Y queda
  muy por debajo de la cota del protón.

## 6. Veredicto (R846)

**La clasificación:** las 160 variantes de tres familias son un único modelo, P47, y lo pasa
todo:

* sin exóticos quirales ni sextetes;
* 0 cargas fraccionarias libres;
* un 24 físico con dirección compatible con el término FI;
* Yukawas del top y del down permitidos por las reglas de selección;
* 20 (5 + 5̄) + 3 (10 + 1̄0) + 24 vectoriales; 11 pares 5 + 5̄ con masa cúbica, y los 10 y el 24
  sin ella.

**Los acoplamientos:**

* **con supersimetría de tipo 2** el modelo unifica al nivel del 1 % o mejor;
* **sin ella** solo unifica si un doblete de quarks vectorial (de los 10 + 1̄0, que no tienen masa
  cúbica) queda unas 100 veces más ligero que sus compañeros U y E. Por ejemplo, Q a
  10⁸–10⁹ GeV, o un solo Q a 1 TeV al 3,4 %. Eso es una separación de tipo doblete-triplete en el
  10 que los operadores de orden más bajo no dan sin ajuste fino.

**Respuesta llana:** la unificación sin supersimetría **no es natural en esta familia**; es
posible numéricamente, con un Q ligero ajustado.

**Lo interesante para el experimento** (*idea por comprobar*): si se toma esa vía, predice un quark
vectorial doblete ligero, quizá al alcance del LHC.

**Confianza:**

* **alta** en la equivalencia de las 160 y en los criterios (a)–(e): código exacto y dos
  invariantes independientes;
* **media** en las masas cúbicas: reglas de selección sin coeficientes;
* **media** en los ajustes con masas libres: un lazo y sin umbrales de cuerda; los dos lazos
  mueven α_s un 5–10 %;
* **baja-media** en el veredicto sin supersimetría: depende de qué operadores de masa cuártica
  permitan de verdad las reglas de la cuerda, cosa no comprobada más allá del orden cúbico.

## 7. Siguiente paso

1. **Masas cuárticas de los tres 10 + 1̄0 de P47** con las reglas de cuerda: si existe
   10_a 1̄0_a S, si existe 10_a 1̄0_a ΦΦ† y de qué orden es cada uno. Es lo que decide si un Q ligero
   puede salir sin ajuste. Se solapa con core-48 (el vacío de P47), así que conviene coordinarlo
   con ese hilo.
2. **Dos lazos** y umbrales de cuerda con los mejores patrones: Q a 1 TeV, y D a 10⁵ con 2Q a 10⁹.
3. **Más modelos:** la etapa `w3w2b` de core-47 (líneas de orden 3 con dos de orden 2) está sin
   terminar. Es el único sitio donde pueden aparecer variantes de tres familias que no sean P47.

## Referencias

* G. Aldazabal, A. Font, L. E. Ibáñez, A. M. Uranga, hep-th/9508033 (punto AFIU, core-46/47).
* P. Nath, P. Fileviez Pérez, *Proton stability in grand unified theories, in strings and in
  branes*, arXiv:hep-ph/0601023 (orden de magnitud de la cota del protón; no se ha releído en esta
  sesión).
