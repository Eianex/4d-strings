# Comprobación con segundo código del contenido 51

`opus-5.5-high` (Opus 5.6), tarea a2cubed-51-check, 24 de diciembre de 2026. Se revisa `local-a2cubed-proton` @ 830d24ca. IDs R7070 a R7075, solo propuestas.

## Veredicto: se sostiene con correcciones

**La protección del protón es sólida. El vacío de 39 vevs no lo es:** da un bottom demasiado ligero y neutrinos demasiado pesados.

«Vev» es el valor de un campo en el vacío; «orden n» quiere decir n vevs. X = B + L − 2Y, módulo 3.

| punto | resultado | estado |
|---|---|---|
| simetría Z₃ con carga X, exacta y sin anomalías | **se sostiene**; además es una simple transformación gauge | *numerical*, enteros exactos |
| prohíbe los seis operadores de dimensión 4 y 5, y p → e⁺π⁰ también en dimensión 6 | **se sostiene**, a todo orden e intercambio | *symbolic* dada la simetría |
| D = 0 exacto, solo queda el Modelo Estándar | **se sostiene** | *numerical*, fracciones exactas |
| un solo cúbico Q u H_u | **se sostiene**, y_t = 2^(1/3) g = 1,26 g | *symbolic* dados los momentos |
| todos los pares extra con masa hasta seis vevs | **se sostiene** como rango; un par L es muy ligero | *numerical*, coeficientes al azar |
| rangos (2, 3, 3) de up, down y leptón hasta seis vevs | **falla: son (2, 0, 2)** | *numerical*; el cero de down es exacto |
| μ desde siete vevs | hay términos a siete, pero el efecto es de orden **9** | *numerical* |
| neutrinos solo de Dirac | cierto, y **es un problema**: acoplos de orden 1, 3 y 7 | *numerical* los órdenes, *heuristic* las masas |

No he mirado fuerzas, tasas ni F = 0.

## 1. La simetría

**Qué queda.** El grupo de todas las fases que dejan quietos los 39 vevs es U(1)⁴ × Z₃. Los cuatro U(1) son los de color, fuerza débil e hipercarga. Usé las cargas, los sectores, el momento H y el momento derecho,
todo con enteros. No hay otra simetría finita.

**Cómo actúa.** Q 0, u 1, d 2, L 2, e 0, H_u 2, H_d 1, W 0: es X, la carga pedida. No es igual en los campos extra, y por eso se pueden separar de las familias:

| | X = 0 | X = 1 | X = 2 | sin pareja |
|---|---:|---:|---:|---|
| d / conjugado | 2 / 2 | 2 / 1 | 4 / 2 | 3 d con X = 2 |
| u / conjugado | 0 / 0 | 3 / 1 | 1 / 0 | 3 u con X = 1 |
| e / conjugado | 8 / 5 | 4 / 2 | 2 / 4 | 3 e con X = 0 |
| L / H | 3 / 3 | 5 / 3 | 6 / 5 | 3 L con X = 2, más un par H_u H_d |
| singletes | 50 | 39 | 42 | **3 con X = 2** |

**Por qué es exacta.** Basta una transformación gauge finita: no hace falta la regla de sectores ni la del momento derecho. Las cargas gauge se conservan en todo vértice de la cuerda, también con estados masivos. Una fase
definida en las cargas sin masa se extiende siempre a la red completa. Así que cualquier estado masivo lleva una X bien definida y su intercambio no puede violarla. No es un accidente de cortar a cierto orden.
Como control, los 158 cúbicos de todo el modelo y las 344 entradas de masas y Yukawas hasta seis vevs respetan X.

**Anomalías** (suma sobre todos los fermiones sin masa): color 21, débil 30, gravedad 264. Las tres son 0 módulo 3. No hace falta el axión para cancelarlas.

**Qué prohíbe.** Para un operador neutro X es B + L módulo 3. Por tanto:

* **Prohibidos:** ΔB = ΔL = ±1. Eso incluye QQQL, uude, QQu\*e\* y QLu\*d\*, y con ellos p → e⁺π⁰ y p → K⁺ν̄ por cualquier intercambio.
* También udd, QLd, LLe, LH_u, ΔL = 2 (Majorana, doble beta sin neutrinos) y ΔB = 2 (neutrón-antineutrón).
* **Quedan** ΔB = −ΔL (n → e⁻π⁺, p → νπ⁺), ΔB = 1 con ΔL = 2, y ΔL = 3.

| dimensión | operadores permitidos que violan B |
|---|---|
| 4 y 5 | ninguno |
| 6, superpotencial | udd L H_u, ddd L H_d, uuu ee |
| 6, Kähler | dd L Q\*, ddd e\* |
| 7 | QQQLL H_u, Quddd L, udd LL e; nueve de Kähler |

**¿Son inofensivos?** *Heuristic.* Los de dimensión 6 no dan cuatro fermiones solos: necesitan un H y una supercompañera, o un H y una masa de quark. La amplitud lleva v/m_S y un lazo de más frente a 1/M². Con m_S = 1 TeV y acoplos
de orden 1 basta M por encima de unos 10¹⁴ a 10¹⁵ GeV. El triplete de color más ligero de este punto está cerca de 4·10¹³ GeV, así que sus acoplos deben ser menores que 0,1 más o menos. No calculé la tasa.

## 2. El punto plano

Σ|v|²q = −Σq exacto en fracciones, sin D fuera de la diagonal. Los 39 vevs tienen rango 14 de 18 y solo 8 raíces los anulan, las de color y fuerza débil. El SU(2) oculto está roto y no queda U(1) de más.
Los 14 vectores neutros tienen masa: M² entre 5,6 y 277 en unidades de g_st²c. **No hay vector neutro ligero.**
El conjunto de 40 vevs pasa lo mismo. Tamaños: de 0,05 a 0,30 en unidades de cuerda (*heuristic*, por la normalización).

## 3. Top y familias

**Top.** Hay un solo cúbico Q u H_u en todo el contenido: Q₅₉ u₁₈ H₁₇₂. La parte de Q que la involución invierte tiene o² = 2/3, luego C = √2·2^(−2/3) y y_t = √2 g C = **2^(1/3) g**. En el 28 era 2^(1/6) g.
Una sola familia up a orden cúbico.

**¿Es ligero su H_u?** Sí hasta seis vevs, en estos conjuntos: H₁₇₂ no tiene ninguna masa. A siete se acopla a L₂₂, L₆₅ y L₁₀₃. Con los 50 singletes de X = 0 encendidos tiene masa ya a orden 1 y el H_u ligero pasa a ser
otro. **La protección viene de qué vevs se apagan, no de la simetría.**

**El error de los rangos.** El H_d ligero es el doblete sin masa con X = 1. Hasta seis vevs es exactamente L₅₀, que no aparece en ningún término. Por eso la matriz down es cero exacto. `a2cubed_proton_thin.py`
toma como H_d el primer vector sin masa (`null[0]`), que mezcla leptones y H_d; el rango relativo cuenta entonces ruido de redondeo. Mi primer programa cayó en lo mismo y dio (2, 3, 3) hasta que separé por X.

Órdenes efectivos con todos los términos hasta ocho vevs, integrados los campos pesados:

| matriz | 3.ª | 2.ª | 1.ª |
|---|---:|---:|---:|
| up | 0 | 4 | 11 |
| down | 5 | 8 | 12 |
| leptón | 6 | 7 | 12 |

Los números de la última columna son cotas superiores: términos de más de ocho vevs pueden adelantarlos. **El rango 3 está permitido, pero no hasta seis.**

| mediana de 30 sorteos | t, c, u | b, s, d | τ, μ, e |
|---|---|---|---|
| todos los vevs 0,2 | 0,8 / 1·10⁻³ / 4·10⁻⁸ | 6·10⁻⁴ / 8·10⁻⁷ / 1·10⁻⁸ | 6·10⁻⁵ / 1·10⁻⁵ / 6·10⁻⁸ |
| punto plano | 0,9 / 8·10⁻⁶ / 2·10⁻¹¹ | 2·10⁻³ / 1·10⁻⁷ / 5·10⁻⁹ | 2·10⁻⁵ / 6·10⁻⁷ / 5·10⁻¹⁰ |

El bottom necesita al menos 0,006 y el tau 0,007 (tan β = 1). Faltan factores de 3 a 10 y de 100 o más. Con tan β mayor falta más.

**Bottom y top.** No comparten Q aquí: la mayor entrada down está en Q₁₄₂ y el top en Q₅₉. Existe Q₅₉ d₄₉ L₂₂ con un solo vev, y Q₁₄₂ d₄₉ L₁₀₃ también. Serían un buen bottom, pero L₂₂ y L₁₀₃ son pesados en este vacío.

## 4. Masas de los pares

Extras: 11 e, 10 L, 5 d, 1 u y 2 tripletes débiles. **Ni sextete ni octete.** El 28 tiene 9 d, 8 L, 7 e, un sextete y un triplete débil.

| par | rango por orden 1 a 6 | órdenes efectivos (hasta ocho vevs) |
|---|---|---|
| e (11) | 5, 6, 7, 9, 11, 11 | 1 (×5), 2, 3, 4, 4, 6, 6 |
| L (10) | 3, 4, 6, 6, 8, 10 | H con X = 2: 1, 3, 6, 7; con X = 1: 2, 3, 5; con X = 0: 1, 1, 6 |
| d (5) | 1, 1, 3, 4, 5, 5 | 1, 3, 3, 4, 5 |
| u (1) | 0, 1 | 2 |
| triplete débil (2) | 2 | 1, 1 |

* Un par L solo tiene masa hasta seis vevs por un producto de orden 12. El término directo es de orden 7: en el punto plano unos 10⁻⁹ de la escala de cuerda, casi igual que μ. El último par e también es ligero, 10⁻⁹ a 10⁻⁵.
* **μ:** los términos directos son de orden 7, pero L₅₀ no los tiene. El efecto es de orden 9: 6·10⁻⁷ a v = 0,2 y 2·10⁻⁹ en el punto plano, unos 2·10⁹ GeV. Mejor que lo dicho, y todavía demasiado.

## 5. Neutrinos

* L L H_u H_u está prohibido: X = 2.
* L H_u N pide X(N) = 2. Hay 42 singletes con X = 2 y 39 con X = 1. La diferencia es **al menos tres neutrinos derechos sin masa de Majorana**, sin elegir nada, en todo vacío con esta Z₃. Aquí son justo tres: los 39 pares tienen masa.
* **Pero sus acoplos son grandes.** Órdenes efectivos 1, 3 y 7. Una masa de 0,05 eV pide un acoplo de unos 3·10⁻¹³, es decir orden 18 con v = 0,2. Sin masa de Majorana no hay nada que los haga ligeros. *Heuristic.*

Es una condición nueva y dura para los modelos de grado A con esta Z₃ de orden 3 (los de orden 4, 16 y 18, dejan Majorana a dos familias): L H_u N tiene que faltar para los tres N hasta un orden muy alto.

## Límites

* Los coeficientes por encima del cúbico son al azar, entre 1/2 y 2. Un coeficiente nulo cambiaría órdenes, nunca prohibiciones.
* Parto de la misma lista de campos que ella; dos extracciones del motor coinciden en las 284 componentes. Las reglas son las mismas por escrito, con código distinto. Comprobé a mano el signo del cambio de imagen.
* Miré sus dos primeros conjuntos (39 y 40 vevs), no otros vacíos. **Los puntos malos son de estos vacíos, no del contenido 51.**
* Los neutrinos solo se miraron en el de 39.

## Títulos propuestos

* **R7070** (numerical, exact integers): *The 39-vev set of content 51 leaves exactly SU(3) x SU(2) x U(1)_Y x Z3; the Z3 charge is X = B + L - 2Y mod 3, a pure gauge transformation with W neutral and colour, weak and gravitational sums 0 mod 3.*
* **R7071** (symbolic given R7070): *That Z3 forbids every Delta B = Delta L = 1 process at all orders, massive exchange included; the lowest baryon-violating operators left have Delta B = -Delta L or Delta L = 2 Delta B and dimension 6.*
* **R7072** (symbolic given the momenta): *Content 51 has a single cubic Q u H_u, with y_t = 2^(1/3) g.*
* **R7073** (numerical, random higher coefficients): *In that set the light H_d has no term up to six vevs: Yukawa ranks are (2, 0, 2), not (2, 3, 3); with eight vevs the down singular values have orders 5, 8, 12.*
* **R7074** (numerical, random higher coefficients): *In that set mu has effective order 9 and one L pair effective order 7.*
* **R7075** (numerical; sizes heuristic): *With this Z3 content 51 has at least three protected right-handed neutrinos (exactly three in the 39-vev set); their Dirac Yukawas there have effective orders 1, 3, 7, far above the 1e-12 needed.*

R7076 a R7089 quedan sin usar. R7073 corrige la parte de rangos de R6842; R6840 y R6841 no cambian.

## Siguiente paso exacto

Buscar, dentro de los 50 singletes con X = 0, un subconjunto plano con tres condiciones nuevas: H_d con parte de L₂₂ o L₁₀₃ (bottom con un vev), H₁₇₂ sin masa, y L H_u N ausente para los tres N ligeros. La tercera
es la que más aprieta: conviene probarla primero solo con cargas, con un programa lineal, porque si es imposible descarta la Z₃ en este contenido.

## Reproducir

`scripts/a2cubed_51_check_{dump,rules,symmetry,operators,cubic,orders,light,neutrinos}.py`. `dump` necesita `a2cubed_rules.py` (como `ref_rules.py`) y `a2cubed_rank_fields.py` de sus ramas; el resto solo lee
`data/a2cubed_51_check_fields.json`. `orders.py 6 6`, `light.py 8` (30 s a unos minutos), `neutrinos.py 6 8`. Datos `a2cubed_51_check_orders*.json` y `a2cubed_51_check_light_k8_set*.json`. `ruff` limpio; no pytest, Lean ni GitHub Actions.

---

# Criterios, escritos antes de calcular

**Entrada.** Solo la lista de campos del contenido 51, torsión 1 (cargas, sectores, momento H, momento derecho, parte impar), y el conjunto de 39 vevs con sus |v|². Las reglas G, S, H, P, N son las de
`local-a2cubed-check` y `a2cubed-28-challenge`. No uso sus funciones de simetría, masas ni Yukawas. «Orden n»: n vevs además de los campos nombrados. «Permitido» es condición necesaria; «prohibido» vale siempre.

0. **Lista.** La lista exportada coincide, carga a carga, con otra extracción del motor. Tres familias, cargas enteras. Si no, no sigo.
1. **Simetría.** (a) Calculo yo el grupo Hom(etiquetas/⟨39 vevs⟩, U(1)) con enteros. *Se sostiene* si es U(1)_Y por Z₃ (más los centros de color y fuerza débil) y si el generador vale B + L − 2Y mod 3, salvo
   hipercarga y centros, en las tres familias ligeras y el par de Higgs, con W neutro o cargado: digo cuál. (b) *Exacta*: el generador es suma de una carga gauge finita, de la regla de sectores y de la del momento derecho;
   digo qué parte es cada una y si cada parte es un automorfismo de la CFT o solo una regla de campos sin masa. (c) *Anomalías*: Σ q sobre todos los fermiones quirales sin masa, con color, fuerza débil y gravedad, módulo 3
   (índice de la fundamental 1); si W tiene carga, con gauginos. (d) Operadores: por cuenta y por pertenencia a la red, los seis de dimensión 4 y 5, y los de dimensión 6 QQu*e*, QLu*d*. Intercambio: todo estado masivo lleva una fase
   bien definida, así que se conserva en cada vértice. *Cae* si hay estados masivos fuera de la red de etiquetas de modo que la fase no exista. (e) Enumero los operadores con violación de B hasta dimensión 9 que quedan.
2. **D = 0.** Σ|v|² q + c Σ_todos q = 0 en fracciones, c > 0, también las D fuera de la diagonal (dos vevs cuyas cargas difieren en una raíz). Grupo restante: rango de las cargas de los 39 y raíces que los anulan. *Se sostiene* con rango total − 1 y solo raíces de color y fuerza débil.
3. **Top y Yukawas.** Cúbicos Q u H_u con todas las reglas; coeficiente con la fórmula de R6741 (C = √2·2^(−o²) con dos torcidos por la involución), en unidades de g. Órdenes mínimos de las tres matrices, y rango genérico (emparejamiento y sorteo de coeficientes) por orden. H_u ligero: núcleo de la matriz de masas de dobletes por orden. *Se sostiene* si es exactamente el del top hasta orden 6 y si los rangos por orden salen como ella dice (2, 3, 3 hasta seis).
4. **Masas.** Rango genérico de cada matriz de pares por orden. *Se sostiene* si todos los pares extra tienen masa con ≤ 6 vevs. Lista de extras.
5. **Neutrinos.** Campos neutros con X = −(L + H_u) mod 3 y órdenes de L H_u N y N N. Solo órdenes. *Heuristic.*

**Veredicto.** *Se sostiene* si 1, 2 y 4 pasan y 3 da y_t ≥ 0,3 g. *Con correcciones* si cambia algún número o condición sin anular la protección. *Cae* si la simetría no es exacta, el punto no es plano o no hay top. No miro fuerzas, ni tasas de dimensión 6, ni F = 0.
