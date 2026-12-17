# R670–R675 · El Yukawa del top en el punto de tres familias con k_Y = 5/3, y un censo justo de Z6-I

Registros R670–R675. Autor `opus-5.5-high`, 17 de diciembre de 2026. Continúa
[core-34.md](core-34.md) (R664–R665, el criterio común) y [astra-line22.md](astra-line22.md)
(R680–R684, las cargas y los acoplamientos en el mismo punto). Usa la maquinaria de core-30 y de
core-32. Sólo usamos los primos 2 y 3.

Código: [`src/strings4d/core_thirtyfive.py`](../src/strings4d/core_thirtyfive.py); datos:
[`scripts/core35_tri_planes.py`](../scripts/core35_tri_planes.py) → `tests/data/core35_tri.json`
(~15 min), [`scripts/core35_yukawa.py`](../scripts/core35_yukawa.py) →
`tests/data/core35_yukawa.json` (~20 min) y
[`scripts/core35_z6i_census.py`](../scripts/core35_z6i_census.py) → `tests/data/core35_z6i.json`
(~3 h); pruebas: [`tests/test_core_thirtyfive.py`](../tests/test_core_thirtyfive.py) (11 rápidas, ~10 s).

Issues: #587 (R670–R672), #588 (R673), #595 (R674), #596 (R675); corrige R665 (#583).

## Respuesta corta

1. **R670 · Los planos sin torcer y los acoplamientos exactos (comprobado por código).** Rehicimos
   los datos del punto D4 + E7 + E8 guardando de qué plano sin torcer viene cada estado. Salen
   idénticos a los de core-30. Calculamos además el coeficiente exacto de los 528 cúbicos sin torcer
   permitidos por las cargas: **ninguno es cero**, y sólo toman cuatro valores, |y|/g ∈ {1/√3,
   √(2/3), 1, 2/√3}.
2. **R671 · El Yukawa del top es de orden uno: y_t = g exacto (comprobado por código).** De los 72
   tríos Q u^c H_u que core-34 encontró con gauge + ℤ6, la regla del momento H deja **36**. Todos
   son del sector sin torcer, U1 U2 U3, y valen **|y| = g** en la escala de cuerda. Los otros 36
   (U2 U2 U2, los acoplamientos **entre las tres familias quirales**) quedan **prohibidos** por el
   momento H.
3. **R672 · Las mezclas lo llevan a las familias ligeras (comprobado por código, reglas de
   selección).** Hay una cuarta copia de Q, u^c y e^c en el plano 1 con su pareja vectorial. Esa
   pareja se casa a grado 3 con las copias del plano 2 y sólo a grado 5 con la del plano 1, así que
   **la copia del plano 1 queda ligera** y el top sale del cúbico con y = g. A nivel cúbico la
   matriz de masas de tipo arriba tiene rango 2. La tercera entrada aparece en grado 6.
4. **R673 · Abajo y leptones (comprobado por código, reglas de selección).** También hay cúbicos sin
   torcer con y = g. Son las masas de abajo si los d^c y L ligeros vienen del sector sin torcer; si
   vienen de θ o θ⁴, empiezan en grado 5 o más. Cuáles quedan ligeros depende del vacío. Las tablas
   de masas H_u – L y d̄ – d^c son **idénticas**: con vevs genéricos no queda ningún par de Higgs
   ligero (el problema doblete-triplete).
5. **R674 · El censo de Z6-I completo (comprobado por código).** 8977 planos × 163 rectas, 4725
   sistemas de raíces, **95 clases**, 15 con color de nivel 1. **Dos clases nuevas con su(7)₁
   llegan a k_Y = 5/3** para tres Q y tres u^c. Pero ese 5/3 **no se alcanza** (en el mínimo los
   índices valen 0) y cerca de él hay singletes de color libres con carga fraccionaria. Si se exige
   carga entera a los singletes libres, el mejor Z6-I es **17/3 ≈ 5,7**.
6. **R675 · El veredicto (idea con apoyo de código).** El criterio (b) tal como estaba **ya no
   separa** los dos giros, y R665 queda superado. **Sí separa** si se añaden dos condiciones físicas:
   que el suelo se alcance y que no haya cargas fraccionarias libres. Entonces queda Z6-II con 5/3
   (las cinco familias completas) frente a Z6-I con 17/3 o más. Es una preferencia con hipótesis
   explícitas, no una selección ni una derivación de D = 4.

| Registro | Contenido | Confianza | Issue |
|---|---|---|---|
| R670 | Planos sin torcer del punto; 528 cúbicos U1 U2 U3, todos ≠ 0, \|y\|/g ∈ {1/√3, √(2/3), 1, 2/√3} | comprobado por código | #587 |
| R671 | Top: 36 de 72 tríos pasan el momento H, todos U1 U2 U3 con y = g; U2 U2 U2 prohibido | comprobado por código | #587 |
| R672 | Pares vectoriales: grado 3 con U2, grado 5 con U1 ⇒ Q1, u1, e1 ligeros; matriz cúbica de rango 2 | comprobado por código (reglas) + recuento tropical | #587 |
| R673 | Abajo/leptones cúbicos con y = g o de grado ≥ 5; tablas H_u–L y d̄–d^c idénticas | comprobado por código (reglas) | #588 |
| R674 | Censo Z6-I: 95 clases, 15 con color de nivel 1; Q + u^c: 5/3 no alcanzado; con cargas enteras 17/3 | comprobado por código | #595 |
| R675 | Veredicto: Z6-II 5/3 frente a Z6-I ≥ 17/3 (suelo alcanzado, sin cargas fraccionarias libres) | idea con apoyo de código | #596 |

## 1. Lo básico

**Qué es un Yukawa.** En el Modelo Estándar, las masas de los quarks y de los leptones salen de
acoplamientos de tres campos, los Yukawas: y · Q · u^c · H_u para los quarks de tipo arriba (el top
es el más pesado), y · Q · d^c · H_d para los de tipo abajo y y · L · e^c · H_d para los leptones
cargados. Cuando el Higgs toma su valor de vacío v ≈ 174 GeV, la masa es m = y · v. El top pesa
173 GeV, así que su Yukawa vale **y_t ≈ 1**: tiene que salir de un acoplamiento «de orden uno», no
suprimido.

**De dónde salen en la cuerda.** En el orbifold ℤ6-II, la parte del superpotencial que da masas son
productos de campos quirales cuya suma de cargas es cero. No basta con eso: hay reglas de selección
de la cuerda. Las que usamos (Kobayashi, Parameswaran, Ramos-Sánchez y Zavala, arXiv:1107.2137):

* **gauge**: los pesos completos (todas las cargas, color y T3 incluidos) suman cero;
* **ℤ6**: los sectores suman 0 módulo 6 (θ^k es el sector torcido k; el sector sin torcer es k = 0);
* **momento H**: cada campo lleva un vector r_B de tres componentes, una por cada plano complejo del
  espacio interno. En el sector sin torcer, el campo del plano j (j = 1, 2, 3) lleva el vector unidad
  e_j. En θ^k lleva las partes fraccionarias de k·v, con v = (1/6, 1/3, −1/2). Por ejemplo, θ¹ lleva
  (1/6, 1/3, 1/2) y θ² lleva (1/3, 2/3, 0). En un término cúbico, la suma tiene que ser
  **exactamente (1, 1, 1)**. Con n > 3 campos, la diferencia Δ_i = Σ r_B,i − 1 se paga con
  operadores de cambio de imagen: Δ_i = 0 en todo plano con menos de 3 campos torcidos, y
  Σ|Δ_i| ≤ n − 3 (regla «H»). La regla «R» exige además Δ_i ≡ 0 módulo (6, 3, 2).

En ℤ6-II los únicos cúbicos que pasan ℤ6 + momento H son **U1 U2 U3** (un campo sin torcer de cada
plano: e_1 + e_2 + e_3 = (1, 1, 1)), θ θ² θ³, U3 θ² θ⁴ y U2 θ³ θ³. Por ejemplo, U2 U2 U2 da
3·e_2 = (0, 3, 0) y queda prohibido.

**Por qué el sector sin torcer es especial.** Un cúbico U1 U2 U3 es la constante de estructura del
grupo gauge de diez dimensiones restringida a la materia (Dixon, Friedan, Martinec y Shenker, 1987).
Por eso vale **exactamente g** (el acoplamiento gauge) por un número de teoría de grupos. Es la
manera de libro de obtener y_t ≈ 1.

**Lo que faltaba en core-34.** Los datos congelados del punto D4 + E7 + E8 no guardaban de qué plano
sin torcer venía cada estado. Por eso allí sólo comprobamos gauge + ℤ6 (72 tríos). Aquí rehacemos
los datos con los planos.

## 2. R670: los planos sin torcer y los acoplamientos exactos

Rehicimos el espectro con el mismo código de core-30 (~12 min con la máquina compartida), guardando
para cada estado el plano sin torcer j. **Sale idéntico** al congelado de core-30 (las cargas, las
etiquetas y los sectores coinciden fila a fila). Los 202 estados sin torcer se reparten 68 + 71 + 63
entre los planos 1, 2 y 3, y cada peso sin torcer aparece una sola vez en su plano.

Además calculamos el **coeficiente exacto** de cada cúbico sin torcer, B(X₁, [X₂, X₃]). Aquí X_j es
el estado como elemento del álgebra de corrientes izquierda y B su forma invariante, que
comprobamos numéricamente: B([x, y], z) = B(x, [y, z]) con error 8·10⁻¹⁵. Para que el número no
dependa de la base elegida lo normalizamos con el estado dual de peso −w en el plano conjugado:

  y² = B(X₁,[X₂,X₃]) · B(X̃₁,[X̃₂,X̃₃]) / Π B(X_i, X̃_i).

Este |y| es el Yukawa en unidades de g. **Los 528 tríos U1 U2 U3 con pesos que suman cero tienen
|y| ≠ 0**, y sólo aparecen cuatro valores: 1/√3, √(2/3), 1 y 2/√3. Son números de teoría de grupos,
como se espera.

Confianza: **comprobado por código** (exacto en los pesos; coeficientes en coma flotante con error
~10⁻¹⁴; `test_r670_*`).

## 3. R671–R672: el Yukawa del top

**Dónde viven las familias.** En el plano óptimo de core-34 (k_Y = 5/3, los cinco índices con signo
iguales a 3) hacemos la tabla de dónde está cada tipo de multiplete (sector, plano):

| tipo | dónde | | tipo | dónde |
|---|---|---|---|---|
| Q (3, 2)_{1/6} | 3 copias en U2 + 1 en U1 | | Q̄ | 1 en U1 |
| u^c (3̄, 1)_{−2/3} | 3 en U2 + 1 en U1 | | ū | 1 en U1 |
| e^c (1, 1)_{1} | 3 en U2 + 1 en U1 | | ē | 1 en U1 |
| d^c (3̄, 1)_{1/3} | 3 en U1, 3 en U3, 2 en θ, 5 en θ⁴ | | d̄ | 3 en U2, 3 en U3, 4 en θ² |
| L, H_d (1, 2)_{−1/2} | igual que d^c | | H_u (1, 2)_{1/2} | igual que d̄ |

Es la estructura de SU(5): Q, u^c y e^c juntos (el «10») y d^c con L (el «5̄»). Las tres copias de
U2 son el triplete del SU(3) de familia de astra-line22 (R682). La cuarta copia (en U1) forma un par
vectorial con Q̄, ū y ē.

**R671 · Qué tríos sobreviven al momento H (comprobado por código).** De los 72 tríos Q u^c H_u que
core-34 encontró con gauge + ℤ6, **36 pasan** el momento H y **36 no**:

* los 36 que pasan son U1 U2 U3: **Q de U1 con u^c de U2**, o **Q de U2 con u^c de U1**, siempre
  con H_u del plano 3 (las tres copias de U3);
* los 36 que caen son U2 U2 U2: Q, u^c y H_u del plano 2. Son justo los acoplamientos **entre las
  tres familias quirales**. El momento H los prohíbe (r_B suma (0, 3, 0)).

**Todos los 36 tienen |y| = 1 exacto**, es decir, **y = g** en la escala de cuerda: el Yukawa de
libro del sector sin torcer. Para cada copia de H_u la matriz Q × u^c tiene rango 2 (Q1 u2 + Q2 u1),
y es diagonal en el índice de familia (invariante bajo el SU(3) de familia).

**R672 · Las mezclas: el par vectorial deja ligera la copia de U1 (comprobado por código,
reglas de selección).** El top sólo puede venir de los tríos con un campo de U1, así que hay que
saber si la copia de U1 queda ligera. Q̄ (en U1) tiene que casarse con una combinación de las
cuatro Q. Buscamos el término de masa de orden más bajo, Q̄ Q φ₁⋯φ_m, con φ singletes del Modelo
Estándar con Y = 0 (los candidatos a tomar vev), hasta m = 3 inserciones:

| par | con la copia de U1 | con cada copia de U2 |
|---|---|---|
| Q̄ – Q | grado 5 | **grado 3** |
| ū – u^c | grado 5 | **grado 3** |
| ē – e^c | grado 5 | **grado 3** |

Con todos los vevs ~ ε, un término de grado n vale ~ ε^{n−2}·M. Así que Q̄ se casa sobre todo con
una combinación de las copias de U2, con masa ~ ε·M, y **la copia de U1 queda ligera** (su mezcla
con la pesada es de orden ε²). Las tres Q ligeras son Q1 más dos combinaciones de U2, y lo mismo
para u^c y e^c. **El Yukawa cúbico del top llega a las familias ligeras, con y = g.**

**La matriz de masas de tipo arriba a nivel cúbico.** En la base ligera (Q1, Q2′, Q2″) × (u1, u2′,
u2″), con un H_u ligero que tenga componentes h_a en las tres copias de U3:

  M_u = g · [[0, (P_u h)ᵀ], [P_Q h, 0]],

con P_Q y P_u las proyecciones sobre la parte ligera de U2. Tiene **rango 2**: dos autovalores de
orden g·v, |P_u h| y |P_Q h|, y uno nulo que sólo aparece en grado 6 (Q2 u2 H_u con H_u de θ² y
tres singletes, con las reglas H y R). Para que haya **un** quark pesado (el top) y el segundo
(el charm) mucho más ligero, el H_u ligero tiene que estar casi alineado con una dirección pesada.
Eso depende del vacío, que no tenemos.

Confianza: **comprobado por código** para las reglas y los coeficientes sin torcer
(`test_r671_*`, `test_r672_*`, `test_r673_*`). Lo de las masas ligeras es **tropical**: exacto para
coeficientes genéricos con todos los vevs del mismo orden. **No comprobado**: la regla del grupo
espacial (puntos fijos) para los tríos torcidos (no hace falta para el top, que es sin torcer), los
coeficientes de los acoplamientos torcidos, y el vacío que rompe su(6) al Modelo Estándar (core-32).

## 4. R673: abajo y leptones, y el problema doblete-triplete

**Cúbicos.** Q d^c H_d y L e^c H_d también tienen cúbicos U1 U2 U3 con |y| = g: Q de U2 (las
familias quirales), d^c de U1 o U3 y H_d del otro plano (72 tríos de peso); lo mismo para los
leptones, con e^c de U2 (24 tríos). Todos pasan el momento H.

**Cuáles d^c y L quedan ligeros.** Hay 13 d^c y 10 d̄ (índice neto 3). Los 10 d̄ se casan a grado 3
y el emparejamiento óptimo cuesta 30 (= 10 × 3), pero hay muchos óptimos empatados: **cualquiera**
de los 13 puede quedar ligero según los coeficientes. Si los d^c ligeros vienen de U1 o U3, el
Yukawa de abajo es cúbico (y = g). Si vienen de θ o θ⁴, es de grado 5 (regla H) o 6 o más (regla
R): una jerarquía natural. **Depende del vacío.**

**El problema doblete-triplete.** La tabla de grados H_u – L es **idéntica** a la de d̄ – d^c. Con
vevs genéricos los 10 H_u se casan todos y no queda ningún par de Higgs ligero. Para que quede uno
hace falta que la matriz 10 × 13 de los dobletes tenga un cero que no tenga la de los tripletes:
el problema clásico de las GUT, aquí sin resolver.

Confianza: **comprobado por código** (reglas de selección hasta 3 inserciones; `test_r673_*`).

## 5. R674: el censo de Z6-I fuera de las cotas de core-22

**Qué faltaba.** En core-34 el lado Z6-I del criterio común tenía sólo dos puntos con color de
nivel 1 (su(4)₁ y su(7)₁). core-27 había ampliado el censo de Z6-I pero no lo calculó. Aquí lo
calculamos entero.

**El censo.** El espacio interno derecho de Z6-I se elige con un «plano» de cuatro dimensiones en el
bloque B6 y una «recta» de dos dimensiones en B3 (core-22). Ampliamos las cotas de core-22:

* planos de B6 generados por vectores de norma −2, −4 y −6 (antes −2 y −4), con mayorante ≤ 12 y
  productos |u·u′|, |u·u′g| ≤ 2: **8977 planos** (antes 1777). core-27 decía 9841, con cotas que no
  dejó escritas;
* rectas A2(−k) de B3 con k ≤ 4 y mayorante ≤ 16 (antes k ≤ 3 y ≤ 12): **163 rectas** (antes 49).

Para no calcular 8977 × 163 ≈ 1,5 millones de redes, agrupamos los planos y las rectas por su
**firma de bloque** (core-27: los vectores cortos del dual ortogonales al plano, clase de pegado a
clase de pegado). Dos planos con la misma firma dan el mismo número de raíces. Quedan 189 × 25 =
**4725 pares**. Calculamos el sistema de raíces de cada uno (~1,2 h con dos procesos): **95
clases**. Para cada clase calculamos g0 con los niveles, y **15 clases** tienen un factor de nivel 1
que contiene un su(3) (un color de nivel 1). Congelamos el espectro de las 15 en el primer marco
consistente: número entero de estados en cada sector, t_A central y sin anomalía cúbica. Ninguna
falló.

**Controles.** La clase A1⁶ + E6 + E7 es el punto su(4)₁ de core-22 y A1³ + A3³ + E8 el punto su(7)₁
de core-25. Reproducen los suelos de core-34: 1289/579, 1843/762, 401/192 y 131/12.

**El criterio (b).** Hay 16 lecturas (inclusión × lectura directa o conjugada) con tres Q y tres u^c
posibles:

| clase (g0 de nivel 1) | lectura | Q + u^c | con cargas enteras | ¿se alcanza? |
|---|---|---|---|---|
| A1⁶ + D4 + E8, det 768 (su(7)₁ + su(2)₁) | conj. | **5/3** | 116/3 | no (índices 0 en el mínimo) |
| A3³ + D4 + E8, det 48 (su(7)₁ + su(2)₁) | directa | **5/3** | 116/3 | no |
| las mismas dos | la otra | 29/3 | 44/3 | — |
| A1³ + D4 + E6 + E7 (su(4)₁) | conj. | 1349/615 ≈ 2,19; 12697/6000 | **17/3**; ninguno < 40 | — |
| A1³ + A2² + D4 + E7 (su(4)₁) | conj. | 1541/399 ≈ 3,86; 1067/300 | **17/3**; ninguno | — |
| A1⁶ + E6 + E7 (su(4)₁, core-22) | conj. | 1289/579 ≈ 2,23; 1843/762 | 29/3; ninguno | — |
| A1³ + A3³ + E8 (su(7)₁, core-25) | dir. / conj. | 401/192 ≈ 2,09; 131/12 | ninguno < 40 | — |
| A1⁹ + A2² + E7, A1⁶ + A2² + E7 (su(4)₁) | — | 1073/147 ≈ 7,3; 173/12 | 29/3; ninguno | — |
| las otras 7 clases | — | no hay tres Q | — | — |

«Con cargas enteras» es el mismo suelo exigiendo que **todo singlete de color sin carga oculta tenga
carga eléctrica entera**: es la condición de que no haya cargas fraccionarias libres. Usamos
`core_thirty.floor` con `quant = "leptons"`, completo por debajo de 40.

**Lo que dice.**

* **Z6-I también llega a 5/3**, en dos clases nuevas con su(7)₁, con el color y el su(2)_L dentro
  del su(7)₁: la misma inclusión tipo SU(5) que en Z6-II. Ese número es exacto.
* **Pero no es físico.** En el punto que minimiza k_Y, los seis índices con signo valen **0**: allí
  coinciden también los conjugados y se cancelan. Así que 5/3 es un ínfimo: se llega a él sólo en
  el límite en que las familias desaparecen. Los puntos cercanos con tres Q y tres u^c dan cargas no
  enteras a singletes de color libres. Con cargas enteras, esas dos lecturas suben a **116/3 ≈ 38,7**.
  Tres familias completas (los cinco tipos) cuestan 47/12 ≈ 3,9, y tampoco se alcanza.
* **El mejor Z6-I físico es 17/3 ≈ 5,7**, en dos clases con su(4)₁. El punto Z6-II su(6)₁ conserva
  **5/3** con la misma condición, alcanzado y con los cinco índices iguales a 3 (y sin violar la
  regla de Wen y Witten, R681).
* El criterio (c) tampoco separa aquí: en las clases nuevas hay 24 cúbicos sin torcer Q u^c H_u que
  pasan el momento H exacto.

Confianza: **comprobado por código** (suelos exactos con la búsqueda completa de core-30;
`test_r674_*`). Hipótesis: un representante por firma (misma firma ⇒ mismo número de raíces, no
necesariamente el mismo espectro), el primer marco consistente de cada clase, y las cotas del censo.

## 6. R675: el veredicto, con la muestra mayor

**Corrección de R665.** En core-34 dijimos «sólo Z6-II llega a k_Y ≤ 1,7». Con el censo completo
eso **ya no es cierto tal como estaba formulado**: Z6-I también tiene suelo Q + u^c igual a 5/3.
R665 queda superado (issue #583).

**Veredicto nuevo.** El criterio separa los dos giros, y con más margen que antes, si se añaden dos
condiciones físicas que ya usábamos en otros sitios:

1. **el suelo se alcanza**: en la hipercarga que lo da hay de verdad tres Q y tres u^c;
2. **no hay cargas fraccionarias libres**: todo singlete de color sin carga oculta tiene carga
   eléctrica entera.

Con eso: **Z6-II su(6)₁ = 5/3** (con las cinco familias completas) y **Z6-I ≥ 17/3** en las 15
clases con color de nivel 1. El presupuesto es 1,7.

Sigue siendo una **preferencia fenomenológica con hipótesis explícitas**: nivel 1, las cotas del
censo, un representante por firma y el presupuesto 1,7. **No es una selección** ni una derivación de
D = 4. Además, el punto Z6-II que gana tiene sus propios problemas abiertos: falta el vacío que rompa
su(6) al Modelo Estándar (core-32), los acoplamientos fallan a un lazo sin umbrales de cuerda
(R684) y queda el problema doblete-triplete (R673).

Confianza: **idea con apoyo de código**.

## 7. Qué es conocido y qué es nuestro

**Conocido:** los Yukawas sin torcer iguales a g por un factor de teoría de grupos (Dixon,
Friedan, Martinec y Shenker, Nucl. Phys. B282 (1987) 13; Hamidi y Vafa, Nucl. Phys. B279 (1987)
465); las reglas de selección con el momento H y la simetría R discreta (Kobayashi,
Parameswaran, Ramos-Sánchez y Zavala, arXiv:1107.2137); el problema doblete-triplete (Georgi y
Glashow, 1974, y toda la literatura de GUT); el determinante tropical. No releídos en esta sesión.

**De otros:** el punto D4 + E7 + E8 con su(6)₁ y su inclusión tipo SU(5) son de core-32; el criterio
(a)(b)(c) es de Astra; el SU(3) de familia es de astra-line22 (R682).

**Nuestro:** los planos sin torcer del punto, los coeficientes |y| exactos, la separación
U1 U2 U3 / U2 U2 U2 del Yukawa del top, la tabla de masas vectoriales, la matriz de rango 2, el
censo ampliado de Z6-I y su suelo Q + u^c.

## Siguiente paso

1. **El vacío del punto su(6)₁** (core-32): romper su(6) al Modelo Estándar con vevs D- y F-planos
   que dejen Y intacta. Con él se decide qué H_u es ligero, y por tanto si el top va solo (H_u casi
   alineado con una dirección pesada) o con el charm al lado (rango 2).
2. **El problema doblete-triplete** en ese vacío: buscar un cero de la matriz 10 × 13 de los
   dobletes que no tenga la de los tripletes, o una simetría que lo proteja.
3. **Los coeficientes torcidos y la regla del grupo espacial** para los Yukawas de abajo, si los d^c
   ligeros resultan torcidos.
4. Si se quiere apurar Z6-I: censo con cotas aún mayores (norma −8, |ip| ≤ 3) y todos los marcos
   consistentes, no sólo el primero.

## Referencias

* L. Dixon, D. Friedan, E. Martinec, S. Shenker, Nucl. Phys. B282 (1987) 13.
* S. Hamidi, C. Vafa, Nucl. Phys. B279 (1987) 465.
* T. Kobayashi, S. L. Parameswaran, S. Ramos-Sánchez, I. Zavala, arXiv:1107.2137.
* core-30 (R600–R605): [core-30.md](core-30.md); core-34 (R660–R665): [core-34.md](core-34.md);
  astra-line22 (R680–R684): [astra-line22.md](astra-line22.md); core-22 (R440–R445):
  [core-22.md](core-22.md); core-27 (R540–R546): [core-27.md](core-27.md).
