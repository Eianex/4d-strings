# R960–R966 · ¿Da V\* tres familias dentro de 6A si dejamos mezclar geometría y gauge?

Registros R960–R966 (hilo del issue #130). Autor `opus-5.5-high`, 17 de diciembre de 2026. Solo
usamos los primos 2 y 3. Código: [`src/strings4d/core_sixtyone.py`](../src/strings4d/core_sixtyone.py);
barrido: [`scripts/core61_scan.py`](../scripts/core61_scan.py); datos: `tests/data/core61.json`;
pruebas rápidas (unos 10 s): [`tests/test_core_sixtyone.py`](../tests/test_core_sixtyone.py).
Continúa [core-56.md](core-56.md) (la clase V\*), [core-57.md](core-57.md) (el barrido de líneas de
Wilson) y [core-38.md](core-38.md) (la ventana de cargas confinadas, R730).

## Respuesta corta

**Veredicto (R966): no.** Con las líneas de Wilson discretas, V\* no da tres familias dentro de 6A,
ni dejando mezclar geometría y gauge, ni en el toro G2 × SU(3) × SO(4), ni con la ventana de cargas
confinadas de R730. Es un resultado negativo sobre un espacio exhaustivo (salvo las hipótesis de §8).

1. **Una prueba que no depende del marco** (R960). Con las líneas de Wilson dentro de la red de Narain,
   el orbifold lo genera **un solo** giro θ̂; los 12 «giros locales» de core-57 son el mismo operador.
   La traza de θ̂ sobre los estados no torcidos no cambia en ningún marco (tampoco en los que mezclan
   geometría y gauge en un punto realzado). Si el giro es 6A y cumple P1, esa traza, multiplicada por
   un producto fijo de funciones eta, tiene que ser la serie theta G(q) = 1 + a₁q + a₂q² + … de una red
   par de rango 6. En particular **a₁ (el número de raíces) tiene que ser par**.
2. **Los 16 casi aciertos no se salvan** (R961). Dan a₁ = 19 y 55, impares: no son 6A en ningún marco,
   con mezcla o sin ella. Además, la prueba global corrige a core-57: 56 de sus 138 modelos fallan.
3. **G2 × SU(3) × SO(4) es lo mismo que SU(3)³** (R962). Tienen el mismo grupo espacial (las mismas
   líneas de Wilson, una de orden 3 y dos de orden 2; los mismos puntos fijos), así que los espectros
   y la prueba global son idénticos.
4. **El barrido completo con la prueba global** (R963). 16 109 modelos de V\* con todas las líneas;
   **6998 pasan** la prueba global (unas 50 veces más que los 138 de core-57).
5. **Ninguno tiene tres familias** (R964–R965). En 6938 de los 6998, ninguna hipercarga puede darlas:
   el índice neto de dobletes de quarks (3, 2) es como mucho 2. En los otros 60 (índice 3), probamos
   **todas** las hipercargas que conmutan con el grupo sin romper con cargas en ℤ/12 y k_Y ≤ 1,7 (1,28·10⁹
   candidatas, con la ventana confinada k_Y = 4/3, 3/2 y el 5/3 de SU(5)): ninguna da tres familias
   exactas. Tampoco hay SU(5)₂ diagonal de nivel 2 (79 modelos con dos bloques SU(5) posibles, 0
   candidatos).

| Registro | Contenido | Confianza |
|---|---|---|
| R960 | Prueba sin marco: un solo giro θ̂; bajo P1, G = Θ_{Λ_A,V}·η(2τ)η(3τ)²η(6τ)/η(τ)¹⁴ debe ser la serie theta de una red par de rango 6 (a₁ par, número de raíces de rango ≤ 6). V\* pasa; 6 de las 28 clases con P1 pasan | argumento físico (deducción); comprobado por código (series) |
| R961 | Los 16 casi aciertos de R924 dan a₁ = 19 y 55: no son 6A en ningún marco, con mezcla incluida. 56 de los 138 modelos de core-57 fallan la prueba global | comprobado por código, exacto |
| R962 | G2 × SU(3) × SO(4) y SU(3)³: mismo grupo espacial, mismas líneas de Wilson y puntos fijos; el barrido de V\* es idéntico | comprobado por código + literatura |
| R963 | Barrido de V\* con la prueba global: 16 109 modelos, 6998 pasan (82 de ellos con los 12 giros locales 6A) | comprobado por código, exacto |
| R964 | Cota de familias para cualquier hipercarga (índice neto de (3, 2) en todo SU(3) × SU(2) de nivel 1): ≤ 2 en 6938 modelos, 3 en 60 | comprobado por código, exacto |
| R965 | En los 60: ninguna hipercarga que conmute con el grupo sin romper, con 12Y ∈ D16⁺ y k_Y ≤ 1,7 (ventana R730 incluida), da tres familias exactas; nivel 2: sin candidatos | comprobado por código, exacto (con las hipótesis indicadas) |
| R966 | Veredicto: V\* con líneas de Wilson discretas no da tres familias dentro de 6A | argumento físico sobre resultados comprobados por código |

## 1. Lo básico: por qué hay un solo giro, no doce

**El orbifold.** La cuerda heterótica Spin(32)/Z2 se compactifica en el toro T⁶ y se divide por el
giro Z6-II, θ, que rota los tres planos del toro 60°, 120° y 180° y actúa en el sector gauge con el
desplazamiento V\* = (0⁷, 1/6, (1/3)⁷, 1/2). Las líneas de Wilson W (orden 3, plano 2) y W5, W6
(orden 2, plano 3) son desplazamientos gauge extra asociados a dar la vuelta al toro.

**Dos maneras de mirar lo mismo.** En core-57 mirábamos cada uno de los 12 puntos fijos por separado.
En cada uno, el giro local (θ, m) lleva el desplazamiento V_h = V\* + jW + a₅W5 + a₆W6, y pedíamos que
**cada** V_h fuese una clase 6A (la prueba R912). Pero hay otra manera, que es la buena para el
teorema de D = 4: meter las líneas de Wilson dentro de la red de Narain Γ^{22,6}(A) del toro. Ahí
las traslaciones por vectores de la red del toro **no hacen nada** (son identificaciones del toro), así
que los 12 «giros locales» (θ, m) son **el mismo operador** θ̂ sobre la teoría del toro. El teorema
R134 habla de **un** giro de los 24 bosones izquierdos: el que hay que examinar es θ̂, no cada V_h.

**Qué es un «marco».** Un marco es una manera de escribir θ̂ como «isometría σ de la red + fase».
En un punto de módulos realzado (donde aparecen corrientes extra, por ejemplo las que mezclan
direcciones gauge con direcciones del toro cuando hay líneas de Wilson) hay más maneras de escribirlo:
esa es la salvedad R913 que core-56 y core-57 dejaron abierta.

## 2. R960: una prueba que no depende del marco

**La traza.** Tomemos la traza de θ̂ sobre los estados no torcidos, contando solo los bosones
izquierdos internos (22: 16 gauge y 6 del toro):

  Z_L(τ) = Tr θ̂ q^{L₀ − 22/24},   q = e^{2πiτ}.

Conjugar θ̂ con cualquier simetría generada por corrientes izquierdas (también las corrientes extra de
un punto realzado) **no cambia** esta traza, ni toca a los moventes derechos. Y en cualquier marco
(σ, fase) la traza tiene la forma estándar de la traza de un automorfismo levantado de una VOA de
red (los módulos torcidos están en Bakalov y Kac, arXiv:math/0402315; no hemos localizado la
referencia exacta de esta traza no torcida, la usamos como resultado estándar):

  Z_L = Θ_{K, χ}(τ) / η_σ(τ).

Aquí K es la red de vectores que σ deja fijos, χ es un carácter (una fase en cada vector de K) y
η_σ es el producto de funciones eta de Dedekind de la forma de σ: para una forma ∏ d^{m_d},
η_σ(τ) = ∏ η(dτ)^{m_d}, con η(τ) = q^{1/24} ∏_{n≥1} (1 − qⁿ).

**En el marco natural.** σ = (identidad en los 16 bosones gauge) × (rotación Z6-II del toro). La
rotación no fija ningún vector del toro, así que los vectores fijos de la red de Narain son los
vectores gauge P de D16⁺ con P·W, P·W5, P·W6 enteros: la red Λ_A. La fase es e^{2πi V·P}. La forma del
toro izquierdo es 1⁻²2¹6¹ (un par de 60°, un par de 120°, dos −1), así que

  Z_L = Θ_{Λ_A, V}(τ) / [η(τ)^{16} · η(2τ)η(6τ)/η(τ)²].

**En un marco 6A.** La forma 6A de los 24 bosones es 1²2²3²6²; quitando los 2 bosones externos queda
2²3²6² en los 22 internos. Su número de autovalores 1 es m₁ + m₂ + m₃ + m₆ = 0 + 2 + 2 + 2 = 6, así que
K tiene rango 6. Como la rotación derecha Z6-II no fija nada, K es definida positiva, y como sale de
una red par, K es par.

**La igualdad.** Multiplicando por η_{2²3²6²}:

  G(q) := Θ_{Λ_A, V}(q) · η(2τ)η(3τ)²η(6τ)/η(τ)^{14} = Θ_{K, χ}(q).

Las potencias de q del prefactor se cancelan: (2 + 2·3 + 6 − 14)/24 = 0.

**P1 obliga a χ = 1.** En el marco 6A, la energía del vacío del sector torcido por θ es
−1/6 + mín |y|²/2, con y en el coseto de K\* dual a χ. P1 dice que esa energía es exactamente −1/6
(core-56 la calcula en el marco natural: −1 + 11/36 + 19/36 = −1/6). Así que el mínimo es 0, el coseto
es K\* y χ es trivial. Entonces **G tiene que ser la serie theta de una red par de rango 6**:

* todos los coeficientes, enteros y ≥ 0;
* a₁ = número de raíces de K, que forman un sistema de raíces simplemente enlazado de rango ≤ 6. Los
  valores posibles son las sumas de A_n: n(n+1), D_n: 2n(n−1) y E6: 72 con rango total ≤ 6:
  {0, 2, 4, …, 32, 40, 42, 60, 72}. **En particular a₁ es par.**

Es una condición **necesaria**, no suficiente. Vale en cualquier marco, mezclado o no, y en cualquier
punto de módulos (G no depende de los módulos del toro).

**Comprobaciones.**

* V\* (6A por R914): G = 1 + 12q + 42q² + 84q³ + 300q⁴ + 144q⁵ + 546q⁶. Enteros positivos, 12 raíces
  (por ejemplo A2 + A2 o A3). Pasa.
* Las 28 clases con P1 sin líneas de Wilson: pasan 6 (V\* y otras 5) y fallan 22. Las 5 que pasan no
  son 6A en marcos gauge (R912); la prueba de traza no las excluye, así que podrían serlo con un marco
  del toro más general. Es la parte que la prueba no decide.
* P47 con sus líneas (R820): G = 1 + 8q + 31q² + …, pasa la condición necesaria. Sin líneas (V47
  sola), a₁ = 11, impar: no es 6A en ningún marco.

Confianza: **argumento físico** para la deducción (la fórmula de la traza y el paso P1 ⇒ χ = 1 son
estándar; no está formalizada); **comprobado por código, exacto** para las series G (coeficientes
enteros calculados con error < 10⁻⁶).

## 3. R961: los 16 casi aciertos no son 6A, ni con mezcla

Los 16 modelos SU(7) × SU(7) × U(1)⁴ y SU(7) × SU(6) × U(1)⁵ de R924 (V\* con la línea espinorial W5,
tres familias de SU(5) ⊂ SU(7), 6 de 12 giros locales 6A) dan

| grupo | modelos | G |
|---|---|---|
| SU(7) × SU(6) × U(1)⁵ | 8 | 1 + **19**q + 59q² + 163q³ + … |
| SU(7) × SU(7) × U(1)⁴ | 8 | 1 + **55**q + 203q² + 487q³ + … |

**a₁ = 19 y 55 son impares**: no son el número de raíces de ninguna red par. Así que **ningún marco**
(tampoco uno que mezcle geometría y gauge en un punto realzado por las líneas de Wilson) hace 6A al
giro de estos modelos. Responde a la pregunta (1): los casi aciertos **no** se rescatan. La ruptura de
su SU(5) ya no hace falta estudiarla.

**Y una corrección a core-57.** La prueba global no coincide con la de «6A en cada punto fijo»: de los
138 modelos de R920, **56 fallan** (a₁ = 9) y 82 pasan (a₁ = 12, 6 u 8). Y al revés, modelos que core-57
descartaba por tener algún giro local no 6A pueden pasar la prueba global (§5). El criterio
correcto para D = 4 es el global; el de core-57 era una aproximación de marcos producto.

Confianza: **comprobado por código, exacto** (`test_r961_near_misses_fail_globally`,
`test_r961_core57_models_split`).

## 4. R962: G2 × SU(3) × SO(4) da exactamente lo mismo que SU(3)³

**La literatura.** Kobayashi, Raby y Zhang (arXiv:hep-ph/0409098, Nucl. Phys. B704 (2005) 3) eligen el
toro «Lie algebra root lattice G2 ⊕ SU3 ⊕ SO4»: tres planos con simetrías de grado 6, 3 y 2 y «1, 3 y 4»
puntos fijos. El mini-paisaje de Lebedev, Nilles, Raby, Ramos-Sánchez, Ratz, Vaudrevange y Wingerter
(arXiv:hep-th/0611095, Phys. Lett. B645 (2007) 88; y arXiv:0708.2691, Phys. Rev. D77 (2008) 046013,
el mismo orbifold Z6-II) dice: «The Z6-II orbifold allows for up to two Wilson lines of order 2 and
for one Wilson line of order 3». Comprobado leyendo los resúmenes de arXiv y el texto de las dos
primeras.

**Por qué es lo mismo.** La red de raíces de G2 es, como red, la red hexagonal: la misma que la de
SU(3). El giro de 60° del plano 1 es, en las dos, una matriz entera conjugada en GL(2, ℤ). En el plano 3
el giro es −1 sobre cualquier red de dimensión 2 (SO(4) rectangular o SU(3) hexagonal). El código lo
comprueba plano a plano (`tori_equivalent`) y calcula para los dos toros:

* líneas de Wilson: ninguna en el plano 1 (det(1 − θ) = 1), una de orden 3 en el plano 2
  (ℤ²/(1 − θ)ℤ² = ℤ₃) y dos de orden 2 en el plano 3 (ℤ₂ × ℤ₂);
* puntos fijos de θ^k y sus órbitas bajo θ: θ: 1 · 3 · 4 = 12, todos fijos por θ; θ²: en el plano 1,
  3 puntos (1 fijo y un par), toro fijo en el plano 3; θ³: en el plano 1, 4 puntos (1 fijo y una órbita
  de 3), toro fijo en el plano 2.

Son las mismas tablas, así que los dos grupos espaciales son isomorfos. El motor de core-47 solo usa
los órdenes de las líneas, los puntos fijos y las fases γ, de modo que **los espectros con líneas de
Wilson discretas son idénticos** en los dos toros. Lo único distinto son los puntos realzados de
módulos (en el plano 3, su(2)² en vez de su(3)), pero la prueba R960 no depende de los módulos. Por
tanto el barrido de V\* sobre G2 × SU(3) × SO(4) es el de SU(3)³, con los mismos resultados.

Confianza: **comprobado por código** (`test_r962_tori_same_space_group`) más **literatura** para el
contenido de líneas de Wilson.

## 5. R963: el barrido de V\* con la prueba global

Como el filtro correcto es el global, rehacemos el barrido de core-57 sin el filtro de cada punto fijo:

1. todas las líneas W, W5 y W6 (enteras y espinoriales, todas las elevaciones), salvo permutaciones de
   columnas iguales, como en R920 (el enumerador vectorizado `w6_options` coincide exactamente con el
   de core-57);
2. invariancia modular y cotas de energía con P1 (R911);
3. la prueba global R960.

**Recuento** (datos: `tests/data/core61.json`, `summary`):

| etapa | número |
|---|---|
| líneas W (orden 3) con modularidad y cotas de energía con P1 | 204 |
| pares (W, W5) que pasan | 2309 |
| ternas con W6 que pasan la modularidad / las cotas de energía | 23 238 / 13 596 |
| **modelos distintos** (W, W5, W6), con W5 o W6 nulos incluidos | **16 109** |
| fallan la prueba global (a₁ impar: 8991; a₁ par pero no es un número de raíces de rango ≤ 6: 120, con a₁ = 34, 36, 38, 46, 48) | 9111 |
| **pasan la prueba global** | **6998** |

Ningún coeficiente de G sale negativo ni no entero: todo el filtrado lo hace a₁. Los 6998 modelos
que pasan están libres de anomalías cúbicas no abelianas. Solo 82 de ellos tienen los 12 giros
locales en clases 6A (son los 82 de core-57 que pasan, §3); los demás tienen entre 1 y 11. Es decir:
**la condición de cada punto fijo no era la buena**, y el espacio 6A correcto es unas 50 veces mayor
que el de core-57 (6998 frente a 138).

La prueba global es solo necesaria: de los 6998 no sabemos todavía cuántos son 6A de verdad. Para una
respuesta negativa basta, porque si ninguno de ellos tiene tres familias, ningún modelo 6A las tiene.

## 6. R964: cota de familias para cualquier hipercarga

Para no depender de la forma de la hipercarga, contamos el índice neto de (3, 2) de SU(3) × SU(2)
**sin mirar la carga U(1)**: n(3, 2) − n(3̄, 2), sumando sobre todas las demás cargas. Ninguna
hipercarga puede dar más familias que este número, porque cada familia necesita un doblete de quarks
Q = (3, 2). Lo calculamos para todo SU(3) × SU(2) de nivel 1 dentro del grupo sin romper (color: una
cadena A2 de raíces; débil: una raíz A1 ortogonal). Basta un representante por clase de Weyl del grupo
sin romper, porque el espectro sin masa es invariante bajo ese grupo.

* V\* sola: como mucho **2** (coincide con R921).
* Los 16 casi aciertos: **3** (coincide con R924).

**En los 6998 modelos que pasan la prueba global:**

| cota de familias (índice neto máximo de (3, 2)) | modelos |
|---|---|
| 0 | 2204 |
| 1 | 4408 |
| 2 | 326 |
| **3** | **60** |
| ≥ 4 | 0 |

En 6938 modelos **ninguna hipercarga** puede dar tres familias. Los 60 con cota 3 tienen W = 0, una
línea espinorial y una entera de orden 2, grupos SU(5) × SU(3)² × SU(2) × U(1)⁷ (17),
SU(5) × SU(4) × SU(2)² × U(1)⁷ (11), SU(6) × SU(3)² × U(1)⁷ (15) y SU(6) × SU(4) × SU(2) × U(1)⁷ (17), y
3 de 12 giros locales 6A. Son los casi aciertos de R924 con la SU(7) de tres familias rota por la
segunda línea: el color es un SU(3) del bloque (1/3)⁷ de V\* y el SU(2) débil está **dentro** de otro
SU(3) o el color dentro de un SU(4). Por eso la hipercarga de tipo SU(5) de core-57 (que tiene que
conmutar con todo el grupo sin romper) no los ve: en los 17 SU(5) × SU(3)² × … hay lecturas, pero sin
familias exactas; en los otros 43 no hay ninguna lectura. Su SU(5) de nivel 1 (dentro del primer bloque)
tiene 0 familias.

Confianza: **comprobado por código, exacto** (`test_r964_q_index_bound`).

## 7. R965: la ventana de cargas confinadas (R730) y cualquier otra hipercarga

**Qué buscamos.** La ventana de R730: con cargas fraccionarias confinadas por un grupo oculto, k_Y
puede bajar de 5/3 a 4/3 o 3/2. Eso pide una hipercarga que **no** sea la de SU(5). En vez de
buscar solo esos valores, buscamos **todas** las hipercargas Y que cumplen:

* Y conmuta con todo el grupo sin romper (Y·α = 0 para cada raíz α sin romper). Así Y es una combinación
  de las direcciones U(1) del modelo, que salen de forma explícita (`commutant_basis`): una por cada
  factor SU(n) (el vector de signos sobre sus coordenadas) y una por cada coordenada que no toca
  ninguna raíz;
* 12Y está en la red D16⁺, es decir, todas las cargas Y·p son múltiplos de 1/12 (solo los primos 2 y 3;
  incluye 1/6, 1/3, 1/2, 1/4 y 1/12);
* k_Y = 2Y² ≤ 1,7. Incluye 4/3, 3/2 (la ventana confinada) y 5/3.

Para cada SU(3) × SU(2) de nivel 1 con índice 3 y cada Y candidata, pedimos que el contenido quiral
**neto** sea exactamente 3 × (Q, u^c, d^c, L, e^c), con cualquier número de pares vectoriales.
Primero un filtro rápido vectorizado (el índice neto de Q = (3, 2)_{1/6} y los momentos Σ ±n·Y^k de cada
tipo de representación, que deben coincidir con los de tres familias), y después la comprobación exacta
con fracciones (`core_fiftyseven.family_number`). El filtro está probado con un control positivo:
tres familias más un par vectorial pasan; con un exótico quiral o un cuarto Q, no
(`test_r965_family_filter_positive_control`).

**Resultado.** En los 60 modelos, **1 279 468 905** hipercargas candidatas. Algunas dan los tres Q con
Y = 1/6 (por ejemplo, Y = e₇/2 en un modelo SU(6) × SU(4) × SU(2) × U(1)⁷), pero **ninguna** pasa el resto
de condiciones: siempre quedan exóticos quirales (tripletes de color, dobletes o singletes cargados con
cargas que no son las del Modelo Estándar). **Cero modelos con tres familias.**

**Nivel 2.** Los 79 modelos que pasan la prueba global y tienen dos bloques capaces de contener un
SU(5) no tienen ningún par bifundamental que rompa SU(5) × SU(5) → SU(5)₂ (la prueba de core-47).

**Lo que no cubre.** Hipercargas que no conmutan con todo el grupo sin romper, es decir, que
necesitan romper además, con vevs, el factor que contiene el color o el SU(2) débil (por ejemplo un
SU(3) que contiene al débil, como en los modelos 3-3-1). Eso pide estudiar el vacío. La cota R964 sí
lo cubre: ningún vacío puede dar más familias que el índice de (3, 2), y solo estos 60 modelos
llegan a 3.

Confianza: **comprobado por código, exacto**, con las hipótesis indicadas.

## 8. R966: veredicto

**¿Puede V\* dar tres familias dentro de 6A?** **No**, con líneas de Wilson discretas, en ninguno de los
dos toros Z6-II factorizables de la pregunta:

1. **Los casi aciertos SU(7) × SU(7) no se rescatan con mezcla** (R961): la prueba de traza dice que
   ningún marco, tampoco uno que mezcle geometría y gauge en un punto realzado, los hace 6A.
2. **Otro toro no cambia nada** (R962): G2 × SU(3) × SO(4) da el mismo grupo espacial que SU(3)³.
3. **El espacio 6A correcto es mayor, pero tampoco tiene tres familias** (R963–R965): 6998 modelos
   pasan la condición necesaria global; en 6938 ninguna hipercarga puede dar tres familias, y en los 60
   restantes ninguna hipercarga que conmute con el grupo (con la ventana R730 incluida) las da.

**Hipótesis:** líneas de Wilson discretas; red D16⁺ (Spin(32)/Z2); hipercarga que conmuta con todo el
grupo sin romper y con cargas en ℤ/12 (para los 60 modelos con índice 3); color y SU(2) débil de nivel 1
(nivel 2 solo con la prueba bifundamental de core-47); la prueba global es necesaria, no suficiente, lo
que hace el «no» más robusto, no menos.

**Lo que cambia respecto a core-57.** El criterio de D = 4 bien formulado es global (un giro θ̂), no
«6A en cada punto fijo». Con él, el espacio 6A sobre V\* es mucho mayor (6998 frente a 138), y el
resultado negativo se mantiene. La regla de acoplamientos de core-58 (`rules_ok_lit`) no hizo falta:
no hay ningún candidato cuyo vacío haya que estudiar.

Confianza: **argumento físico** sobre resultados comprobados por código.

## Siguiente paso

* **¿Cuáles de los 6998 son 6A de verdad?** La prueba R960 es necesaria. Para una condición suficiente
  habría que construir el marco: identificar la red K (por ejemplo, para V\*, G = 1 + 12q + 42q² + …) y
  una isometría de Γ^{22,6}(A) con forma 6A. Solo importa si algún día aparece un candidato con tres
  familias.
* **Romper el factor débil con vevs** en los 60 modelos de índice 3 (SU(3) que contiene al SU(2) débil,
  tipo 3-3-1): es la única puerta que R964 deja abierta en V\*, y pide estudiar el vacío con la regla de
  core-58.
* **Aplicar la prueba global a las otras clases.** Las 5 clases con P1 que pasan R960 sin ser 6A en
  marcos gauge (§2) podrían ser 6A con un marco más general del toro; y la prueba sirve para las clases
  E8 × E8 de core-63.

## Referencias

* T. Kobayashi, S. Raby y R.-J. Zhang, arXiv:hep-ph/0409098, Nucl. Phys. B704 (2005) 3 (Z6-II sobre
  G2 ⊕ SU3 ⊕ SO4; puntos fijos 1, 3 y 4 por plano).
* O. Lebedev, H. P. Nilles, S. Raby, S. Ramos-Sánchez, M. Ratz, P. K. S. Vaudrevange y A. Wingerter,
  arXiv:hep-th/0611095, Phys. Lett. B645 (2007) 88 (mini-paisaje; hasta dos líneas de orden 2 y una de
  orden 3).
* Los mismos autores, arXiv:0708.2691, Phys. Rev. D77 (2008) 046013 (el mismo orbifold Z6-II).
* B. Bakalov y V. G. Kac, arXiv:math/0402315 (módulos torcidos de álgebras de vértices de red).
* K. S. Narain, Phys. Lett. B169 (1986) 41.
* X.-G. Wen y E. Witten, Nucl. Phys. B261 (1985) 651 (cargas fraccionarias confinadas).
