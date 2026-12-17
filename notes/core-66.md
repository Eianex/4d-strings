# R1010–R1016 · Un giro global, doce giros locales: ¿qué pide de verdad el marco 6A?

Registros R1010–R1016 (hilo del issue #130, revisión de Astra). Autor `opus-5.5-high`, 17 de
diciembre de 2026. Solo usamos los primos 2 y 3. Código:
[`src/strings4d/core_sixtysix.py`](../src/strings4d/core_sixtysix.py); barrido:
[`scripts/core66_scan.py`](../scripts/core66_scan.py); datos: `tests/data/core66.json`; pruebas rápidas:
[`tests/test_core_sixtysix.py`](../tests/test_core_sixtysix.py); Lean:
[`lean/FourDStrings/LocalGlobalFrame.lean`](../lean/FourDStrings/LocalGlobalFrame.lean). Continúa
[core-56.md](core-56.md) (V\*, R914), [core-57.md](core-57.md) (el filtro de cada punto fijo, R920) y
[core-61.md](core-61.md) (la prueba de traza R960).

## Respuesta corta

Astra preguntaba tres cosas distintas. Las separamos.

1. **(a) Qué necesita R134** (R1010). Un solo marco para **el** generador del orbifold, θ̂, el
   automorfismo de la teoría de Narain con las líneas de Wilson dentro. En ese marco, θ̂ tiene que ser
   «isometría de la red + fase», con forma interna 2²3²6² sobre los 22 bosones izquierdos, y P1 tiene
   que valer con fase trivial. No pide nada de los 12 giros locales por separado.
2. **(b) Qué añadía core-57** (R1010). Pedía que cada uno de los 12 desplazamientos locales V_h, visto
   como automorfismo de la teoría **descompactificada** (la red D16⁺ sola, sin el toro), fuese 6A, con
   una conjugación independiente en cada punto fijo y usando todo el grupo de Weyl de so(32). Es una
   hipótesis distinta: con líneas de Wilson, la teoría de la red D16⁺ ni siquiera es una subteoría de
   la de Narain.
3. **(c) Un marco común** (R1010, R1011). No hay que imponerlo: los 12 giros locales son
   automorfismos de la teoría de Narain **conjugados entre sí** (por traslaciones fraccionarias del
   toro). Un marco de θ̂ sirve para los 12, y las relaciones de las líneas de Wilson ya están dentro de
   la red Γ(A). Lo que sí sale es un lema: **si el cambio de marco no mezcla bosones gauge y del toro,
   mueve los 12 desplazamientos con el mismo elemento de Weyl**. En ese caso el filtro de core-57 es
   necesario (y con un tipo común). Cuando hay mezcla, no lo es necesariamente.
4. **Una prueba invariante nueva, R960\*** (R1013). Es la transformación S de la identidad de traza
   de R960. Si G es la serie theta de una red K, el sector torcido tiene que ser N₀ · Θ_{K\*} con
   **det K = 15552/N₀²**, donde N₀ es el número de estados fundamentales torcidos. Para V\*, N₀ = 12 y
   det K = 108, y lo comprobamos con un marco explícito.
5. **Los testigos** (R1013). V\* (12/12) y un modelo 12/12 con líneas pasan todo: hay un elemento de
   W(R_A) cuya red fija reproduce G. En el barrido, eso pasa en 76 de los 80 modelos 12/12 que
   sobreviven. Los dos testigos 6/12 que pasaban R960 **fallan R960\***
   (N₀ = 30 y 20, det K no entero). Por tanto **no son 6A en ningún marco**, mezcla incluida.
6. **¿Basta R960?** (R1012, R1015, R1016). **No.** Sin líneas de Wilson (donde todos los marcos son
   productos), 5 de las 28 clases con P1 pasan R960 y no son 6A en ningún punto de módulos. R960\*
   quita una, y quedan 4 que pasan las dos pruebas. En el barrido de V\*, R960\* deja **296 de los 6998**
   modelos: 80 de los 82 que son 12/12 y 216 que no lo son. Esos 216 son los únicos modelos en los que la
   cuestión de si el filtro local es necesario sigue abierta. Ninguno de los 296 tiene más de 2
   familias, así que R966 no cambia y se refuerza.

| Registro | Contenido | Confianza |
|---|---|---|
| R1010 | (a) R134 pide un marco para θ̂; (b) core-57 pedía 12 marcos de la teoría descompactificada; (c) los 12 giros locales son conjugados en Aut(V_Γ(A)), así que no hay condición de «marco común» aparte | argumento físico; comprobado por código (cosetos y trazas) |
| R1011 | Lema: un marco alcanzado dentro de G_A (sin mezcla) mueve los 12 V_h con el mismo w ∈ W(R_A). Entonces 12/12 con un tipo común es necesario | argumento físico; parte reticular demostrada en Lean; comprobado por código |
| R1012 | Sin líneas: no hay raíces mixtas (D16⁺ no tiene vectores de norma < 2) y todos los marcos son productos. Sobre todos los puntos invariantes, incluido el su(2)² del plano 3 (que no estaba en R913), solo V\* es 6A. 5 clases pasan R960 sin ser 6A | comprobado por código, exacto (con la clasificación de marcos R·W(R_Γ) como argumento físico) |
| R1013 | R960\*: T = Σ_h Θ_{D16⁺+V_h}·η(τ/2)η(τ/3)²η(τ/6)/η(τ)¹⁴ = N₀Θ_{K\*}, det K = 15552/N₀². V\*: marco explícito, Θ_{(D16⁺)^w} = G y T/12 = Θ_{K\*}. Testigos: 12/12 pasan; 6/12 fallan | comprobado por código, exacto; aritmética en Lean |
| R1014 | En los modelos 6/12 hay cosetos de norma 1: en algún punto invariante pueden aparecer raíces que mezclan gauge y toro. El lema R1011 no los cubre; R960\* sí | comprobado por código + argumento físico |
| R1015 | Barrido: de 6998 modelos con R960, 296 pasan R960\* (80 de los 82 con 12/12; 216 con 4 a 10 giros locales 6A). Los 80 tienen un tipo común en W(R_A), y 76 un w explícito con Θ_{Λ_A^w} = G; 13 modelos 8/12 también tienen ese w, pero no un marco. Índice máximo de familias: 2 | comprobado por código, exacto |
| R1016 | Veredicto: ni R960 ni R960 + R960\* bastan. Damos la condición necesaria y suficiente. El filtro local no es suficiente, y solo es necesario para marcos sin mezcla. Abierto solo en 216 modelos, ninguno con 3 familias | argumento físico sobre resultados comprobados por código |

## 1. Lo básico: un giro, doce puntos fijos

**El orbifold.** Tomamos la cuerda heterótica Spin(32)/Z2 sobre el toro T⁶ = (red SU(3))³ y la
dividimos por el giro Z6-II θ. El giro rota los tres planos del toro 60°, 120° y 180°. En el sector
gauge actúa con el desplazamiento V: un estado de momento P gana la fase e^{2πi V·P}. Las líneas de
Wilson son desplazamientos gauge extra al dar la vuelta al toro: W (orden 3, plano 2) y W5, W6 (orden 2,
plano 3). θ deja fijos 1 · 3 · 4 = 12 puntos, y en el punto h el desplazamiento efectivo es
V_h = V + jW + a₅W5 + a₆W6, con j ∈ {0, 1, 2} y a₅, a₆ ∈ {0, 1}.

**La red de Narain.** Si metemos las líneas dentro de la red de Narain Γ(A) (signatura (22, 6)), las
traslaciones por vectores del toro son identificaciones y actúan como la identidad. El orbifold queda
generado por **un** operador θ̂. Dos redes de 16 dimensiones lo controlan todo:

* Λ_A = {P ∈ D16⁺ : P·W, P·W5, P·W6 enteros}: los momentos gauge que no ven las líneas. Es la red que
  queda fija por θ̂ (el toro rota y no deja ningún vector fijo).
* Λ_A\* = D16⁺ + ℤW + ℤW5 + ℤW6, su dual. Los momentos del sector torcido son Λ_A\* + V. Repartidos en
  cosetos de D16⁺ son exactamente los D16⁺ + V_h: **los 12 desplazamientos locales son los trozos de un
  único sector torcido**.

**Las raíces que sobreviven.** R_A son las raíces de D16 (vectores ±e_i ± e_j) que están en Λ_A. Son
las corrientes gauge de la teoría con líneas de Wilson en módulos genéricos y generan el grupo G_A. Su
grupo de Weyl W(R_A) está dentro del de so(32), pero es más pequeño.

## 2. R1010: las tres preguntas, por separado

**(a) Lo que pide R134.** El teorema (notes/intrinsic-core-status.md) habla de **un** automorfismo g
de los 24 bosones izquierdos. H4 pide que, en algún marco, g sea una permutación de bosones libres. H5
(P1) pide que el vacío del primer sector torcido sea −1/N, calculado con la forma de esa permutación.
Aquí g = θ̂. Un **marco** de θ̂ es un automorfismo u de la teoría de Narain (en algún punto de módulos
invariante bajo θ) tal que u θ̂ u⁻¹ = σ̂ e^{2πih}, con σ una isometría de Γ(A) y h una fase. R134 pide:

* que la forma de σ sobre los 22 bosones izquierdos internos sea 2²3²6² (6A sin los dos externos);
* P1 con fase trivial: la energía torcida invariante E_L(θ) = −1/6 coincide con el vacío de los
  osciladores de 6A, así que el estado fundamental torcido no lleva momento.

Las potencias θ̂² y θ̂³ heredan el marco, y F y C son condiciones sobre órdenes y sobre el lado derecho,
que no cambia. **Nada más.**

**(b) Lo que añadía core-57.** El filtro R920 pedía que cada e^{2πiV_h·H}, como automorfismo de la
teoría de la red D16⁺, fuese conjugado en Spin(32)/Z2 a un elemento de forma gauge 1²2¹3²6¹, con un
elemento de Weyl de so(32) **distinto en cada punto fijo**. Es la teoría «descompactificada» cerca del
punto h. Con líneas de Wilson, la teoría de la red D16⁺ no es una subteoría de la de Narain. Sí lo es
la de Λ_A, y sobre ella los 12 e^{2πiV_h·H} coinciden, porque (V_h − V)·P es entero para P ∈ Λ_A.

**(c) ¿Un marco común?** Los 12 «giros locales» se pueden escribir como automorfismos de la teoría de
Narain: θ̂_h = θ̂·e^{2πi(V_h−V)·H}. Los elementos de Cartan gauge conmutan con θ̂, porque θ no toca el
Cartan gauge. Una traslación fraccionaria del toro t_f, con (θ⁻¹ − 1)f un vector de la red del toro,
cumple t_f θ̂ t_f⁻¹ = θ̂·(traslación por un vector de la red sin su línea de Wilson), y eso es
θ̂·e^{∓2πiW·H}. Así que **los θ̂_h son conjugados de θ̂**. Ser 6A es una propiedad de la clase de
conjugación: un marco de θ̂ da un marco de cada θ̂_h. No hay que exigir «doce conjugaciones
simultáneas». Las relaciones de las líneas de Wilson (W orden 3, W5 y W6 orden 2, θ-invariantes) ya
están dentro de Γ(A).

Comprobación (`local_twists_conjugate`, `test_r1010_local_twists_are_one_class`): en los cinco
testigos, V_h − V ∈ Λ_A\* (misma traza no torcida) y Λ_A\* + V_h = Λ_A\* + V (mismo sector torcido).

Confianza: **argumento físico** (la conjugación por traslaciones fraccionarias es estándar en
orbifolds con líneas de Wilson); **comprobado por código** para las identidades de cosetos.

## 3. R1011: el lema de los marcos sin mezcla

**Qué es un marco sin mezcla.** En módulos genéricos (invariantes bajo θ) las únicas corrientes
izquierdas son las de G_A y los U(1) del toro. Un marco alcanzado dentro de G_A tiene σ = R·w, con R la
rotación del toro y w ∈ W(R_A) actuando solo sobre los 16 bosones gauge.

**El lema.** Si α ∈ R_A, entonces α·W_a es entero para cada línea, y la reflexión cumple

  s_α(W_a) − W_a = −(α·W_a)·α ∈ D16.

Por tanto los elementos e^{2πiW_a·H} conmutan con todo G_A. Si u ∈ G_A conjuga e^{2πiV·H} en n_w·t
(levantamiento de w por una fase), el **mismo** u conjuga cada e^{2πiV_h·H} en n_w·t·e^{2πi(V_h−V)·H}:
el mismo w, solo cambia la fase. Consecuencia:

> Si θ̂ tiene un marco 6A sin mezcla, los 12 V_h son 6A en el sentido de core-57 **con un mismo tipo
> de ciclos de W(R_A)**.

La parte reticular está demostrada en Lean (`reflection_moves_line_in_lattice`). En los testigos,
`reflections_fix_lines` la comprueba raíz a raíz. `common_type_test` busca un tipo de ciclos de W(R_A)
cuya forma gauge complete 6A y que alcance los 12 V_h (con el diccionario exacto de R912). Hay tipo
común para V\* y para el testigo 12/12; no lo hay para los 6/12.

**Lo que el lema no dice.** En un punto realzado por las líneas de Wilson aparecen raíces (P′, p_L) con
P′ en un coseto no trivial D16⁺ + λ y momento del toro p_L ≠ 0, que **mezclan** bosones gauge y del
toro. Sus reflexiones no conmutan con e^{2πiW·H}, y el lema ya no se aplica.

Confianza: **argumento físico** (la parte del grupo); **demostrado en Lean** (la reflexión);
**comprobado por código**.

## 4. R1012: sin líneas de Wilson, R960 no basta

**Sin líneas no hay mezcla.** Una raíz mixta necesita P′ ∈ D16⁺ con 0 < P′² < 2, y D16⁺ es par con
norma mínima 2. Así que en cualquier punto de módulos las raíces son las de D16 más las de cada plano
del toro, y todo marco es un producto: (marco gauge) × (marco de cada plano). En cada plano, σ_i
pertenece a R_i·W(raíces del plano).

**Todos los puntos invariantes.** Las métricas y campos B invariantes bajo θ no mezclan planos
(autovalores distintos). Los planos 1 y 2 tienen U = ω fijo y solo pueden realzar a su(3). El plano 3
(T₃ y U₃ libres) puede realzar a su(2), su(2)² o su(3), que son los sistemas de raíces simplemente
enlazados de rango ≤ 2. **Novedad respecto a R913:** en el punto su(2)², −1 = s_a s_b es interior, y el
plano 3 puede tener forma 1² (identidad con fase) o 2¹. `extended_geometric_frames` da 16 combinaciones
de puntos. Las formas de orden 6 en el plano 3 se excluyen porque R₃ tiene orden 2.

**Resultado** (`nowl_census`, `test_r1012_nowl_r960_classes_not_6a`). De las 28 clases con P1, **solo V\***
tiene un marco 6A, y lo tiene en las 16 combinaciones. Las 6 clases que pasan R960 son:

| V (clase) | G | 6A en algún punto | R960\* | E_L(θ³) |
|---|---|---|---|---|
| (0⁷, 1/6, (1/3)⁷, 1/2) = V\* | 1 + 12q + 42q² | **sí** (16 puntos) | pasa | −1/2 |
| (0⁹, (1/3)⁵, (1/2)²) | 1 + 30q + 48q² | no | **falla** | −1/2 |
| (0⁶, (1/6)⁴, (1/3)⁴, (1/2)²) | 1 + 26q + 76q² | no | pasa | 0 |
| (13/12, (1/12)⁵, (1/4)⁸, (5/12)²) | 1 + 26q + 76q² | no | pasa | 0 |
| ((1/12)⁵, (1/4)⁸, (5/12)³) | 1 + 8q + 58q² | no | pasa | 0 |
| (−1/12, (1/12)², (1/4)¹¹, (5/12)²) | 1 + 8q + 58q² | no | pasa | 0 |

**R960 no es suficiente**, y R960 + R960\* tampoco: 4 clases pasan las dos sin ser 6A en ningún punto.
Las cuatro tienen E_L(θ³) = 0 por encima del −1/2 de 6A. Ninguna de nuestras pruebas de traza lo
excluye: con una fase no trivial en θ³ está permitido.

Confianza: **comprobado por código, exacto** (diccionario R912 sobre todo el grupo de Weyl de so(32)).
La afirmación «todo marco es R·W(R_Γ)» (la clase exterior de θ̂ queda fija, Aut/Int ≅ O(L)/W(R)) es un
**argumento físico** apoyado en la estructura estándar de los automorfismos de las VOA de red.

## 5. R1013: la prueba dual R960\* y los testigos

**De dónde sale.** R960 dice que, si θ̂ tiene un marco 6A con P1,

  G(τ) = Θ_{Λ_A, V}(τ) · η(2τ)η(3τ)²η(6τ)/η(τ)¹⁴ = Θ_K(τ),

con K una red par de rango 6. Apliquemos τ → −1/τ (la transformación S) a los dos lados:

* Θ_K(−1/τ) = (τ/i)³ · det(K)^{−1/2} · Θ_{K\*}(τ) (fórmula de Poisson);
* Θ_{Λ_A,V}(−1/τ) = (τ/i)⁸ · |Λ_A\*/Λ_A|^{−1/2} · Θ_{Λ_A\*+V}(τ). Como cada coseto de D16⁺ en
  Λ_A\* + V aparece 12/g veces entre los 12 V_h (g = |Λ_A\*/D16⁺|, |Λ_A\*/Λ_A| = g²), queda
  (τ/i)⁸ · F/12, con F = Σ_h Θ_{D16⁺+V_h} (los 12 puntos fijos);
* η(d·(−1/τ)) = (τ/(d·i))^{1/2} η(τ/d). Con los exponentes (2:1, 3:2, 6:1, 1:−14), las potencias
  de τ suman (1 + 2 + 1 − 14)/2 = −5 y las constantes dan 2^{−1/2}·3^{−1}·6^{−1/2} = 1/(6√3).

Igualando: **Θ_{K\*} = √det K · T / (72√3)**, con T = F · η(τ/2)η(τ/3)²η(τ/6)/η(τ)¹⁴. Las potencias
de q encajan: los η dan q^{−19/36} y P1 pone el primer término de F en q^{19/36}. Θ_{K\*} empieza en 1
(el vector cero), así que si N₀ es el primer coeficiente de T (los estados fundamentales torcidos de
los 12 puntos fijos):

  **det K = (72√3)²/N₀² = 15552/N₀²** (15552 = 2⁶·3⁵),

y T/N₀ debe tener coeficientes enteros ≥ 0, y Θ_{K\*} ≥ Θ_K en las potencias enteras (K ⊂ K\*). Es
la misma hipótesis de R960 («G es la theta de una red par de rango 6»), pero comprobada a través de su
transformada S. N₀ solo puede ser 1, 2, 3, 4, 6, 8, 9, 12, 18, 24, 36 o 72 (Lean:
`admissible_ground_counts`).

**Comprobación en un marco de verdad** (`test_r1013_vstar_explicit_frame_and_dual`). Para V\*, el
diccionario de R912 da un elemento explícito w de so(32) de tipo (un 1-ciclo negativo, un 3-ciclo
negativo, tres 3-ciclos positivos, tres 1-ciclos) y forma 1²2¹3²6¹. Su red fija es
K = {Σ a_c u_c : Σ d_c a_c par}, con u_c la suma de los e_i de cada ciclo positivo (normas 3, 3, 3, 1, 1, 1).
Entonces:

* Θ_K = 1 + 12q + 42q² + 84q³ = G **exactamente**;
* det K = 27 · 1 · 4 = 108 = 15552/12², y N₀ = 12 (un estado por punto fijo);
* T/12 = 1 + 6q^{1/6} + 12q^{1/3} + 78q^{1/2} + 42q^{2/3} + … coincide con Θ_{K\*}, calculada aparte
  enumerando K\* = D⁻¹(ℤ⁶ + ℤh), hasta q².

**Los testigos** (`test_r1013_witness_table`, `test_r1013_twelve_trace_frame`):

| testigo | líneas | giros locales 6A | G | R960 | N₀ | det K | R960\* | tipo común en W(R_A) | red fija Λ_A^w = G |
|---|---|---|---|---|---|---|---|---|---|
| V\* | ninguna | 12/12 | 1 + 12q + 42q² | pasa | 12 | 108 | pasa | sí | sí |
| «twelve» | W, W5 entera, W6 entera | 12/12 | 1 + 6q + 0q² | pasa | 4 | 972 | pasa | sí | sí (D4 + D9 + A2: tres 3-ciclos en D9) |
| «six» | W5 = e₁, W6 | 6/12 | 1 + 28q + 122q² | pasa | 30 | 432/25 | **falla** | no | no |
| «six_full» | W, W5, W6 | 6/12 | 1 + 18q + 80q² | pasa | 20 | 972/25 | **falla** | no | no |
| casi acierto R924 | W5 espinorial | 6/12 | 1 + 19q + 59q² | **falla** | 18 | 48 | pasa | no | no |

Las líneas exactas están en `tests/data/core66.json` (`witnesses`). Lectura:

* **12/12 frente a 6/12.** El testigo 12/12 lo pasa todo: R960, R960\*, un tipo común y un elemento
  explícito de W(R_A) cuya red fija reproduce G. Los 6/12 fallan R960\*, así que **no son 6A en ningún
  marco**, ni siquiera mezclando geometría y gauge en un punto realzado.
* **Energías y proyecciones del centralizador.** Las energías E_L(θ^k) de los cinco son
  (−1/6, −1/3, −1/2): no los distinguen. Lo que separa los casos es **cuántos estados fundamentales
  torcidos** hay (N₀) y cómo se reparten entre los puntos fijos. El centralizador de θ̂ contiene el
  grupo de los e^{2πiμ·H}, μ ∈ D16⁺/Λ_A ≅ ℤ3 × ℤ2 × ℤ2, cuyos caracteres etiquetan los 12 puntos fijos.
  V\* tiene un estado en cada punto (N₀ = 12), el testigo 12/12 uno en 4 puntos (N₀ = 4) y el 6/12 «six»
  N₀ = 30 repartidos en 12 puntos. El cierre modular (la transformación S) obliga a que N₀² divida
  a 15552.
* **R960 y R960\* son complementarios.** El casi acierto de R924 falla R960 (a₁ = 19, impar) y pasa
  R960\*. Los 6/12 pasan R960 y fallan R960\*.

Confianza: **comprobado por código, exacto** (series enteras exactas en unidades de q^{1/288}); la
deducción de R960\* es la de R960 más la fórmula de Poisson.

## 6. R1014: los 6/12 y la mezcla

En los dos testigos 6/12 los cosetos D16⁺ + λ de las líneas del plano 3 tienen vectores de norma 1
(`mixing_cosets`). En el plano 3 (T₃ y U₃ libres) siempre hay un punto invariante en el que un vector
(P′, p_L) con P′² = 1 y p_L² = 1 tiene p_R = 0: es una raíz mixta. Así que el lema R1011 no los cubre, y
a priori un marco mixto podría hacerlos 6A. R960\* lo descarta para estos dos testigos en **todos** los
marcos. Para otros modelos queda abierto (§7).

Confianza: **comprobado por código** (normas); **argumento físico** (existencia del punto realzado:
cuatro parámetros reales para dos condiciones).

## 7. R1015: el barrido de V\* con R960\*

Aplicamos R960\* a los 6998 modelos de V\* que pasan R960 (R963). Datos:
`tests/data/core66.json` (`scan`, `frames`); script `scripts/core66_scan.py`.

| giros locales 6A | modelos que pasan R960 | pasan R960\* |
|---|---|---|
| 1–3 | 1548 | 0 |
| 4 | 1495 | 38 |
| 5 | 952 | 22 |
| 6 | 1658 | 63 |
| 7 | 361 | 10 |
| 8 | 702 | 77 |
| 9 | 19 | 0 |
| 10 | 173 | 6 |
| 11 | 8 | 0 |
| **12** | **82** | **80** |
| total | 6998 | **296** |

* Pasan **296**, con N₀ ∈ {4, 8, 9, 12, 24} y det K ∈ {972, 243, 192, 108, 27}.
* **80 de los 82 modelos 12/12** pasan, y los 80 tienen un tipo común en W(R_A). Los 2 que fallan
  muestran, junto con los 56 que fallan R960, que **el filtro local no es suficiente**.
* **216 modelos pasan R960 y R960\* sin ser 12/12.** Por el lema R1011, solo pueden ser 6A con un
  marco mixto. Son exactamente los modelos en los que **la necesidad del filtro local sigue
  abierta**.
* **Marcos explícitos sin mezcla** (`trace_frame_candidates`, toro genérico, forma gauge 1²2¹3²6¹).
  Hay un w ∈ W(R_A) con Θ_{Λ_A^w} = G (hasta q³) en **76 de los 80** modelos 12/12. Los otros 4 tienen
  un tipo común, pero ningún w de forma genérica reproduce G. Podrían ser 6A solo en un punto realzado
  del toro, donde la red fija gana raíces del toro. Y en **13 modelos con 8/12** también hay un w con
  Θ_{Λ_A^w} = G, pero ningún tipo común. Por el lema R1011, ese w no puede ser un marco: la traza sobre
  V_{Λ_A} coincide, pero las trazas sobre los otros módulos V_{Λ_A+λ} no. Es exactamente la información
  que llevan los 12 giros locales (§8). **Ni siquiera R960 con un w explícito es suficiente.**
* **Familias:** el índice máximo de (3, 2) (R964) en los 296 es 0 (87), 1 (129) o 2 (80). Los 60 modelos
  con índice 3 de core-61 fallan todos R960\*. R966 se mantiene y se refuerza.

Confianza: **comprobado por código, exacto**.

## 8. R1016: la condición necesaria y suficiente, y el veredicto

**Condición necesaria y suficiente** (de la definición de R134 y del argumento de clases exteriores de
§4): θ̂ admite un marco 6A con P1 si y solo si existen

1. un punto de módulos μ invariante bajo θ (en Z6-II sobre SU(3)³: T₁, T₂, T₃, U₃);
2. un elemento w del grupo de Weyl de las raíces izquierdas R_Γ(μ) de Γ(A) en μ (las de G_A, las del
   toro y, si las hay, las mixtas), tal que σ = R·w tiene forma 2²3²6² sobre los 22 bosones internos;
3. una fase h con σ̂e^{2πih} conjugado a θ̂ en el grupo generado por las corrientes de R_Γ(μ).

Con P1, la fase es trivial sobre la red fija K = Γ(A)^σ. **Para marcos sin mezcla**, el punto 3
equivale a que las trazas de e^{2πiV·H} y de n_w·t coincidan en todos los módulos V_{Λ_A+λ}, con
λ ∈ Λ_A\*/Λ_A. La parte λ ∈ D16⁺/Λ_A es exactamente la información de los 12 giros locales (es su
transformada de Fourier), así que el filtro local es **una parte** de esta condición. La parte λ = 0
es R960 con w explícito (Θ_{Λ_A^w} = G). La prueba que hacemos (tipo común + red fija) es necesaria;
la conjugación exacta en G_A no la hemos programado.

**Veredicto.**

* **R960 no es suficiente** (R1012: 5 clases sin líneas). **R960 + R960\* tampoco** (4 clases).
* **El filtro local (core-57) no es suficiente** (58 de los 138 modelos de core-57 fallan R960 o
  R960\*). **Es necesario para los marcos sin mezcla** (R1011), y no se puede sustituir por la traza
  sobre V_{Λ_A}: 13 modelos 8/12 tienen un w ∈ W(R_A) con Θ_{Λ_A^w} = G, pero ningún marco sin mezcla. Que lo sea en general está abierto, y
  solo importa para los 216 modelos de §7.
* **Los testigos:** el 12/12 pasa todas las pruebas que sabemos hacer; los dos 6/12 no son 6A en ningún
  marco (R960\*); el casi acierto de R924 tampoco (R960, como ya decía R961).
* **Para la fenomenología:** los 296 modelos que quedan tienen como mucho 2 familias. El «no» de R966
  (V\* con líneas de Wilson discretas no da tres familias dentro de 6A) se mantiene con el criterio
  global, sea cual sea la respuesta en los 216.

**Lo que esto no dice.** No extrapolamos nada fuera de V\* con líneas de Wilson discretas sobre el toro
Z6-II SU(3)³ ≅ G2 × SU(3) × SO(4). No decimos nada sobre E8 × E8 (core-63), otras redes Z6-II no
factorizables (SU(6) × SU(2), SU(3) × SO(8)), otros orbifolds ni otras construcciones en 4D. Los 16
casi aciertos de R924 siguen con su problema de ruptura de SU(5), y además no son 6A (R961). Los marcos
mixtos (R913) quedan abiertos solo para los 216 modelos de §7.

Confianza: **argumento físico** sobre resultados comprobados por código.

## Siguiente paso

* **Marcos mixtos en los 216.** Construir Γ(A) en los puntos realzados del plano 3 (y de T₂ en el
  plano 2) en los que aparecen raíces mixtas, por ejemplo D16 + plano 3 → D18. Allí, R₃ = −1 es un
  elemento de Weyl interior, y el giro restringido a los 18 bosones es un desplazamiento (V, 0, 1/2). Hay
  que ver si tiene un tipo de W(R_Γ(μ)) de forma 2³3²6¹ (con los planos 1 y 2 genéricos).
* **La conjugación exacta en G_A** para los 80 modelos 12/12 (trazas en todos los V_{Λ_A+λ}). Así la
  condición necesaria pasaría a ser suficiente para los marcos sin mezcla.
* **Pruebas θ̂³ y θ̂²**: las 4 clases sin líneas con E_L(θ³) = 0 pasan R960 y R960\*. Una versión de
  R960\* para θ̂³ (red fija de rango 14, dependiente de T₂) podría separarlas.
* Aplicar R960\* a las clases E8 × E8 de core-63 y a P47 con sus líneas.

## Referencias

* B. Bakalov y V. G. Kac, arXiv:math/0402315 (automorfismos torcidos de VOA de red).
* C. Dong y K. Nagatomo, arXiv:math/9808088 (grupo de automorfismos de las VOA de red: Aut/Int y
  O(L)/W).
* V. G. Kac, *Infinite dimensional Lie algebras*, 3.ª ed., cap. 8 (automorfismos de orden finito).
* K. S. Narain, Phys. Lett. B169 (1986) 41; K. S. Narain, M. H. Sarmadi y E. Witten, Nucl. Phys.
  B279 (1987) 369 (líneas de Wilson en la red de Narain).
* L. E. Ibáñez, H. P. Nilles y F. Quevedo, Phys. Lett. B187 (1987) 25 (líneas de Wilson en orbifolds).
* J. H. Conway y N. J. A. Sloane, *Sphere packings, lattices and groups*, cap. 4 (series theta y
  fórmula de Poisson).
