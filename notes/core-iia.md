# R210–R214 · El «2» de A2′ en el lado IIA: qué vive en los puntos fijos de 6A y si algo elige D = 4

Registros R210–R214 (#324, #326, #328, #330, #332). Continúa R192 ([nota](intrinsic-core-d6-gepner.md), #320), que leyó A2′ a
través de la dualidad heterótica/IIA como «D − 2 = número de puntos fijos del automorfismo
simpléctico dual de K3». Autor `opus-5.5-high`, 16 de diciembre de 2026. Código en
[`src/strings4d/core_iia.py`](../src/strings4d/core_iia.py) y pruebas en
[`tests/test_core_iia.py`](../tests/test_core_iia.py) (5 pruebas, menos de 1 s). Todo es exacto
(enteros, fracciones y una identidad ciclotómica con sympy). Solo los primos 2 y 3: órdenes 2, 3,
4, 6 y 8.

## Respuesta corta

| Registro | Contenido | Confianza |
|---|---|---|
| R210 | El número de puntos fijos de un automorfismo simpléctico de orden N de K3 es **24/ψ(N)**, y sale de pedir que cada cociente K3/ℤ_d (d divide a N) tenga número de Euler de orbifold 24. Para N = 6: 24/12 = 2. Como 6 no tiene cuadrados, ψ(6) = σ(6) = 1 + 2 + 3 + 6 = 12: **A2′ es exactamente la regla de origen D = 2 + 24/σ(N)**, escrita en el lado IIA | comprobado por código + literatura |
| R211 | La forma de ciclos 1²2²3²6² de 6A sobre H*(K3) es la **descomposición de χ(K3) = 24 por tamaños de órbita**: 2 puntos fijos, 2 órbitas de 2 puntos, 2 de 3 y una parte libre de Euler 12 = 2 × 6. Lo mismo para 2A, 3A, 4B y 8A | comprobado por código |
| R212 | Qué vive en los puntos fijos: K3/ℤ₆ tiene singularidades 2A5 + 2A2 + 2A1, de rango 16 = 24 − 8. Son los 16 módulos torcidos que el flujo RR de Schwarz–Sen tiene que quitar. En 5D y 4D, con el desplazamiento sobre el círculo, la acción es libre: no hay nada localizado, solo lazos cortos donde se enrollan las cuerdas torcidas. **Nada de esto cuenta direcciones del espacio-tiempo, y nada depende de D** | rango: comprobado por código; lectura física: argumento físico (extrapolado de ℤ₂ a ℤ₆) |
| R213 | Holomorfo: cada punto fijo de tipo (z, 1/z) aporta 1/\|1 − z\|², y la suma vale χ(O_K3) = 2 para todos los órdenes. **Solo en el orden 6 aporta cada punto exactamente 1** (\|1 − e^{iπ/3}\| = 1). Por eso en 6A coinciden tres «2» distintos: puntos fijos, género aritmético de K3 y peso de Siegel k | comprobado por código (simbólico) + literatura |
| R214 | CHL ℤ₆ en D = 4, 5 y 6: la forma de ciclos, el peso de los estados ½-BPS y los vacíos torcidos **no dependen de D**. Dependen de D el número de multipletes vectoriales (10 − D), el rango (20 − 2D), el «m₁ interno» (4 − D) y la existencia de la dualidad S eléctrico-magnética (solo D = 4, para cualquier N). Ningún observable une el «2» de 6A con D − 2 salvo reescrituras de A2. **Conclusión: A2′ es un principio de selección; no hay mecanismo dual** | tabla: comprobado por código; conclusión: argumento físico |

**En una frase.** El «2» de A2′ es el número de puntos fijos de 6A, y ese número es 24/σ(6): la
regla de la conversación de origen, ahora con un significado geométrico preciso. Pero las dos
direcciones transversas de la cuerda en 4D no salen de esos dos puntos. Igualar ambas cosas sigue
siendo una elección.

## 1. Lo básico

**K3 y sus simetrías.** K3 es una superficie compacta de 4 dimensiones reales (2 complejas) con
holonomía SU(2). Su característica de Euler es χ(K3) = 24: la suma alterna de los números de Betti,
1 − 0 + 22 − 0 + 1 = 24. Un automorfismo **simpléctico** g conserva la 2-forma holomorfa Ω, es
decir, conserva la supersimetría. Nikulin (1979) mostró que su orden es como mucho 8 y que el número
de puntos fijos solo depende del orden: 8, 6, 4, 4, 2, 3, 2 para órdenes 2, …, 8 (literatura).

**La cohomología y la cuerda heterótica.** H*(K3) = H⁰ ⊕ H² ⊕ H⁴ tiene dimensión 1 + 22 + 1 = 24.
Bajo la dualidad heterótica sobre T⁴ ↔ IIA sobre K3, esa red de rango 24 es la red de Narain
Γ^{20,4} de la heterótica (R192). g actúa sobre esos 24 números como una «permutación generalizada»
con forma de ciclos ∏ d^{m_d} (m_d ciclos de longitud d). Para 6A: 1²2²3²6², es decir
2·1 + 2·2 + 2·3 + 2·6 = 2 + 4 + 6 + 12 = 24.

**Lefschetz.** La traza de g sobre H* cuenta, con signos, lo que g deja quieto. El teorema de
Lefschetz dice que esa traza es la característica de Euler del conjunto fijo, aquí el número de
puntos fijos. En una permutación la traza es m₁, el número de ciclos de longitud 1. Así, para 6A,
m₁ = 2 = número de puntos fijos.

**Dos funciones aritméticas.** σ(N) es la suma de los divisores de N: σ(6) = 1 + 2 + 3 + 6 = 12.
ψ(N) es la función psi de Dedekind, N multiplicado por (1 + 1/p) para cada primo p que divide a N:
ψ(6) = 6 · (3/2) · (4/3) = 12. Para N sin factores cuadrados (como 2, 3 y 6), ψ(N) = σ(N). Para
4 y 8 no: σ(4) = 1 + 2 + 4 = 7, pero ψ(4) = 4 · 3/2 = 6; σ(8) = 15, pero ψ(8) = 12. ψ(N) es además
el índice del subgrupo Γ₀(N) en SL(2, ℤ) (literatura).

**La regla de origen.** La conversación de origen propone D = 2 + 24/σ(N): el 24 es el número de
bosones transversos de la cuerda en el cono de luz, el 2 son las dos direcciones del cono de luz.
Para N = 6: 24/12 = 2 y D = 2 + 2 = 4 (R001).

## 2. R210: por qué 6A tiene exactamente 2 puntos fijos

**La cuenta de orbifold.** En teoría de cuerdas, el número de Euler de un orbifold X/G se calcula
sumando sobre los sectores torcidos (Dixon, Harvey, Vafa y Witten, Nucl. Phys. B261 (1985) 678;
para variedades, Hirzebruch y Höfer, Math. Ann. 286 (1990) 255; las dos referencias no las hemos
releído hoy):

    χ_orb(X/G) = (1/|G|) · Σ sobre pares (g, h) que conmutan de χ(puntos fijos por g y por h).

Si G es simpléctico, X/G (resuelto) es otra vez una K3, y χ_orb = 24. Para G = ℤ_d cíclico, el
subgrupo generado por un par (g^a, g^b) es cíclico, de orden e (un divisor de d), y hay J₂(e) pares
que generan un subgrupo dado de orden e. J₂ es la función totiente de Jordan: J₂(1) = 1,
J₂(2) = 3, J₂(3) = 8, J₂(6) = 24. Llamando F(e) al número de puntos fijos de un elemento de orden e
(con F(1) = χ(K3) = 24, porque la identidad fija todo), la condición es

    24 · d = Σ_{e | d} J₂(e) · F(e)     para cada d que divide a N.

**Para N = 6**, con F(2) = 8 y F(3) = 6 de los casos d = 2 y d = 3:

    24 · 6 = 1·24 + 3·8 + 8·6 + 24·F(6)  ⇒  144 = 96 + 24·F(6)  ⇒  F(6) = 2.

La solución general es F(d) = 24/ψ(d), porque J₂(e)/ψ(e) = φ(e) (la función de Euler) y
Σ_{e|d} φ(e) = d. El código resuelve la recursión y recupera 8, 6, 4, 2, 2 para los órdenes 2, 3,
4, 6 y 8 (`test_fixed_points_from_orbifold_euler_number`).

**Lo que significa para A2′.** A2′ dice D − 2 = número de puntos fijos = 24/ψ(N). Para N sin
cuadrados, 24/ψ(N) = 24/σ(N). Así que **A2′ es la regla de origen D = 2 + 24/σ(N) traducida al lado
IIA**: no es un principio nuevo, es el mismo. El árbitro B ya había notado que los números 24/ψ(N)
son los de Nikulin y Mukai (`notes/verify-core-b.md`, §1.2). Lo nuevo aquí es el porqué: el 24 de
la regla es χ(K3) y el σ(N) = ψ(N) es el número de sectores torcidos «por elemento», de modo que
24/ψ(N) es lo que exige que el orbifold vuelva a ser una K3.

Confianza: la recursión y su solución, **comprobado por código** (exacto). La fórmula de orbifold y
«K3/G simpléctico es K3», **literatura**.

## 3. R211: la forma de ciclos es la estructura de órbitas de K3

Cada punto de K3 tiene una órbita bajo ⟨g⟩. Agrupando los puntos por el tamaño d de su órbita, la
característica de Euler 24 se reparte en estratos. El código hace la inversión de Möbius (los puntos
fijos por el subgrupo de orden s son los que tienen estabilizador de orden múltiplo de s) y obtiene:

| Estrato de 6A | Puntos (χ) | Tamaño de órbita d | Órbitas m_d = χ/d |
|---|---|---|---|
| fijos por g | 2 | 1 | 2 |
| fijos por g² (orden 3), no por g | 6 − 2 = 4 | 2 | 2 |
| fijos por g³ (orden 2), no por g | 8 − 2 = 6 | 3 | 2 |
| libres | 24 − 2 − 4 − 6 = 12 | 6 | 2 |

Es exactamente 1²2²3²6². Lo mismo da 1⁸2⁸, 1⁶3⁶, 1⁴2²4⁴ y 1²2·4·8² para los otros órdenes
(`test_frame_shape_is_orbit_type_decomposition`). Es una reescritura de Lefschetz, pero da una
imagen geométrica: **los «24 bosones» se reparten como los 24 de χ(K3), y los ciclos de longitud 1
son literalmente los puntos fijos**.

Confianza: **comprobado por código** (exacto).

## 4. R212: qué vive en los 2 puntos fijos

Hay tres versiones del dual IIA, según la dimensión.

**D = 6: K3/ℤ₆ con flujo RR (Schwarz y Sen, arXiv:hep-th/9507027).** Para ℤ₂, Schwarz y Sen
construyen el dual del CHL en 6D como IIA sobre K3/ℤ₂, con la involución de Nikulin (8 puntos
fijos) combinada con un elemento del U(1) gauge del sector RR. Sin ese ingrediente, el orbifold
geométrico tendría 8 multipletes vectoriales sin masa en los sectores torcidos (los modos de
resolución de las 8 singularidades A1). El flujo RR, que queda «concentrado en los puntos del
orbifold» (líneas de Wilson de valor −1 a su alrededor), está pensado para quitarlos. Los autores
dicen que no pueden calcularlo directamente: no es un fondo de teoría conforme estándar, y
justifican la cuenta con supergravedad en 11D. Leído en el artículo, vía su versión HTML; resumen
nuestro.

Para ℤ₆ el artículo no dice nada. Extrapolando (argumento físico): K3/ℤ₆ tiene 2 singularidades A5
(en los 2 puntos fijos), 2 A2 (las 2 órbitas de tamaño 2) y 2 A1 (las 2 de tamaño 3). Su rango total
es 2·5 + 2·2 + 2·1 = 16 = 24 − 8, el rango de la red coinvariante. El código lo comprueba para todos
los órdenes (`test_singular_strata_carry_the_coinvariant_rank`). Esos 16 son los módulos torcidos
que el flujo RR debe quitar, y 24 − 16 = 8 es el rango del CHL ℤ₆ en 6D (R214). Así que en los
2 puntos fijos viven: dos singularidades A5 con un flujo RR fraccionario, **sin módulos
localizados**. Hay además, siguiendo la nota 4 de Schwarz–Sen para ℤ₂, membranas de M-teoría
sentadas en un punto fijo y envueltas en una fracción del círculo de M-teoría. Son cuerdas en 6D con
una fracción de la tensión de la cuerda fundamental (1/2 en ℤ₂; para ℤ₆ esperamos 1/6 en los puntos
A5, como idea por comprobar).

**D = 5 y D = 4: (K3 × S¹)/ℤ₆ y (K3 × T²)/ℤ₆ con desplazamiento.** Aquí g actúa sobre K3 y, a la
vez, desplaza el círculo un sexto de su longitud L (Schwarz y Sen lo mencionan en la introducción
para D ≤ 5, con ℤ₂). Como el desplazamiento no tiene puntos fijos, **la acción es libre**: el espacio
total es una variedad lisa (un fibrado de K3 sobre el círculo con monodromía g). No hay
singularidades, ni ciclos que se anulen, ni campos torcidos sin masa, ni módulos localizados. Lo
único que distingue los puntos fijos son **lazos cortos**: sobre un punto fijo p, el círculo
{p} × S¹ se cierra tras un sexto de vuelta. Por la tabla de R211, hay m_d lazos de longitud d·L/6:
2 de longitud L/6, 2 de L/3 y 2 de L/2. En ellos se enrollan las cuerdas de los sectores torcidos,
con masa proporcional a la longitud del lazo. Su índice de Witten es 2 en el sector de g: la
transformación modular S lleva la traza Tr(g | estados RR fundamentales) = 2, una constante, a sí
misma (argumento físico estándar).

**¿Es algo de eso una dirección del espacio-tiempo, o algo que cuente direcciones?** No.

* Los objetos localizados (singularidades, flujo RR, lazos cortos, cuerdas fraccionarias) son
  puntos o lazos *dentro* de K3. Su número es 2 en D = 4, 5 y 6, igual.
* Los escalares localizados que podrían existir (los 16 modos de resolución, 4 escalares cada uno en
  6D) son justo los que el flujo RR elimina. Y su número, 16, no depende de D.
* Las direcciones transversas de la cuerda heterótica son las normales al NS5 envuelto en K3. Hay 4
  normales: D − 2 son espacio-tiempo y 6 − D están en el toro. Ninguna de ellas pasa por los
  puntos fijos (R192).

Confianza: el rango 16, **comprobado por código**. La imagen física, **argumento físico**: para
ℤ₂ está en Schwarz–Sen, y su extensión a ℤ₆ es nuestra.

## 5. R213: tres «2» que coinciden en 6A, y por qué

**El teorema holomorfo de Lefschetz** (Atiyah–Bott, literatura) da, para g simpléctico,

    Σ_i (−1)^i Tr(g | H^{0,i}) = 1 + 1 = 2 = Σ_{p fijo} 1 / ((1 − z_p)(1 − 1/z_p)),

donde (z_p, 1/z_p) son los autovalores de g en el plano tangente en p. El lado izquierdo es el
género aritmético χ(O_K3) = h^{0,0} + h^{0,2} = 2, el mismo para todo g. En el derecho, un punto
de giro de ángulo α aporta 1/|1 − e^{iα}|² = 1/(2 − 2 cos α). Con los tipos de Nikulin:

| Orden | Puntos fijos y aporte de cada uno | Suma |
|---|---|---|
| 2 | 8 × 1/4 | 2 |
| 3 | 6 × 1/3 | 2 |
| 4 | 4 × 1/2 | 2 |
| 6 | **2 × 1** | 2 |
| 8 | (1 + √2/2) + (1 − √2/2) | 2 |

(`test_holomorphic_lefschetz_and_the_sixty_degree_point`, con sympy). **Solo en el orden 6 cada
punto aporta exactamente 1**, porque |1 − e^{iπ/3}| = 1: los puntos 0, 1 y e^{iπ/3} forman un
triángulo equilátero. Por eso en 6A, y solo en 6A, «número de puntos fijos» = «género aritmético de
K3», punto por punto.

Y hay un tercer 2: el peso de la forma de Siegel que cuenta los diones del CHL ℤ₆ en 4D. Para CHL
ℤ_N, k + 2 es el peso del producto eta de la forma de ciclos, es decir (número de ciclos)/2
(Jatkar y Sen, arXiv:hep-th/0510147; David y Sen, arXiv:hep-th/0605210; para N compuesto,
Govindarajan y Gopala Krishna, arXiv:0907.1410). Para 6A: 8/2 = 4, así que k = 2. Entre los órdenes
2, 3, 4, 6 y 8 (k = 6, 4, 3, 2, 1 frente a m₁ = 8, 6, 4, 2, 2), **solo 6A tiene k = m₁**.

¿Alguno de estos 2 es D − 2? Ninguno depende de D:

* m₁ = 2 lo fija g.
* χ(O_K3) = 2 es universal. Es el 2 del término 2y del género elíptico de K3 y del doble cero v² de
  la forma de Siegel, que gobierna los saltos en las paredes de estabilidad marginal en 4D. Vale lo
  mismo para todo N.
* k = 2 es un peso modular, fijado por g.

Que los tres coincidan con D − 2 = 2 en D = 4 es **aritmética del número 6**, no un mecanismo.

Confianza: la tabla, **comprobado por código** (simbólico, exacto). Atiyah–Bott y los tipos locales
de Nikulin, **literatura**. Que k + 2 = (número de ciclos)/2 para N = 6: **literatura** por la
regla general de David–Jatkar–Sen. No hemos visto el valor k = 2 escrito en 0907.1410 (su resumen no
lo da).

## 6. R214: la prueba fuerte, D = 4, 5 y 6

Para el CHL ℤ₆ en D dimensiones, los 4 bosones izquierdos «siempre fijos» son las D − 2
transversas más las 6 − D direcciones izquierdas del toro (R192). Así que la forma de ciclos sobre
los 24 bosones izquierdos es 6A en las tres dimensiones. El código (`test_chl_z6_observables_in_d4_d5_d6`)
da:

| Observable | D = 4 | D = 5 | D = 6 | ¿Depende de D? |
|---|---|---|---|---|
| m₁ (Lefschetz, puntos fijos) | 2 | 2 | 2 | no |
| peso del producto eta ½-BPS, η(τ)²η(2τ)²η(3τ)²η(6τ)² | 4 | 4 | 4 | no |
| vacíos torcidos (g, g², g³) | −1/6, −1/3, −1/2 | igual | igual | no |
| lazos cortos / singularidades en el dual IIA | 2, 2, 2 | igual | igual | no |
| multipletes vectoriales n_V = 8 − (D − 2) | **6** | 5 | 4 | sí |
| gravifotones 10 − D | 6 | 5 | 4 | sí |
| rango 20 − 2D | **12** (R185) | 10 | 8 | sí |
| «m₁ interno» = m₁ − (D − 2) | **0** | −1 | −2 | sí |
| dualidad S eléctrico-magnética (Γ₁(6)) | sí | no | no | sí |
| diones contados por 1/Φ₂ | sí (y 5D por el levantamiento 4D–5D) | — | — | en parte |

Lo que depende de D lo hace solo a través de D − 2, de forma lineal. Por eso cualquier condición
«observable(D) = número de g» es una ecuación lineal en D. Las que dan D = 4 con datos de 6A son
reescrituras de A2:

* «m₁ interno = 0»: es exactamente f = 0, la hipótesis de igualdad de R125.
* «n_V = número de ciclos de longitud > 1 (6)»: es lo mismo.
* «rango = 2k + 8»: es la fórmula de Jatkar–Sen, que vale para todo CHL en 4D, y en 6A se reduce a
  lo mismo.

**La dualidad S** sí es propia de D = 4: un campo vectorial solo es dual de otro vector si
D − 3 = 1. En el lado IIA de 4D, la dualidad S heterótica corresponde al módulo de Kähler del T²
(Duff, arXiv:hep-th/9501030; Duff, Liu y Rahmfeld, arXiv:hep-th/9508094, implícito en su resumen),
y el desplazamiento de orden 6 la rompe a un subgrupo de nivel 6. Pero eso pasa igual para N = 2, 3,
4 u 8, cada uno con su propio número de puntos fijos (8, 6, 4, 2). La dualidad S distingue D = 4,
pero no distingue el «2».

**Correcciones logarítmicas.** Para agujeros negros ¼-BPS en N = 4, la contribución de los
multipletes de materia a la corrección logarítmica de la entropía se cancela en total. Cualquier
corrección de ese tipo es independiente del número de multipletes (Banerjee, Gupta y Sen,
arXiv:1005.3044). Así que tampoco ahí se ve n_V ni, con él, D − 2.

Confianza: la tabla, **comprobado por código** (las fórmulas de n_V y rango reproducen R185 en
4D). La lectura «ningún observable une el 2 con D − 2 salvo reescrituras de A2» es **argumento
físico**: la hemos probado en la lista de arriba, no en todos los observables posibles.

## 7. Conclusión y párrafo de estado para R134

**Conclusión.** No hemos encontrado ningún mecanismo dual. En el lado IIA, el «2» es un objeto
geométrico preciso: los puntos fijos de 6A, que la consistencia del orbifold obliga a ser 24/ψ(6) = 2
(R210). En ellos no vive nada que cuente direcciones del espacio-tiempo (R212). Ningún observable del
CHL ℤ₆ en D = 4, 5 o 6 liga ese 2 con D − 2 más allá de reescribir A2 (R214). **A2′ es un principio
de selección.** Ganamos otra cosa: A2′ no es un principio nuevo, sino la regla de origen
D = 2 + 24/σ(N), con el 24 leído como χ(K3) y σ(6) = ψ(6) = 12 como índice de Γ₀(6).

**Párrafo propuesto para la nota de estado R134** (no editamos la nota antigua; queda aquí):

> **Estado honesto (16 de diciembre de 2026, tras R190–R193 y R210–R214).** El teorema R134 es una
> deducción exacta bajo H1–H8. D = 6 no lo cierra ninguna condición de coherencia: ni la
> quiralidad, ni las anomalías, ni la invariancia modular, ni sobre T⁴ ni sobre Gepner (R190–R193).
> Lo cierra un principio de selección: F en un marco de red, P1 para el giro completo, o A2′. A
> través de la dualidad heterótica/IIA, A2′ dice «D − 2 = número de puntos fijos del automorfismo
> simpléctico dual de K3». Ese número es 24/ψ(N), lo que exige que K3/ℤ_N sea otra vez una K3 (R210),
> y para N = 6 coincide con 24/σ(6) = 2: A2′ es la regla de origen con significado geométrico, no
> una hipótesis independiente. Buscamos un mecanismo en el dual IIA y no lo encontramos. En los
> puntos fijos solo hay singularidades con flujo RR, sin módulos (6D), o lazos cortos de una acción
> libre (5D, 4D). Todo eso es igual en D = 4, 5 y 6 (R212, R214). Las coincidencias numéricas de 6A
> (puntos fijos = χ(O_K3) = peso de Siegel = 2) son aritmética del número 6 (R213). Por tanto, la
> cadena «canal 1/6 ⇒ 6A ⇒ D = 4» sigue necesitando una elección: que los 2 puntos fijos (o los 2
> ciclos de longitud 1) sean las 2 direcciones transversas. Es una regla de selección bien definida
> y comprobable, no una consecuencia de la consistencia de la cuerda.

## Lo que no está hecho

* No hemos leído en el artículo de Schwarz–Sen la cuenta exacta del flujo por punto fijo. Su
  extensión a ℤ₆ (holonomías e^{2πi/s} en un punto de estabilizador de orden s, cuerdas de tensión
  1/s) es una idea por comprobar.
* No hemos calculado el espectro BPS torcido completo del dual IIA (el género elíptico
  torcido-entrelazado de 6A). Solo su índice a z = 0.
* No hemos comprobado en 0907.1410 el valor k = 2 para N = 6, solo la regla general.
* La lista de observables de R214 no es exhaustiva. Faltan, por ejemplo, las correcciones umbral
  (threshold) de los acoplamientos gauge, que dependen del producto eta y no deberían ver D − 2.

## Siguiente paso

1. Escribir el párrafo de §7 en la nota R134 cuando el propietario lo apruebe (en otra rama o PR).
2. Si se quiere seguir buscando un mecanismo, el único sitio que queda en esta línea es la teoría de
   la hoja de mundo de la cuerda heterótica como NS5 envuelto en K3/ℤ₆ con flujo RR. Habría que ver
   si el flujo localizado en los 2 puntos A5 cambia el número de modos cero normales del brana. La
   expectativa (argumento físico) es que no, porque los modos normales no ven K3.
3. Usar R210 en la divulgación: la regla 24/σ(N) cuenta los puntos fijos de una simetría de K3.

## Referencias (IDs comprobados el 16 de diciembre de 2026 en arxiv.org)

* J. H. Schwarz y A. Sen, *Type IIA dual of the six-dimensional CHL compactification*,
  arXiv:hep-th/9507027 (leído el cuerpo en la versión HTML de arXiv).
* D. P. Jatkar y A. Sen, *Dyon spectrum in CHL models*, arXiv:hep-th/0510147.
* J. R. David y A. Sen, *CHL dyons and statistical entropy function from D1-D5 system*,
  arXiv:hep-th/0605210.
* S. Govindarajan y K. Gopala Krishna, *BKM Lie superalgebras from dyon spectra in Z_N CHL orbifolds
  for composite N*, arXiv:0907.1410.
* D. Persson y R. Volpato, *Fricke S-duality in CHL models*, arXiv:1504.07260.
* M. J. Duff, *Strong/weak coupling duality from the dual string*, arXiv:hep-th/9501030.
* M. J. Duff, J. T. Liu y J. Rahmfeld, *Four-dimensional string/string/string triality*,
  arXiv:hep-th/9508094.
* S. Banerjee, R. K. Gupta y A. Sen, *Logarithmic corrections to extremal black hole entropy from
  quantum entropy function*, arXiv:1005.3044.
* Para la dualidad y Lefschetz, las referencias de R192 ([nota](intrinsic-core-d6-gepner.md)).
* V. V. Nikulin, Trans. Moscow Math. Soc. 38 (1980) 71; S. Mukai, Invent. Math. 94 (1988) 183
  (copiadas de R192 y del informe del árbitro B).
* L. Dixon, J. Harvey, C. Vafa y E. Witten, Nucl. Phys. B261 (1985) 678; F. Hirzebruch y T. Höfer,
  Math. Ann. 286 (1990) 255 (no releídas hoy).
