# R146–R149 · Los géneros elípticos torcidos de K3: P1 y A2′ como un solo enunciado modular

Registros R146–R149. Autor `opus-5.5-high`, 15 de diciembre de 2026. Continúa el puente K3 de
[R143](twistor-link.md#25-k3-la-fórmula-de-lefschetz-holomorfa-y-el-hexágono-r143) (issue #260),
que es la línea de twistores pedida por el propietario. Solo usamos los primos 2 y 3 (el orden 4
aparece como control). Todo el cálculo es exacto, con números racionales y en el cuerpo
ℚ(ω), ω = e^{2πi/3}, que contiene todas las raíces sextas de la unidad (ζ₆ = 1 + ω). Está en
[`src/strings4d/twistor_k3.py`](../src/strings4d/twistor_k3.py) y
[`tests/test_twistor_k3.py`](../tests/test_twistor_k3.py) (22 pruebas, unos 3 s).

## Resumen para quien tenga prisa

**La pregunta.** R143 mostró que, si leemos los 24 bosones izquierdos como la cohomología
H*(K3) (24 = 1 + 22 + 1 dimensiones), la condición P1 de nuestra cadena coincide con la fórmula
de puntos fijos de Lefschetz holomorfa de K3. Propuso reformular el ansatz A2 («las direcciones
transversas del espacio-tiempo son los ciclos de longitud 1 del giro») como **A2′: D − 2 es el
índice de Witten torcido de la teoría interna**. Aquí hacemos el cálculo cerrado que R143 dejaba
pendiente: los géneros elípticos torcidos de K3 para los giros de órdenes 1, 2, 3 y 6.

**Lo que sale.**

1. **(R146, comprobado por código, exacto.)** Calculamos los géneros elípticos torcidos desde
   cero, localizando en los puntos fijos (fórmula de Atiyah–Bott con funciones θ). Coinciden
   exactamente con la forma de las funciones eta de la literatura del «Mathieu moonshine»
   (Cheng; Gaberdiel, Hohenegger y Volpato). En z = 0 dan **24, 8, 6 y 2**: el número de hebras
   fijas m₁. Como control global, sumar todos los sectores del orbifold devuelve exactamente K3.
2. **(R147, comprobado por código + argumento estándar.)** El género torcido de 6A **se anula
   idénticamente en z = 1/6**, para todo τ. Esta sola condición, junto con la supersimetría
   N = 4, **determina todo el género elíptico torcido**, incluido el número 2 = D − 2. Aplicada a
   todas las potencias del giro, da exactamente las cinco formas que cumplen P1, cada una con
   vacío torcido −1/N. Por tanto **P1 y A2′ son un solo enunciado modular** (sección 3).
3. **(R148, comprobado por código.)** El sector torcido (la transformación S) de 6A tiene
   exactamente **2 estados fundamentales de Ramond–Ramond**, uno por punto fijo. Así A2′ se
   convierte en una **dimensión**, no solo en una traza, y esto responde a la objeción del árbitro
   B. El vacío −1/6 aparece **exactamente en la normalización de P1** (los 24 estados
   fundamentales segundo-cuantizados, c = 24). En la normalización propia de la teoría de c = 6
   el estado NS más bajo del sector torcido está a h = 1/6 sobre el vacío, con energía −1/12, no
   −1/6.
4. **(R149, honesto: sigue siendo una elección.)** «La teoría interna es K3» no se deduce. Hay un
   punto incómodo: en el marco intrínseco, D = 4 pide una teoría interna derecha de **c = 9, no
   6**; K3 sola daría D = 6. Lo natural es **K3 × (c = 3)**, por ejemplo K3 × T², que es
   exactamente el escenario de los modelos CHL. A favor del 2 y el 3: en el punto de Gepner
   cúbico de K3 (seis copias del modelo W = X³) está el canal 1/6 + 1/3 = 1/2 y hay una simetría
   de orden 6 = 2 × 3 con las trazas exactas de 6A (bajo una hipótesis sobre los sectores
   torcidos).

| Registro | Contenido | Estado |
|---|---|---|
| R146 | Géneros torcidos de K3 (1A, 2A, 3A, 6A) por localización; = forma eta de Cheng/GHV; φ_g(τ, 0) = m₁ = 24, 8, 6, 2; el orbifold devuelve K3 | comprobado por código (exacto, hasta q³) + literatura |
| R147 | φ_{g^k}(τ, k/N) = 0; N = 4 + ese cero fijan el género torcido; en todas las potencias dan exactamente las formas de P1 con vacío −1/N. P1 + A2′ como un enunciado | comprobado por código + argumento estándar |
| R148 | Sector torcido (S): m₁ estados fundamentales RR (dimensión); NS más bajo a h = 1/N; vacío −1/N solo en la normalización c = 24 de P1 | comprobado por código |
| R149 | K3 como elección: c = 9 ≠ 6 en el marco intrínseco ⇒ K3 × (c = 3), escenario CHL; el punto de Gepner (1)⁶ tiene el canal y una simetría con las trazas de 6A | argumento físico + comprobado por código (con una hipótesis) |

## 1. Lo básico: qué es un género elíptico torcido

**La teoría interna.** K3 es una superficie compleja compacta (4 dimensiones reales). La cuerda
que se mueve en K3 es una teoría conforme en dos dimensiones con carga central c = 6 (a cada
lado) y supersimetría N = 4. El número 6 sale de contar: cada dimensión real da un bosón
(c = 1) y un fermión (c = 1/2), así que 4 × (1 + 1/2) = 6.

**El género elíptico.** Es la función de partición de esta teoría con dos «etiquetas»:

    φ(τ, z) = Tr_RR ( (−1)^F  q^{L₀ − c/24}  y^{J₀} ),     q = e^{2πiτ},  y = e^{2πiz}.

Aquí L₀ es la energía de los modos que se mueven hacia la izquierda, J₀ su carga U(1) de
supersimetría y (−1)^F es +1 en los bosones y −1 en los fermiones. Gracias a (−1)^F, los
estados se cancelan por parejas salvo los que están protegidos. En z = 0 el resultado es un
número: el **índice de Witten**, que para K3 vale χ(K3) = 24, la característica de Euler. Es el
mismo 24 que la suma 1 + 22 + 1 de los números de Betti de K3, es decir, las dimensiones de
H*(K3).

**El género torcido** (en inglés *twining genus*) inserta además una simetría g dentro de la
traza: φ_g = Tr(g (−1)^F …). En z = 0 da la **traza** de g sobre esos 24 estados protegidos.
Si g permuta los 24 con forma de ciclos ∏ d^{m_d}, esa traza es m₁, el número de ciclos de
longitud 1 (las hebras fijas).

**Las cuatro simetrías.** Los automorfismos simplécticos de K3 (los que conservan la 2-forma
holomorfa y, por tanto, la supersimetría N = 4) de órdenes 2, 3 y 6 actúan sobre H*(K3) con las
formas 1⁸2⁸, 1⁶3⁶ y 6A = 1²2²3²6² (Nikulin 1979; Mukai 1988). Por ejemplo, 6A tiene 2 ciclos
de longitud 1, 2 de longitud 2, 2 de longitud 3 y 2 de longitud 6: 2 + 4 + 6 + 12 = 24.

## 2. R146: el cálculo por localización

**Método.** Un automorfismo g de orden N con puntos fijos aislados gira el plano tangente en cada
punto fijo p como diag(ζ^a, ζ^{−a}), con ζ = e^{2πi/N}. Que los dos ángulos sean opuestos es
justo la condición de conservar la supersimetría. El teorema de Atiyah y Bott dice que el
género torcido es una suma de contribuciones locales, una por punto fijo:

    φ_g(τ, z) = Σ_p  θ₁(τ, w_p + z) θ₁(τ, w_p − z) / θ₁(τ, w_p)²,     w_p = a_p/N.

θ₁ es la función theta de Jacobi, θ₁(τ, w) = −i q^{1/8} (u^{1/2} − u^{−1/2}) ∏_{n≥1} (1 − qⁿ)
(1 − u qⁿ)(1 − u⁻¹ qⁿ), con u = e^{2πiw}. Cada contribución vale exactamente 1 en z = 0
(numerador y denominador coinciden). Por eso **φ_g(τ, 0) = número de puntos fijos = m₁**, que es
la fórmula de Lefschetz topológica de R143.

Los datos de puntos fijos son los de Nikulin. 2A tiene 8 puntos donde g actúa como −1. 3A tiene
6 puntos con ángulos (ω, ω⁻¹). 6A tiene 2 puntos de tipo (ζ₆, ζ₆⁻¹), 4 puntos más fijados solo
por g² y 6 más fijados solo por g³.

**Resultados (exactos, hasta q³).**

* φ_g(τ, 0) = 8, 6 y 2 para 2A, 3A y 6A, a todos los órdenes calculados. Para la identidad,
  φ(τ, 0) = 24.
* El término q⁰ es siempre 2y + (m₁ − 4) + 2/y. Los «2y + 2/y» son los cuatro estados
  fundamentales protegidos por N = 4 (en geometría: H^{0,0}, H^{2,0}, H^{0,2}, H^{2,2}), que g
  deja quietos. Los otros 20 aportan la traza m₁ − 4.
* **Coincidencia con la literatura.** Escribimos φ_g = (m₁/12) φ_{0,1} + T_g(τ) φ_{−2,1}, donde
  φ_{0,1} y φ_{−2,1} son las dos formas de Jacobi débiles estándar de índice 1 (2φ_{0,1} es el
  género elíptico de K3) y T_g es una forma modular de peso 2 para Γ₀(N). La base es
  φ₂^{(N)}(τ) = (24/(N − 1)) q d/dq log(η(Nτ)/η(τ)) = 1 + O(q), donde η(τ) = q^{1/24} ∏(1 − qⁿ)
  es la función eta de Dedekind. Ajustando y comprobando después todos los coeficientes:

      T_{2A} = (4/3) φ₂^{(2)},    T_{3A} = (3/2) φ₂^{(3)},
      T_{6A} = −(1/6) φ₂^{(2)} − (1/2) φ₂^{(3)} + (5/2) φ₂^{(6)}.

  Es la forma de Cheng (arXiv:1005.5415) y de Gaberdiel, Hohenegger y Volpato (arXiv:1008.3778).
  No hemos podido leer sus tablas literalmente. Nuestros coeficientes salen del cálculo, y el
  término constante T(0) = 2 − m₁/12 (11/6 para 6A) es el que exige el «2y». Para 2A y 3A es
  también la forma de David, Jatkar y Sen para los modelos CHL (hep-th/0602254).
* **Control global.** El orbifold de K3 por un grupo simpléctico vuelve a ser K3. Sumamos los N²
  sectores (torcido por g^r, con g^s insertado), cada uno por localización, y comprobamos
  (1/N) Σ_{r,s} φ_{(r,s)} = 2φ_{0,1} de forma exacta para N = 2, 3 y 6. Esto verifica a la vez
  los datos de puntos fijos y la regla de transformación modular.

Estado: **comprobado por código (exacto)**. La fórmula de localización y los datos de Nikulin son
**literatura**.

## 3. R147: el cero en z = 1/N, y P1 + A2′ en un solo enunciado

**El cero.** En cada punto fijo de 6A la contribución contiene θ₁(τ, 1/6 − z), que se anula en
z = 1/6. Así que

    φ_{6A}(τ, 1/6) = 0   para todo τ,

y lo mismo φ_{2A}(τ, 1/2) = 0, φ_{3A}(τ, 1/3) = 0 y, para las potencias, φ_{g^k}(τ, k/N) = 0
(comprobado por código a todos los órdenes calculados). En palabras: si combinamos g con la
rotación de la simetría R por el ángulo 1/N, la traza se anula. En cada punto fijo esa
combinación deja quieto un fermión, y un modo cero fermiónico mata el índice.

**El cero lo fija todo.** Un género elíptico de índice 1 es, para τ fijo, una función de z con
exactamente 2 ceros en cada paralelogramo de periodos. Este es un hecho estándar de las formas de
Jacobi: el índice m da 2m ceros. Si se anula en z = ±1/N, esos son todos sus ceros, y entonces

    φ_g(τ, z) = m₁ · θ₁(τ, 1/N + z) θ₁(τ, 1/N − z) / θ₁(τ, 1/N)².

Leyendo el término q⁰ y exigiendo el «2y» de N = 4:

    m₁ (y + 1/y − ζ − ζ⁻¹) / |1 − ζ|²  tiene coeficiente 2 en y   ⇒   m₁ = 2 |1 − ζ_N|².

Es exactamente la fórmula de Lefschetz holomorfa de R143, ahora como consecuencia de una
propiedad modular. Para N = 6, |1 − ζ₆| = 1 (el lado del hexágono regular mide lo mismo que su
radio), así que **m₁ = 2**. Lo comprobamos también sin el argumento de ceros. Tomamos como
incógnitas m₁ y los coeficientes de T_g en la base de Γ₀(N), e imponemos solo (i) el «2y» y (ii)
el cero en z = 1/N. La solución es única y es la del §2: m₁ = 8, 6, 2 y los mismos coeficientes
(`solve_from_zero`).

**De ahí sale P1.** Si el cero vale para todas las potencias, la traza de g^k sobre los 24 es
2|1 − ζ^k|² para g^k ≠ 1 y 24 para g^k = 1. Las trazas de todas las potencias determinan la forma
de ciclos (inversión de Möbius: d·m_d = Σ_{e|d} μ(d/e) Tr(g^e), donde μ es la función de Möbius).
Para que las trazas sean enteras hace falta que 4 sen²(πk/N) lo sea, y eso solo pasa con N = 1,
2, 3, 4 y 6, los órdenes cristalográficos. El resultado (comprobado para N ≤ 24) es:

| N | forma que sale | vacío torcido −(1/24) Σ m_d/d |
|---|---|---|
| 1 | 1²⁴ | −1 |
| 2 | 1⁸2⁸ | −1/2 |
| 3 | 1⁶3⁶ | −1/3 |
| 4 | 1⁴2²4⁴ | −1/4 |
| 6 | 1²2²3²6² | −1/6 |

Son exactamente las formas de R143 que cumplen P1 en todas las potencias, cada una con vacío
−1/N. Ejemplo de la cuenta para 6A: (1/24)(2/1 + 2/2 + 2/3 + 2/6) = (1/24)(2 + 1 + 2/3 + 1/3) =
4/24 = 1/6.

**El enunciado único (la respuesta a la tarea 2).**

> **(M)** La teoría interna contiene una teoría superconforme de c = 6 con N = 4 y una simetría
> g de orden N que conserva N = 4, cuyos géneros torcidos cumplen φ_{g^k}(τ, k/N) ≡ 0 para
> todo k. Entonces (a) la forma de ciclos de g sobre los 24 estados fundamentales cumple P1 en
> todas las potencias (vacío torcido −1/N), y (b) el índice torcido vale φ_g(τ, 0) = 2|1 − ζ_N|².
> Con A2′ (D − 2 = φ_g(τ, 0)) y 6 | N (el canal 1/6 + 1/3 = 1/2 de la derecha): N = 6 y
> **D = 4**.

P1 deja de ser una condición aparte: sale de (M). Lo que **sigue siendo elección** es: (i) que
haya una pieza interna de c = 6 con N = 4 y índice no nulo (eso es K3; la otra posibilidad, T⁴,
tiene género elíptico nulo); (ii) que g sea de «tipo geométrico» con el cero en 1/N, es decir, un
punto del espacio de moduli de K3 con una simetría 6A; (iii) **A2′ en sí**, que identifica el
índice con D − 2; (iv) 6 | N, que viene del lado derecho (R120).

Estado: los ceros, la unicidad y la tabla son **comprobado por código (exacto)**. El conteo de
ceros es un **argumento estándar** de formas de Jacobi. (M) como principio físico es una **idea
por comprobar**: reorganiza los supuestos (P1 deja de serlo), pero no elimina A2′.

## 4. R148: el sector torcido (transformación S)

**Qué es.** El sector torcido por g contiene las cuerdas que se cierran solo módulo g: X(σ + 2π) =
g X(σ). Su función de partición se obtiene del género torcido por la transformación modular
S: τ → −1/τ, que intercambia «g insertado» con «torcido por g». En la fórmula de localización,
eso cambia w_p = a/N por w_p = aτ/N. Lo calculamos como serie en q^{1/6}.

**Resultados (exactos).**

* **Estados fundamentales RR.** El término q⁰ del sector torcido es exactamente m₁ · y⁰: 8, 6 y 2
  estados de carga 0 y todos con el mismo signo. Es decir, el sector torcido de 6A tiene **un
  espacio de estados fundamentales de dimensión 2**, uno localizado en cada punto fijo (en el
  lenguaje de twistores: una recta de twistores sobre cada punto fijo).
  **Esto responde a la objeción del árbitro B.** La objeción era que una traza no es una
  dimensión, y que lo que una permutación deja invariante son Σ m_d = 8 direcciones, no 2. Por la
  invariancia modular del índice, la traza m₁ del sector sin torcer es igual a la dimensión del
  espacio fundamental del sector torcido. A2′ puede escribirse así:
  **D − 2 = dimensión de los estados fundamentales RR del sector torcido por g.**
  Sigue siendo un ansatz, pero ahora cuenta estados, no signos.
* **¿Vacío −1/6 en la normalización de P1?** Hay que separar dos normalizaciones.
  - *En la teoría de c = 6 misma:* el estado NS más bajo del sector torcido (tras el flujo
    espectral) tiene energía −c/24 + h = −1/4 + 1/N, es decir, está **a h = 1/N por encima del
    vacío**: 1/2, 1/3 y 1/6. Para 6A eso es −1/12, **no −1/6**. Ese estado de h = 1/6 tiene
    carga 0. No es un primario quiral y la proyección del orbifold lo elimina.
  - *En la normalización c = 24 de P1:* los 24 estados fundamentales, segundo-cuantizados (24
    osciladores bosónicos sobre los que g actúa con su forma de ciclos), dan la función
    η_g(τ) = ∏ η(dτ)^{m_d}. Este es también el primer coeficiente de Fourier–Jacobi de la forma
    de Siegel torcida de los modelos CHL (David, Jatkar y Sen). Leemos las trazas Tr(g^k) en
    φ_{g^k}(τ, 0), reconstruimos la forma por Möbius y aplicamos S:
    η_g(−1/τ) ∝ ∏ η(τ/d)^{m_d} empieza en q^{(1/24) Σ m_d/d}. El sector torcido tiene vacío
    **−1/2, −1/3 y −1/6 exactamente**. Además, como 6A es equilibrada (m_d = m_{6/d}), el sector
    torcido es el sin torcer con τ → τ/6.

  Conclusión: el −1/6 de P1 **vive en los 24 estados fundamentales tratados como 24 bosones**,
  no en la teoría de c = 6. Esta es la identificación «24 bosones = H*(K3)» de R143, y es la
  misma que usan los modelos CHL para contar estados BPS. En la teoría de c = 6 el eco del
  mismo número es el «1/N» del primer estado torcido.

Estado: **comprobado por código (exacto)**. La conexión con η_g y las formas de Siegel es
**literatura** (hep-th/0602254; Cheng 1005.5415), no releída en esta sesión.

## 5. R149: ¿se puede motivar «K3» con el 2 y el 3? (respuesta honesta)

**Lo que sí se puede decir.**

1. *K3 es la única opción una vez pedida la pieza.* Una teoría de c = 6 con N = 4 tiene un
   género elíptico de peso 0 e índice 1. Ese espacio de formas de Jacobi débiles tiene dimensión
   1 (φ_{0,1}), y la normalización deja solo 2φ_{0,1} (K3) o 0 (T⁴). Por tanto «índice torcido no
   nulo» ⇒ K3. Estado: **literatura** (argumento estándar; no hemos citado un artículo concreto).
2. *El 2.* La supersimetría N = 4 trae un SU(2) de simetría R a nivel 1. El «2y + 2/y» del
   término q⁰ es un doblete de espín 1/2. El «2» de m₁ = 2|1 − ζ|² es χ(𝒪_K3) = 1 + 1, los dos
   extremos de ese doblete. Así que el 2 de D − 2 = 2 es literalmente el doblete de N = 4.
   Estado: **comprobado por código** (la aritmética) y **argumento físico** (la lectura).
3. *El 3.* K3 tiene un punto de Gepner hecho de **seis copias del modelo cúbico W = X³** (cada
   una de c = 1, total c = 6), orbifoldeado por el Z₃ diagonal. Comprobado por código:
   - el recuento de Vafa da 24 estados fundamentales RR (22 del sector sin torcer, monomios
     x^a con a ∈ {0,1}⁶ y Σa ∈ {0, 3, 6}: 1 + 20 + 1; y 1 en cada uno de los 2 sectores
     torcidos);
   - tiene el **canal del anillo quiral 1/6 + 1/3 = 1/2** de R039 (`channel((1,)*6)`). El campo
     x tiene h = 1/6, x_i x_j tiene h = 1/3 y x₁x₂x₃ tiene h = 1/2;
   - entre las simetrías σ ⋉ Z₃⁶ que conservan N = 4 (σ par y Σn ≡ 0 mod 3) hay elementos de orden
     6 con trazas sobre los 24 exactamente **(2, 6, 8, 6, 2, 24)**, las de 6A. Un ejemplo:
     intercambiar dos pares de campos (x₂ ↔ x₃, x₄ ↔ x₅; el «2») y multiplicar x₃ por ω y x₅ por
     ω² (el «3»). Un recorrido completo (unos 60 s, fuera de las pruebas) encuentra solo otro
     vector de trazas de orden 6, (5, −3, 8, −3, 5, 24), que no es una permutación.
   **Hipótesis:** hemos supuesto que la simetría actúa trivialmente sobre los 2 estados de los
   sectores torcidos y con signo sgn(σ) sobre la forma d⁶x. Falta comprobarlo con el género
   elíptico del orbifold de Landau–Ginzburg (siguiente paso).

**Lo que no se puede decir, y un problema.**

* **c = 9, no 6.** En el marco intrínseco (R120) la teoría interna derecha tiene
  c_der = 12 − (3/2)(D − 2). Para D = 4 eso es **9**. Para c_der = 6 sale D = 6. Así que K3 no
  puede ser toda la teoría interna con D = 4. Lo coherente es **K3 × (pieza de c = 3)**, por
  ejemplo K3 × T². Ese es justo el escenario de los modelos CHL: IIA en (K3 × T²)/Z_N, dual
  del heterótico en T⁶ con un giro asimétrico. Allí g actúa en K3 por un automorfismo
  simpléctico (6A para N = 6; Govindarajan y Krishna, arXiv:0907.1410, estudian N compuesto,
  no releído) y por una traslación en T². La pieza de c = 3 encaja con el 3. El toro hexagonal
  (red de Eisenstein ℤ[ω]) es la curva cúbica x³ + y³ + z³ = 0, el punto de Gepner (1)³, y tiene
  una simetría Z₆. Pero eso es **analogía/idea por comprobar**, no un cálculo.
* **¿Por qué N = 4 en el marco intrínseco?** No lo sabemos. La cadena intrínseca pide N = 2
  derecho (flujo espectral para la GSO). N = 4 en una pieza de c = 6 es más fuerte. Lo único que
  podemos decir es que, si la pieza interna tiene N = 4, el índice torcido queda fijado por el
  cero en 1/N y vale 2|1 − ζ_N|². Sin N = 4 el «2y» no está protegido y m₁ deja de estar fijado.
  Estado: **sin derivación**; es una elección con buenas propiedades.
* **Lado izquierdo frente a derecho.** P1 vive en los 24 bosones *izquierdos*; K3 como teoría N = 4
  es una pieza (4, 4), con ambos lados. La identificación de los 24 estados fundamentales RR de
  K3 con los 24 bosones transversos izquierdos de la heterótica es la de la dualidad
  heterótica/IIA (H*(K3, ℤ) ≅ Γ^{4,20}). La aceptamos como literatura, pero en el marco intrínseco
  es una elección más.

**Veredicto de R149.** «K3» queda bien motivada como *la* pieza de c = 6 con N = 4 que tiene
índice, y su punto cúbico contiene el 2 y el 3 de forma explícita. No queda **deducida**, y la
cuenta de cargas centrales pide K3 × (c = 3), no K3 sola. Estado: **argumento físico** más las
comprobaciones de código citadas.

## 6. Qué cambia para A2 y qué sigue

**Antes (R143):** A2′ = «D − 2 es una traza», sin relación explícita con P1.

**Ahora:** con una pieza interna K3 de N = 4 y una simetría de orden N con el cero en z = 1/N:

* P1 en todas las potencias **se deduce** (§3, exacto);
* D − 2 = índice torcido = **dimensión** de los estados fundamentales del sector torcido (§4);
* el vacío −1/6 de P1 es el sector torcido de los 24 estados fundamentales segundo-cuantizados
  (§4, exacto);
* con 6 | N, D − 2 = 2|1 − ζ₆|² = 2.

Lo que queda abierto, en orden de prioridad:

1. **Cerrar la hipótesis de R149.** Calcular el género elíptico del orbifold de Landau–Ginzburg
   (1)⁶/Z₃ con la simetría (x₂ ↔ x₃, x₄ ↔ x₅) × (ω en x₃, ω² en x₅) insertada, y comprobar que
   es φ_{6A} (fórmula de Kawai, Yamada y Yang para géneros de LG; las permutaciones se tratan
   con el truco de los ciclos, τ → dτ).
2. **K3 × T² con c = 9.** Escribir la teoría interna derecha de D = 4 como K3 × E_ω (toro
   hexagonal) y comprobar si el giro derecho Z₆-II v = (1/6, 1/3, −1/2) de la cadena es
   compatible con 6A en K3 más una rotación o traslación de orden 6 en E_ω.
3. **Un mecanismo para A2′.** Buscar en los modelos CHL de N = 6 si los estados del sector
   torcido localizados en los dos puntos fijos se emparejan con los dos bosones transversos
   (la «D − 2 = dimensión» de §4 lo hace plausible, pero no hay mecanismo).

## Referencias (IDs verificados en arXiv el 15 de diciembre de 2026)

* M. Cheng, *K3 Surfaces, N=4 Dyons, and the Mathieu Group M24*, arXiv:1005.5415.
* M. Gaberdiel, S. Hohenegger, R. Volpato, *Mathieu Moonshine in the elliptic genus of K3*,
  arXiv:1008.3778; *Symmetries of K3 sigma models*, arXiv:1106.4315.
* T. Eguchi, K. Hikami, *Note on Twisted Elliptic Genus of K3 Surface*, arXiv:1008.4924.
* J. David, D. Jatkar, A. Sen, *Product Representation of Dyon Partition Function in CHL
  Models*, hep-th/0602254; D. Jatkar, A. Sen, *Dyon Spectrum in CHL Models*, hep-th/0510147.
* S. Govindarajan, K. Gopala Krishna, *BKM Lie superalgebras from dyon spectra in Z_N CHL
  orbifolds for composite N*, arXiv:0907.1410.
* M. Gaberdiel, A. Taormina, R. Volpato, K. Wendland, *A K3 sigma model with Z₂⁸:M₂₀
  symmetry*, arXiv:1309.4127 (ejemplo de punto de Gepner de K3 con simetría grande).
* V. Nikulin (1979); S. Mukai, Invent. Math. 94 (1988) 183: automorfismos simplécticos de K3.
* D. Gepner, Nucl. Phys. B296 (1988) 757 (modelos de Gepner; no releído).
* Las tablas de 1008.3778 no se pudieron leer literalmente. Nuestros coeficientes salen de
  nuestro propio cálculo, y su forma coincide con la publicada.
