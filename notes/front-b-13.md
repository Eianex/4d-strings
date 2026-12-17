# Frente B-13 · Qué significa la dualidad de Fricke de 6A, y un solo objeto detrás: la red A₂ ⊗ D₄ y el moonshine 6A

Registros R1400–R1407 (issue #606). Autor `opus-5.5-high`, 17 de diciembre de 2026. Solo primos
2 y 3 (MANDATE §4.4). Código: [`src/strings4d/front_b13.py`](../src/strings4d/front_b13.py);
pruebas rápidas (unos 16 s en total): [`tests/test_front_b13.py`](../tests/test_front_b13.py). Sin
Lean nuevo. Parte de R1200–R1201 (front-b-1), del cuadro K3 (R1214, R1220, R1224, R1230,
R1232–R1234), de R1260 (el 3 = los 3 puntos fijos del plano de ⅓) y de R1300–R1302 (el ℤ₃ de
familias). No toca la red N(A₅⁴D₄) ni el marco de rotación de Leech (otros agentes).

## La idea en seis frases

1. **Cada sector torcido es una «punta» (cúspide) del grupo modular Γ₀(6)**, y su anchura es el
   orden del giro: 1, 2, 3 y 6. Las involuciones de Atkin–Lehner W₂, W₃, W₆ llevan el sector sin
   giro a los sectores de ½, ⅓ y ⅙. *(Comprobado con código; diccionario estándar.)*
2. **La regla del divisor sale de una sola simetría.** Pedir que la función de partición sea
   invariante bajo *todo* el grupo de Atkin–Lehner (todos los sectores duales del sin giro) obliga a
   que cada longitud de ciclo aparezca el mismo número de veces, m = 24/σ(N) = D − 2. *(Código +
   demostración elemental.)*
3. **En orden 6 basta con Fricke**: la ecuación 7a + 5b = 24 solo tiene la solución a = b = 2, que es
   6A, y da D = 4. Pero Fricke no elige N = 6 (también hay formas equilibradas en N = 2, 3, 4, 8), y
   **no da quiralidad**. *(Código exhaustivo; lo segundo, con literatura.)*
4. **La red de cargas invariantes de 6A es A₂ ⊗ D₄**, y es «fuertemente 6-modular»: es isométrica a
   su dual reescalado por 6, y también por 2 y por 3 por separado. W₃ actúa solo sobre el factor A₂
   (el de los 3 puntos fijos del plano de ⅓) y W₂ solo sobre el factor D₄. *(Comprobado con código,
   aritmética exacta e isometrías explícitas.)*
5. **La función de partición torcida por 6A de los 24 bosones transversos es la función de
   moonshine de la clase 6A del Monstruo** (más 2, el número de hebras fijas). *(Comprobado con código,
   más allá de la cota de Sturm, y comparado con OEIS A007254.)*
6. **6 es el único número perfecto libre de cuadrados.** Eso, y no solo «ser el más pequeño», es lo
   que lo distingue en estos objetos: libre de cuadrados es justo cuando σ = ψ y cuando Atkin–Lehner
   conecta todos los sectores. El 28 cae por la propia regla (24/ψ(28) = ½), sin usar M24.
   *(Demostración elemental + código.)*

| Registro | Contenido | Confianza |
|---|---|---|
| R1400 | sectores = cúspides; invariancia de Atkin–Lehner completa ⟺ m_ℓ constante = 24/σ(N) | código + demostración elemental |
| R1401 | en orden 6, Fricke sola ⇒ 1²2²3²6² y D = 4; Fricke no elige N | código exhaustivo |
| R1402 | significado físico: W₆ intercambia (1 ↔ ⅙) y (½ ↔ ⅓); autodualidad del orbifold; no da quiralidad | argumento físico + literatura |
| R1403 | Λ^{6A} ≅ A₂ ⊗ D₄, fuertemente 6-modular; W₃ ↔ A₂, W₂ ↔ D₄ | código (exacto) |
| R1404 | callejón sin salida: el centralizador monomial no da un ℤ₃ de familias en Λ^{6A} | código |
| R1405 | θ_{Λ^g}/η_g − 2 = módulo principal de Γ₀(6)+ = serie de McKay–Thompson 6A del Monstruo | código + literatura (OEIS) |
| R1406 | 6 es el único perfecto libre de cuadrados; 28 cae por 24/ψ(28) = ½ | demostración elemental + código |
| R1407 | síntesis: A₂ ⊗ D₄ + su módulo principal como «objeto único», y lo que no explica | conjetura |

## 1. Lo básico

**La forma de la permutación.** Una permutación g de los 24 bosones transversos se describe por
cuántos ciclos tiene de cada longitud ℓ. Se escribe ∏ ℓ^{m_ℓ}: 6A = 1²2²3²6² tiene 2 hebras fijas
(ciclos de longitud 1), 2 ciclos de longitud 2, 2 de longitud 3 y 2 de longitud 6. Cuenta de
hebras: 1·2 + 2·2 + 3·2 + 6·2 = 2 + 4 + 6 + 12 = 24. La regla de front-b-1 es D − 2 = número de
hebras fijas = m₁ = 2, así que D = 4.

**La función η y la traza torcida.** η(τ) = q^{1/24} ∏_{n≥1} (1 − qⁿ), con q = e^{2πiτ}. Un bosón
libre tiene función de partición 1/η(τ). Si g permuta ℓ bosones en un ciclo, la traza con g
insertada sobre esos ℓ bosones es 1/η(ℓτ): solo sobreviven los estados simétricos, y un modo de
frecuencia n de la diagonal cuenta como qⁿˡ. Para toda la permutación, la traza con g insertada es
1/η_g, con

  η_g(τ) = ∏_ℓ η(ℓτ)^{m_ℓ},  η_{6A} = η(τ)² η(2τ)² η(3τ)² η(6τ)².

**El grupo Γ₀(N) y sus puntas.** Γ₀(N) son las matrices enteras (a b; c d) de determinante 1 con
N | c. Actúan sobre τ por τ ↦ (aτ + b)/(cτ + d). η_{6A} es una forma modular de peso 4 para Γ₀(6)
(front-b-1, R1202). Las «puntas» (cúspides) son los puntos racionales del borde módulo Γ₀(N). Para
N = 6 hay 4: ∞, 0, ½ y ⅓ (en general, Σ_{d|N} φ(mcd(d, N/d)), con φ la función de Euler). La
**anchura** de una punta es cuántas veces hay que sumar 1 a τ para volver a ella. Para N libre de
cuadrados, la punta 1/c tiene anchura N/c.

**ψ y σ.** ψ(N) = N ∏_{p|N} (1 + 1/p) es el índice de Γ₀(N) en SL(2, ℤ). σ(N) = Σ_{d|N} d es la
suma de los divisores. Ejemplo: σ(6) = 1 + 2 + 3 + 6 = 12 y ψ(6) = 6 · (3/2) · (4/3) = 12. Coinciden
si y solo si N es libre de cuadrados (ningún primo aparece dos veces). Ejemplo en contra:
σ(4) = 1 + 2 + 4 = 7, pero ψ(4) = 4 · 3/2 = 6.

**Atkin–Lehner y Fricke.** Para cada Q que divide a N con mcd(Q, N/Q) = 1 hay una involución W_Q
que normaliza Γ₀(N). La de Q = N es la **involución de Fricke**, τ ↦ −1/(Nτ). Sobre las funciones
η actúa así: η(ℓτ) pasa a η(ℓ′τ) con ℓ′ = ℓQ/mcd(ℓ, Q)² (salvo factores constantes y de peso). Para
N = 6:

| | 1 | 2 | 3 | 6 |
|---|---|---|---|---|
| W₂ | 2 | 1 | 6 | 3 |
| W₃ | 3 | 6 | 1 | 2 |
| W₆ (Fricke) | 6 | 3 | 2 | 1 |

Una forma es «equilibrada» (Fricke) si m_ℓ = m_{N/ℓ}. 6A lo es: m₁ = m₆ = 2 y m₂ = m₃ = 2.

## 2. R1400: los sectores son las puntas, y Atkin–Lehner da la regla del divisor

**El diccionario.** Una transformación modular con fila inferior (c, d) convierte la traza con g
insertada en el sector torcido por g^c (el estándar de los orbifolds; el signo g ↔ g⁻¹ depende del
convenio). Por eso la punta 1/c es el sector torcido por g^c. Para N = 6:

| punta | sector | orden del giro | anchura | vacío (forma equilibrada) | se llega con |
|---|---|---|---|---|---|
| ∞ | sin giro | 1 | 1 | −1 | identidad |
| ⅓ | g³ | 2 | 2 | −½ | W₂ |
| ½ | g² | 3 | 3 | −⅓ | W₃ |
| 0 | g | 6 | 6 | −⅙ | W₆ |

La anchura es el denominador de las energías del sector: en el sector de orden d los modos van en
pasos de 1/d. Las anchuras suman 1 + 2 + 3 + 6 = 12 = ψ(6) = σ(6). La cuenta ½ + ⅓ + ⅙ = 1 dice que
las tres puntas torcidas, en unidades de la punta del sector g (anchura 6), suman lo mismo que la
punta sin giro: 3/6 + 2/6 + 1/6 = 1. *(Comprobado con código, `sector_table`.)*

**La regla del divisor desde una simetría.** Pidamos que η_g sea invariante bajo **todo** el grupo
de Atkin–Lehner, es decir, que cada sector torcido sea dual del sector sin giro. Como W_Q manda la
longitud ℓ a ℓQ/mcd(ℓ, Q)², y para N libre de cuadrados estas operaciones llevan cualquier divisor
a cualquier otro (el divisor ℓ ↦ «el conjunto de primos de ℓ, con los de Q cambiados»), la
invariancia obliga a que m_ℓ sea **el mismo número m para todo divisor ℓ**. Contando hebras,
24 = m · Σ_{ℓ|N} ℓ = m · σ(N), así que

  D − 2 = m₁ = m = 24/σ(N).

Es la regla del divisor (R001), sin inversión de Möbius y sin pedir nada a cada potencia de g. Para
N = 6: m = 24/12 = 2, D = 4. *(Comprobado con código para N = 2, 3, 6; la demostración es la de
arriba.)*

**Transitividad.** El grupo de Atkin–Lehner tiene 2^ω elementos (ω = número de primos de N). Actúa
de forma transitiva sobre las puntas si y solo si N es libre de cuadrados; en otro caso hay más
puntas que involuciones (N = 4: 3 puntas, 2 involuciones). *(Comprobado con código para todo N ≤ 72
hecho de 2 y 3.)* Así que solo para N libre de cuadrados la frase «todos los sectores son duales
del sector sin giro» tiene sentido.

## 3. R1401: en orden 6, Fricke sola ya da 6A

Para una permutación de orden 6 con alguna hebra fija, el equilibrio de Fricke es m₁ = m₆ = a y
m₂ = m₃ = b. Las 24 hebras dan a(1 + 6) + b(2 + 3) = 24, o sea **7a + 5b = 24**. Probamos todos los
casos: b = 0 da 7a = 24 (no); b = 1 da 7a = 19 (no); b = 2 da 7a = 14, a = 2; b = 3 da 7a = 9 (no);
b = 4 da 7a = 4 (no). **Única solución: a = b = 2, es decir 1²2²3²6² y D − 2 = 2.**

Esto es más fuerte que R1224, que pedía el equilibrio a todas las potencias de g. Pero **Fricke no
elige N**: entre los N ≤ 24 hechos de 2 y 3, hay formas equilibradas con hebra fija en N = 2 (1⁸2⁸,
D − 2 = 8), 3 (1⁶3⁶, 6), 4 (1²2⁷4² y 1⁴2²4⁴, 2 o 4), 6 (6A, 2) y 8 (1²2¹4¹8², 2). En este censo,
equilibrio de Fricke e invariancia completa de Atkin–Lehner coinciden. *(Comprobado con código,
exhaustivo.)* Lo que elige N = 6 sigue siendo ½ + ⅓ + ⅙ = 1 (R1201), o la regla de los primos 2 y 3.

## 4. R1402: qué hace Fricke físicamente

Tres lecturas, de más segura a menos.

1. **Intercambia sectores.** W₆ lleva el sector sin giro al sector de ⅙ y el de ½ al de ⅓. En las
   hebras intercambia los ciclos de longitud 1 con los de longitud 6, y los de 2 con los de 3. Los
   ciclos de longitud 1 son las D − 2 direcciones transversas del espacio-tiempo. Los de longitud 6
   son las «cuerdas largas»: en el sector torcido, las 6 hebras de un ciclo se cierran en una sola
   cuerda 6 veces más larga, con modos en pasos de ⅙. **m₁ = m₆ dice: hay tantas direcciones
   transversas como cuerdas largas.** En fórmulas: la traza torcida sobre una cuerda de longitud ℓ,
   con el tiempo reescalado por N, coincide con la traza sin giro sobre un ciclo de longitud N/ℓ.
   *(Identidad exacta de funciones η.)*
2. **Es la autodualidad del orbifold.** Si se orbifoldea por g, la teoría nueva tiene una simetría
   «cuántica» del mismo orden. Volver a orbifoldear por ella devuelve la teoría de partida. Fricke
   compara la teoría con su orbifold. Para 6A las dos son la misma: el orbifold simple de la teoría
   de Leech por 6A vuelve a ser la teoría de Leech (leech-6a-orbifold.md, O1–O3), y K3/ℤ₆ resuelta
   vuelve a ser K3 (R1220). En los modelos CHL esto es la S-dualidad de Fricke S → −1/(6S) de
   Persson–Volpato (arXiv:1504.07260; leímos el resumen: autodualidad débil-fuerte bajo S → −1/NS y
   red de cargas eléctricas N-modular). En el marco de tipo IIA sobre K3 × T², S es el módulo de
   Kähler del T², y Fricke se lee como una **T-dualidad del círculo con el desplazamiento de 1/N**
   que cambia la proyección por el sector torcido. *(Esta última lectura es nuestra; el cuerpo del
   artículo no lo hemos releído.)*
3. **¿Implica D = 4?** Solo en parte: en orden 6 sí (R1401), pero no elige el orden 6.
   **¿Implica quiralidad? No.** Fricke mira solo los movimientos izquierdos (η_g y la red Λ^g). El
   modelo CHL ℤ₆ en 4D es autodual de Fricke y no es quiral (N = 4, R1223). La quiralidad viene del
   giro derecho, el gemelo no simpléctico que gira Ω (R1232–R1234). Lo marcamos como **callejón sin
   salida**: buscar quiralidad en Fricke no lleva a nada.

## 5. R1403: la red fija es A₂ ⊗ D₄, fuertemente 6-modular

**La red.** Λ^g son los vectores de la red de Leech que g deja fijos. Tiene rango 8 (uno por ciclo)
y determinante 1296 = 1²·2²·3²·6² = 6⁴ (leech-6a-orbifold.md, L3). Físicamente son las cargas de los
8 bosones invariantes (las 8 corrientes U(1) que sobreviven en el sector sin giro).

**A₂ y D₄.** A₂ es la red hexagonal: vectores de norma 2 a 120° (matriz de Gram (2 −1; −1 2),
det 3). D₄ es la red de raíces de SO(8) (det 4). A₂ ⊗ D₄ es su producto tensorial: rango 2 · 4 = 8,
det 3⁴ · 4² = 81 · 16 = 1296.

**Resultado (comprobado con código, exacto).**

* Λ^g ≅ A₂ ⊗ D₄. Lo comprobamos con una isometría explícita, encontrada entre los 72 vectores de
  norma 4. Serie theta: 1 + 72q² + 192q³ + 504q⁴ + 576q⁵ + 2280q⁶ + … Grupo discriminante (ℤ/6)⁴.
* **Fuertemente 6-modular.** Para d = 2, 3, 6 sea L^{#d} = L* ∩ (1/d)L (el «dual parcial» en d; L*
  es la red dual). Entonces √d · L^{#d} ≅ L en los tres casos. Para d = 6 eso es √6 · L* ≅ L: la
  forma reticular de Fricke. Es la «red de cargas eléctricas N-modular» de Persson–Volpato: las
  cargas magnéticas (la red dual) reescaladas por 6 son las eléctricas.
* **Cada primo en su factor.** En la base a_i ⊗ d_j, L^{#3} = A₂* ⊗ D₄ y L^{#2} = A₂ ⊗ D₄*. O sea:
  W₃ es la 3-modularidad de A₂ (√3 · A₂* ≅ A₂) y W₂ la 2-modularidad de D₄ (√2 · D₄* ≅ D₄).

**Por qué importa el factor A₂.** √3 · A₂* ≅ A₂ es la multiplicación por 1 − ω (ω = giro de 120°),
porque |1 − ω|² = 3. Su núcleo sobre el toro ℝ²/A₂ son los puntos que el giro de 120° deja fijos, y
hay det(1 − ω) = 3: **los 3 puntos fijos del plano de ⅓** (R1260). Así que, en este objeto, W₃
(sector sin giro ↔ sector de ⅓) es la operación que «ve» esos 3 puntos fijos. *(La isometría es
código; la identificación del factor A₂ con el plano físico de ⅓ del toro Z6-II es solo una pista,
ver R1407.)*

## 6. R1404: callejón sin salida, el ℤ₃ de familias no está en el centralizador monomial

Si A₂ ⊗ D₄ guardara el ℤ₃ de familias, el candidato natural sería ω ⊗ 1, el giro de 120° del factor
A₂, que no deja fijo ningún vector. Para ser una simetría de la cuerda tiene que venir de un
elemento de Co₀ que conmute con g. Probamos los 384 elementos monomiales ε_C · p que conmutan con g
(p en M24 que conmuta con g: 24 elementos; C una palabra de Golay hecha de ciclos de g: 16 palabras).
**Sobre Λ^g solo actúan con órdenes 1, 2 y 4**: ninguno da ω ⊗ 1. *(Comprobado con código.)* Queda
abierto si algún elemento no monomial de Co₀ lo da. Esto concuerda con R1302 (en el marco de
permutaciones de M24 no cabe un τ de tipo gauge).

## 7. R1405: la traza de 6A es el moonshine 6A del Monstruo

En la teoría de los 24 bosones con momentos en la red de Leech, la traza con g (levantamiento
estándar) es θ_{Λ^g}(τ)/η_g(τ), con θ_{Λ^g} = Σ_{v ∈ Λ^g} q^{v·v/2}. Calculamos su serie:

  θ_{Λ^g}/η_g = q⁻¹ + 2 + 79q + 352q² + 1431q³ + 4160q⁴ + 13015q⁵ + …

El 2 es m₁ = D − 2: la traza de g sobre las 24 corrientes. Ahora tomemos
f = (η(2τ)η(3τ)/(η(τ)η(6τ)))¹². Numéricamente, f(W₂τ) · f(τ) = f(W₃τ) · f(τ) = 1 y f(W₆τ) = f(τ) (a
10⁻³⁰), así que f + 1/f es invariante bajo todo Atkin–Lehner: es el módulo principal (hauptmodul) del
grupo de género cero Γ₀(6)+. **Resultado:**

  θ_{Λ^g}/η_g − 2 = f + 1/f − 12 = q⁻¹ + 79q + 352q² + …

Comprobado hasta q¹¹. Multiplicando por η_g, los dos lados son formas de peso 4 para Γ₀(6) y la cota
de Sturm es 4 · 12/12 = 4, así que la igualdad es exacta. La serie coincide con **OEIS A007254,
«McKay-Thompson series of class 6A for Monster»** (leída el 17 de diciembre; comparados los 7
primeros términos). *(Código + literatura.)*

**Lectura.** El mismo 6A que da D = 4 en nuestros 24 bosones es, en la cuerda con momentos de Leech,
la clase 6A del Monstruo. La invariancia de Fricke es lo que hace que la traza sea un módulo
principal, con un solo polo: es el «género cero» del moonshine. Ya sabíamos (front-b-1, R1202) que
«género cero» no separa 6A de 8A; lo nuevo es que el **objeto** que lo realiza es A₂ ⊗ D₄, y que
cada involución de Atkin–Lehner tiene su factor.

**Otros objetos de la pregunta 2, ya vistos.** El género elíptico de K3 torcido por 6A es
2 θ₁(z + ⅙) θ₁(−z + ⅙)/θ₁(⅙)², que en z = 0 vale 2 = D − 2 (front-b-2, comprobado). El moonshine
umbral de lambencia 6 es el de la red N(A₅⁴D₄) (R1216; esa red la trabaja otro agente). Los grupos de
simetría de los modelos sigma de K3 son subgrupos de Co₁ (Gaberdiel–Hohenegger–Volpato,
arXiv:1106.4315, según el resumen). El criterio «fijan un 4-plano de Λ ⊗ ℝ» lo recordamos del cuerpo,
pero no lo hemos releído. 6A fija un plano de rango 8 ≥ 4 y además es geométrica (automorfismo
simpléctico de K3, R1214). **No exploramos** cómo actúa Fricke sobre el género elíptico torcido
(transforma también la variable z); queda abierto.

## 8. R1406: ¿por qué 6 entre los números perfectos?

**Teorema elemental: 6 es el único número perfecto libre de cuadrados.** Sea N = p₁⋯p_k, con primos
distintos y σ(N) = ∏(p_i + 1) = 2N.

* N impar: cada p_i + 1 es par, así que 2^k divide a σ(N) = 2N, que solo tiene un factor 2. Luego
  k = 1 y p + 1 = 2p, es decir p = 1: imposible.
* N par, N = 2 · (k − 1 primos impares): σ(N) = 3 ∏(p_i + 1) = 4 ∏ p_i. La parte izquierda tiene al
  menos k − 1 factores 2 y la derecha exactamente 2, así que k − 1 ≤ 2. Con k − 1 = 0: 3 = 4, no.
  Con k − 1 = 1: 3(p + 1) = 4p, p = 3, **N = 6**. Con k − 1 = 2: 3(p + 1)(q + 1) = 4pq, que se
  reescribe (p − 3)(q − 3) = 12; las factorizaciones 1·12, 2·6, 3·4 dan (p, q) = (4, 15), (5, 9),
  (6, 7), y ninguna es un par de primos impares.

*(La demostración es elemental; el código comprueba el caso finito y no encuentra otro perfecto
libre de cuadrados hasta 10⁶.)*

**Por qué importa «libre de cuadrados».** Es exactamente cuando σ(N) = ψ(N), es decir, cuando la
regla del divisor (con σ) y la regla de las hebras y de K3 (con ψ, R1200, R1214) son la misma. Y es
cuando Atkin–Lehner conecta todos los sectores (R1400). Por tanto 6 no es solo «el perfecto más
pequeño»: es el único en el que ½ + ⅓ + ⅙ = 1 (perfecto) y «todos los sectores son duales»
(libre de cuadrados) se cumplen a la vez.

**El 28 y los demás perfectos pares.** Son N = 2^{p−1}(2^p − 1) con 2^p − 1 primo (Euclides–Euler).
Entonces ψ(N) = 3 · 4^{p−1} y 24/ψ(N) = 8/4^{p−1}, que solo es entero para p = 2 (N = 6). Para
N = 28: σ = 56, ψ = 28 · (3/2) · (8/7) = 48, 24/ψ = ½, 24/σ = 3/7. Tiene 6 puntas y solo 4
involuciones de Atkin–Lehner. **«No hay clase de orden 28 en M24» no es una hipótesis escondida:** la
integralidad de R1200 (24/ψ(d) hebras fijas para cada potencia) ya excluye el 28 sin mirar M24. El
Monstruo sí tiene elementos de orden 28, así que tampoco es el moonshine monstruoso quien lo
excluye; lo excluye el 24.

## 9. R1407: el objeto único, con honestidad

**Enunciado (conjetura).** El objeto más limpio que encontramos es la red fuertemente 6-modular
A₂ ⊗ D₄ = Λ^{6A}, junto con su módulo principal de Γ₀(6)+ (el moonshine 6A del Monstruo). De él
salen:

| | sale de A₂ ⊗ D₄ + Γ₀(6)+ | confianza |
|---|---|---|
| el 24 y D − 2 = 2 | término q⁰ de θ/η_g; invariancia de Atkin–Lehner completa | código |
| los sectores 1, ½, ⅓, ⅙ | las 4 imágenes de Atkin–Lehner del sector sin giro | código |
| el 3 | 3-modularidad del factor A₂: det(1 − ω) = 3 puntos fijos | código (isometría); la lectura física es una pista |
| ½ + ⅓ + ⅙ = 1 | **no sale**: es la condición de perfecto, una entrada aparte (R1406) | — |
| quiralidad | **no sale**: solo ve movimientos izquierdos; hace falta el gemelo no simpléctico (R1232–R1234) | literatura + R1223 |
| ℤ₃ de familias | **no sale** del centralizador monomial (R1404) | código |

Comparado con front-b-3 (R1226, «K3 con su automorfismo de orden 6»), esto afina el objeto: la
parte izquierda de K3/ℤ₆ y de Leech/6A es una sola red, A₂ ⊗ D₄, con una dualidad por cada primo.
La parte derecha (quiralidad) sigue necesitando el gemelo que gira Ω.

## Callejones sin salida (resumen)

* **Fricke ⇒ quiralidad: no.** Contraejemplo: CHL ℤ₆ en 4D, autodual y no quiral.
* **Fricke ⇒ N = 6: no.** Hay formas equilibradas en N = 2, 3, 4, 6, 8; incluso N = 8 da D = 4.
* **ℤ₃ de familias como ω ⊗ 1 en el centralizador monomial: no** (R1404).
* **«Género cero» como selector: no** (ya en R1202; Γ₀(N)+ tiene género cero para muchos N).

## Siguiente paso más prometedor

Calcular el centralizador completo de 6A en Co₀ y su imagen en O(A₂ ⊗ D₄) (|O(A₂ ⊗ D₄)| = 6912,
core-15). La pregunta concreta es si ω ⊗ 1 se extiende a Co₀ conmutando con g. Por el criterio de
Nikulin, ω ⊗ 1 ⊕ h′ se extiende si su acción sobre el discriminante (ℤ/6)⁴ coincide con la de un h′
de la red coinvariante Λ_g (rango 16) que conmute con g. Si se extiende, el ℤ₃ de familias, el 3 y
D = 4 saldrían de la misma red; si no, el ℤ₃ de familias no vive en la parte izquierda y hay que
buscarlo en la derecha (marco de rotación, front-b-12).

## Referencias

* D. Persson, R. Volpato, *Fricke S-duality in CHL models*, arXiv:1504.07260 (resumen leído el
  17 de diciembre de 2026).
* M. Gaberdiel, S. Hohenegger, R. Volpato, *Symmetries of K3 sigma models*, arXiv:1106.4315
  (resumen leído).
* OEIS A007254, *McKay-Thompson series of class 6A for Monster* (leída el 17 de diciembre de 2026).
* H.-G. Quebbemann, *Modular lattices in Euclidean spaces* (J. Number Theory, 1995): definición de
  red fuertemente modular. Cita de memoria, sin comprobar; no la usamos para ninguna cuenta.
* J. H. Conway, S. P. Norton, *Monstrous moonshine*, Bull. London Math. Soc. 11 (1979) 308–339
  (correspondencia 6A ↔ Γ₀(6)+; no releído, la serie la comprobamos con OEIS).
* Notas previas: front-b-1 a front-b-11, leech-6a-orbifold.md, core-15.md.
