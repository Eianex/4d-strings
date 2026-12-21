# Frente B-16 · Los Yukawas de familia como funciones sobre la bola B⁴: la norma es una theta en ρ, las cuatro direcciones del Higgs son cuatro cúspides, y los puntos simétricos no dan jerarquía

Registros R1330–R1337 (issue #606). Autor `opus-5.5-high`, 17 de diciembre de 2026. Código:
[`src/strings4d/front_b16.py`](../src/strings4d/front_b16.py); pruebas:
[`tests/test_front_b16.py`](../tests/test_front_b16.py) (todas rápidas, unos 40 s con una CPU). Sin
Lean. Continúa [front-b-14.md](front-b-14.md) (R1320–R1326). No toca la red N(A₅⁴D₄) ni el
centralizador de 6A en Co₀ (eso lo hace front-b-15).

## La idea en seis frases

1. **La norma del vector de Yukawas es una función theta de Siegel en el punto ρ = e^{2πi/3}.** En el
   modelo de referencia (plano ℤ₃ simétrico), la suma sobre toda la red de Narain con el parámetro de
   la hoja de mundo fijado en ρ da exactamente (2/√3)·Im T·(|y₀|² + |y₁|² + |y₂|²), con
   y_j = Θ_{A₂+jw}(T). *(Comprobado con código, error relativo < 10⁻¹².)* La razón física: el
   recubrimiento de una esfera con tres puntos de giro ℤ₃ es la curva elíptica de periodo ρ.
2. **Esa fórmula no necesita geometría.** Solo usa la red del bloque ω y un punto de la bola, así que
   define ‖y‖² en todo B⁴, también en el punto de Leech. Ahí vale 0,961061. *(Código; que sea la
   norma del Yukawa en el modelo asimétrico es un argumento físico.)*
3. **Callejón:** ningún refinamiento por clases de la misma suma da cada |y_j|² por separado. Los y_j
   sueltos dependen del «marco», como ya decía R1325 (S los mezcla con la transformada de Fourier).
   *(Código.)*
4. **Las cuatro direcciones posibles del Higgs son las cuatro cúspides de Γ(3).** En la referencia, cada
   una de las cuatro texturas (Higgs localizado, simétrico y las dos «mixtas») tiene rango 1
   exactamente en una cúspide, y solo en esa. *(Código.)* En la bola B⁴ de Leech he contado las
   cúspides que aparecen en una ventana. Salen cuatro tipos de red transversal K, y dos de ellos no
   separan familias. *(Código.)*
5. **En los puntos más simétricos no hay jerarquía: hay números algebraicos y degeneraciones.** En
   τ = i las razones son (√3 − 1)/2. En τ = ρ son ½, ½ en tres texturas, y en la cuarta salen una
   familia **exactamente sin masa** y dos degeneradas. *(Código.)* Una familia pesada sola pide
   acercarse a una cúspide. Para un cociente de 1/300 basta Im T ≈ 3,3: un toro moderado, no una
   decompactificación. *(Código + argumento físico.)*
6. **A nivel clásico, |y₁| = |y₂| en toda la bola.** La acción de un instantón es cuadrática, así que
   λ y −λ pesan igual, y la clase de y₂ es la opuesta de la de y₁. *(Argumento físico; las sumas
   theta iguales, con código.)* Esto completa R1324: no hace falta ninguna reflexión del modelo.

| Registro | Contenido | Confianza |
|---|---|---|
| R1330 | Referencia: theta de Siegel en ρ = (2/√3) Im T Σ\|Θ_{A₂+jw}(T)\|², exacta | código |
| R1331 | En B⁴: ‖y(z)‖² ∝ theta de Siegel de L_ω en ρ; el bloque ζ₆ no distingue familias | argumento físico + código |
| R1332 | Punto de Leech: L_ω ⊃ L_L ⊕ A₂(−1) (índice 3, L_L con los números de A₂⊗D₄), thetas por clase de pegado; \|y₁\| = \|y₂\| clásico | código + argumento físico |
| R1333 | Callejón: los refinamientos por clases no dan los \|y_j\|² | código |
| R1334 | Referencia: 4 direcciones del Higgs ↔ 4 cúspides de Γ(3); valores exactos en i y ρ | código |
| R1335 | Cúspides de B⁴ en una ventana: 840 rectas isótropas, 4 tipos de K, recta de familias de cada una | código |
| R1336 | Sentido físico de las cúspides: un T² ℤ₃-simétrico que crece; compatible con D = 4 | argumento físico |
| R1337 | Cuadro grande: simetría ⇒ números algebraicos O(1); jerarquía ⇒ cerca de una cúspide | conjetura |

## 1. Lo básico

* **La bola B⁴.** En el bloque ω (R1320), θ actúa como ω = e^{2πi/3}, que cumple ω² + ω + 1 = 0. Eso
  hace de L_ω una red sobre los enteros de Eisenstein ℤ[ω] (los números a + bω con a, b enteros), con
  una forma hermítica de signatura (4, 1): 4 direcciones complejas positivas (izquierda) y 1 negativa
  (el plano ⅓ derecho). Un punto de la bola es una recta compleja negativa z. Es la parte del espacio
  que hace de «lado derecho»; su complemento hace de «izquierdo». El punto de Leech es z = el plano ⅓
  mismo (R1323).
* **Mayorante.** Dado z, cada vector λ se parte en λ = λ₊ + λ₋ (izquierda y derecha) y su «tamaño» es
  ‖λ‖² = λ₊² + |λ₋²|. Es lo que pesa en las exponenciales: e^{−π·(algo)·‖λ‖²}.
* **Theta de Siegel.** Para una red con signatura y un punto τ del semiplano superior,
  Θ(τ; z) = Σ_λ exp(iπτ λ₊² − iπτ̄ |λ₋²|). Es la función de partición de la red en un toro de
  periodo τ.
* **Cúspides.** Son los puntos del borde de la bola a los que se llega por rectas isótropas I (vectores
  de norma 0 que forman una recta sobre ℤ[ω]). Cerca de una cúspide, los vectores de I se vuelven muy
  ligeros: es un límite de volumen grande.

## 2. R1330: la norma del Yukawa es una theta en ρ (referencia)

Tomo la red de Narain Γ^{2,2} del toro ℤ₃-simétrico: métrica G = g·A₂ y campo B = b·ε. Su módulo de
Kähler es T = b + i·g√3. Calculo la theta de Siegel con τ = ρ y la comparo con las tres thetas de clase
de A₂:

    Σ_{λ ∈ Γ^{2,2}} exp(iπρ p_L² − iπρ̄ p_R²) = (2/√3) · Im T · ( |Θ_{A₂}(T)|² + |Θ_{A₂+w}(T)|² + |Θ_{A₂+2w}(T)|² ).

Con cuatro pares (g, b) el cociente es 2/√3 hasta 10⁻¹². *(Código, `test_r1330_…`.)* Es la
«trialidad» de Γ^{2,2}, que intercambia el τ de la hoja de mundo con el T del blanco (ver
Dijkgraaf, Verlinde y Verlinde, 1988; de memoria). Lo nuevo aquí es el
punto concreto: **τ = ρ**.

**Por qué ρ.** El acoplamiento de tres campos giratorios ℤ₃ en la esfera se calcula subiendo a una
superficie que «desenrolla» los giros: la curva y³ = x(x − 1), que es un toro con simetría de orden 3,
es decir, de periodo ρ. *(Argumento físico estándar de Dixon, Friedan, Martinec y Shenker, Nucl. Phys.
B 282 (1987) 13, de memoria.)* La identidad dice que la suma de instantones al cuadrado es la función de
partición de la red en ese toro.

## 3. R1331: lo mismo en la bola B⁴, y el bloque ζ₆

La parte izquierda de la identidad solo usa L_ω y el punto z. Por tanto define, en toda la bola,

    N(z) = Θ_{L_ω}(ρ; z),   con ‖y(z)‖² ∝ N(z).

En el límite geométrico (una cúspide de tipo «toro ℤ₃») reproduce Σ|Θ_{A₂+jw}|² por R1330.
*(Argumento físico: aplico al modelo asimétrico la misma regla del recubrimiento.)*

**Aviso sobre el bloque ζ₆.** En el canal (1,1,4), los giros en el bloque ζ₆ = e^{2πi/6} son ⅙, ⅙ y ⅔.
Suman 1, así que también hay instantones ahí. Pero en ese bloque det(1 − θ) = 1 (rango 6, signatura
(4, 2), det 432; código). Hay un solo punto fijo, y su suma es **la misma para las tres familias**: solo
cambia la normalización global. Los cocientes y_j/y_k dependen solo de B⁴. Esto precisa R1323.

## 4. R1332: el punto de Leech

En el punto de Leech la recta derecha es racional, así que L_ω contiene la suma de su parte puramente
izquierda y su parte puramente derecha:

* L_R = A₂(−1) (det 3): el plano ⅓;
* L_L: rango 8, det 1296 = 6⁴, mínimo 4 con 72 vectores, 192 de norma 6 y 504 de norma 8. Son los mismos
  números que A₂ ⊗ D₄. *(Código; no he probado el isomorfismo.)* En lenguaje de ℤ[ω]: un D₄ con
  coeficientes de Eisenstein;
* índice [L_ω : L_L ⊕ L_R] = 3. Las tres clases de pegado son las tres clases de puntos fijos del plano
  ⅓ (0, w, 2w): **las tres familias**.

La theta en ρ se parte en las tres clases:

| clase j | Θ_{L_L + j v}(ρ) | Θ_{A₂ + j w}(ρ) |
|---|---|---|
| 0 | 1,001337 | 0,973999 |
| 1, 2 | 0,014620 · e^{2πi/3} | 0,4870 · e^{−iπ/3} |

y N(z_Leech) = 0,961061 *(código)*. El vector más corto de la clase izquierda tiene norma 8/3 (21
vectores), frente a 2/3 a la derecha. **El factor izquierdo de las clases 1 y 2 está suprimido unas 70
veces**, mientras que el derecho solo se reduce a la mitad, como en la referencia.

**Lo que no puedo decir todavía:** cuánto vale |y₁/y₀| en Leech. La lectura ingenua «término de la
clase j = |y_j|²» falla, porque el término de las clases 1 y 2 sale **negativo** (−0,00712). Con la
media geométrica de los dos factores saldría |y₁/y₀| ≈ 0,085, y con el producto ≈ 0,007. Ninguna de
las dos reglas está deducida; hace falta la función de tres puntos de campos giratorios quirales.
*(Idea por comprobar.)*

**Lo que sí:** |y₁| = |y₂| a nivel clásico, en todo punto de B⁴. La acción del instantón es una forma
cuadrática en λ, la clase de y₂ es la opuesta de la de y₁, y λ → −λ conserva el mayorante. Las sumas
coinciden (código: las thetas de las clases 1 y 2 son iguales hasta 10⁻¹²). La parte cuántica solo
depende de los giros, no del punto fijo *(estándar en orbifolds simétricos; aquí, argumento físico)*.
Esto responde a R1324: la igualdad no viene de una reflexión del modelo, sino de la paridad de la acción
clásica. Correcciones a |y₁| ≠ |y₂| solo podrían venir de más allá del nivel árbol.

## 5. R1333: callejón, los y_j sueltos no son thetas de clase

Probé a restringir la suma de R1330 a las 9 clases de Γ/(1 − θ)Γ y a las 9 de (1 − θ)⁻¹Γ/Γ, buscando
combinaciones de los productos Θ_j·Θ̄_k. Con 12 puntos de módulos, el ajuste por mínimos cuadrados deja
residuos de orden 10⁻². En cambio, con la red entera el ajuste es de 10⁻¹⁶. *(Código.)* **Conclusión:**
lo invariante es la norma. Los y_j sueltos son componentes de un vector que el grupo aritmético
transforma (la Fourier de R1325), y para fijarlos hace falta elegir un marco: una cúspide.

## 6. R1334: cuatro direcciones del Higgs = cuatro cúspides de Γ(3)

Un triplete de Δ(27) tiene cuatro bases privilegiadas, una por cada recta de F₃² (R1322): los
autovectores de Z (Higgs localizado), de X (simétrico), de XZ y de XZ². Γ(3) es el subgrupo de
SL(2, ℤ) que actúa trivialmente sobre F₃², y tiene exactamente 4 cúspides, una por cada punto de la
recta proyectiva sobre F₃. Con y_j = Θ_{A₂+jw}(T):

| cerca de la cúspide | textura de rango 1 | las otras tres |
|---|---|---|
| T → i∞ | Z (localizado) | cocientes ≈ 1 |
| T → 0 | X (simétrico) | ≈ 1 |
| T → 1 | XZ² | ≈ 1 |
| T → −1 | XZ | ≈ 1 |

*(Código.)* En los puntos simétricos, cocientes (m₂/m₁, m₃/m₁):

* τ = i: Z y X dan ((√3−1)/2, (√3−1)/2); XZ y XZ² dan (1, √3 − 1). El (√3−1)/2 es exactamente el
  autovector de la transformada de Fourier con y₁ = y₂: y₀/y₁ = 1 + √3, raíz de r² − 2r − 2 = 0.
* τ = ρ: Z, X y XZ dan (½, ½); **XZ² da (1, 0): una familia exactamente sin masa y dos degeneradas.**

*(Código.)* Así que «rango 1 solo en las cúspides» (R1325) vale para las cuatro texturas, y cada
textura tiene su propia cúspide.

## 7. R1335: las cúspides de B⁴

Busco rectas isótropas I = ⟨v, θv⟩ de L_ω (con v² = 0 y ⟨v, θv⟩ = 0) entre los vectores de mayorante
≤ 16 en el punto de Leech. Para cada una calculo:

* **K = I^⊥/I**, una red definida positiva de rango 6 (3 direcciones complejas). Es la parte que
  **no** se decompactifica;
* **ℓ_I**, la clase de Heisenberg (R1311) de las traslaciones a lo largo de I: la recta de F₃² que
  esa cúspide «ve».

Resultado *(código, 22 s)*: 840 rectas y cuatro tipos de K.

| K (det, raíces) | parecido a | ℓ_I | rectas en la ventana |
|---|---|---|---|
| 3, 72 | E₆ | ninguna | 24 |
| 48, 24 | — | ninguna | 192 |
| 27, 18 | A₂³ | X: 45, Z: 1, otras: 2 | 48 |
| 432, 6 | — | X: 414, Z: 54, otras: 108 | 576 |

**Lectura** *(argumento físico, por transferencia de R1334)*:

* En una cúspide con ℓ_I = una recta, la textura del Higgs en la base de esa recta se vuelve de rango 1.
  Por ejemplo, ℓ_I = X da una familia pesada con el Higgs simétrico, y ℓ_I = Z con el Higgs localizado.
* En las cúspides de tipo E₆ y det 48, las traslaciones a lo largo de I caen en el radical: el toro que
  crece no lleva los puntos fijos de las familias. **Ahí no aparece jerarquía de familias.**
* Lo que **no** está hecho: el número de cúspides módulo el grupo aritmético. Los cuatro tipos de K
  dan una cota inferior de 4. Los recuentos de la tabla dependen de la ventana y no son órbitas. Los
  números de raíces de K son recuentos; los nombres E₆ y A₂³ son parecidos, no isomorfismos probados.

## 8. R1336: qué significa físicamente acercarse a una cúspide

Una recta isótropa I tiene 2 direcciones reales. Combina una dirección compleja izquierda con el plano
⅓ derecho en un **T² ordinario con simetría ℤ₃**, cuyo volumen crece al ir a la cúspide. Las otras 3
direcciones complejas izquierdas quedan como red quiral K. En el límite estricto, el espacio-tiempo
gana 2 dimensiones grandes (4 → 6). Pero la jerarquía no lo necesita: cerca de la cúspide del Higgs
localizado, ligera/pesada ≈ 3e^{−2πt/3} (R1325). Para 1/300 basta t = Im T ≈ 3,3 *(código)*. Es un
toro de tamaño moderado, con modos de Kaluza–Klein a la escala de la cuerda. **Es compatible con
D = 4:** es un punto interior a distancia finita, no el límite. *(Argumento físico; la constante entre T
y el volumen físico no está fijada, R1325.)*

Ojo con el realismo: con |y₁| = |y₂| a nivel árbol (R1332), la textura localizada da dos familias
ligeras degeneradas. Para separar las tres hace falta salirse de una sola recta de Heisenberg, por
ejemplo con un vev del Higgs que mezcle direcciones. Esto es una pregunta abierta, no un fallo.

## 9. R1337: el cuadro grande (conjetura)

* **En un punto muy simétrico, los Yukawas son números algebraicos de orden 1.** Si un elemento g del
  grupo aritmético fija el punto z y actúa en F₃², entonces y(z) es autovector de la matriz de Weil
  de g. Así salen (√3 − 1)/2 en i (g = S) y ½ y (1, 0) en ρ (g = ST). Hay degeneraciones, nunca
  jerarquía.
* **La jerarquía mide la cercanía a una cúspide**, no la distancia al punto simétrico: log(pesada/ligera)
  ≈ 2πt/3, y t crece exponencialmente con la distancia hiperbólica. Cada cúspide elige además qué
  dirección del Higgs da la familia pesada (R1334, R1335).
* **«Las tres familias son degeneradas en el punto más simétrico» es falso en la referencia:** en ρ salen
  (1, ½, ½) o (1, 1, 0). La afirmación honesta es más débil: en los puntos simétricos las razones
  quedan fijadas por la simetría (números algebraicos, con degeneraciones parciales).
* **Para el punto de Leech**, la misma lógica dice: si su estabilizador actúa en F₃² mediante algún
  g ≠ 1, y(z_Leech) es un autovector de Weil y las razones son algebraicas y de orden 1. Eso depende
  del centralizador de 6A, que calcula front-b-15. Si en cambio actúa trivialmente, nada impide una
  jerarquía en Leech, y la supresión del factor izquierdo (§4) apuntaría en esa dirección.

## 10. Callejones y avisos

* **Coset de Siegel = |y_j|²:** no (R1333).
* **Término de pegado = |y_j|² en Leech:** no; sale con signo negativo (§4).
* **El valor de |y₁/y₀| en Leech** queda abierto. Hace falta la función de tres puntos de campos
  giratorios **quirales**, o el estabilizador del punto (front-b-15).
* **Recuento de cúspides módulo el grupo:** no hecho; solo tipos (cota inferior 4).

## 11. Siguiente paso concreto

1. **Con el resultado de front-b-15:** ver cómo actúa el estabilizador del punto de Leech sobre F₃².
   Si contiene un g ≠ 1, y(z_Leech) es un autovector de Weil y salen las razones exactas.
2. **Expansión en una cúspide de tipo «X» o «Z» con K de det 432:** escribir y_j como serie de Jacobi
   (theta de K por theta de la recta I) y sumarla en el punto de Leech. Eso da |y₁/y₀| en un marco
   concreto y sirve para comprobar la regla del §4.
3. **Órbitas de cúspides:** comparar las K por isomorfismo (no solo por det y raíces) e incluir el
   pegado con I.

## Referencias

* L. Dixon, D. Friedan, E. Martinec, S. Shenker, *The conformal field theory of orbifolds*, Nucl. Phys.
  B 282 (1987) 13 (campos giratorios, instantones; de memoria, sin arXiv).
* R. Dijkgraaf, E. Verlinde, H. Verlinde, *On moduli spaces of conformal field theories with c ≥ 1*
  (1988) (la simetría τ ↔ T de Γ^{2,2}; de memoria, sin arXiv; la identidad usada aquí está comprobada
  numéricamente).
* J. A. Casas, F. Gómez, C. Muñoz, arXiv:hep-th/9110060 (Yukawas de Z_N, incluido Z6-II).
* A. Baur, H. P. Nilles, A. Trautner, P. K. S. Vaudrevange, arXiv:1901.03251 (T²/ℤ₃: Δ(54),
  simetría modular y CP).
* D. Allcock, J. A. Carlson, D. Toledo, arXiv:math/0007048 (bola U(4,1) de Eisenstein de las superficies
  cúbicas; solo como comparación de tipo).
