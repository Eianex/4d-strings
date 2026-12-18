# Frente B-21 · La fase del ℤ₃ de Leech sobre las familias: textura (1, 1, 0), no democrática

Registros R1360–R1366 (issue #606). Autor `opus-5.5-high`, 17 de diciembre de 2026. Código:
[`src/strings4d/front_b21.py`](../src/strings4d/front_b21.py); pruebas:
[`tests/test_front_b21.py`](../tests/test_front_b21.py) (todas rápidas, unos 35 s con una CPU). Sin
Lean. Continúa [front-b-20.md](front-b-20.md) (R1350–R1357). No toca N(A₅⁴D₄), ni el S₃ de W(D₄),
ni los modelos Z6-I.

## La idea en siete frases

1. **El giro θ del modelo se parte en tres simetrías de la red.** Son el 6A solo a la izquierda
   (g_L), el giro solo derecho del plano ⅓ (r) y el giro solo derecho del resto del lado derecho
   (r_resto). Las tres son automorfismos de Γ y conmutan con θ. *(Comprobado con código.)*
2. **El ℤ₃ interno de R1350 es, módulo θ, el giro solo derecho r del plano ⅓.** Sobre el bloque ω,
   r actúa como (1 a la izquierda, ω a la derecha). Es un elemento del estabilizador de Leech, y sobre
   las familias es la transvección que fija X. Los 144 elementos internos son potencias de g_L = θ·r⁻¹·r_resto⁻¹
   por un núcleo que no toca las familias. *(Código.)*
3. **Por eso la fase buscada es la de un giro del lado derecho, y el lado izquierdo no interviene.**
   r solo toca el factor quiral derecho A₂(−1) del plano ⅓. Ese factor es **el mismo** objeto que en
   el modelo de referencia (el toro ℤ₃) en su punto SU(3), T₀ = ρ − 1. *(La identificación es un
   argumento físico; las piezas de red, con código.)*
4. **El modelo de referencia mide la fase.** En T₀ = ρ − 1, el giro solo derecho actúa sobre los
   Yukawas con valor propio 1 en el plano (2, −1, −1) y ω en la recta democrática (1, 1, 1). Los
   Yukawas exactos de ese punto son y = (1, −½, −½). *(Código, hasta 10⁻¹².)*
5. **Resultado: en el punto de Leech, y ∝ (2, −1, −1) en el marco Z.** Con el Higgs simétrico la
   textura es (1, 1, 0): dos familias pesadas degeneradas y una sin masa. **La democrática (1, 0, 0)
   queda excluida.** *(Argumento físico apoyado en código; confianza media-alta.)*
6. **No hay torsión discreta que cambie la respuesta.** Las únicas libertades de normalización son
   caracteres del grupo de giros, y se cancelan en todo acoplamiento permitido. La única alternativa
   que queda abierta es que y se anule por completo en Leech. *(Argumento físico.)*
7. **La sub-bola sin líneas de Wilson sí es un lugar simétrico** (pregunta 2). La reflexión −1 sobre
   la red unimodular H se extiende a Γ, porque Γ = H ⊕ H^⊥. En ella el único módulo es T.
   *(Código.)*

| Registro | Contenido | Confianza |
|---|---|---|
| R1360 | θ = g_L·r·r_resto; r = (1, ω) en L_ω es la transvección de familias; internos = g_L^c × núcleo | código |
| R1361 | El carácter de giro det_L/g_R (parte cúbica) depende solo de la acción sobre F₃²; ninguna transvección es «sin giro» | código |
| R1362 | Referencia: T₀ = ρ − 1 es punto SU(3); el giro solo derecho fija el plano (2, −1, −1) y mueve la recta (1, 1, 1) por ω | código |
| R1363 | Leech: y ∝ (2, −1, −1); textura (1, 1, 0); la democrática queda excluida | argumento físico + código |
| R1364 | Sin dependencia de torsión discreta; la única alternativa es y(Leech) = 0 (abierta) | argumento físico |
| R1365 | La reflexión de la sub-bola sin líneas de Wilson se extiende a Γ (con −1 fuera de L_ω) | código |
| R1366 | Cuadro grande: Leech es un punto «dos pesadas + una sin masa»; masas = transformada de Fourier de y | código + argumento físico |

## 1. Lo básico (repaso)

* **El modelo.** La red de Narain es Γ = pegado(Λ ∩ F^⊥, N(−1)), con Λ la red de Leech (24 direcciones
  izquierdas) y N = A₂ ⊕ D₄ (6 direcciones derechas). El giro es θ = 6A a la izquierda y Z6-II a la
  derecha. El Z6-II es el elemento de Coxeter de A₂ (giro de 120°, el «plano ⅓») junto con un elemento
  de W(D₄) (los planos de giro ⅙ y ½).
* **El bloque ω y las familias.** L_ω es la parte de la red donde θ actúa como ω = e^{2πi/3}
  (ω² + ω + 1 = 0). Tiene rango 10: 8 direcciones izquierdas y las 2 del plano ⅓. Las tres familias
  forman un triplete del grupo de Heisenberg, con X (traslación, familia f → f + 1) y Z (fase ω^f).
  Sus clases forman F₃², y las cuatro rectas de F₃² (X, Z, XZ, XZ²) dan cuatro bases de familias.
* **El vector de Yukawa.** El acoplamiento de tres familias es Y_abc = y_{b−a} si a + b + c ≡ 0 (mód 3),
  y 0 si no. Con el Higgs h, la matriz de masas es M[f₁, f₂] = y[f₂ − f₁]·h[−f₁ − f₂] (R1321).
* **La pregunta de front-b-20.** En el punto de Leech la simetría (un ℤ₃ que fija X y lleva Z → XZ)
  obliga a y a estar en uno de dos subespacios (R1351): la recta (1, 1, 1) o el plano
  {y₀ + y₁ + y₂ = 0}, cuyo representante simétrico es (2, −1, −1). Cuál de los dos depende de una
  raíz cúbica de la unidad, la fase con la que la simetría actúa sobre los estados torcidos. La recta
  da la textura democrática (1, 0, 0): una familia pesada y dos sin masa. El plano da (1, 1, 0).

## 2. R1360: θ se parte en tres, y el ℤ₃ interno es un giro del lado derecho

**Tres factores.** Sobre las 30 coordenadas ambiente (24 de Leech, 6 de N):

* g_L = 6A en las 24 coordenadas de Leech y la identidad en N;
* r = el giro de 120° (elemento de Coxeter) en el sumando A₂ de N y la identidad en el resto;
* r_resto = el elemento de W(D₄) en el sumando D₄ de N y la identidad en el resto.

Se cumple θ = g_L·r·r_resto, y los tres conservan Γ y conmutan con θ. *(Código.)* Que r conserve Γ no
es casual: el elemento de Coxeter es un elemento del grupo de Weyl de A₂, así que no mueve las clases
de A₂*/A₂ que usa el pegado.

**r en el bloque ω.** Restringido a L_ω, r es (identidad en L_L, ω en L_R): un elemento de orden 3 de
los 864 del estabilizador de Leech (R1350). Sobre F₃² es una transvección que fija X. g_L da la
transvección inversa, y θ actúa trivialmente sobre F₃². *(Código.)*

**Los 144 internos.** Sus determinantes en los bloques de 6A sobre Leech son:

| bloque de 6A | determinante |
|---|---|
| ζ₆ = e^{2πi/6} (2 dimensiones complejas) | ±ω^c |
| ω (4 dimensiones complejas) | ±ω^c (el mismo) |
| −1 y fijo | 1 |

Aquí c es el parámetro de la transvección. *(Código.)* Es exactamente lo que hace g_L^c: el ℤ₃
interno de R1350 es **el propio 6A actuando solo a la izquierda**, por un núcleo (48 elementos de la
forma 1 ⊗ σ con σ en el estabilizador de una raíz de D₄) que no toca las familias.

**Consecuencia.** Como θ está «gaugeado» (los estados físicos son invariantes bajo θ), el ℤ₃ interno
actúa sobre los acoplamientos físicos igual que r⁻ᶜ·r_resto⁻ᶜ (por un elemento del núcleo).
*(Argumento estándar de orbifolds.)*

## 3. R1361: el carácter de giro

En cada elemento h de los 864 miro dos números: el determinante de h en las 4 direcciones complejas
izquierdas del bloque ω en Leech (det_L) y su autovalor en la dirección compleja derecha (g_R). La
parte cúbica de det_L/g_R (la potencia de ω que queda tras quitar el signo) **depende solo de cómo
actúa h sobre las familias**:

* vale 1 en los elementos que no tocan F₃² (incluido el −1);
* vale ω o ω² en las dos clases de transvecciones, una para cada clase.

*(Código.)* Dicho de otro modo: en el estabilizador de Leech **no existe ninguna transvección «sin
giro»**. Todas giran el bloque ω por una raíz cúbica que va pegada a la transvección. Esto ya indica
que la normalización «pura» de la matriz de Weil (la de una transvección sin giro, como el
desplazamiento T → T + 1 del modelo de referencia, que deja invariante la recta) no es la que se
aplica aquí.

## 4. R1362: el modelo de referencia en su punto SU(3)

**El punto.** En el toro ℤ₃ con T = b + i g√3 (convención de front-b-17), tomo T₀ = ρ − 1, es decir
g = ½ y b = −3/2. Entonces G − B = [[1, 1], [−2, 1]] y G + B = [[1, −2], [1, 1]] son enteras. Así hay
vectores con p_R = 0 y vectores con p_L = 0, ambos de rango 2:

    Γ^{2,2} ⊃ A₂ ⊕ A₂(−1)   (índice 3).

Es el punto de simetría SU(3) del toro, la copia exacta en el modelo de referencia de la
descomposición de Leech L_ω ⊃ L_L ⊕ L_R = (A₂⊗D₄) ⊕ A₂(−1). *(Código.)*

**El giro solo derecho.** r_H = (1 en A₂, giro de 120° en A₂(−1)) es una isometría entera de Γ^{2,2},
conmuta con el giro θ_H del toro y no es ±θ_H^k. *(Código.)* Así que mueve el módulo T y lo deja fijo
en T₀: actúa sobre T como el estabilizador de orden 3 de T₀, γ = [[−2, −3], [1, 1]].

**Lo que hace sobre los Yukawas.** Los Yukawas exactos son y_j = Θ_{A₂+jw}(T), con
Θ_{A₂+jw}(T) = Σ_{v ∈ A₂+jw} e^{iπT v²} (Casas, Gómez y Muñoz). Ajusto la matriz ρ(γ) de
y(γT) = (cT + d)·ρ(γ)·y(T) en seis puntos al azar (residuo 6·10⁻¹⁶). En T₀:

| dirección | autovalor de (cT₀ + d)·ρ(γ) |
|---|---|
| (2, −1, −1) | **1** |
| (1, 1, 1) | ω = cT₀ + d |

*(Código, hasta 10⁻¹².)* Y en efecto y(T₀) = (1, −½, −½) exactamente. **El giro solo derecho del
plano ⅓, en el punto SU(3), conserva el plano y mueve la recta democrática.**

## 5. R1363: la fase en el punto de Leech

**El argumento** *(argumento físico; cada pieza de red, con código)*:

1. El ℤ₃ de Leech actúa sobre los acoplamientos como r⁻ᶜ (R1360), por r_resto y por el núcleo.
2. r solo actúa sobre el factor quiral derecho A₂(−1). En el punto de Leech, el bloque ω es un factor
   izquierdo (L_L), un factor derecho (A₂(−1)) y su pegado de índice 3. Los estados torcidos con
   familia son pares diagonales (estado izquierdo, estado derecho b). Sobre el acoplamiento, r solo
   multiplica el factor derecho, la «función de tres puntos» de tres campos de giro del A₂ quiral
   derecho con giro ⅓ cada uno.
3. Ese factor derecho es **el mismo objeto matemático** en el modelo de referencia en T₀: la misma red
   A₂(−1), el mismo giro, el mismo canal (tres giros ⅓ en el plano ⅓; en Leech el canal (θ, θ, θ⁴)
   también da ω, ω, ω⁴ = ω en el bloque ω). La parte izquierda de cada modelo es distinta (A₂ frente a
   A₂⊗D₄), pero r no la toca.
4. Los fermiones derechos del plano ⅓ también giran con r. Pero el acoplamiento de Yukawa (un escalar
   en la imagen −1 y dos fermiones en la imagen −½) conserva el momento H de cada plano, así que su
   fase total es 1. Lo mismo vale para los bosones derechos sin osciladores: el producto de tres
   vacíos torcidos de giros (⅓, ⅓, ⅓) tiene componente vacío–vacío no nula, así que no da fase.
5. r_resto no toca L_ω, así que es una simetría en **toda** la bola. Si actuara con una fase no trivial
   sobre este canal, anularía el canal en toda la bola, incluso cerca de las cúspides de det 432, donde
   el acoplamiento tiende al del modelo de referencia (R1343), que no es nulo. Por tanto actúa
   trivialmente.

**Conclusión.** En Leech, y está en el autoespacio de r con el mismo valor propio que en el modelo de
referencia: el plano. El −1 central fija todos los puntos de la bola, y cerca de una cúspide
y₁ = y₂ ≠ 0. Así actúa con signo +, y descarta (0, 1, −1). Queda

    y(Leech) ∝ (2, −1, −1)   (marco Z),   |y₁/y₀| = ½,

y con el Higgs simétrico h = (1, 1, 1) la textura es **(1, 1, 0)**. Esto confirma la elección de
R1353 con un argumento distinto y más directo. **La textura democrática (1, 0, 0) queda excluida.**

**Segunda vía (coherencia).** R1361 dice que en Leech toda transvección gira el bloque ω por una raíz
cúbica pegada a ella. El desplazamiento T → T + 1 del modelo de referencia es una transvección sin
ningún giro, y deja invariante la recta (ρ(T) = diag(1, ω, ω), autovalor 1 solo en (1, 0, 0)_Z). La
recta democrática solo saldría con una transvección sin giro en el estabilizador de Leech, y no hay
ninguna. *(Código para el carácter; la lectura, argumento físico.)*

**Lo que no está demostrado.** El paso 3 (que el factor derecho y su acción sean literalmente los
mismos en los dos modelos, incluida la normalización del levantamiento) es un argumento de
factorización quiral, no un cálculo del acoplamiento de Leech. Un cálculo directo pediría la función
de tres puntos de los módulos torcidos de V_{A₂⊗D₄}. No la he hecho.

## 6. R1364: ¿depende de una elección discreta?

* **Torsión discreta, no.** El levantamiento de una simetría a los sectores torcidos solo es ambiguo
  por un carácter del grupo de giros, ε(θᵏ) = λᵏ (la «simetría cuántica»). En un acoplamiento
  permitido los giros suman 0 mód 6 (canal (1, 1, 4)), y los caracteres se cancelan. La torsión
  discreta H²(ℤ₆ × ℤ₃, U(1)) = ℤ₃ solo importaría si también se orbifoldeara por el ℤ₃ de Leech, y no
  se hace. *(Argumento físico estándar; Vafa, Nucl. Phys. B 273 (1986) 592.)*
* **Lo que sí queda abierto: y(Leech) = 0.** Los elementos del núcleo (no tocan las familias) actúan
  sobre el acoplamiento por un número. Si alguno de orden 3 diera ω, todo y se anularía en Leech. Los
  8 elementos de orden 3 del núcleo fijan una sub-bola de dimensión compleja 2 (red fija de rango 6)
  que pasa por Leech y llega a cúspides **con familias**, de tipo det K = 27 (rectas Z, X y «otra»).
  *(Código, exploración con cota 20.)* Si el acoplamiento no se anula cerca de esas cúspides, el núcleo
  actúa trivialmente y y(Leech) ≠ 0. No está comprobado, porque las cúspides de det 27 no tienen aún un
  modelo de referencia.

## 7. R1365: la sub-bola sin líneas de Wilson es un lugar simétrico (pregunta 2)

En una cúspide de det 432, L_ω = H ⊕ K con H unimodular (signatura (2, 2), det 1) y K de det 432
(R1342).

* **1_H ⊕ −1_K, extendido con +1 fuera de L_ω, no conserva Γ.** El −1 no es trivial en la parte
  3-ádica de K*/K. *(Código.)*
* **Pero s_H = −1 en H, +1 en H^⊥, sí la conserva.** Como H es par y unimodular, se separa:
  Γ = H ⊕ (Γ ∩ H^⊥). Además conmuta con θ. *(Código.)* Junto con el −1 central da
  −s_H = 1_H ⊕ −1_K ⊕ (−1 en L_ω^⊥), y sobre L_ω es exactamente 1_H ⊕ −1_K. *(Código.)*
* **Su lugar fijo en la bola** son las rectas negativas contenidas en H ⊗ ℂ: la sub-bola sin líneas de
  Wilson, de dimensión compleja 1, con coordenada T. Ahí el único módulo es T (Im T y el campo B,
  Re T).
* **Como simetría física**, s_H invierte 2 direcciones izquierdas y las 2 derechas del plano ⅓. A la
  derecha es un giro de π del plano ⅓ (con sus fermiones): una simetría interna de tipo R.
  *(Argumento físico.)*

Así se cierra la nota de R1357: la sub-bola sin líneas de Wilson **es** un lugar simétrico de todo
el modelo, no solo de L_ω.

## 8. R1366: el cuadro grande (pregunta 3, versión honesta)

**Masas en Leech.** Con el Higgs simétrico h = (1, 1, 1), M[f₁, f₂] = y[f₂ − f₁] es una matriz
**circulante**. Sus valores singulares son los módulos de la transformada de Fourier discreta de y:

    m_k = |y₀ + ω^k y₁ + ω^{2k} y₂|,   k = 0, 1, 2.

Para y = (2, −1, −1): m = (0, 3, 3). La familia sin masa es k = 0, y su masa es |y₀ + y₁ + y₂|, la
componente democrática de y. *(Código.)*

**Lejos de Leech.** Si y = (2, −1, −1) + δy, a primer orden:

* familia ligera: m₀/m_pesada = |δy₀ + δy₁ + δy₂|/3, lineal en el desplazamiento;
* las dos pesadas: 3 + O(δy), y se separan también a primer orden.

**Lo que implica.** El patrón natural cerca de Leech es 1 : 1 : δ: dos pesadas casi iguales y una
ligera. El observado es una pesada y dos ligeras muy separadas (m_μ/m_τ ≈ 0,06, m_e/m_τ ≈ 3·10⁻⁴;
m_c/m_t ≈ 7·10⁻³). Para llevar la segunda masa de 3 a 0,18 (×0,06) hace falta un desplazamiento de
orden 1 en y: no es una distancia natural. **El punto de Leech explica bien que haya una familia
mucho más ligera que las otras, pero tiene la jerarquía «al revés»**: separa una ligera de dos
pesadas, no una pesada de dos ligeras. *(Las fórmulas, con código; la conclusión, argumento físico.)*

Esto refuerza R1357: la jerarquía observada vive cerca de una cúspide de familias (Im T ≈ 2–3 en la
sub-bola sin líneas de Wilson, que ahora sabemos que es un lugar simétrico), no cerca del punto de
Leech. La idea de una «familia pesada en el punto más simétrico» (democrática) no se sostiene en
este modelo.

## 9. Callejones sin salida

* **La textura democrática en el punto de Leech:** excluida (R1363), salvo que el argumento de
  factorización quiral falle.
* **Z(θ, h) por transformación S:** ⟨θ, h⟩ = ℤ₆ × ℤ₃ no es cíclico, así que Z(θ, h) no está en la
  órbita modular de ninguna traza sin giro Z(1, g). La transformación S no fija la fase por sí sola:
  solo la relaciona con Z(h, θ⁻¹), igual de ambigua. Por eso usé el factor derecho y el modelo de
  referencia.
* **La norma «pura» de Weil (det U = 1, o sin giro):** no es la que actúa en Leech. Todas las
  transvecciones del estabilizador llevan un giro (R1361).
* **(1, 1, 0) como punto de partida de la jerarquía:** da 1 : 1 : δ, no 1 : ε : ε² (R1366).

## 10. Siguiente paso

1. **Cerrar y(Leech) ≠ 0:** construir el marco de una cúspide de det 27 y ver si el acoplamiento tiene
   allí un límite no nulo, como en las de det 432 (R1343). Así se comprueba que el núcleo ℤ₃ actúa
   trivialmente.
2. **Cálculo directo del factor izquierdo:** la función de tres puntos de los módulos torcidos de
   V_{A₂⊗D₄} (Bakalov y Kac), para convertir R1363 de argumento físico en cálculo.
3. **Jerarquía en la sub-bola simétrica:** ahora que la sub-bola sin líneas de Wilson es un lugar fijo
   de una simetría de Γ, buscar un potencial de un lazo restringido a T que tenga su mínimo en
   Im T ≈ 2–3.

## Referencias

* L. Dixon, D. Friedan, E. Martinec, S. Shenker, *The conformal field theory of orbifolds*, Nucl. Phys.
  B 282 (1987) 13 (campos de giro y sus funciones de tres puntos; de memoria, sin arXiv).
* J. A. Casas, F. Gómez, C. Muñoz, *Complete structure of Z_N Yukawa couplings*, arXiv:hep-th/9110060
  (Yukawas del toro ℤ₃ como funciones theta).
* B. Bakalov, V. G. Kac, *Twisted modules over lattice vertex algebras*, arXiv:math/0402315 (módulos
  torcidos de álgebras de vértices de red y su estado fundamental).
* C. Vafa, *Modular invariance and discrete torsion on orbifolds*, Nucl. Phys. B 273 (1986) 592
  (torsión discreta; de memoria, sin arXiv).
* T. Kobayashi, H. P. Nilles, F. Plöger, S. Raby, M. Ratz, *Stringy origin of non-Abelian discrete
  flavor symmetries*, arXiv:hep-ph/0611020 (Δ(27)/Δ(54) en orbifolds; contexto).
* S. Navas et al. (Particle Data Group), *Review of Particle Physics*, Phys. Rev. D 110 (2024) 030001
  (cocientes de masas citados en §8, los de R1356).
