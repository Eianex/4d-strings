# Frente B-20 · La simetría del punto de Leech fija la recta X, obliga a una familia sin masa, y la jerarquía observada solo aparece en un punto ajustado

Registros R1350–R1357 (issue #606). Autor `opus-5.5-high`, 17 de diciembre de 2026. Código:
[`src/strings4d/front_b20.py`](../src/strings4d/front_b20.py); pruebas:
[`tests/test_front_b20.py`](../tests/test_front_b20.py) (todas rápidas, unos 50 s con una CPU). Sin
Lean. Continúa [front-b-17.md](front-b-17.md) (R1340–R1347) y usa el centralizador de
[front-b-15.md](front-b-15.md) (R1410). No toca N(A₅⁴D₄), ni el S₃ de W(D₄), ni los modelos Z6-I.

## La idea en siete frases

1. **El estabilizador del punto de Leech existe y es pequeño.** Dentro de U(L_ω) tiene 864
   elementos. Los que vienen de simetrías internas del modelo (elementos de C_Co₀(6A) que fijan el
   plano del espacio-tiempo) dan 144. Sobre el grupo de Heisenberg de las familias, F₃², actúan como
   un ℤ₃: **fijan la recta X y permutan cíclicamente Z → XZ → XZ²**. *(Comprobado con código.)* Esto
   explica la observación de front-b-17: las cúspides Z y XZ/XZ² de igual altura dan los mismos
   números.
2. **La matriz de Weil restringe el vector de Yukawa a dos opciones.** En el marco Z son y ∝ (1, 1, 1)
   o y ∝ (2, −1, −1), es decir, |y₁/y₀| = 1 o ½. *(Código.)*
3. **Criterio de Hesse (exacto):** det M = h₀h₁h₂(y₀³ + y₁³ + y₂³) − y₀y₁y₂(h₀³ + h₁³ + h₂³). Hay una
   familia sin masa exactamente cuando el Yukawa y y el Higgs h están en la misma cúbica del haz de
   Hesse. *(Cálculo simbólico.)*
4. **En el punto de Leech, todo Higgs simétrico deja una familia sin masa.** Todos los vectores
   simétricos caen en la cúbica singular (tres rectas). *(Cálculo simbólico.)* La opción preferida da
   la textura (1, 1, 0). La otra daría la textura «democrática» (1, 0, 0). *(La elección entre las
   dos es un argumento físico.)*
5. **κ no es exactamente 1/√3.** κ² = (1/9)·Σ sobre los 9 instantones dominantes. Solo 3 de ellos
   sobreviven a las líneas de Wilson, y de ahí sale el ⅓. κ vale 0,5747, 0,5773 o 0,5841 según el
   marco. *(Código.)*
6. **Ningún lugar simétrico llega a una cúspide de familias.** Los discos fijos del ℤ₃ terminan en
   cúspides ciegas a las familias (det 48). *(Código.)*
7. **La jerarquía observada pide un punto ajustado.** Con los datos del PDG hacen falta Im T ≈ 2,2
   (leptones) o 3,2 (quarks up), más una pequeña desalineación del Higgs (η ≈ 0,03 o 0,004). Ningún
   punto simétrico lo da. *(Los números, con código; la conclusión, argumento físico.)*

| Registro | Contenido | Confianza |
|---|---|---|
| R1350 | Estabilizador de Leech: 864 en U(L_ω), 144 internos; sobre F₃²: ℤ₆ (internos ℤ₃) que fija X | código |
| R1351 | Autoespacios de Weil sobre y: ⟨(1,1,1)⟩ y {Σy = 0}; y simétrico = (1,1,1) o (2,−1,−1) | código |
| R1352 | det M = h₀h₁h₂Σy³ − y₀y₁y₂Σh³ (haz de Hesse); familia sin masa en Leech | simbólico |
| R1353 | Elección física: y ∝ (2,−1,−1), \|y₁/y₀\| = ½; Higgs X; textura (1,1,0); N_j ≠ \|y_j\|² | argumento físico |
| R1354 | κ exacto: 3 de 9 instantones sobreviven; κ = 0,5747 / 0,5773 / 0,5841 | código |
| R1355 | Lugares fijos del ℤ₃: solo el punto, o un disco con cúspides ciegas (det 48) | código |
| R1356 | PDG: Im T para cada cociente; ajuste (Im T, η) por sector | código |
| R1357 | Cuadro grande: jerarquía solo en un punto ajustado; \|y₁\| = \|y₂\| en toda la bola | argumento físico |

## 1. Lo básico (repaso)

* **Las familias y su grupo de Heisenberg.** Las tres familias viven en los tres puntos fijos del
  «plano ⅓». Dos operaciones actúan sobre ellas. X traslada (familia f → f + 1) y Z multiplica por una
  fase (familia f → ω^f · familia f, con ω = e^{2πi/3}, ω² + ω + 1 = 0). Juntas forman el grupo de
  Heisenberg. Sus clases, módulo fases, forman F₃² = {(a, b) : a, b ∈ {0, 1, 2}}: la clase (a, b) es
  XᵃZᵇ. Las cuatro **rectas** de F₃² son X, Z, XZ y XZ². Cada una da una base de las familias: sus
  vectores propios.
* **El vector de Yukawa.** Por la simetría de Heisenberg, el acoplamiento de tres estados de familia
  a, b, c es Y_abc = y_{b−a} si a + b + c ≡ 0 (mod 3), y 0 en otro caso. Quedan tres números
  (y₀, y₁, y₂). Con el Higgs en la dirección h = (h₀, h₁, h₂), la matriz de masas es
  M[f₁, f₂] = y[f₂ − f₁]·h[−f₁ − f₂] (R1321). Las masas son los valores singulares de M.
* **Matriz de Weil.** Una simetría que conjuga el grupo de Heisenberg (por ejemplo X → X, Z → XZ)
  actúa sobre las tres familias por una matriz 3 × 3 U, la «matriz de Weil», única salvo un factor.
  Si la simetría es exacta en un punto del espacio de módulos, el tensor Y debe ser invariante ahí.
* **El punto de Leech.** Es el punto de la bola B⁴ de módulos del bloque ω donde L_ω se parte en una
  red izquierda L_L ≅ A₂⊗D₄ y una derecha L_R = A₂(−1) (R1340).

## 2. R1350: el estabilizador (pregunta 1)

**Cómo se calcula.** Una simetría del punto de Leech es una isometría de L_ω que conmuta con θ y
conserva L_L y L_R. Es, pues, un par (h_L, h_R) compatible con el pegado de índice 3.

* Los automorfismos de L_L que conmutan con θ: sobre la base tensorial de R1340, se buscan las
  imágenes de v₁…v₄ entre los 72 vectores mínimos. Salen **3456**, la mitad de |O(A₂⊗D₄)| = 6912.
  *(Código.)*
* Los de L_R son las 6 unidades ±ω^k.
* Los pares compatibles con el pegado son **864**. *(Código.)*

**Los que son simetrías del modelo entero.** Un elemento de C_Co₀(6A) que fija **punto a punto** el
plano del espacio-tiempo K se extiende a Γ poniendo la identidad en la red derecha N. Así conmuta
con θ y conserva el punto de Leech. De los 6912 automorfismos de Λ^g = A₂⊗D₄, **48** fijan K punto a
punto. Por R1410 cada uno se extiende a 6 elementos de C_Co₀(6A) (los productos por g^j): son 288
elementos. Restringidos a L_ω dan **144** elementos distintos, todos dentro de los 864. (g³ actúa como
la identidad en el bloque ω.) *(Código.)*

**Su acción sobre las familias** *(código)*:

| grupo | imagen en F₃² |
|---|---|
| 144 internos | {X ↦ X, Z ↦ XᶜZ : c = 0, 1, 2}, 48 elementos cada uno |
| 864 de U(L_ω) | lo anterior por ±1: un ℤ₆, 144 elementos cada uno |

**Sí: fija la recta X y permuta Z → XZ → XZ²** (las rectas que pasan por (c, 1)). El −1 es el −1
central de Γ. Como simetría física va acompañado de un giro de π en el plano transverso (una
rotación de Lorentz) *(argumento físico)*. Sobre las cúspides de la ventana, un elemento interno de
orden 3 lleva las cúspides de recta Z a cúspides XZ/XZ² **de la misma altura**, y las de recta X a
otras de recta X. *(Código.)* Esto explica la observación de R1344.

## 3. R1351: qué obliga la matriz de Weil (pregunta 1, continuación)

Tomo la matriz de Weil U del giro X → X, Z → XZ, normalizada con det U = 1, y calculo su acción sobre
el espacio de los y. *(Código.)*

* autovalor 1 en el plano {y₀ + y₁ + y₂ = 0};
* autovalor ω en la recta (1, 1, 1).

La inversión (el −1, familia f → −f) añade y₁ = ±y₂. Así, **un vector de Yukawa simétrico en el punto
de Leech es, en el marco Z, y ∝ (1, 1, 1) o y ∝ (2, −1, −1)**: |y₁/y₀| = 1 o ½ (y ∝ (0, 1, −1) si la
inversión actúa con signo −).

Pasado al marco X (la transformada de Fourier, la base de vectores propios de X):

* (1, 1, 1) se vuelve (1, 0, 0): un Yukawa «localizado» en el marco X;
* (2, −1, −1) se vuelve (0, 1, 1).

**Lo que no fija la red:** cuál de las dos opciones elige la teoría. Depende de la fase (una raíz
cúbica de la unidad) con la que la simetría actúa sobre el sector torcido. No la he calculado.

## 4. R1352: el criterio de Hesse (resultado exacto)

Para la matriz de masas de §1, con sympy:

    det M = h₀h₁h₂ (y₀³ + y₁³ + y₂³) − y₀y₁y₂ (h₀³ + h₁³ + h₂³).

Si ningún producto se anula, det M = 0 equivale a μ(y) = μ(h), con
μ(x) = (x₀³ + x₁³ + x₂³)/(x₀x₁x₂). Es el parámetro del **haz de Hesse** de cúbicas planas
x₀³ + x₁³ + x₂³ = μ·x₀x₁x₂: las cúbicas invariantes bajo el grupo de Heisenberg. Dicho de otro modo:

> **Una familia no tiene masa exactamente cuando el vector de Yukawa y el vector del Higgs están en
> la misma curva elíptica del haz de Hesse.**

El haz tiene 4 miembros singulares (μ = 3, 3ω, 3ω², ∞), cada uno formado por tres rectas. Hay uno
por cada recta de F₃², y por tanto uno por cada tipo de cúspide (Z, X, XZ, XZ²). Los vectores
simétricos de §3 están todos en el miembro μ = 3:
x₀³ + x₁³ + x₂³ − 3x₀x₁x₂ = (x₀ + x₁ + x₂)(x₀ + ωx₁ + ω²x₂)(x₀ + ω²x₁ + ωx₂). En efecto, (1, 1, 1)
anula el segundo factor, y el plano Σx = 0 es el primero. Lo mismo vale para el Higgs: un Higgs que
respeta el ℤ₃ es (1, 1, 1) (el vector propio de X con valor 1, el único punto fijo aislado) o está en
la recta Σh = 0. Por tanto:

> **En el punto de Leech, cualquier Higgs que respete la simetría deja al menos una familia
> exactamente sin masa (a nivel de árbol).** *(Cálculo simbólico, más la hipótesis de R1351.)*

| y \ h | (1, 1, 1) | (2, −1, −1) | (0, 1, −1) |
|---|---|---|---|
| (1, 1, 1) | **(1, 0, 0)** democrática | (1, 1, 0) | (1, 1, 0) |
| (2, −1, −1) | (1, 1, 0) | (1, 1, 0) | (1, 1, 0) |

(Valores singulares relativos. *Código.*)

## 5. R1353: el marco físico y |y₁/y₀| en Leech (argumento físico)

Dos indicios eligen el plano {Σy = 0}, es decir, **y ∝ (2, −1, −1) y |y₁/y₀| = ½** en el marco Z:

1. **Normalización det U = 1.** Con la matriz de Weil de determinante 1, es el autoespacio de valor
   1. Pero la teoría podría actuar con otra fase.
2. **Modelo de referencia.** Su punto elíptico de orden 3 cuyo estabilizador fija la cúspide X
   (T = ρ − 1, en el toro ℤ₃ sin líneas de Wilson) da exactamente y = (1, −½, −½). *(Código.)* Pero
   ese elemento gira el plano derecho, y así su factor de automorfía no es trivial. Es un indicio, no
   una prueba.

**Higgs físico:** el más simétrico es (1, 1, 1), el vector propio de X (el Higgs del marco X). Con
y ∝ (2, −1, −1) la textura es (1, 1, 0): dos familias pesadas degeneradas y una sin masa. Si la fase
eligiera (1, 1, 1), saldría la textura democrática (1, 0, 0): una pesada y dos sin masa, el punto de
partida clásico de las texturas «democráticas».

**Consecuencia para front-b-17.** La simetría obliga a |y₁/y₀| ∈ {1, ½} en el marco Z. Pero las
normas de marco N_j de R1343–R1344 dan 0,951 y 1,257 en dos cúspides Z distintas. Por tanto **N_j no
es |y_j|² en el punto de Leech.** Esto confirma el aviso de R1347: aquellos números no son Yukawas
físicos.

## 6. R1354: κ, exactamente (pregunta 2)

Al hacer G → λG con (B, A) fijos en Leech, solo cuentan los instantones de acción mínima de la serie
de R1343. En los tres marcos hay **9** en la clase 1, y entonces

    κ² = (1/9) Σ_{9 instantones} Θ_K[Aw](ρ; Am)·e^{2πi m·B·w − iπ m·AᵀCA·w} / Θ_K(ρ).

*(Código; coincide con los κ de R1345 hasta 10⁻⁶.)*

* **3 instantones con w = 0** (solo «momento»). Su factor es Θ_K torcido por el carácter
  k ↦ e^{−2πi⟨k, Am⟩}. Vale 1,031, 1,040 y 1,036 en los tres marcos: casi 1.
* **6 instantones con w ≠ 0.** Su theta de K está desplazada por el vector fraccionario de Wilson Aw,
  que no está en K. Quedan suprimidos: |factor| < 0,06.

Así, κ² ≈ 3/9 = ⅓ porque **las líneas de Wilson matan 6 de los 9 instantones dominantes**. No es la
interferencia «(1, 1, ω)» que propuso front-b-17: esa idea era errónea. Las correcciones vienen de las
6 raíces de K, con |e^{iπρ·2}| = e^{−π√3} ≈ 0,004 cada una:

| marco | κ | κ√3 − 1 |
|---|---|---|
| Z/otra, altura 0,1237 | 0,574698 | −0,46 % |
| X, altura 0,0962 | 0,577301 | −0,01 % |
| Z/otra, altura 0,2165 | 0,584131 | +1,17 % |

**κ → 1/√3 falla como enunciado exacto.** Es 1/√3 + O(e^{−π√3}), y depende del marco. *(Código.)*

## 7. R1355: ¿hay un lugar simétrico que llegue a una cúspide?

De los 144 elementos internos, 18 tienen orden 3 y actúan como giro (Z → XᶜZ, c ≠ 0). *(Código.)*

* 2 fijan **solo** el punto de Leech (su red fija tiene rango 2: es L_R).
* 16 fijan un **disco** complejo que pasa por Leech. Su red fija tiene rango 4, det 81 y signatura
  (2, 2). Las cúspides del disco son **todas** de tipo det K = 48, con 24 raíces y recta de familia
  «ninguna»: cúspides ciegas a las familias.

A lo largo del disco, y se queda en el mismo autoespacio de Weil. Así que |y₁/y₀| en el marco Z es
constante (½, según R1353) hasta la cúspide. **Ningún lugar fijo del ℤ₃ llega a una cúspide Z o X**,
que es donde vive la jerarquía. *(Código; la constancia, argumento físico.)*

## 8. R1356: los datos del PDG (pregunta 3)

Masas del PDG 2024 (S. Navas et al., Particle Data Group, *Phys. Rev. D* 110 (2024) 030001):
m_e = 0,51099895 MeV, m_μ = 105,6583755 MeV, m_τ = 1776,93 MeV (masas de polo);
m_u = 2,16 MeV (MS̄ a 2 GeV), m_c(m_c) = 1,273 GeV, m_t = 172,57 GeV (medida directa). Los cocientes
de quarks mezclan escalas. Correrlos a una escala común (por ejemplo M_Z, con los valores de Xing,
Zhang y Zhou, arXiv:0712.1419) mueve los Im T de abajo en unas décimas.

**Una sola razón.** En la sub-bola sin líneas de Wilson (B = 0) y con el Higgs localizado en el marco
Z, las masas son (|y₀|, |y₁|, |y₁|). Así, cada cociente fija Im T por |Θ_{A₂+w}/Θ_{A₂}|(iT) = cociente.
*(Código, solución exacta de la serie.)*

| cociente | valor | Im T |
|---|---|---|
| m_μ/m_τ | 0,0595 | 1,872 |
| m_e/m_τ | 2,88·10⁻⁴ | 4,418 |
| m_c/m_t | 7,38·10⁻³ | 2,869 |
| m_u/m_t | 1,25·10⁻⁵ | 5,914 |

Las dos familias ligeras salen **siempre degeneradas** (§9), así que un Im T no da los dos cocientes
de un sector a la vez.

**Dos parámetros.** Con el Higgs h = (1, η, η) (localizado en Z más una mezcla par):

* leptones: Im T = 2,201 y η = 0,0296;
* quarks up: Im T = 3,199 y |η| = 0,0037.

Ambos reproducen los dos cocientes de su sector. *(Código.)* Estas alturas son entre 10 y 26 veces
las del punto de Leech (0,10 a 0,22).

## 9. R1357: el cuadro grande (respuesta honesta)

* **Los puntos simétricos no dan jerarquía.** El punto de Leech da |y₁/y₀| ∈ {1, ½}. Los puntos
  elípticos del toro ℤ₃ dan 0,37 (T = i) o ½ (T = ρ − 1). Además, los puntos aislados fijados por un
  subgrupo finito tienen altura acotada (Im T ≲ 1 en los marcos de cúspide). Los lugares fijos del ℤ₃
  de Leech no alcanzan las cúspides de familias (R1355).
* **El único lugar «natural» que llega a la cúspide Z es una sub-bola entera:** la que no tiene líneas
  de Wilson. Es el conjunto fijo de 1_H ⊕ (−1_K), que pertenece a U(L_ω) porque L_ω = H ⊕ K (R1342).
  Ahí **solo Im T fija la jerarquía**, pero Im T es un módulo libre: ninguna simetría elige su valor.
  *(Argumento físico; que 1_H ⊕ −1_K se extienda a todo Γ no está comprobado.)*
* **|y₁| = |y₂| en toda la bola.** El −1 central actúa trivialmente sobre la bola y como −1 sobre F₃².
  Por eso un Higgs localizado en Z da siempre dos familias ligeras degeneradas. Separar e de μ pide un
  segundo número pequeño, como la desalineación η del Higgs. *(Argumento físico.)*
* **Conclusión:** la jerarquía observada **solo se alcanza en un punto ajustado**, no en uno natural.
  El ajuste es suave porque la dependencia es exponencial: basta Im T ≈ 2–3, un número de orden 1.
  Pero nada en la red elige ese valor, ni el pequeño η. Haría falta estabilizar los módulos.

## 10. Callejones sin salida

* **κ = 1/√3 exacto:** falso. Es 1/√3 + O(e^{−π√3}) y depende del marco (R1354). La idea de las fases
  (1, 1, ω) era errónea.
* **Las normas de marco N_j como |y_j|² en Leech:** falso (R1353).
* **Un punto especial cerca de la cúspide Z:** no hay ninguno aislado. Solo existe el lugar sin líneas
  de Wilson, de dimensión positiva y con Im T libre.
* **No calculado:** la fase cúbica de la acción de la simetría sobre el sector torcido, que decide
  entre las texturas (1, 1, 0) y (1, 0, 0).

## 11. Siguiente paso

1. **Fijar la fase.** Calcular la traza del elemento interno de orden 3 sobre los estados
   fundamentales del sector θ (función de partición torcida y retorcida, y su transformación S). Eso
   decide entre (1, 1, 0) y la democrática (1, 0, 0). La democrática sería un punto de partida
   fenomenológico excelente: una familia pesada y dos ligeras, a corregir lejos de Leech.
2. **El y holomorfo fuera de la sub-bola sin líneas de Wilson** (formas de Jacobi en A). Sin él no hay
   valores físicos de |y_j| en puntos genéricos.
3. **Estabilización de Im T:** ver si algún potencial (por ejemplo, umbrales de un lazo) tiene su
   mínimo en Im T ≈ 2–3.

## Referencias

* S. Navas et al. (Particle Data Group), *Review of Particle Physics*, Phys. Rev. D 110 (2024) 030001
  (masas de leptones y quarks).
* Z.-z. Xing, H. Zhang, S. Zhou, *Updated values of running quark and lepton masses*,
  arXiv:0712.1419 (masas a escala común; solo como comparación).
* M. Artebani, I. Dolgachev, *The Hesse pencil of plane cubic curves*, arXiv:math/0611590 (haz de
  Hesse, sus 4 miembros singulares y el grupo de Heisenberg).
* F. Feruglio, *Are neutrino masses modular forms?*, arXiv:1706.08749 (simetría de sabor modular de
  nivel 3; contexto, no usado en las cuentas).
* L. Dixon, D. Friedan, E. Martinec, S. Shenker, *The conformal field theory of orbifolds*, Nucl. Phys.
  B 282 (1987) 13 (Yukawas de campos de giro; de memoria, sin arXiv).
