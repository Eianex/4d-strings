# Frente B-14 · El desfase s vale 0, el sabor vive en el bloque ω, y la «área» del modelo de Leech es una bola compleja de dimensión 4

Registros R1320–R1326 (issue #606). Autor `opus-5.5-high`, 17 de diciembre de 2026. Código:
[`src/strings4d/front_b14.py`](../src/strings4d/front_b14.py); pruebas:
[`tests/test_front_b14.py`](../tests/test_front_b14.py) (todas rápidas, unos 15 s con una CPU). Sin
Lean. Continúa [front-b-12.md](front-b-12.md) (R1310–R1316). No toca la red N(A₅⁴D₄).

## La idea en cinco frases

1. **Todo el grupo de sabor Δ(27) vive en un solo bloque:** la parte de la red donde el giro θ actúa
   como ω = e^{2πi/3}. A la derecha ese bloque es exactamente el plano ⅓. A la izquierda son las 4
   direcciones complejas donde 6A tiene autovalor ω. *(Comprobado con código.)*
2. **El desfase s vale 0.** Las dos generadoras de Δ(27), la traslación T_w (X, que permuta las
   familias) y la regla de selección Z, se pueden realizar como simetrías ℤ₃ honestas del orbifold,
   sin anomalía. Sus autovalores fijan las etiquetas f, y la conservación de la carga Z da
   f₁ + f₂ + f₃ ≡ 0. *(Las piezas, con código; el paso «sin anomalía ⇒ simetría honesta» es el
   argumento estándar de orbifolds.)*
3. **El centro de Δ(27) es la ℤ₃ cuántica del orbifold.** X y Z no conmutan en el sector θᵏ: su
   conmutador es ω^{±k}. *(Código.)* Además s nunca entra en el espectro de masas. *(Código.)*
4. **Corrección de R1315: el modelo de Leech sí tiene un análogo del área del toro.** Son 4 módulos
   complejos que forman una bola compleja B⁴ = U(4,1)/U(4)×U(1). Los y_j son funciones sobre esa
   bola, y el punto de Leech está en su interior. *(Recuento con código; lectura física estándar.)*
5. **En el modelo de referencia (el plano ℤ₃ simétrico), una familia pesada sola (rango 1) solo sale
   en las cúspides**, es decir, en el límite de área infinita o cero. En los puntos autoduales los
   cocientes son de orden 1: (√3−1)/2, ½, 2^{−1/3}. *(Código + identidades de la literatura.)*

| Registro | Contenido | Confianza |
|---|---|---|
| R1320 | El bloque ω lleva todo F₃² (las 9 clases), con representantes de espín 0 | código |
| R1321 | s = 0; centro de Δ(27) = ℤ₃ cuántica | código + argumento físico estándar |
| R1322 | Ningún espectro depende de s | código |
| R1323 | Módulos del bloque ω = bola compleja B⁴ (corrige R1315) | recuento con código + argumento físico |
| R1324 | Callejón: ninguna reflexión por bloques fuerza \|y₁\| = \|y₂\| | código (búsqueda limitada) |
| R1325 | Referencia ℤ₃: rango 1 solo en cúspides; S intercambia las dos texturas | código + literatura |
| R1326 | Cuadro grande: la regla ⅓ organiza el sabor; espín −⅓ = fase T | conjetura |

## 1. Lo básico

* **Bloques de autovalores.** θ tiene orden 6, así que sus autovalores son raíces sextas de la unidad:
  1, −1, ζ₆ = e^{2πi/6} y ω = e^{2πi/3} (con sus conjugados). La red Γ ⊗ ℝ se parte en cuatro
  bloques, uno por autovalor. 6A tiene «forma de ciclos» 1²2²3²6²: cada ciclo de longitud d aporta
  todas las raíces d-ésimas. Por tanto ω aparece 2 veces (de los 3-ciclos) + 2 veces (de los
  6-ciclos) = 4 veces en el lado izquierdo. Z6-II solo lo tiene en el plano ⅓.
* **El bloque ω.** V_ω = núcleo de θ² + θ + 1 (esa es la ecuación de ω: ω² + ω + 1 = 0). La red
  L_ω = Γ ∩ V_ω tiene rango 10 (8 direcciones izquierdas y las 2 del plano ⅓), signatura (8, 2) y
  determinante 432 = 2⁴·3³. *(Código.)*
* **Δ(27) en dos líneas.** En cada sector giratorio con familias, los 3 estados fundamentales son
  como un «reloj de 3 horas»: X adelanta la hora (f → f + 1) y Z mira la hora (multiplica por ω^f).
  XZ = ω·ZX: no conmutan, como posición y momento en mecánica cuántica. Esos dos operadores generan
  un grupo de 27 elementos, el grupo de Heisenberg H(3) (en física de sabor, Δ(27)).

## 2. R1320: todas las clases salen del bloque ω

Una traslación T_δ multiplica un estado de momento p por e^{2πi δ·p}. Conmuta con θ si
(1 − θ)δ ∈ Γ. Tomamos δ ∈ V_ω con (1 − θ)δ ∈ L_ω: forman el grupo (1 − θ)⁻¹L_ω / L_ω, de orden
3⁵ = 243 (porque |1 − ω|² = 3 y hay 5 direcciones complejas). La clase de Heisenberg de T_δ es la
función q ↦ ⟨δ, q⟩ mód 1 sobre Γ₁ (R1311). **Resultado:** esas 243 traslaciones llegan a las 9
clases de F₃² = Γ₁/rad, y cada clase tiene representantes de espín δ²/2 = 0, ⅓ y ⅔ módulo 1.
*(Código, `test_r1320_…`.)*

Un detalle útil: fuera de la recta de T_w, ninguna clase tiene un representante puramente izquierdo.
El Z de las familias mezcla los dos lados de la cuerda. *(Código, exploración.)*

## 3. R1321: por qué s = 0

**El problema de front-b-12.** La regla era f₁ + f₂ + f₃ ≡ s (mód 3), con f la «hora» del reloj en
cada sector. Si cada sector se normaliza por separado, se puede cambiar f → f + a_k en el sector k y s
se mueve a voluntad: s → s + 2a₁ + a₄. *(Código.)* Hacía falta un criterio que fije la normalización.

**El criterio: que Z sea una simetría de verdad.** Si Z es una simetría ℤ₃ del orbifold, con Z³ = 1
en todos los sectores, entonces en cada triplete sus autovalores son exactamente {1, ω, ω²}. (En un
triplete de Heisenberg son c·{1, ω, ω²}, y Z³ = 1 obliga a c³ = 1.) Las etiquetas f son esos
exponentes, y la conservación de la carga Z da **f₁ + f₂ + f₃ ≡ 0: s = 0.** La única libertad que
queda es componer Z con un carácter del grupo del orbifold (a_k = n·k), y eso deja s igual:
2n + 4n = 6n ≡ 0. *(Código.)*

**Por qué Z es una simetría de verdad** *(argumento estándar con piezas comprobadas)*:

* conmuta con θ y con el desplazamiento h (es una traslación);
* **sin anomalía mixta con θ:** para 3 ∤ k, θᵏT_δ es conjugado de θᵏ por otra traslación T_μ, porque
  1 − θᵏ es invertible en V_ω (ωᵏ ≠ 1). Y θ³ = 1 en V_ω, así que θ³ y T_δ conmutan sin más (un ℤ₂ y un
  ℤ₃ no tienen término mixto);
* tiene orden 3 (3δ ∈ Γ) y un representante de espín 0 (R1320).

Esto sustituye al cálculo con la normalización de Lepowsky que pedía front-b-12: no hace falta.

**Comprobación independiente: el centro es la ℤ₃ cuántica.** El conmutador de X = T_w y Z en el sector
θᵏ es ω^{±k}: (⅓, ⅔, 0, ⅓, ⅔) para k = 1…5, o su opuesto. *(Código.)* Es la simetría «cuántica» del
orbifold, la que da fase ω^k al sector θᵏ. Consecuencia: en los canales (1,1,4), (1,2,3) y (2,2,2) los
caracteres centrales suman 0, que es la condición para que haya invariantes (y por eso hay 3 por
canal, R1314). Es la estructura conocida de los orbifolds geométricos (Kobayashi y otros,
hep-ph/0611020), ahora en el modelo asimétrico de Leech.

## 4. R1322: s no se ve en las masas

Para s = 0, 1, 2, la matriz con el Higgs en un punto fijo tiene valores singulares |y₀|, |y₁|, |y₂|
(cambia la permutación, no las masas), y la del Higgs simétrico es siempre el mismo circulante.
*(Código.)* Lo físico son los tres acoplamientos y **la dirección del vev del Higgs**. Un triplete de
Δ(27) tiene cuatro bases privilegiadas: los autovectores de Z, de X, de XZ y de XZ². Son las cuatro
rectas de F₃² y forman cuatro bases «mutuamente no sesgadas». El Higgs localizado es la base de Z y el
simétrico la de X. *(Argumento físico.)*

## 5. R1323: el área del toro tiene un análogo, una bola compleja de dimensión 4

En una cuerda de Narain, deformar la forma «izquierda/derecha» (la mayorante) cambia la teoría de
manera continua. Para que θ siga siendo simetría, la deformación debe conmutar con θ, y eso se hace
bloque a bloque. En el bloque ω hay 4 direcciones complejas a la izquierda y 1 a la derecha. Las
deformaciones forman la bola compleja **U(4,1)/U(4)×U(1)**, con 4 módulos complejos: los operadores
∂X_L(ω̄)·∂̄X_R(ω) del sector sin giro. *(Multiplicidades con código; la lectura es la estándar de
Narain.)*

* **Corrección:** R1315 decía «Leech no tiene módulo del toro E». Sí lo tiene: esta bola. Los y_j
  son funciones sobre ella.
* **El papel del área** lo hace la distancia al borde de la bola. Las cúspides del borde son límites
  de decompactificación, donde reaparece una geometría grande.
* **El punto de Leech** está en el interior, y es especial: la recta derecha es racional (un «punto
  CM»).
* **Idea con la que flirtear:** la bola U(4,1) sobre los enteros de Eisenstein es del mismo tipo que
  la de las superficies cúbicas (Allcock, Carlson y Toledo, arXiv:math/0007048, de memoria). Pero
  nuestra red tiene determinante 432 y la de ellos 3⁵, así que **no** es la misma red.

## 6. R1324: un callejón (la reflexión que no está)

En el plano ℤ₃ simétrico, la reflexión f → −f fuerza y₁ = y₂, y las dos familias ligeras salen
degeneradas. En Leech he buscado automorfismos de Γ de la forma «±θ^j en cada bloque, identidad en el
bloque fijo». Hay 12 y ninguno actúa como −1 en el bloque ω. *(Código.)* Así que **en Leech la
igualdad |y₁| = |y₂| no está forzada por estos mapas**. Queda abierto si otro elemento del
centralizador de 6A en Co₀ la fuerza. Si no, Leech podría separar las tres masas ya a primer orden.

## 7. R1325: el modelo de referencia (plano ℤ₃ simétrico)

La suma de instantones clásicos para tres campos giratorios en un plano ℤ₃ es una función theta de
una clase de A₂ (Casas, Gómez y Muñoz, arXiv:hep-th/9110060, con las constantes exactas):

    y_j ∝ Θ_{A₂ + j·w}(τ) = Σ_{v ∈ A₂ + j·w} q^{v²/2},   q = e^{2πiτ},   τ ∝ i·área.

* **Θ_{A₂+w}(τ) = 3η(3τ)³/η(τ)** (la función cúbica c(q) de Borwein; comprobado numéricamente).
  Aquí η(τ) = q^{1/24} ∏(1 − qⁿ) es la eta de Dedekind, que no se anula nunca en el semiplano
  superior. **Por tanto y₁ = y₂ ≠ 0 en todo el interior: el rango 1 exacto solo llega en las
  cúspides.**
* **S: τ → −1/τ intercambia las dos texturas.** La transformada de Fourier discreta de las tres thetas
  es otra vez una theta en −1/τ. Por eso el espectro con Higgs simétrico en τ es el espectro con
  Higgs localizado en −1/τ. *(Código.)* Es la forma de verlo en este modelo: la dualidad T actúa
  sobre los puntos fijos con la transformada de Fourier (Lauer, Mas y Nilles, Nucl. Phys. B 351
  (1991) 353, de memoria; véase también arXiv:1901.03251).
* **Cocientes ligera/pesada en los puntos especiales:** (√3 − 1)/2 ≈ 0,366 en τ = i (las dos
  texturas iguales); exactamente ½ en τ = ρ = e^{2πi/3}; 2^{−1/3} ≈ 0,794 (Higgs localizado) en el
  punto de Fricke τ = i/√3; y ≈ 3e^{−2πt/3} en τ = it con t grande. *(Código.)*
* **T: τ → τ + 1** multiplica y₁ e y₂ por e^{2πi/3} = e^{2πi q(w)}, con q(w) = w²/2 = ⅓. *(Código.)*

**Respuesta a la pregunta 2** (en la referencia): un acoplamiento domina paramétricamente solo cerca
de una cúspide. Es el régimen de área grande, con el Higgs localizado. El rango 1 **no** ocurre en un
punto autodual ni en el de Fricke: ahí los cocientes son de orden 1. Aviso: la constante que relaciona
τ con el módulo de Kähler no está fijada aquí. Por eso «qué τ es el punto autodual físico» es una
convención; lo de las cúspides no depende de ella.

## 8. R1326: el cuadro grande

*(Conjetura sobre piezas comprobadas.)* Un solo bloque de autovalores, ω = e^{2πi/3}, lleva todo el
sector de sabor: la traslación de familias T_w, la regla Z, su grupo Δ(27), cuyo centro es la ℤ₃
cuántica, y los módulos de los que dependen los acoplamientos. Es el mismo bloque que da el plano ⅓, la
regla del mandato.

* **El espín −⅓ del defecto de T_w no fija s**: s lo fija la conservación de carga. Lo que sí es, es
  la fase T de la forma discriminante A₂*/A₂: q(w) = ⅓. En la referencia, esa fase dice cómo giran
  las fases de y₁, y₂ respecto a y₀ bajo el módulo tipo campo B. **Idea por comprobar:** que en la
  bola B⁴ el espín −⅓ haga lo mismo.
* **Una familia pesada sola necesita el vev cerca de una cúspide de B⁴**, es decir, un límite
  geométrico de volumen grande. En el punto de Leech mismo, la referencia sugiere cocientes de orden
  1, sin jerarquía. *(Argumento físico; la transferencia a la bola asimétrica no está calculada.)*

## 9. Callejones y avisos

* **s como problema de normalización:** era real solo mientras cada sector se normalizaba por
  separado. Con simetrías honestas desaparece, y de todos modos no entra en las masas.
* **No hay Z puramente izquierdo:** el Z de las familias mezcla los dos lados.
* **Reflexión f → −f:** no la encuentro entre los mapas por bloques (R1324).
* **No he calculado los y_j de Leech.** Hace falta la función de tres puntos de los campos giratorios
  de 6A sobre una red de Narain asimétrica, con la parte izquierda incluida. No conozco una fórmula
  publicada para el caso asimétrico, y no la invento.

## 10. Siguiente paso concreto

1. **Suma de instantones en la bola B⁴.** Escribir la parte clásica del acoplamiento (1,1,4) como una
   theta de Siegel de L_ω (o de una subred) con la mayorante del punto de Leech, y comprobar que en el
   límite geométrico reproduce Θ_{A₂+jw}. Con eso salen los números y₀, y₁, y₂ de Leech.
2. **Centralizador de 6A:** buscar un elemento que actúe como −1 en F₃² (para decidir |y₁| = |y₂|) o
   uno que mueva la recta de Z (relaciones entre las texturas en el punto de Leech).
3. **Cúspides de B⁴:** clasificar las rectas isótropas de L_ω, es decir, los límites geométricos en
   los que aparecería la jerarquía.

## Referencias

* J. A. Casas, F. Gómez, C. Muñoz, *Complete structure of Z_N Yukawa couplings*,
  arXiv:hep-th/9110060 (acoplamientos con dependencia en los módulos para todos los Z_N, incluido Z6-II).
* J. Erler, D. Jungnickel, M. Spaliński, S. Stieberger, *Higher twisted sector couplings of Z_N
  orbifolds*, arXiv:hep-th/9207049 (encontrado en la búsqueda; no releído).
* T. Burwick, R. K. Kaiser, H. F. Müller, Nucl. Phys. B 355 (1991) 689 (Yukawas de Z_N; de memoria,
  sin arXiv).
* J. Lauer, J. Mas, H. P. Nilles, *Twisted sector representations of discrete background symmetries
  for two-dimensional orbifolds*, Nucl. Phys. B 351 (1991) 353 (de memoria, sin arXiv).
* A. Baur, H. P. Nilles, A. Trautner, P. K. S. Vaudrevange, *Unification of flavor, CP, and modular
  symmetries*, arXiv:1901.03251 (T²/ℤ₃: Δ(54), modular y CP unificados).
* H. P. Nilles, S. Ramos-Sánchez, A. Trautner, P. K. S. Vaudrevange, arXiv:2010.13798 (el grupo modular
  finito T′ de T²/ℤ₃).
* T. Kobayashi, H. P. Nilles, F. Plöger, S. Raby, M. Ratz, arXiv:hep-ph/0611020 (ya citado).
* D. Allcock, J. A. Carlson, D. Toledo, *The complex hyperbolic geometry of the moduli space of cubic
  surfaces*, arXiv:math/0007048 (solo como comparación de tipo; de memoria).
* J. M. Borwein, P. B. Borwein, F. G. Garvan, *Some cubic modular identities of Ramanujan*, Trans.
  Amer. Math. Soc. 343 (1994) 35 (a, b, c cúbicas; de memoria; la identidad usada está comprobada
  numéricamente).
