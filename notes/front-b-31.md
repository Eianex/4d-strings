# Frente B-31 · ¿Es V_W un modelo 3-3-1? Medio sí: el lado débil tiene la forma 3-3-1, el color no

Registros R1710–R1717 (issue #606). Autor `opus-5.5-high`, 18 de diciembre de 2026. Código:
[`src/strings4d/front_b31.py`](../src/strings4d/front_b31.py); pruebas:
[`tests/test_front_b31.py`](../tests/test_front_b31.py) (las rápidas tardan unos 2 min con una CPU;
la comparación de índices en tres puntos necesita `STRINGS4D_SLOW=1`). Sin Lean. Continúa
[front-b-30.md](front-b-30.md) (R1700–R1707) y [front-b-28.md](front-b-28.md). No toca
N(A₅⁴D₄), el teorema de color del lado de la red ni Z6-I frente a Z6-II.

## La idea en siete frases

1. **El motor exacto ya funciona en cualquier punto de la bola B⁴.** Lo aplico en V_W, donde el
   álgebra gauge es su(3)_F ⊕ su(3)_W ⊕ u(1)⁶. Obtengo el espectro sin masa completo, con todos los
   sectores. La invariancia modular se cumple hasta 10⁻¹³. *(Código.)*
2. **El color sigue sin antiquarks quirales.** En V_W, θ³ es singlete de color, el sector sin
   torcer da el 10 de color y θ² es vectorial. Lo quiral de color vuelve a ser 27 × 3 + 10̄.
   *(Código.)*
3. **Y no los hay en ningún punto cercano.** El índice quiral por carga es idéntico en tres puntos
   muy distintos (W_R, P* y V_W). Además, un índice quiral no cambia al mover los módulos. Por eso
   ningún punto de los planos ⅙ y ½, ni del lugar B², tiene antiquarks quirales.
   *(Código + argumento físico.)*
4. **su(3)_W no es lo que parecía.** Viene de dos D₄ que θ intercambia, y su generador diagonal
   (el «Cartan») no está dentro de las cargas I: un tercio lo ponen dos corrientes «ocultas» Z.
   Esto corrige una hipótesis de R1705. *(Código.)*
5. **El lado débil sí tiene la forma 3-3-1.** Del sector θ salen 3 (3_c, 3_W), y del sector θ³
   salen tripletes débiles sin color. La anomalía de su(3)_W cancela como 3 familias × 3 colores =
   9 contra 9 (1, 3̄). *(Seis de los nueve se ven en el código; los otros tres los impone la
   anomalía.)*
6. **Pero no hay hipercarga, y faltan antiquarks.** Ninguna hipercarga hecha con las cargas I
   funciona. Además, θ² tiene 6 antitripletes vectoriales, y un modelo 3-3-1 necesitaría 9
   quirales. *(Código.)*
7. **Veredicto.** V_W es **medio modelo 3-3-1**. «Tres familias porque hay tres colores» no sale
   de aquí: en la cuerda la anomalía se cancela sola, y los dos 3 tienen orígenes distintos.
   *(Argumento físico sobre resultados de código.)*

| Registro | Contenido | Confianza |
|---|---|---|
| R1710 | Motor exacto en B⁴; espectro completo de V_W; anomalías U(1) nulas | código |
| R1711 | Color en V_W: 27 × 3 + 10̄, sin (3̄, 1) quirales | código |
| R1712 | Mismo índice quiral en W_R, P* y V_W ⇒ sin antiquarks en B² × (módulos ⅙, ½) | código + argumento físico |
| R1713 | su(3)_W: D₄ ⊕ D₄′ intercambiados, automorfismo interno; el Cartan es ⅔ I + ⅓ Z | código |
| R1714 | Multipletes de su(3)_W: 3 (3, 3) y 9 (1, 3̄) netos (6 vistos + 3 por anomalía) | argumento físico sobre código |
| R1715 | Sin hipercarga en las cargas I; 6 antitripletes, no 9 | código |
| R1716 | Referencias 3-3-1 verificadas | literatura |
| R1717 | Veredicto: medio 3-3-1; callejón sin salida para «el MS dentro de un 3-3-1» | argumento físico |

## 1. Lo básico

* **Qué es un modelo 3-3-1.** El Modelo Estándar (MS) tiene el grupo SU(3)_c × SU(2)_L × U(1)_Y:
  el color, el débil y la hipercarga. Un modelo 3-3-1 agranda el débil a SU(3)_L, con un U(1)_X
  aparte. Al romperse SU(3)_L × U(1)_X → SU(2)_L × U(1)_Y, la hipercarga es Y = β T₈ + X. Aquí T₈
  es el generador diagonal de SU(3)_L que no está en SU(2)_L, y β es un número fijo del modelo.
  Cada triplete débil se parte en un doblete del MS y un estado más.
* **La anomalía de SU(3)_L.** Un triplete zurdo aporta +1 y un antitriplete −1, y la suma debe
  ser 0. Los quarks son tripletes de color, así que cada (3_c, 3_L) cuenta 3 veces. En el modelo
  mínimo, Pisano y Pleitez ponen dos familias de quarks en 3̄_L y una en 3_L, y los leptones en
  3_L. Entonces la anomalía solo se anula si el número de familias es múltiplo del de colores.
  Frampton lo resumió como «familias = colores». Además, cada componente de un triplete de quarks
  necesita su antiquark (3̄_c, 1).
* **Nuestro punto V_W** (front-b-30). Es un punto de la bola B⁴ de líneas de Wilson. Allí los
  3 puntos fijos del toro H son un triplete de su(3)_F, que leemos como el **color**. Además
  aparece un su(3)_W de clase 0. El sector θ contiene 3 (3, 3) y 18 (3, 1).

## 2. El motor exacto en cualquier punto de B⁴ (R1710)

Un punto v de B⁴ mueve el plano derecho ⅓ a R = span(v, θv); los planos ⅙ y ½ quedan en W_R. La
red de Narain Γ no cambia. Lo único que cambia es qué parte de cada vector se mueve a la izquierda
y qué parte a la derecha:

  gram_R = −co · f · P · f · coᵀ,  gram_L = co · f · coᵀ + gram_R,

donde f es la forma (+ a la izquierda, − a la derecha) y P es el proyector f-ortogonal sobre el
6-plano negativo W_R ⊕ R. Con eso, `front_a3.Orbifold` construye cada Z(a, b) aplicando T y S a
las trazas sin torcer. En V_W:

* la clausura modular Z(a, b)|T = Z(a, a + b), Z(a, b)|S = Z(b, −a) se cumple hasta 3 · 10⁻¹⁴;
* todas las multiplicidades proyectadas son enteras y no negativas.

| Sector | vectores | fermiones h = −½ | h = +½ | escalares |
|---|---|---|---|---|
| sin torcer | 22 | 64 | 64 | 84 |
| θ | 0 | 81 | 0 | 81 |
| θ² | 0 | 18 | 18 | 36 |
| θ³ | 0 | 55 | 55 | 110 |
| θ⁴ | 0 | 18 | 18 | 36 |
| θ⁵ | 0 | 0 | 81 | 81 |

Los 22 vectores son exactamente su(3)_F ⊕ su(3)_W ⊕ u(1)⁶, como predecía R1704. El índice quiral
neto por carga I, χ(q) = #(h = −½) − #(h = +½), da 27 cargas con χ = 3 en el par θ/θ⁵ y 9
fermiones quirales en θ³. **Todas** las anomalías U(1) de las cargas I, cúbicas y lineales, valen
0. *(Código.)*

## 3. El color en V_W (R1711)

* **θ³ es singlete de color.** Hay 79 momentos sin masa (78 de norma 1 y uno nulo), y ninguno tiene
  componente en D4_F. En P* eran 247, también singletes.
* **Sin torcer.** Los estados de raíz con carga I nula se reparten por la fase r·v del fermión
  derecho: 10 gauginos (8 de su(3)_F y 2 de las corrientes Z); 10 en la fase −⅓, que son el 10 de
  color (8 raíces de D4_F + 2 osciladores, como en R1701); y 2 + 2, que son raíces de peso I nulo de
  D4_W ⊕ D4_W′, singletes de color.
* **θ** da 27 tripletes (multiplicidad 3 en cada carga), y **θ²/θ⁴** son vectoriales.

Lo quiral de color es de nuevo **27 × 3 + 10̄**, y no hay **ningún (3̄, 1) quiral**. Este es el
punto que decide: un modelo 3-3-1 necesita antiquarks quirales, y V_W no los tiene.

## 4. ¿Y en otros módulos? El índice no se mueve (R1712)

La pregunta 3 pedía barrer los módulos de los planos ⅙ y ½, que front-b-30 dejó fijos. Antes de
barrer conviene preguntarse si puede salir algo.

* **Dato** *(código)*. El índice quiral por carga I es **idéntico** en tres puntos muy distintos:
  el punto base W_R (6 bosones gauge), P* (30) y V_W (22). Son las mismas 72 cargas con los mismos
  valores.
* **Argumento** *(físico, estándar)*. Al mover los módulos de forma continua, los fermiones solo
  pueden ganar masa por parejas vectoriales. Así que el índice quiral de cada carga conservada no
  cambia. En B² × (módulos ⅙, ½) se conservan las cargas I y el Cartan de su(3)_F: D4_F es
  ortogonal a los planos ⅙ y ½. Además, θ y θ⁵ no dependen de ninguno de esos módulos.

Conclusión: **en ningún punto de B² × (módulos ⅙, ½) aparece un (3̄, 1) quiral**, y el barrido es
innecesario. Fuera de B² el color su(3)_F se rompe, así que ya no hay nada que buscar.

## 5. Qué es en realidad su(3)_W (R1713)

* Las 72 raíces de V_W forman **D4_F ⊕ D4_W ⊕ D4_W′**. θ fija D4_F e **intercambia** D4_W y D4_W′.
  Todas sus raíces son de clase 0, y 6 de cada copia tienen peso I nulo.
* θ² actúa en D4_W con autovalores (1, 1, ω, ω²) y no fija ninguna raíz. El álgebra invariante del
  par es su(3)_W ⊕ u(1)², de rango 4: un **automorfismo interno** de orden 3. Con su(3)_F pasa
  otra cosa: allí el automorfismo es externo y el 28 se parte en 8 + 10 + 10̄.
* **El Cartan de su(3)_W no está dentro de I.** El conmutador [E_w, E_−w] da 4/3 de la acción
  sobre E_w desde las corrientes de Cartan y 2/3 desde las dos corrientes invariantes Z, que son
  combinaciones de raíces de peso I nulo. Normalizado, el corrector es ⅔ (I) + ⅓ (Z). Una
  comprobación lo confirma: con las corrientes I solas, los pesos de los sectores torcidos salen
  semienteros, cosa imposible en su(3).

Esto **corrige una hipótesis de R1705**: las corrientes de clase 0 y peso I nulo **no** actúan de
forma trivial sobre los sectores torcidos. Las Z sí actúan. El recuento 0/120 de R1705 sigue en
pie, pero su frase «ningún otro U(1) puede ayudar» ya no está justificada.

## 6. Los multipletes de su(3)_W y su anomalía (R1714)

Aunque no veamos el peso completo, sí sabemos cómo se mueve la carga I: la corriente E_w la cambia
en w, uno de los seis pesos del hexágono. Así que un multiplete débil es una **componente conexa**
de cargas I bajo esos saltos. Un triángulo {x, x + a₁, x + a₁ + a₂} es un 3̄, y {x, x + a₂,
x + a₁ + a₂} es un 3. Fermiones de helicidad +½:

| Sector | Componentes | Anomalía de su(3)_W |
|---|---|---|
| θ⁵ (conjugado de θ) | 3 triángulos «3» × 3 colores + 18 singletes × 3 | **+9** |
| θ³ | 6 triángulos «3̄» de multiplicidades (2, 2, 1): como mucho un (1, 3̄) cada uno; 3 singletes quirales; una componente {0, ±w} de tipo adjunto (multiplicidades 10 y 2) | −6 + ? |
| θ², θ⁴ | 6 singletes cada uno | 0 |
| sin torcer | tipo adjunto | 0 |

La invariancia modular garantiza que la anomalía total es 0. Eso obliga a que la componente
{0, ±w} de θ³ aporte **−3** netos. La alternativa sería que los triángulos de θ⁵ no fueran
tripletes, pero el elemento de matriz de E_w entre estados fundamentales torcidos con
⟨w, q⟩ = −⅓ no se anula, así que sí lo son. Resultado: **θ³ contiene 9 (1, 3̄) netos**: 6 se ven
directamente y 3 están dentro de la componente de tipo adjunto. *(Argumento físico sobre el
espectro exacto; los autovalores de Z en θ³ no se han calculado.)*

Es el recuento de un modelo 3-3-1: 3 (3_c, 3_W) dan 3 × 3 = 9 tripletes débiles, y 9
antitripletes débiles sin color los cancelan. Es decir, **familias × colores = 9 = leptones**.

## 7. Hipercarga (R1715)

* Las cuatro direcciones I que conmutan con su(3)_W valen (−⅙, 0, 0, 0), (0, 0, 0, −⅙) y
  (⅙, 0, 0, ⅙) en las tres (3, 3). Son dos U(1) de familia. Una X universal, igual para las tres
  familias, tiene que valer **0 en todos los quarks**.
* Con X = 0 en los quarks, β = 1/√3 y el triplete es (u, d, D) con Q_D = −⅓. Es el tipo de
  Foot–Long–Tran.
* Un leptón (1, 3̄) necesita entonces X = −⅓, para que su doblete tenga Y = −½. Como mucho **2** de
  los 6 triángulos de θ³ lo consiguen a la vez, y los 3 tripletes deducidos tienen X = 0 en la
  parte I.
* **Antiquarks.** Incluso contando los estados vectoriales, θ² tiene 6 antitripletes de color.
  Tres familias de (u, d, D) necesitan 9 antiquarks quirales: u^c, d^c y D^c.

Las U(1) que contienen Z (el u(1)² del bloque W) no están cubiertas, porque no sabemos cómo actúa
Z sobre los sectores torcidos. Pero no pueden arreglar el problema de los antiquarks. Tampoco sale
ningún k_Y ni ningún sin²θ_W.

## 8. Veredicto (R1717)

**V_W es medio modelo 3-3-1.**

* **Lado débil: forma 3-3-1.** Hay 3 (3_c, 3_W), salidos del producto 3 × 3 × 3 de las cargas θ
  (R1706), y 9 (1, 3̄) netos en θ³. La anomalía de su(3)_W cancela como 3 familias × 3 colores.
* **Lado de color: no.** La anomalía de color cancela 27 tripletes contra un 10̄ exótico, y no
  contra antiquarks. No hay ningún (3̄, 1) quiral ni en V_W ni en B² × (módulos ⅙, ½). Tampoco
  hay hipercarga en las cargas I.
* **«Familias = colores» no sale de aquí.** En la cuerda ambas anomalías se cancelan solas, por
  invariancia modular. El 3 de las familias (la red, 3 × 3 × 3) y el 3 del color (los puntos fijos)
  son dos 3 distintos, aunque los dos vengan de estructuras de tipo A₂. La relación N_f · N_c = 9
  se cumple, pero no explica nada.

### Callejones sin salida (contados pronto)

* «El MS cabe en un 3-3-1 con el color en los puntos fijos»: no, porque faltan antiquarks quirales
  (R1711, R1712).
* «Barrer los módulos ⅙, ½ dará antiquarks»: no, porque el índice no cambia (R1712).
* «Las corrientes de peso I nulo no actúan en los sectores torcidos» (R1705): falso (R1713).
* «Hipercarga lineal en I para el 3-3-1»: no (R1715).

## 9. Siguiente paso (el más prometedor)

* **Si se quiere salvar el 3-3-1**, el color tiene que venir de otro sitio y no de los puntos
  fijos. El lado débil de V_W es interesante por sí mismo. Habría que buscar un punto o un modelo
  donde los 3 puntos fijos sean familia (como antes de front-b-28) y su(3)_W siga siendo el débil.
* **Cálculo técnico pendiente:** los autovalores de Z en los sectores torcidos. Hay dos caminos.
  Uno es la fórmula de Lepowsky/Bakalov–Kac para los modos cero, con cociclos. El otro es usar que
  en θ³ el D₄ diagonal actúa por momentos. Ese cálculo convertiría R1714 en un resultado de código
  y cubriría las hipercargas con Z.

## Referencias

* F. Pisano, V. Pleitez, *SU(3) ⊗ U(1) model for electroweak interactions*, arXiv:hep-ph/9206242,
  Phys. Rev. D 46 (1992) 410.
* P. H. Frampton, *Chiral dilepton model and the flavor question*, Phys. Rev. Lett. 69 (1992) 2889,
  doi:10.1103/PhysRevLett.69.2889.
* R. Foot, H. N. Long, T. A. Tran, *SU(3)_L ⊗ U(1)_N and SU(4)_L ⊗ U(1)_N gauge models with
  right-handed neutrinos*, arXiv:hep-ph/9402243, Phys. Rev. D 50 (1994) R34.
* B. Bakalov, V. G. Kac, *Twisted modules over lattice vertex algebras*, arXiv:math/0402315.
* K. S. Narain, M. H. Sarmadi, C. Vafa, *Asymmetric orbifolds*, Nucl. Phys. B 288 (1987) 551.
