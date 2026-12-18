# Frente A-9 · El color no ve a las familias: el presupuesto de ⅙ y el triángulo del plano del espacio-tiempo

Registros R1510–R1515 (issue #605). Autor `opus-5.5-high`, 17 de diciembre de 2026. Solo los primos
2 y 3. Código: [`src/strings4d/front_a9.py`](../src/strings4d/front_a9.py); pruebas:
[`tests/test_front_a9.py`](../tests/test_front_a9.py). Las rápidas tardan alrededor de 1,5 min. Los recorridos
completos de los 15 552 levantamientos de N(D₄⁶) y N(D₈³) (unos 30 y 40 min) y el censo de D₈³ y A₈³
(unos 10 min) necesitan `STRINGS4D_SLOW=1`. Sin Lean en esta sesión. Continúa
[front-a-7.md](front-a-7.md) (R1500–R1507). No toca N(A₅⁴D₄) (lo lleva front-a-8).

## La idea en seis frases

1. **Respuesta corta a la pregunta 1: no.** En la clase D₁ = 3 de N(D₄⁶), ninguno de los 15 552
   levantamientos da un SU(3) con tripletes y antitripletes en el sector ⅙. En 13 824 hay un
   SU(3)³ y las 81 familias son singletes; en los otros 1728 no hay ningún SU(3). *(Comprobado con
   código, todos los levantamientos.)*
2. **La razón es un presupuesto de energía.** Un estado sin masa del sector ⅙ tiene x² = 2. El
   vector de Kostant ya gasta 5/3 en las direcciones que el giro mueve, así que solo quedan
   **2 − 5/3 = ⅓ libres** (energía ⅙). Un triplete de color cuesta x² = ⅔ (energía ⅓). Solo cabe si
   el SU(3) toca ciclos girados que aporten al menos otro ⅓. En D₄⁶ los SU(3) que sobreviven tocan
   un 1-ciclo y un 3-ciclo, que aportan 2/9: **⅓ + 2/9 = 5/9 < ⅔**. *(Demostración en papel + código.)*
3. **El presupuesto es necesario, pero no basta.** N(D₈³) tiene un elemento 6A con la misma clase
   D₁ = 3, H1, y presupuesto 17/18 > ⅔. Aun así, en sus 15 552 levantamientos las familias quirales
   son singletes de color, y los levantamientos no quirales solo dan tripletes, sin antitripletes:
   el patrón del no-go R1285 vuelve. *(Comprobado con código, todos los levantamientos.)*
4. **Las tres familias son un triángulo.** En D₄⁶, la componente del espacio-tiempo es un D₄ que
   contiene el plano F y un A₂ perpendicular. Las 3 copias de cada familia ocupan, en ese A₂, los
   tres puntos de la órbita del vector de Kostant bajo el giro: −ρ/3, −wρ/3 y −w²ρ/3. Son las tres
   clases de A₂*/A₂ = ℤ₃, el centro de un SU(3) roto a U(1)². *(Comprobado con código; la lectura
   como «SU(3) de familia roto» es un argumento físico.)*
5. **Los 24 X son neutros justamente bajo ese U(1)².** De las 16 cargas U(1) que conmutan con
   SU(3)³, las de los X ocupan 13 dimensiones. Las 3 restantes dejan neutros a todos los X, y sobre
   las familias actúan como los pesos de un triplete (más una dirección que no las ve). Así, el
   acoplamiento F₁F₂F₃X «uno de cada familia» es el ε_abc invariante del triángulo. Sin hipercarga
   del Modelo Estándar, la lectura «neutrinos derechos» no se puede probar. *(Recuentos con código;
   lectura, argumento físico.)*
6. **Censo de redes (pregunta 3).** Entre las 17 redes de Niemeier con solo componentes A y D, 13
   tienen elementos de Weyl con la forma de 6A (una es A₅⁴D₄, que lleva front-a-8 y no recorro). Con D₁ = 3 y H1 a la vez solo aparecen tres:
   **D₄⁶, D₈³ y A₇²D₅²**, y en las tres el elemento tiene las mismas piezas de Coxeter,
   **D₄² A₂⁴**, las de Leech. A₈³ tiene clases con D₁ = 3, pero rompe H1 en todas. En A₇²D₅² no
   sobrevive ningún SU(3) en ningún levantamiento. **Así que en ninguno de los tres casos hay color
   visible en las familias.** *(Comprobado con código.)*

| Registro | Contenido | Confianza |
|---|---|---|
| R1510 | Presupuesto de color: el peso de un estado del sector ⅙ bajo un SU(3) que sobrevive tiene norma ≤ ⅓ + Σ κ de las piezas que toca; un triplete necesita ⅔ | demostración en papel; el paso de Voronoi, comprobado con código para A₁, A₂, A₅ y D₄ |
| R1511 | N(D₄⁶), clase D₁ = 3: sin color visible en ninguno de los 15 552 levantamientos ni en ninguno de los 12 planos; presupuesto 5/9 | código (recorrido completo) + demostración |
| R1512 | Las 3 copias son el triángulo de Kostant del A₂ ⊥ F; los X son neutros bajo el U(1)² de ese triángulo; ε_abc | recuentos con código; lectura, argumento físico |
| R1513 | Censo 6A en las redes A/D: 13 redes con elementos (A₅⁴D₄ aparte); D₁ = 3 y H1 solo en D₄⁶, D₈³ y A₇²D₅², siempre con piezas D₄²A₂⁴; A₈³ rompe H1; A₇²D₅² no deja ningún SU(3) | comprobado con código |
| R1514 | N(D₈³): presupuesto 17/18, pero en los 15 552 levantamientos nunca hay tripletes y antitripletes juntos en el sector ⅙ | comprobado con código (recorrido completo) |
| R1515 | Conjetura: con D₁ = 3 y H1, las familias quirales son siempre singletes de color; «Leech + raíces» guarda el 3, pero el color tiene que venir de otra parte | conjetura (cierta en los 3 casos A/D; faltan las redes con E) |

## 1. Lo básico

**El modelo.** Es el de front-a-7. La cuerda heterótica tiene 24 bosones izquierdos con momentos en
una red de Niemeier N (par, autodual, de dimensión 24) y, a la derecha, el giro **Z6-II**: tres
planos complejos girados ⅙, ⅓ y ½ de vuelta. Un elemento w del grupo de Weyl de N, con la forma de
6A (1²2²3²6²), actúa a la izquierda. Dos direcciones que w deja quietas, el plano F, son las dos
direcciones transversales de nuestro espacio-tiempo (4 = 2 + 2).

**El marco del desplazamiento.** Como w es un producto de reflexiones, el orbifold se puede escribir
sin girar nada: θ actúa por la fase exp(2πi V·p) con V = V_K + μ (R1500).

* **V_K, el vector de Kostant**, es la suma de ρ/h sobre las «piezas de Coxeter» de w. Una pieza
  es un subsistema de raíces sobre el que w actúa como su elemento de Coxeter, h es su número de
  Coxeter y ρ la mitad de la suma de sus raíces positivas. Por ejemplo, un 3-ciclo de coordenadas es
  la pieza A₂: h = 3, ρ = (1, 0, −1) y ρ/3 = (⅓, 0, −⅓).
* **μ** es un vector quieto bajo w. Cada elección válida de μ es un **levantamiento**. En la clase
  D₁ = 3 de D₄⁶ hay exactamente **15 552** (μ = a·K′/6 con a ∈ (ℤ/6)⁶, salvo traslaciones de K′, y
  con el ajuste de niveles a·G′·a ≡ 0 mód 12).
* Un estado sin masa del sector ⅙ es un vector x del conjunto desplazado L* − V con **x² = 2**.
* El **grupo gauge** lo forman las raíces α (vectores de norma 2) de N perpendiculares a F con
  α·V entero.

**La norma de Kostant κ.** Cada pieza tiene κ = |ρ/h|² = dim/(12h), con dim el número de
generadores del grupo de la pieza. Por ejemplo:

* A₂ (un 3-ciclo): dim = 8, h = 3, así que κ = 8/36 = **2/9**;
* A₁ (un 2-ciclo): 3/24 = **1/8**;
* A₅ (un 6-ciclo): 35/72;
* D₄ (el elemento de Coxeter de D₄): 28/72 = **7/18**;
* un punto fijo (1-ciclo): **0**.

Para cualquier elemento con la forma de 6A, las κ suman **5/3** (R1500). En D₄⁶ hay dos piezas D₄ y
cuatro piezas A₂: 2·(7/18) + 4·(2/9) = 7/9 + 8/9 = 15/9 = 5/3.

**Qué es color visible (el criterio de R1285).** Una familia del Modelo Estándar tiene quarks Q
(tripletes de color) y antiquarks u^c, d^c (antitripletes), todos de la misma quiralidad. Así que
pedimos un SU(3) bajo el cual el sector ⅙ tenga, en neto, **tripletes y antitripletes a la vez**.
En Leech eso es imposible (R1285): el único color visible era un SU(3) de nivel 6, y bajo él todo el
sector ⅙ eran tripletes. Front-a-7 vio que N(D₄⁶) escapa de la hipótesis H2 (sus SU(3) tienen el
Cartan fuera de I), así que la pregunta seguía abierta.

**Cómo se clasifican los estados bajo un SU(3).** Tomamos dos raíces simples α₁, α₂ del SU(3). Para
un estado x calculamos los números enteros p = x·α₁ y q = x·α₂ (los «índices de Dynkin» del peso).

* Si p + 2q ≡ 1 (mód 3), el estado es parte de un **3**.
* Si p + 2q ≡ 2 (mód 3), es parte de un **3̄**.
* Si p + 2q ≡ 0, es un singlete (peso 0) o parte de un 8 (peso de norma 2).

Como x² = 2, la parte de x en el plano del SU(3) tiene norma como mucho 2. Eso deja solo las
representaciones 1, 3, 3̄ y 8: el 6, por ejemplo, tiene pesos de norma 8/3.

## 2. R1510: el presupuesto de color (lo general primero)

**Enunciado.** Sea w un elemento de Weyl con la forma de 6A que sea producto de piezas de Coxeter c,
con normas κ_c, y V = V_K + μ cualquier levantamiento. Sea S el plano de un SU(3) que sobrevive.
Entonces, para todo estado sin masa x del sector ⅙,

    |P_S x|² ≤ ⅓ + Σ_{c toca S} κ_c,

donde P_S es la proyección sobre S y la suma recorre las piezas cuyas coordenadas comparten algo
con las raíces del SU(3). Un triplete necesita |P_S x|² = ⅔, que es la norma de un peso del 3 (por
ejemplo, ω₁ = (2, −1, −1)/3 tiene norma (4 + 1 + 1)/9 = ⅔). Así que:

> **Solo puede haber tripletes de color en las familias si Σ_{c toca S} κ_c ≥ ⅓.**

**Demostración.**

1. Proyectamos x sobre el espacio que mueve cada pieza c: x_c = P_c x. Esa proyección cae en el
   retículo de pesos de la pieza menos ρ/h. Para cualquier vector n de N y cualquier raíz α de la
   pieza, n·α es entero, y V_K tiene, en esa pieza, la componente ρ/h.
2. **El paso de Voronoi:** el punto del retículo de pesos más cercano a ρ/h está a distancia
   exactamente |ρ/h|. Así que |x_c|² ≥ κ_c. Para A_{l−1} es un cálculo: un peso minúsculo ω_i
   cumple ω_i·ρ/l = i(l − i)/(2l) = ω_i²/2, de modo que ω_i y 0 están a la misma distancia de ρ/l.
   Para A₁, A₂, A₅ y D₄, las piezas que aparecen aquí, el código lo comprueba recorriendo una caja
   de radio 2 (`kostant_voronoi_gap`).
3. Las piezas viven en subespacios perpendiculares, y x² = 2. Así que la parte de x fuera de las
   piezas que tocan S cuesta al menos Σ_{c no toca S} κ_c = 5/3 − Σ_{c toca S} κ_c.
4. Por tanto, |P_S x|² ≤ 2 − (5/3 − Σ_{c toca S} κ_c) = ⅓ + Σ_{c toca S} κ_c. ∎

**Lectura con energías** *(argumento físico)*. En energía (la mitad de la norma), el sector ⅙ tiene
x²/2 = 1. El vacío girado ya se lleva 5/6, así que **quedan ⅙ libres**. Un triplete de color
cuesta **⅓**. La diferencia, otro ⅙, tiene que salir de los bosones girados de los ciclos que toca
el color. Son la regla del ⅙ y la regla del ⅓ del propietario, puestas una contra otra.

## 3. R1511: por qué D₄⁶ no tiene color visible

**El grupo gauge en todos los levantamientos** *(código, los 15 552)*:

| levantamientos | grupo no abeliano | estados del sector ⅙ | contenido bajo cada SU(3) |
|---|---|---|---|
| 13 824 | SU(3)³ (en las componentes de tipo A₂) | 81 (quirales) | 81 singletes |
| 1728 | SU(2)⁹ | 60 (vectoriales en las cargas de I) | — (no hay SU(3)) |

El rango total es siempre 22. El resto son U(1).

**La razón.** El presupuesto. En D₄⁶ las piezas son:

* cuatro componentes D₄ con w = (1-ciclo, 3-ciclo), es decir, una pieza A₂ con κ = 2/9;
* dos componentes con w = Coxeter de D₄, con κ = 7/18.

Las raíces de las piezas D₄ de Coxeter están todas rotas, en todos los levantamientos. Ahí μ no
tiene componente, y α·ρ/6 = altura/6 nunca es entero, porque las alturas de D₄ van de 1 a 5. La
componente de F tampoco deja raíces: su A₂ ⊥ F está dentro de la pieza movida, con V_K·α = ±⅓ o ±⅔.
Así que todo SU(3) que sobrevive vive en una componente (1-ciclo, 3-ciclo) y toca
κ = 0 + 2/9. El presupuesto es **⅓ + 2/9 = 5/9 < ⅔**. El código lo comprueba para los 12 planos de
la clase D₁ = 3 y para todos los levantamientos.

**Lo que se ve en los números.** Cada uno de los 81 estados quirales tiene exactamente las normas
mínimas por componente: (2/9, ⅓, ⅓, ⅓, 7/18, 7/18), que suman 2/9 + 1 + 7/9 = 2. No sobra nada para
el color.

**SU(2) sí.** En los 1728 levantamientos con SU(2)⁹, cada SU(2) tiene 3 dobletes en el sector ⅙:
un doblete tiene norma ½ ≤ 5/9, así que cabe. Pero esos levantamientos son vectoriales en las cargas
de I.

## 4. R1514: N(D₈³), presupuesto suficiente pero sin color visible

**El elemento.** En D₈³ hay un tipo de elemento 6A, salvo el orden de las componentes, con una
clase de planos D₁ = 3 que cumple H1: w = (1, 1, 3, 3) en una D₈ y (1, 3, ±1, ±3) en las otras dos.
Aquí ±1 y ±3 son ciclos con signo, que juntos forman una pieza de Coxeter de D₄. Las piezas son otra
vez D₄² A₂⁴: dos A₂ en la primera D₈, y un A₂ y un D₄ en cada una de las otras. *(Código:
`survey_element`.)* La clase det K′ = 1728 tiene 4 planos.

**El presupuesto deja sitio.** Un SU(3) que toca un 3-ciclo y una pieza D₄ tiene
⅓ + 2/9 + 7/18 = **17/18 > ⅔**.

**Pero el recorrido completo dice que no** *(código, los 15 552 levantamientos)*:

| levantamientos | grupo no abeliano | estados del sector ⅙ | bajo cada subgrupo SU(3) |
|---|---|---|---|
| 13 824 | SU(4)² × SU(3) × SU(2)⁴ | 81 (quirales) | 81 singletes (los 9 SU(3)) |
| 1728 | SU(4)² × SU(3)² × SU(2)³ | 60 | 3 tripletes y **ningún antitriplete** (los 10 SU(3)) |

Nunca hay tripletes y antitripletes a la vez en el sector ⅙. **El presupuesto es una condición
necesaria, no suficiente.** Los estados quirales vuelven a estar en el mínimo de cada pieza, y el
color no los distingue. Los no quirales repiten el patrón de R1285, con solo tripletes.

## 5. R1513: el censo de redes (la pregunta 3)

**Qué elementos tienen la forma de 6A.** El polinomio característico de 1²2²3²6² es
(x − 1)²(x² − 1)²(x³ − 1)²(x⁶ − 1)². En los cuatro «ladrillos» Φ₁ = x − 1, Φ₂ = x + 1,
Φ₃ = x² + x + 1 y Φ₆ = x² − x + 1, los exponentes son (8, 4, 4, 2). En W(A_n) los elementos son
permutaciones: un ℓ-ciclo da x^ℓ − 1. En W(D_n) son permutaciones con signo: un ℓ-ciclo negativo da
x^ℓ + 1, y el número de ciclos negativos tiene que ser par. Solo valen ℓ ∈ {1, 2, 3, 6} positivos y
ℓ ∈ {1, 3} negativos, porque x² + 1 traería orden 4. El código cuenta todas las asignaciones
ordenadas, una por componente:

| red | elementos 6A | red | elementos 6A |
|---|---|---|---|
| D₂₄ | 5 | A₉²D₆ | 32 |
| A₂₄ | 1 | D₆⁴ | 156 |
| D₁₂² | 36 | A₈³ | 24 |
| A₁₅D₉ | 16 | A₇²D₅² | 21 |
| D₈³ | 51 | A₆⁴ | 30 |
| A₁₂² | 7 | D₄⁶ | 15 |
| A₄⁶, A₃⁸, A₂¹², A₁²⁴ | 0 | A₅⁴D₄ | 162 (front-a-8, no recorrida aquí) |

(Las seis redes con componentes E, como E₆⁴, no entran en este recuento. E₆⁴ ya está en R1502.
Los elementos con dos 3-ciclos negativos sin 1-ciclos negativos que los acompañen no son producto
de piezas de Coxeter; su censo de planos sí está hecho, y ninguno cumple H1.)

**D₁ = 3 y H1 a la vez** *(código: todas las clases de planos de cada elemento; en D₆⁴, A₆⁴, D₁₂² y
D₄⁶, un orden por cada multiconjunto de tipos)*:

| red | ¿D₁ = 3 con H1? | piezas de Coxeter | presupuesto máximo |
|---|---|---|---|
| D₄⁶ | sí (12 planos) | D₄² A₂⁴ | 5/9 (no cabe un triplete) |
| D₈³ | sí (4 planos) | D₄² A₂⁴ | 17/18 (cabe, pero R1514 dice que no) |
| A₇²D₅² | sí (4 planos) | D₄² A₂⁴ | ningún SU(3) sobrevive en ningún levantamiento (en los 4 planos) |
| A₈³ | D₁ = 3 existe, pero **H1 falla en todas las clases** | — | — |
| D₂₄, A₁₅D₉, D₁₂², A₉²D₆ | H1 solo con D₁ = 12, 6, 4 o 2 | — | — |
| D₆⁴ | H1 solo con D₁ = 6 o 2 | — | — |
| A₂₄, A₁₂², A₆⁴ | H1 falla siempre | — | — |

En A₇²D₅², el presupuesto calculado raíz a raíz (13/18) es engañoso: cada raíz por separado puede
sobrevivir con algún μ, pero nunca dos que formen un SU(3) a la vez. Los 15 552 levantamientos de
cada uno de los 4 planos dejan SU(2)² (13 824) o SU(2)⁴ (1728).

**El patrón** *(observación con código)*. Siempre que D₁ = 3 y H1 se cumplen a la vez, el elemento
es dos piezas de Coxeter de D₄ y cuatro de A₂: la misma «receta» que el 6A de Leech visto en el marco
del giro. Los 6-ciclos y 2-ciclos positivos (piezas A₅ y A₁) aparecen con H1 roto o con D₁ ≠ 3.

## 6. R1512: las familias, el triángulo y los X (la pregunta 2)

**Las familias como triángulo** *(código)*. En el levantamiento quiral de front-a-7, la parte de x
en la componente del espacio-tiempo (la D₄ que contiene a F) toma solo tres valores, 27 veces cada
uno:

    (0, ⅓, −⅓, 0),   (0, 0, ⅓, −⅓),   (0, −⅓, 0, ⅓).

Son −V_K de esa componente, V_K = (0, ⅓, 0, −⅓), y sus dos imágenes bajo el 3-ciclo de w. Los tres
vectores forman un triángulo equilátero en el A₂ ⊥ F. Sus diferencias son pesos de A₂, uno de cada
clase de A₂*/A₂ = ℤ₃. Es la clase ℤ₃ de R1506: la de los tres puntos fijos del plano ⅓.

**Los X** *(código)*. Las 22 direcciones de Cartan (cargas sin masa) se reparten así: 6 de SU(3)³ y
16 de U(1). Las cargas de los 24 X de R1507 ocupan 13 de esas 16 dimensiones. Las 3 restantes dejan
neutros a todos los X. Sobre las familias:

* una de esas direcciones no ve a ninguna familia;
* las otras dos, el U(1)² del A₂ ⊥ F, dan a las familias tres cargas distintas, una por clase ℤ₃,
  formando el triángulo.

**Lectura** *(argumento físico, por comprobar)*:

* El acoplamiento F₁F₂F₃X «uno de cada familia» conserva el U(1)² porque los tres vértices del
  triángulo suman cero. Es el ε_abc de tres tripletes, el invariante cúbico de SU(3).
* Las familias se comportan como un **triplete de un SU(3) de familia roto a U(1)²**. Ese SU(3) es
  el A₂ de la componente del espacio-tiempo perpendicular a F, y lo rompe el propio vector de
  Kostant. El ℤ₃ de familia (traslación de front-b-11) es el centro de ese SU(3).
* Los X son singletes de ese U(1)² y del SU(3)³. Eso encaja con «singletes pesados que acoplan las
  tres familias por igual», la forma de unos neutrinos derechos. Pero **sin una hipercarga del Modelo
  Estándar no se puede decir que tengan Y = 0**. Lo único que sabemos es que existe un espacio de
  dimensión 3 de cargas U(1) bajo las que todos los X son neutros.

**Un objeto que explica tres cosas.** El D₄ del espacio-tiempo contiene a F (2 direcciones, D = 4)
y al A₂ ⊥ F. El 3-ciclo de w sobre ese A₂:

* da el plano ⅓ de la derecha (ajuste de niveles, R1234);
* da sus 3 puntos fijos, que son las 3 familias (R1506);
* y deja el ℤ₃ como centro de un SU(3) roto, que es lo que hace democrático el acoplamiento ε_abc.

## 7. R1515: ¿«Leech más las raíces adecuadas» es un mecanismo general?

**Enunciado honesto** *(conjetura)*.

> En una red de Niemeier, un elemento de Weyl con la forma de 6A y una clase de planos con D₁ = 3 y
> H1 guardan el 3 de Leech: tres copias exactas, ligadas al plano ⅓. Las raíces añaden grupo gauge
> (rango 22) y escapan de la hipótesis H2 de R1285. Pero **las familias quirales son singletes de
> todo SU(3) que sobrevive**. El color visible no aparece. En las redes A/D esto ya está comprobado
> en los tres casos que existen: D₄⁶ (por el presupuesto), D₈³ (recorrido completo) y A₇²D₅² (no
> sobrevive ningún SU(3)).

**Qué falta para un mecanismo general.**

* **Demostrar por qué las familias quirales de D₈³ son singletes**, aunque el presupuesto lo
  permita. Pista: todos los estados quirales están en el mínimo de cada pieza (carga invariante de
  norma ⅓ y ninguna energía extra), y en ese mínimo el peso bajo el SU(3) se anula. Un estado con un
  triplete necesita la energía extra de un oscilador, como en los levantamientos no quirales.
* **Las redes con componentes E** (E₈³, D₁₆E₈, A₁₇E₇, D₁₀E₇², A₁₁D₇E₆; E₆⁴ ya está en R1502),
  que necesitan las clases de Carter de W(E₇) y W(E₈).

**Las salidas que quedan.**

1. **El color fuera del sector ⅙.** En D₄⁶ y D₈³, el sector ½ sí lleva tripletes y antitripletes
   (6 y 3 por SU(3) en D₄⁶). Pero ahí no hay etiqueta de familia (R1506).
2. **Romper H1** (A₅⁴D₄, A₈³), la vía de front-a-8. El levantamiento de orden 12 cambia el
   presupuesto.
3. **Que la familia sea el color**: un SU(3) bajo el cual la fibra de 3 copias sea un triplete. En
   D₄⁶ ese SU(3) existe, es el A₂ ⊥ F, pero está roto por V_K. Es una idea por comprobar.

## 8. Callejones y aviso temprano

* **Callejón:** N(D₄⁶) no tiene color visible en el sector ⅙, en ningún levantamiento ni plano de la
  clase D₁ = 3 (R1511, con demostración).
* **Callejón:** en N(D₈³) el presupuesto lo permite, pero el recorrido completo dice que no (R1514).
* **Callejón:** N(A₈³) rompe H1 en todas sus clases con D₁ = 3.
* **Callejón:** N(A₇²D₅²) cumple D₁ = 3 y H1, pero no deja ningún SU(3) en ningún levantamiento.
* **Sin cubrir:** las redes con componentes E (salvo E₆⁴, R1502).

## 9. Siguiente paso concreto

1. **Cerrar las redes con E**: E₆⁴ (R1502) tiene clases con 3 | D₁ y H1, y D₁ = 6, 12, 18. Ahí
   el 3 no es exacto, pero el presupuesto de las piezas A₅ (35/72) es mayor. Es el sitio natural
   para buscar color visible con H1.
2. **Demostrar la anulación en el mínimo**: escribir los vértices de Kostant de cada pieza (los
   puntos de P a distancia κ de ρ/h) y ver que su proyección sobre cualquier SU(3) que sobrevive es
   cero, en lugar de comprobarlo recorriendo.
3. **Probar «la familia es el color»**: buscar redes donde el A₂ ⊥ F de la componente del
   espacio-tiempo sobreviva al levantamiento.

## Referencias

* K. S. Narain, M. H. Sarmadi, C. Vafa, *Asymmetric orbifolds*, Nucl. Phys. B 288 (1987) 551–577,
  doi:10.1016/0550-3213(87)90228-8 (D₁² det I = 15 552; ya citado en front-b-7 y front-a-7).
* B. Kostant, *The principal three-dimensional subgroup and the Betti numbers of a complex simple
  Lie group*, Amer. J. Math. 81 (1959) 973–1032 (el elemento exp(2πiρ/h); ya citado en front-a-7).
* J. H. Conway, N. J. A. Sloane, *Sphere Packings, Lattices and Groups*, cap. 16, tabla 16.1 (los
  códigos de pegado de las redes de Niemeier que usa `niemeier_glue`).
* La equidistancia de ρ/h a 0 y a los pesos minúsculos está comprobada aquí con código. No cito
  ninguna referencia para ella porque no tengo una a mano.
