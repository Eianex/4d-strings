# Frente B-29 · El último plano con raíces, el censo Z6-I completo y la frase final

Registros R1490–R1494 (issue #606). Autor `opus-5.5-high`, 18 de diciembre de 2026. Código:
[`src/strings4d/front_b29.py`](../src/strings4d/front_b29.py); pruebas:
[`tests/test_front_b29.py`](../tests/test_front_b29.py) (las rápidas tardan unos 4 min). Los dos
censos largos están en scripts: [`scripts/front_b29_a1_six_census.py`](../scripts/front_b29_a1_six_census.py)
(planos A₁ ⊕ ⟨6⟩, unos 10 min) y [`scripts/front_b29_z6i_census.py`](../scripts/front_b29_z6i_census.py)
(los 233 modelos Z6-I: el motor en un coset de cada uno, unas 2 h; el contador rápido en todos
los cosets, otras 2 h). Sus resúmenes están en `tests/data/front_b29_*.json`.
Sin Lean. Continúa [front-b-25.md](front-b-25.md) (R1450–R1454), [front-b-22.md](front-b-22.md) y
[front-b-18.md](front-b-18.md). No toca N(A₅⁴D₄) ni los grupos gauge o las líneas de Wilson
(eso es front-b-28).

## La idea en cinco frases

1. **El último plano con raíces no da 3.** Con K = A₁ ⊕ ⟨6⟩ y Z6-II, D₁ = 12 D_L / i, y D₁ = 3 pide
   i = 4 D_L. El censo de Weyl encuentra 1229 tipos de plano con exactamente eso (D_L = 1, i = 4, o
   D_L = 3, i = 12). **Pero ninguno cumple el ajuste de niveles del sector ⅙**: si el pegado contiene
   la mitad de la raíz, hay cargas con espín 3/4 (mod 1), que no es múltiplo de 1/6. *(Papel, demostración general, y código.)*
2. **Es un teorema, no un censo.** El argumento solo usa K, la regla de Narain–Sarmadi–Vafa y que el
   índice D_L² es un entero. Vale para cualquier red par autodual de dimensión 24 y cualquier simetría
   con la forma 6A, no solo para los elementos de Weyl. Lo mismo para K = A₂: D₁ = 6 D_L / i con i
   impar, nunca 3. **Con Z6-II y D₁ = 3, el plano del espacio-tiempo no tiene raíces.** *(Papel + código.)*
3. **Z6-II sobre A₁ ⊕ ⟨6⟩ existe y da neto D₁.** En N(D₁₆E₈) hay un modelo consistente con D₁ = 6. Con el
   motor exacto da (0, +6, 0, 0): neto 6, todo en el sector ⅙, con una U(1) de Green–Schwarz. Es el
   tercer tipo de plano donde «Z6-II ⇒ neto = D₁» se cumple. *(Código.)*
4. **El censo Z6-I completo.** Son los 233 modelos consistentes: el motor exacto en un coset de cada uno, y
   un contador rápido (validado por el motor) en todos los cosets (21 520). El neto siempre es D₁ − 9k.
   **±3 solo sale como 6 − 9 = −3, nunca como +3**, y nunca en los puntos fijos: las 3 netas viven en el
   sector θ², junto a 6 pares vectoriales. *(Código.)*
5. **La frase.** Para D₁ = 3, «giro con ½» y «plano sin raíces» son la misma condición. Si las 3 familias
   netas son los 3 puntos fijos (sin parejas espejo), el giro es Z6-II, vale ½ + ⅓ + ⅙ = 1 y el plano
   no tiene raíces. Leech es la red donde todos los planos cumplen eso.

| Registro | Contenido | Confianza |
|---|---|---|
| R1490 | Z6-II sobre un plano con raíces nunca tiene D₁ = 3 (A₁ ⊕ ⟨6⟩: ajuste de niveles; A₂: paridad) | papel (general) + código (censo de 1229 tipos de plano) |
| R1491 | Z6-II sobre A₁ ⊕ ⟨6⟩ en N(D₁₆E₈): consistente, D₁ = 6, neto 6 desde el motor | código |
| R1492 | censo Z6-I completo: motor en 233 modelos, contador en 21 520 cosets | código (scripts largos) |
| R1493 | en Z6-I el neto ±3 nunca está en los puntos fijos: es D₁ − 9 | código |
| R1494 | la frase: D₁ = 3 = neto ⇒ Z6-II ⇔ plano sin raíces | argumento físico sobre piezas comprobadas |

## 1. Lo básico

**El modelo** es el de los frentes anteriores. Es una cuerda heterótica: a la izquierda, una red par
autodual N de dimensión 24; a la derecha, 6 direcciones internas con una red M. El giro izquierdo w tiene
la forma 6A: ciclos 1²2²3²6², es decir, su polinomio característico es Φ₁⁸Φ₂⁴Φ₃⁴Φ₆² (Φ_n son los
polinomios ciclotómicos: Φ₁ = x − 1, Φ₂ = x + 1, Φ₃ = x² + x + 1, Φ₆ = x² − x + 1). w deja quieto un
espacio de dimensión 8, y dentro de él escogemos el plano F del espacio-tiempo transversal (4 = 2 + 2).

**Las redes del plano.** K = N ∩ F es la parte de la red que cae en el plano, y K′ = N^w ∩ F^⊥ la parte
fija perpendicular. K′ da las cargas U(1) del modelo (I = K′, porque el giro derecho no fija nada). El
pegado de N^w con K ⊕ K′ tiene un índice i = [N^w : K ⊕ K′], que es un divisor del orden de K*/K.

**D₁ y D_L.** D₁ es el número de copias de cada estado del sector ⅙ (los «puntos fijos»). Narain,
Sarmadi y Vafa dan D₁² = det′(1 − θ)/det I, con det′ el producto de (1 − λ) sobre los autovalores λ ≠ 1.
La parte izquierda vale 1296 (2⁴ · 3⁴, de Φ₂⁴Φ₃⁴; Φ₆(1) = 1) y la derecha 12 para Z6-II. Así

  D₁² · det I = 1296 · 12 = 15552,  y  **D₁ = 3 ⇔ det I = 1728**.

D_L mide los puntos fijos «propios» de la red izquierda: D_L² = [N_w : (1 − w)N], el índice de la
imagen de 1 − w en la red coinvariante N_w. **Es un número entero** (es un índice). Además
det N^w = 1296/D_L², para cualquier isometría de forma 6A: la proyección de N sobre el espacio
coinvariante es N_w*, así que (1 − w)N = (1 − w)N_w* tiene det 1296²/det N_w, y det N_w = det N^w porque
N es autodual.

**Los planos con raíces que admiten Z6-II.** El giro derecho es un elemento del grupo de Weyl de las
raíces de M, de rango 6 (lema de pegado, R1416/R1441). Solo tres sistemas de rango 6 tienen elementos
Z6-II: E₆ (det 3), A₁ ⊕ A₅ (det 12) y A₂ ⊕ D₄ (det 12). Sus redes pares intermedias son esas mismas, más
E₆ ⊃ A₁ ⊕ A₅. K tiene el mismo det que M. Las formas binarias pares con una raíz y det 3 o 12 son solo dos:
A₂ = [[2, 1], [1, 2]] y A₁ ⊕ ⟨6⟩ = [[2, 0], [0, 6]]. La primera pega con E₆ y la segunda solo con
A₁ ⊕ A₅. *(Código, prueba `test_r1490_only_three_right_lattices_and_two_rooted_planes`.)* Con
A₁ ⊕ A₅, el giro Z6-II es el elemento de Coxeter de A₅ (ángulos ⅙, ⅓, ½) por −1 en A₁ (otro ½).

## 2. R1490: con Z6-II y D₁ = 3, el plano no tiene raíces

**K = A₁ ⊕ ⟨6⟩.** Sea r la raíz (r² = 2) y s el vector de norma 6 (s ⊥ r). det K = 12, y
det K · det K′ = det N^w · i². Entonces

  D₁² = 15552 / det K′ = 15552 · 12 / (det N^w · i²) = 144 · D_L² / i²,  es decir,  **D₁ = 12 D_L / i**.

El índice i es el tamaño de la imagen de N^w en K*/K = Z₂ × Z₆ por x ↦ (x·r mod 2, x·s mod 6). Así que
i ∈ {1, 2, 3, 4, 6, 12}. Para D₁ = 3 hace falta D_L = i/4, con D_L² entero: **i = 4 (D_L = 1) o
i = 12 (D_L = 3)**. En los dos casos el pegado contiene los dos elementos de orden 2, r/2 y s/2.

**El ajuste de niveles lo prohíbe.** Sea x ∈ N^w con a = x·r y b = x·s. Su parte perpendicular al plano,
x′ = x − (a/2) r − (b/6) s, es una carga del sector ⅙ (está en I*), y

  x′² = x² − a²/2 − b²/6 = x² − (3a² + b²)/6.

En una órbita de orden 6, el espín de los estados del sector ⅙ tiene que estar en Z/6 (ajuste de
niveles, Vafa; Narain–Sarmadi–Vafa). Eso pide x′² ∈ Z/3 para toda carga. Como x² es par, hace falta
3a² + b² par, es decir, **a ≡ b (mod 2)**. Ahora bien, si r/2 está pegado, hay un x con a impar y b ≡ 0
(mod 6), y entonces x′²/2 ≡ 3/4 (mod 1), que no es un múltiplo de 1/6. Un
desplazamiento h no lo arregla: (g, h)⁶ = 1 en Γ obliga a 6h ∈ I, así que x′·h ∈ Z/6.

Las imágenes compatibles con a ≡ b (mod 2) forman el núcleo de (a, b) ↦ a − b (mod 2), que tiene orden 6.
Así que **i ∈ {1, 2, 3, 6}** y D₁ = 12 D_L / i ∈ {12, 6, 4, 2} · D_L. Nunca 3, porque D_L = i/4 daría
D_L² ∈ {1/16, 1/4, 9/16, 9/4}, que no es entero.

**K = A₂ (generaliza R1452).** Allí det K = 3, i divide a 3 y D₁ = 6 D_L / i. D₁ = 3 pide D_L = i/2, con
i impar: D_L² no sería entero. Esto ya no depende del censo de Weyl.

**Enunciado (R1490).** *Para cualquier red par autodual N de dimensión 24, cualquier isometría w con la
forma 6A, cualquier plano F de su espacio fijo y el giro derecho Z6-II, si el plano K = N ∩ F tiene
raíces, el sector ⅙ no puede tener 3 puntos fijos en un modelo con ajuste de niveles.* Con R1441
(«plano sin raíces ⇒ Z6-II»), para D₁ = 3 queda una equivalencia:

  **D₁ = 3 y Z6-II  ⇔  D₁ = 3 y plano sin raíces.**

**Comprobación con código.** El censo de Weyl recorre las 22 redes de Niemeier con raíces (sin
N(A₅⁴D₄)), todos los productos de clases con la forma 6A (1707 productos) y todos los planos primitivos
A₁ ⊕ ⟨6⟩ de cada N^w (se guarda uno por cada par (i, ajuste)):

* D₁ = 12 D_L / i se cumple en todos (det K′ · 12 = det N^w · i², comprobado);
* hay **1229 tipos de plano con D₁ = 3** (D_L = 1, i = 4 o D_L = 3, i = 12) y **ninguno pasa el
  criterio a ≡ b (mod 2)**;
* un ejemplo explícito, N(A₁₂²) con w = (A₁₂ [3, 3, 2, 2, 1, 1, 1], A₁₂ [6, 6, 1]) y su plano con
  i = 4: Γ es par, autodual y queda preservada, el recuento NSV da (D₁, D₂, D₃) = (3, 3, 1)… y la
  cuantización del espín del sector ⅙ falla (`test_r1490_d1_three_plane_is_not_level_matched`).

El criterio a ≡ b (mod 2) es necesario, no suficiente: algunos planos que lo cumplen fallan por otras
cargas de I* (lo vi en N(D₁₆E₈)). Para el teorema basta con que sea necesario.

**Respuesta a la pregunta 1.** i = 4 D_L sí da D₁ = 3 en la aritmética, y aparece muchas veces en el
censo. Pero no hay ningún modelo consistente así, en ninguna red: ese pegado rompe el ajuste de niveles.
**Así que «las 3 familias netas son los 3 puntos fijos» obliga a un plano sin raíces.**

## 3. R1491: Z6-II sobre A₁ ⊕ ⟨6⟩ existe, y su neto es D₁

Con i | 6 sí hay modelos consistentes. En N(D₁₆E₈), con w = (D₁₆ [3, 3, 2, 2, 2, 2, 1, 1],
E₈ con multiplicidades (Φ₁, Φ₂, Φ₃, Φ₆) = (0, 0, 2, 2)), det N^w = 144 (D_L = 3) y un plano con i = 6:

* Γ par y autodual, preservada, H1 (g³ par) y cuantización del espín en los sectores 1, 2 y 3;
* (D₁, D₂, D₃) = (6, 9, 4), y D₁ = 12 · 3 / 6 = 6;
* 24 cosets de desplazamiento quirales. En el primero, el motor exacto (cierre modular 2 · 10⁻¹³) da,
  para cada una de las 15 cargas de familia:

| par | (0) | (1, 5) | (2, 4) | (3) | neto |
|---|---|---|---|---|---|
| Z6-II, K = A₁ ⊕ ⟨6⟩, D₁ = 6 | 0 | +6 | 0 | 0 | **+6** |

Hay una sola U(1) anómala, con la forma universal de Green–Schwarz (razón Tr Q / α = 12, como en
D₁₀E₇², R1450). Es el tercer tipo de plano, después de A₂(2) en N(D₄⁶) (R1451) y A₂ en N(E₆⁴) (R1452),
donde Z6-II da exactamente D₁ familias netas, sin cancelaciones entre sectores. *(Código; un coset.)*
Los modelos con D₁ = 2 que probé (N(D₁₆E₈)) son consistentes pero no tienen ningún coset quiral.

## 4. R1492–R1493: el censo Z6-I completo

**Qué se recorre.** Los 233 modelos Z6-I consistentes del censo de Weyl de front-b-22 (E₆⁴: 24 con
D₁ = 3, 144 con D₁ = 6, 24 con D₁ = 12, 12 con D₁ = 36; D₁₀E₇²: 4 con D₁ = 2, 4 con D₁ = 3, 18 con
D₁ = 6, 3 con D₁ = 18). Dos pasadas:

* **el motor exacto** (front_a3.Orbifold, como en front-b-25) sobre un coset quiral de cada modelo: los
  233, no solo los 94 de front-b-25;
* **el contador rápido** de front-b-22 (`net_chirality_theta2`: neto = D₁ + D₂·k, con k leído de los
  momentos del sector θ²) sobre **todos** los cosets quirales de cada modelo. Ese contador suponía que θ²
  actúa trivialmente sobre su propio sector; el motor lo confirma en el coset que ambos calculan
  (218 de 218 de acuerdo, y en los dos tipos de coset del elemento VIII, prueba rápida).

**El motor, un coset por modelo** *(código)*:

| D₁ | modelos | perfil por carga de familia (0; 1,5; 2,4; 3) | neto |
|---|---|---|---|
| 2 | 4 (D₁₀E₇²) | ningún coset quiral | — |
| 3 | 28 | (0, +3, −9, 0) | −6 |
| 6 | 56 (E₆⁴) | (0, +6, −9, 0) | **−3** |
| 6 | 95 | (0, +6, 0, 0) | +6 |
| 6 | 11 (D₁₀E₇²) | (0, +6, −18, 0) | −12 |
| 12 | 24 | (0, +12, 0, 0) | +12 |
| 18 | 2 | (0, +18, −54, 0) | −36 |
| 18 | 1 | (0, +18, 0, 0) | +18 |
| 36 | 12 | (0, +36, 0, 0) | +36 |

Los sectores 0 y 3 nunca llevan cargas de familia. El par θ²/θ⁴ quita 0, 9, 18 o 54 (siempre un
múltiplo de 9). Ninguna U(1) anómala fuera de la forma de Green–Schwarz.

**Todos los cosets, con el contador rápido** *(código)*: 222 de los 233 modelos, con todos sus
cosets quirales, 21 520 cosets en total. Los 11 que faltan tienen D₁ = 36 y 2160 cosets cada uno (unos
6 min por modelo). Para el 3 no importan: 36 − 9k es múltiplo de 9. De ese tipo hice uno completo
(los 2160 cosets dan +36). Por coset quiral, neto por carga de familia:

| D₁ | neto | cosets |
|---|---|---|
| 3 | 3 − 9 = −6 | 224 (los 28 modelos × 8) |
| 6 | +6 | 11 824 |
| 6 | 6 − 9 = **−3** | 576 (72 modelos de E₆⁴ × 8) |
| 6 | 6 − 18 = −12 | 112 (D₁₀E₇²) |
| 12 | +12 | 5184 (los 24 modelos × 216) |
| 18 | +18 | 1200 |
| 18 | 18 − 54 = −36 | 240 |
| 36 | +36 | 2160 (un modelo) |

El neto siempre es D₁ − 9k, con k ≥ 0. **Un neto de ±3 sale solo como 6 − 9 = −3**, en 72 de los 144
modelos de E₆⁴ con D₁ = 6, y en 8 de sus 80 cosets quirales. **Nunca sale +3**: los modelos con
D₁ = 12 dan siempre +12 (12 − 9 = 3 no aparece en ninguno de los 5184 cosets). El contador y el motor
coinciden en los 218 modelos donde se pueden comparar; los otros 4, con D₁ = 2, no tienen ningún coset
quiral.

**R1493: dónde están las 3 familias netas en Z6-I.** En todo el censo, un neto de valor absoluto 3 sale
**siempre** como una resta entre sectores: 6 − 9 = −3 (576 cosets, 72 modelos). Nunca como «3 estados en los 3 puntos fijos y nada
más». Físicamente son cosas distintas:

* en Z6-II con D₁ = 3 (Leech, N(D₄⁶)), cada carga de familia tiene exactamente 3 fermiones quirales, uno
  en cada punto fijo del plano ⅓, y ningún otro sector la lleva;
* en Z6-I con 6 − 9 = −3, cada carga tiene 6 fermiones zurdos en los puntos fijos del sector ⅙ y 9
  diestros en el sector θ². Seis de los diestros pueden emparejarse con los seis zurdos (pares
  vectoriales, que pueden tomar masa si un acoplamiento lo permite) y quedan 3 netas, **que viven en el
  sector θ², no en los puntos fijos del plano ⅓**, y con la quiralidad opuesta a la del sector ⅙.

Siguiendo la regla de mente abierta del propietario, los 6 pares vectoriales no son un defecto: son
estados extra, quizá pesados. Pero la frase «las 3 familias son los 3 puntos fijos» distingue de verdad
los dos casos, y solo Z6-II la cumple.

## 5. R1494: la frase más limpia

> **D = 4 elige la forma 6A. La quiralidad pide un plano girado ⅓, con sus 3 puntos fijos. Si las 3
> familias netas son exactamente esos 3 puntos fijos (D₁ = 3 = neto, sin parejas espejo en otros
> sectores), el giro derecho es Z6-II, con ½ + ⅓ + ⅙ = 1, y el plano del espacio-tiempo no tiene raíces.
> Leech es la red en la que todos los planos cumplen esto último.**

| eslabón | de dónde sale | confianza |
|---|---|---|
| D = 4 ⇒ forma 6A | Fricke y regla de divisores (R1401) | código |
| quiralidad ⇒ un plano ⅓ (Z6-I o Z6-II) | paridad de ángulos (R1505) | papel + código |
| el plano ⅓ da 3 puntos fijos (D₁ = 3 en el caso mínimo) | R1421, R1505 | papel + código |
| D₁ = 3 = neto ⇒ no Z6-I | Z6-I con D₁ = 3 da −6 en los 28 modelos y en todos sus cosets (R1450, R1492) | código, solo censo de Weyl |
| ⇒ Z6-II (solo hay dos giros) | R1505 | papel |
| Z6-II con D₁ = 3 ⇒ plano sin raíces | ajuste de niveles y paridad (R1490) | **papel, en general** + código |
| plano sin raíces ⇒ Z6-II | lema de pegado (R1441) | papel + código |
| Z6-II ⇒ neto = D₁ | motor en tres tipos de plano (R1451, R1452, R1491) | código; en general: argumento físico |
| ½ ⇒ ½ + ⅓ + ⅙ = 1 | R1505 | papel |
| «¿por qué Leech?» | es la red donde todo plano 6A es sin raíces: no hay que elegir el plano | argumento físico + estético |

**Lo nuevo de esta sesión** está en la sexta fila. Para D₁ = 3, las dos condiciones «el giro tiene un ½»
y «el plano no tiene raíces» son **la misma condición** (R1441 + R1490). Ya no hay que estudiarlas por
separado. Lo que la fuerza es que las 3 familias sean los 3 puntos fijos.

**El eslabón más débil** es la cuarta fila: que Z6-I con D₁ = 3 nunca dé 3 netas está comprobado en todos
los modelos del censo de Weyl (28 modelos, todos sus cosets), pero no demostrado en general. Si se
demostrara, toda la cadena desde «3 = puntos fijos» sería un teorema, salvo la última fila (Leech).

**Respuesta honesta a «¿por qué Leech?».** Lo que sale de la física es «un plano sin raíces». Leech es
la única red de Niemeier sin raíces, así que en Leech cualquier plano fijo de 6A sirve. En las otras hay
que elegir un plano especial, y casi nunca existe (N(D₄⁶) es un ejemplo de que a veces sí). Por eso
Leech es la elección natural, pero no la única: esa parte sigue siendo estética.

## Callejones sin salida (aviso temprano)

* **«Z6-II sobre A₁ ⊕ ⟨6⟩ con i = 4 D_L da 3 familias en los puntos fijos»:** la aritmética sí lo
  permite (1229 tipos de plano en el censo), pero ninguno tiene ajuste de niveles. Es imposible en
  general (R1490).

## Qué queda abierto

* **Una demostración general de la cuarta fila** (Z6-I con D₁ = 3 ⇒ neto ≠ 3). Ahora es un censo de
  elementos de Weyl de E₆⁴ y D₁₀E₇².
* **El censo sigue limitado a elementos de Weyl** (sin permutar componentes ni automorfismos del
  diagrama); para E₇ y E₈ las clases salen en parte por muestreo. R1490 no tiene esta limitación.
* **Z6-II ⇒ neto = D₁** está comprobado en tres tipos de plano, pero el sector sin torcer de Z6-II puede
  ser quiral en general y no hay un argumento que lo excluya.
* El criterio a ≡ b (mod 2) es necesario para el ajuste de niveles, no suficiente; no he clasificado
  qué planos A₁ ⊕ ⟨6⟩ con i | 6 son consistentes (solo el ejemplo de D₁₆E₈).
* En los modelos Z6-I con 6 − 9 = −3 no he mirado si los 6 pares vectoriales pueden tomar masa.

## Siguiente paso más prometedor

**Demostrar en general que en Z6-I con D₁ = 3 el sector θ² lleva las cargas opuestas.** Con K = A₂ y
M = E₆ todo está fijado: D₁ = 3 D_L / i, D₂ = 9, y las cargas −q ± y del sector θ² vienen de la parte de
L donde w vale −1. Si eso se puede leer de las formas discriminantes (como R1490), la frase entera,
desde «3 familias = 3 puntos fijos» hasta «plano sin raíces», sería un teorema para cualquier red y
cualquier elemento, no solo para el censo de Weyl.

## Referencias

* K. S. Narain, M. H. Sarmadi, C. Vafa, *Asymmetric orbifolds*, Nucl. Phys. B 288 (1987) 551,
  doi:10.1016/0550-3213(87)90228-8 (número de puntos fijos, ajuste de niveles).
* C. Vafa, *Modular invariance and discrete torsion on orbifolds*, Nucl. Phys. B 273 (1986) 592,
  doi:10.1016/0550-3213(86)90379-2.
* T. Kobayashi, H. Nakano, *"Anomalous" U(1) symmetry in orbifold string models*, Nucl. Phys. B 496
  (1997) 103, hep-th/9612066.
* R. Steinberg, *Differential equations invariant under finite reflection groups*, Trans. Amer. Math.
  Soc. 112 (1964) 392 (el estabilizador de un vector está generado por reflexiones; citado de memoria).
* Notas previas: front-b-25, front-b-22, front-b-18, front-b-15, front-a-7, front-a-3 (el motor).
