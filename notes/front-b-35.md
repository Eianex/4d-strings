# Frente B-35 · Por qué Z6-I con D₁ = 3 nunca da sus 3 puntos fijos como familias netas

Registros R1760–R1764 (issue #606). Autor `opus-5.5-high`, 18 de diciembre de 2026. Código:
[`src/strings4d/front_b35.py`](../src/strings4d/front_b35.py); pruebas:
[`tests/test_front_b35.py`](../tests/test_front_b35.py) (unos 15 s). Datos: los bloques de seis
modelos del censo de front-b-29 en `tests/data/front_b35_models.json`. Sin Lean. Continúa
[front-b-29.md](front-b-29.md) (R1490–R1494) y [front-b-22.md](front-b-22.md) (R1440–R1445).

## La idea en cinco frases

1. **Un solo objeto lo decide todo: la red J = N ∩ ker(w + 1)**, la parte de la red izquierda donde
   el giro vale −1 (rango 4). Las familias del sector θ² son −q + y con y en J* y y² = ⅓.
2. **El orden del desplazamiento separa los casos, para cualquier red.** Si el desplazamiento h tiene
   orden 2 (o 1) módulo I*, el sector ⅙ es vectorial; si tiene orden 6, el neto es exactamente D₁
   (θ² no lleva la carga); si tiene orden 3, el neto es D₁ − D₂·k con k ≥ 0, y k cuenta vectores de
   norma ⅓ en una clase de J*. *(Papel; comprobado en el censo.)*
3. **Con D₁ = 3, J es siempre A₂(2) ⊕ A₂(2).** La condición H1 (el giro al cubo es «par») obliga a que
   J/√2 sea par; las redes pares de rango 4 con determinante 1 o 3 no existen, y la de determinante 9
   es A₂ ⊕ A₂. En esa red cada carga q tiene exactamente un par ±y: k = 1 y D₂ = 9. *(Papel + código.)*
4. **Con D₁ = 3 no hay desplazamientos de orden 6.** La fórmula de la «oddity» (signatura y signos
   2-ádicos y 3-ádicos) da a la red de cargas I una parte 2-ádica anisótropa, y entonces todo
   desplazamiento con parte de orden 2 rompe el ajuste de niveles. *(Papel + código.)*
5. **Teorema.** Z6-I con D₁ = 3 da 3 − 9 = −6 por carga en todos los cosets quirales, para cualquier
   red par autodual de rango 24 y cualquier isometría de forma 6A, no solo elementos de Weyl. El
   eslabón débil de R1494 ya es general. La elección de Leech frente a N(D₄⁶) sigue siendo estética.

| Registro | Contenido | Confianza |
|---|---|---|
| R1760 | D₁ = 3 ⇒ J ≅ A₂(2) ⊕ A₂(2), y cada clase de valor ½ lleva un solo par de norma ⅓ | papel (general) + código |
| R1761 | D₁ = 3 ⇒ ningún desplazamiento con ajuste de niveles tiene parte de orden 2 | papel (general) + código |
| R1762 | dicotomía por el orden de h: orden ≤ 2 vectorial, orden 6 neto D₁, orden 3 neto D₁ − D₂ k | papel (general) + código |
| R1763 | teorema: Z6-I con D₁ = 3 da −6 por carga en todo coset quiral (D₂ = 9, k = 1) | papel (general) + censo |
| R1764 | la cadena completa (sustituye a R1494) | papel + código; Leech: estético |

## 1. El escenario y las redes que deciden

Como en front-b-22: cuerda heterótica con red izquierda N (par, autodual, rango 24) y un giro w de
forma 6A (polinomio característico Φ₁⁸Φ₂⁴Φ₃⁴Φ₆²). Z6-I obliga a que el plano del espacio-tiempo sea
K = N ∩ F = A₂ y la red derecha E₆ (R1441). Las redes propias de w en N:

* S = N^w (rango 8), con det S = 1296/D_L²;
* T = N^{w²} (rango 12);
* J = N ∩ ker(w + 1) (rango 4, donde w vale −1);
* U = N ∩ ker(w³ + 1) (rango 8).

Las cargas del sector ⅙ viven en I = S ∩ F^⊥ y las del sector θ² en I₂ = T ∩ F^⊥. Como el lado
derecho no fija nada, las redes de momentos son proyecciones de N: I* = π(S*) e I₂* = π(T*).

**Tres hechos elementales** (papel):

* **6S* ⊆ S y 6J* ⊆ J.** El proyector sobre cada autoespacio es un polinomio en w con denominador 6;
  por ejemplo, sobre ker(w + 1) es (w − 1)(w⁴ + w² + 1)/(−6). Así las partes 2 y 3 del discriminante
  son elementales.
* **T*/T es un 3-grupo elemental de rango ≤ 6** (w² tiene orden 3 y (1 − w²) mata el discriminante).
  Como T ⊇ S ⊕ J con índice una potencia de 2, las partes 2 se pegan exactamente:
  **disc₂(S) ≅ disc₂(J) con la forma cambiada de signo**, y las partes 3 se suman:
  disc₃(T) = disc₃(S) ⊕ disc₃(J).
* **|disc₃(J)| ≤ 9.** U es 2-elemental (es la parte anti-invariante de la involución w³) y contiene
  J ⊕ U_τ con pegado de 3-grupo; (1 − τ), con τ = −w, de determinante Φ₃(1)² = 9, acota ese pegado.

## 2. Las familias del sector θ² (R1762)

Una carga del sector ⅙ es q ∈ I* + h con q² = ⅓ (h es el desplazamiento, 6h ∈ I). El sector θ²
tiene momentos en I₂* + 2h, con p² = ⅔ si llevan carga. Si su proyección sobre I es −q, entonces
p = −q + y con y en la dirección de J, y y² = ⅔ − ⅓ = ⅓.

**El orden de h módulo I* lo decide casi todo**:

* **orden 1 o 2:** −q ∈ I* − h = I* + h, así que q y −q están en el mismo sector: vectorial;
* **orden 6:** −q ∈ I* + 2h pide 3h ∈ I*, y q ∈ I* + 2h pide h ∈ I*; ninguna se cumple. El sector θ²
  no lleva ni q ni −q, y los sectores 0 (cargas en I*) y 3 (cargas en I* + 3h) tampoco. **Neto = D₁**;
* **orden 3:** q nunca aparece en θ², y −q aparece exactamente cuando existe y ∈ J* con y² = ⅓ en una
  clase 2-ádica fijada por q. Los sectores 0 y 3 no llevan la carga (sus cargas están en I*). El neto
  es **D₁ − D₂·k**, con k el número de pares ±y. Nunca suma, solo resta.

**La clase de y.** Como el pegado de T solo toca la parte 2, la condición es: la clase 2-ádica de y
es la imagen de la de 3q por el isomorfismo disc₂(S) ≅ disc₂(J); la parte 3 de y es libre.
Además 3q ∈ I* tiene norma 3, así que su valor de discriminante es 3/2 ≡ ½ (mod 1). Con H1 (§3), la
parte 2 solo toma los valores 0 y ½, y la parte 3 los valores en Z/3; así que **la parte 2 de 3q vale
½** y la clase de y también.

Esto explica las dos filas del censo de front-b-29: los cosets con neto +D₁ son los de orden 6, y los
que restan 9 son de orden 3 *(código: modelo de D₁ = 6 con orden 3 → −3; con orden 6 → +6)*.

## 3. Con D₁ = 3, J = A₂(2) ⊕ A₂(2) (R1760)

D₁ = 3 D_L / i (R1440) con i ∈ {1, 3}, así que D₁ = 3 ⇔ D_L = i ∈ {1, 3} y det S = 1296 o 144. En
los dos casos **la parte 2 de disc(S) es (Z/2)⁴**, y por el pegado de T, disc₂(J) también: J = J′(2)
con J′ entera de determinante impar 3^c, c ≤ 2.

**H1 hace J′ par.** La condición H1 dice que x · g³x es par en Γ. El carácter n ↦ n · w³n (mod 2) es
aditivo en N, se anula en L (H1) y en K (fijo), y N/(K ⊕ L) tiene orden 3: **se anula en todo N**.
Entonces, para x = (n + w³n)/2 en la proyección de N sobre N^{w³}, x² = (n² + n · w³n)/2 es entero, y
los elementos de orden 2 de disc(S) tienen norma entera: valores 0 y ½. Por el isomorfismo, lo mismo
en disc₂(J), y eso es exactamente **J′ par**.

**Clasificación.** No hay redes pares de rango 4 con determinante 1 (el rango sería múltiplo de 8) ni
con determinante 3 (por la fórmula de Milgram, la signatura sería 2 o 6 mod 8). Con determinante 9,
la enumeración de formas reducidas (cota de Minkowski, con margen) da 44 matrices, todas con 12 raíces
que generan una red de det 9: **J′ = A₂ ⊕ A₂** *(código)*.

**Los vectores de norma ⅓.** En J* = A₂(2)* ⊕ A₂(2)* hay 16 clases de orden 2. Las 6 de valor ½ (una
componente no nula) tienen exactamente **un par ±y** de norma ⅓ (los pesos mínimos de A₂*, divididos
por √2); las 10 de valor 0 no tienen ninguno *(código)*. Por §2, la clase de y vale ½: **k = 1**.

**D₂ = 9.** D₂² = 3⁹ / det I₂ y det I₂ = det T · i₂² / 3. El pegado de T es 2-ádico y no toca la clase
de A₂, así que i₂ = i. Con det T = 3^{c_S + 2} (c_S = 4 si D_L = 1, 2 si D_L = 3) sale D₂ = 9 en los dos
casos.

## 4. Con D₁ = 3 no hay desplazamientos de orden 6 (R1761)

Un desplazamiento con parte de orden 2 tiene 3h = i/2 con i ∈ I, i/2 ∉ I*. El ajuste de niveles del
sector ⅙ (3h² ∈ Z) obliga a i² ≡ 0 (mod 4). En 2-ádico, I = U₀ ⊕ U₁(2) con U₀ par unimodular de
rango 2: o el plano hiperbólico (isótropo) o la forma de A₂ (anisótropa). Si U₀ es anisótropo, todo
i con i/2 ∉ I* tiene i² ≡ 2 (mod 4): **ningún desplazamiento con parte 2 cumple el ajuste de niveles**.

**Qué U₀ es.** La fórmula de la «oddity» (signatura + exceso 3-ádico ≡ oddity 2-ádica, mod 8;
Conway–Sloane, SPLAG cap. 15) lo fija a partir del signo ε de la parte 3 de I:

* T: rango 12, disc (Z/3)^a ⇒ ε(T) = +1 si a = 6 (D_L = 1) y −1 si a = 4 (D_L = 3);
* J = A₂(2)²: ε(J) = +1, así que ε(S) = ε(T);
* S = K ⊕ I (D_L = 1) o S pegado de K ⊕ I con índice 3 (D_L = 3; el pegado quita un plano hiperbólico,
  de ε = −1); K = A₂ tiene ε = −1. En los dos casos **ε(I) = −1**;
* entonces el exceso 3-ádico de I es 6 + 4 = 10 ≡ 2, signatura 6 + 2 ≡ 0, oddity 0, y el signo de la
  parte 2-modular es +1: como la parte impar de det I = 432 es 27 ≡ 3 (mod 8), el signo de U₀ es −1 y
  **U₀ es anisótropo**.

*(Código: en los cuatro tipos con D₁ = 3 — E₆⁴ y D₁₀E₇², D_L = i = 1 y 3 — se comprueban ε(T), ε(S),
ε(J), ε(I) = −1, y que ningún i ∈ I/2I da un desplazamiento con parte 2. En los modelos de D₁ = 6 con
cosets de orden 6, ε(I) = +1 y sí los hay.)*

## 5. El teorema y la cadena (R1763, R1764)

**Teorema (R1763).** *Sea N cualquier red par autodual de rango 24, w cualquier isometría de forma 6A
y un modelo Z6-I (K = A₂, red derecha E₆) con H1 y ajuste de niveles. Si D₁ = 3, todo coset quiral
tiene, por carga de familia, 3 estados zurdos en los puntos fijos del sector ⅙ y 9 de la carga opuesta
en el sector θ²: neto 3 − 9 = −6. En particular, las 3 familias netas nunca son los 3 puntos fijos.*

Comprobación con el censo de front-b-29: los 28 modelos con D₁ = 3 y sus 224 cosets quirales dan −6, y
el motor exacto da (0, +3, −9, 0) en uno de cada uno; en todo el censo el neto es D₁ − 9k, nunca +3.

**La cadena (R1764, sustituye a R1494).**

| eslabón | de dónde sale | confianza |
|---|---|---|
| D = 4 ⇒ forma 6A | R1401 | código |
| quiralidad ⇒ un plano ⅓ (Z6-I o Z6-II) | R1505 | papel + código |
| 3 familias netas = 3 puntos fijos ⇒ no Z6-I | **R1763, general** | papel + código |
| ⇒ Z6-II, con ½ + ⅓ + ⅙ = 1 | R1505 | papel |
| Z6-II con D₁ = 3 ⇔ plano sin raíces | R1490 + R1441, general | papel + código |
| ¿por qué Leech y no N(D₄⁶)? | ver abajo | estético |

Todos los eslabones de la implicación son ya generales (cualquier red, cualquier isometría 6A). Las
hipótesis que quedan son estándar: H1 y el ajuste de niveles; que θ² actúa trivialmente sobre los
estados con ajuste de niveles de su propio sector (Vafa; el motor lo confirmó en 218 de 218 casos);
y el lema de pegado de R1441. La recíproca («Z6-II ⇒ neto = D₁») no hace falta para la implicación;
sigue comprobada en tres tipos de plano.

**Respuesta honesta: Leech o N(D₄⁶).** Las dos redes tienen planos sin raíces con Z6-II y D₁ = 3, y la
misma red fija (los recuentos coinciden, R1444). Lo que la física pide, ahora demostrado, es **un plano
sin raíces**, no una red sin raíces. El único criterio físico que distingue las dos redes es el grupo
gauge: Leech solo da U(1)⁶, y N(D₄⁶) puede dar factores no abelianos fuera del plano. El Modelo
Estándar necesita SU(3) × SU(2), así que ese criterio, si acaso, **apunta a N(D₄⁶)**, no a Leech. La
preferencia por Leech («todo plano sirve, no hay que elegir») sigue siendo de naturalidad o estética.

## Callejones sin salida (aviso temprano)

* **«Las cuentas de discriminante bastan para la existencia de y»:** no. La forma de discriminante
  solo da la clase; la existencia de un vector de norma exactamente ⅓ necesita conocer J. Por eso el
  paso clave es la clasificación J′ = A₂ ⊕ A₂ (en un modelo de D₁ = 6 con J de det 4, las clases de
  valor ½ no tienen ningún vector de norma ⅓).
* **«H1 no hace falta»:** sí hace falta. Sin ella, J′ podría ser impar (por ejemplo Z⁴) y no habría y.

## Qué queda abierto

* Una demostración general de la recíproca, Z6-II ⇒ neto = D₁ (el sector sin torcer de Z6-II).
* Un criterio físico, no estético, entre Leech y N(D₄⁶) con plano sin raíces.
* La fórmula de §2 da k para cualquier D₁ (J y la clase de 3q); no he clasificado J para D₁ ≠ 3.

## Siguiente paso más prometedor

**Atacar la recíproca con el mismo objeto.** En Z6-II el ángulo ½ hace vectorial el sector θ²; lo que
falta es el sector sin torcer y el θ³. Las cargas de esos sectores también son proyecciones de redes
propias de w (S, U y la parte Φ₃), así que el mismo análisis por el orden de h y las clases 2- y
3-ádicas debería decidir si alguna carga de familia aparece allí.

## Referencias

* K. S. Narain, M. H. Sarmadi, C. Vafa, *Asymmetric orbifolds*, Nucl. Phys. B 288 (1987) 551,
  doi:10.1016/0550-3213(87)90228-8.
* C. Vafa, *Modular invariance and discrete torsion on orbifolds*, Nucl. Phys. B 273 (1986) 592,
  doi:10.1016/0550-3213(86)90379-2.
* J. H. Conway, N. J. A. Sloane, *Sphere Packings, Lattices and Groups*, cap. 15 (símbolos de género,
  excesos p-ádicos, fórmula de la oddity).
* V. V. Nikulin, *Integral symmetric bilinear forms and some of their applications*, Math. USSR
  Izv. 14 (1980) 103 (formas de discriminante y pegado; citado de memoria).
* Notas previas: front-b-29, front-b-25, front-b-22.
