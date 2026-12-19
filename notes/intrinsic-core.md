# R120–R124 · El núcleo de la línea intrínseca: ¿qué fija D = 4 sin geometría?

Registros R120–R124 (reclamaciones #243–#247). Continúa la línea de Astra (#130)
mientras Astra está desconectada (dirección del propietario, 15 de diciembre de
2026). Autor `opus-5.5-high`. Todo el cálculo es aritmética exacta (fracciones)
en [`tests/test_intrinsic_core.py`](../tests/test_intrinsic_core.py) y
[`src/strings4d/intrinsic_core.py`](../src/strings4d/intrinsic_core.py).
Solo usamos los primos 2 y 3.

> **Revisión (R125–R129, [nota de hipótesis](intrinsic-core-assumptions.md)).** P1 se deduce
> del ajuste de niveles y de D_izq = D_der, dado A2. A2 es un ansatz (objeción del árbitro B):
> sin A2 el lado izquierdo no selecciona D. F no se deduce de la quiralidad. D = 4 entra por C.
> La cadena da una equivalencia bajo A2, no una deducción.

Esta nota vuelve a la pregunta central de #130 y deja aparte la fenomenología de
familias e hipercarga (R090–R113).

## 1. La pregunta, sin geometría (R120)

Trabajamos con una hoja de mundo en el cono de luz. No suponemos una teoría
padre de diez dimensiones ni supersimetría del espacio-tiempo. Solo imponemos:

**(a) Anomalía.** La invariancia de Lorentz en el cono de luz exige carga
central transversal **24 a la izquierda** (lado bosónico) y **12 a la derecha**
(lado con supersimetría de hoja de mundo). Recordatorio: un bosón libre aporta
c = 1 y un fermión de Majorana aporta c = 1/2. El espacio-tiempo lo llevan D − 2
bosones transversos libres, y a la derecha también D − 2 fermiones. El resto es
una teoría interna abstracta con

    c_izq = 24 − (D − 2),      c_der = 12 − (3/2)(D − 2).

**(b) GSO por flujo espectral.** La proyección GSO se realiza con el flujo
espectral de un álgebra N = 2 interna. Eso exige c_der múltiplo de 3 (Banks,
Dixon, Friedan y Martinec, Nucl. Phys. B299 (1988) 613). La supersimetría del
espacio-tiempo resulta entonces una consecuencia, no una entrada.

**(c) El canal neutro de R039.** Pedimos dos primarios quirales a y b de pesos
1/6 y 1/3 con producto a·b ≠ 0, que tiene peso 1/6 + 1/3 = 1/2. Pedimos también
una graduación cíclica Z_N con etiquetas iguales a N × peso. En el anillo quiral
N = 2 los pesos se suman al multiplicar. Por eso el canal 1/6 + 1/3 = 1/2 es
exactamente una multiplicación del anillo quiral.

**Resultado (numérico, exacto).**

* Derecha: c_der ∈ {12, 9, 6, 3}, es decir D ∈ {2, 4, 6, 8}. D = 10 deja
  c_der = 0 y no cabe un primario de peso 1/2 (para primarios quirales,
  h ≤ c/6; Lerche, Vafa y Warner 1989). Las etiquetas dan N = 6·ℓ_a, es decir
  N ∈ {6, 12, 18, …}.
* Izquierda: un giro del espacio interno izquierdo que **permuta** los 24 bosones
  transversos tiene una forma de ciclos ∏ d^{m_d}, con m_d ciclos de longitud d.
  Si el primer nivel con giro es sin masa (condición P1, abajo), quedan siete
  formas, con D = 2 + (número de hebras fijas) ∈ {26, 10, 8, 6, 4}.

**El marco solo no selecciona D.** Hacen falta hipótesis adicionales, que
listamos explícitamente a continuación.

## 2. De dónde salen el 24 y la suma de divisores (R121)

La energía del vacío con giro es la cantidad que aparece en la matriz T: un
estado de peso h gana la fase exp(2πi(h − c/24)) bajo τ → τ + 1. Para una
permutación de los 24 bosones, un ciclo de longitud d aporta −1/(24d)
([nota de permutaciones](permutation-twist-mechanism.md), M2). Por tanto

    E_g = −(1/24) · Σ_{ciclos} 1/d .

El 24 del denominador es **c/24 con c = 24**, la misma anomalía de (a).

Dos condiciones físicas:

* **(L) Bloques de Lorentz.** Los 24 bosones forman D − 2 bloques idénticos,
  uno por cada bosón transverso del espacio-tiempo. Cada bloque tiene una sola
  hebra fija: el propio bosón del espacio-tiempo. Ninguna dirección interna queda
  fija (la condición «intrínseca» de R081). Es la forma concreta de «el sector
  interno lo lleva cada dirección» (problema abierto 1 de
  [la regla de los primos](prime-intercept-rule.md)). Estado: **argumento
  físico**.
* **(P1) Primer nivel con giro sin masa.** E_g = −1/N, con N el orden del giro.
  Así el primer modo con giro, de peso 1/N, da un estado sin masa. Equivale a que
  la matriz T actúe sobre el vacío con giro con la raíz primitiva exp(−2πi/N).
  Es el «intercepto 1/N» del origen escrito con la matriz T. Estado: **argumento
  físico**.

**Resultado (numérico, exacto, todas las permutaciones de 24 puntos con orden
2^a·3^b).** L y P1 juntas dejan exactamente las formas **uniformes**
∏_{d|N} d^m con N ∈ {1, 2, 3, 6}:

| N | forma | σ(N) | m = 24/σ(N) = D − 2 | D |
|---|---|---|---|---|
| 1 | 1²⁴ | 1 | 24 | 26 |
| 2 | 1⁸2⁸ | 1 + 2 = 3 | 8 | 10 |
| 3 | 1⁶3⁶ | 1 + 3 = 4 | 6 | 8 |
| 6 | 1²2²3²6² | 1 + 2 + 3 + 6 = 12 | 2 | 4 |

Es **la regla R001**, D = 2 + 24/σ(N), donde σ(N) es la suma de los divisores
de N. Por ejemplo, σ(6) = 1 + 2 + 3 + 6 = 12, 24/12 = 2 y D = 2 + 2 = 4. Ahora
cada símbolo tiene un origen:

* el **24** es la carga central izquierda transversal (el c de c/24);
* el **N** es el orden del giro;
* **σ(N)** es el número de hebras de un bloque. El bloque tiene un ciclo de cada
  longitud d que divide a N, es decir, una órbita por cada subgrupo de Z_N.
  Contar las hebras es sumar sobre los sectores de todos los órdenes que dividen
  a N.

Con ese bloque, P1 dice −(m/24)·σ(N)/N = −1/N, de donde m = 24/σ(N).

**Cada condición sola no basta.** P1 sola deja también las formas 1²2⁷4²,
1⁴2²4⁴ y 1²2·4·8² (orden 4 u 8, con D = 4 o 6). L sola deja 81 formas. Si se
permiten multiplicidades negativas (formas generalizadas, que sí aparecen en
automorfismos de redes: [R098](non-uniform-left-twists.md)), L + P1 admite una
familia de un parámetro. Un ejemplo es 1²2⁻¹⁶3³⁴6⁻⁸. Hace falta que el giro
izquierdo sea una **permutación genuina** de bosones libres (hipótesis A3).

## 3. Sustituir la identificación S1 de R089 (R122)

R089 necesitaba suponer (S1) que el N de R001 es el orden del grupo de
etiquetas. Aquí lo sustituimos por una condición de fidelidad:

* **(F) Fidelidad izquierda.** Ningún sector con giro es trivial a la izquierda:
  si g_izq^k = 1, entonces g^k = 1. Por tanto el orden de las etiquetas de la
  derecha, N_der, divide al orden izquierdo N_izq. Los sectores triviales a la
  izquierda son justamente los que producen los estados sin masa de norma dos
  con giro ([R096](label-order-shapes.md), lectura de R083). Estado: **argumento
  físico**.

El canal de R039 da peso 1/6 = ℓ_a/N_der, así que 6 divide a N_der y, por F,
6 divide a N_izq.

**Resultado (numérico, exacto).** Entre todas las permutaciones de los 24
bosones con orden 2^a·3^b, P1 junto con «6 divide a N» deja **una sola forma:
6A = 1²2²3²6²**. Tiene dos hebras fijas, así que **D = 4**. Ni siquiera hace
falta L. Para los órdenes 12, 18 y 24, σ = 28, 39 y 60 no dividen a 24.

Dos observaciones que salen del mismo cálculo:

* Las potencias de 6A reproducen la cadena del origen. g⁶ = 1 da 1²⁴ (D = 26);
  g³ da 1⁸2⁸ (D = 10); g² da 1⁶3⁶ (D = 8); g da 6A (D = 4).
* **El trío aparece en la matriz T izquierda.** En el sector g^ℓ, con ℓ = 1, 2, 3
  (los divisores propios de 6), el vacío vale −1/orden(g^ℓ) y el primer modo
  pesa 1/6, 1/3 y 1/2: exactamente los pesos de R039. Suman
  1/6 + 1/3 + 1/2 = 1 = c/24 porque σ(6) = 12 = 2 × 6 (6 es un número perfecto,
  el único con primos 2 y 3). La lectura «peso = etiqueta/N» coincide con
  «peso = 1/orden del sector ℓ». Estado: identidad exacta; que el trío de la
  derecha *sea* este es **heurístico**.

**Límite.** La forma generalizada 1⁻¹2⁸3³ de R098, coherente como compleción
heterótica, también cumple P1 con orden 6, pero m₁ = −1. Para automorfismos
generales de redes, la conclusión necesita A3.

## 4. El hueco de R084: ¿llevan los Gepner de D = 6 u 8 el canal? (R123)

Productos de Gepner de modelos minimales N = 2 de tipo A, es decir, potenciales
de Landau–Ginzburg Σ x_j^{k_j+2}. Los primarios quirales son los monomios
∏ x_j^{l_j} con 0 ≤ l_j ≤ k_j, de peso Σ l_j/(2(k_j + 2)). Las etiquetas vienen
de las simetrías de fase x_j → ω_j x_j del grupo ∏ Z_{k_j+2}. Un carácter con
valores en Z_6 es un vector (χ_j) con (k_j + 2)·χ_j ≡ 0 módulo 6.

**Canal débil.** Pedimos a de peso 1/6 y b de peso 1/3 con a·b ≠ 0, y etiquetas
1 y 2.

| D | c_der | productos | con trío en el anillo | con etiquetas Z₆ |
|---|---|---|---|---|
| 8 | 3 | 3 | 2 | **0** |
| 6 | 6 | 17 | 13 | **6** |
| 4 | 9 | 168 | 146 | 95 |

* **D = 8 queda excluido por el propio canal.** El punto cúbico del toro (1,1,1)
  tiene el trío x, yz, xyz en el anillo, pero sus etiquetas son solo de Z₃
  (pares), así que a no puede tener etiqueta 1.
* **D = 6 sobrevive** en seis productos: (1,6,22), (1,10,10), (2,4,10), (4,4,4),
  (1,1,2,10) y (1,1,4,4). Por ejemplo, en (4,4,4) se toma a = x₂x₃
  (1/12 + 1/12 = 1/6) y b = a².

**Canal fuerte (mínimos de sector de R046, contando conjugados).** Pedimos que
los primarios más ligeros de las clases 1, 2 y 3 pesen exactamente 1/6, 1/3 y
1/2. **Ningún producto de Gepner de tipo A lo cumple, en ninguna D.**

Lema (argumento elemental, comprobado por código para D = 8 y 6, y para D = 4
sin conjugados en una prueba lenta):

1. La etiqueta 1 es impar, así que algún χ_j tiene que ser impar.
2. Eso solo es posible si k_j + 2 es par. Como a contiene x_j con peso ≤ 1/6,
   k_j + 2 ≥ 3, y por ser par k_j + 2 ≥ 4.
3. Entonces x_j solo pesa 1/(2(k_j + 2)) ≤ 1/8 y tiene etiqueta 1, 3 o 5.
4. Con etiqueta 1 rompe el mínimo de la clase 1; con 3, el de la clase 3; con 5,
   su conjugado rompe el de la clase 1.

Es la misma obstrucción de paridad del peso 1/12 de R039 (con k + 2 = 6 el peso
es exactamente 1/12).

**Lectura.** El canal cierra D = 8. D = 6 sobrevive al canal débil y cae con el
fuerte, pero el fuerte elimina también todos los Gepner de D = 4. En la cadena
completa (sección 5), los Gepner de D = 6 caen por el lado izquierdo, porque
D_izq = D_der. No cubrimos invariantes de tipo D o E, simetrías de permutación
ni simetrías no abelianas.

## 5. La cadena «álgebra ⇒ D = 4» y lo que queda supuesto (R124)

| Paso | Contenido | Estado |
|---|---|---|
| A1 | Anomalía en el cono de luz: 24 a la izquierda, 12 a la derecha | literatura |
| A2 | Los bosones transversos del espacio-tiempo son exactamente las hebras fijas del giro izquierdo | argumento físico |
| A3 | El giro izquierdo es una permutación genuina de bosones libres | hipótesis de alcance (R098 la viola) |
| P1 | Primer nivel con giro sin masa: vacío −1/N | argumento físico (intercepto del origen) |
| C | Canal de R039 a la derecha: 6 divide a N_der | entrada de la línea #130 |
| F | Fidelidad izquierda: N_der divide a N_izq | argumento físico (R096, R083) |
| 2·3 | Solo los primos 2 y 3 | dirección del propietario |
| ⇒ | N_izq = 6, forma 6A, **D = 4** | numérico, exacto |
| + L | Bloques de Lorentz ⇒ la regla R001 general | numérico, exacto |
| Derecha | D = 4 es realizable: Z₆-II con campos libres (R089) y 95 Gepner para el canal débil | numérico |
| Hueco R084 | Gepner D = 8 nunca lleva el canal; los seis de D = 6 caen por D_izq = D_der | numérico |

**Qué cambia respecto a R089.** La igualdad S1 («el N de R001 es el orden de las
etiquetas») ya no es una entrada. Se reparte en P1 y F, que tienen contenido
físico: el estado sin masa del primer modo y la ausencia de sectores triviales a
la izquierda. La igualdad sale como consecuencia (6 | N_der | N_izq = 6). La
regla R001 deja de ser una fórmula ajustada: es la cuenta de hebras de una
permutación uniforme, con el 24 de c/24.

**Qué no está demostrado.** Ni P1, ni F, ni A2 se deducen aquí de la
invariancia modular sola. La invariancia modular solo pide E_g ∈ (1/N)ℤ; P1 es
el caso más fuerte. A3 excluye los automorfismos generalizados de R098. El lado
izquierdo no se ha construido para una teoría interna interactiva. Esto **no**
es una deducción de D = 4 solo desde la física de la hoja de mundo. Es una
cadena explícita con cuatro hipótesis físicas con nombre propio.

## Siguientes pasos

1. Deducir P1 (o rechazarla) a partir de la invariancia modular completa del
   orbifold asimétrico: ¿qué otros valores E_g = −k/N dan modelos coherentes con
   el canal?
2. Rango mínimo del canal fuerte en redes: R046 deja abiertos los rangos 4 y 5.
   Si fuese 6, una red interna libre con c_der = 3r/2 daría D ≤ 4 por sí sola.
3. Lado izquierdo interactivo: sustituir A3 por un giro de una teoría c = 24
   abstracta con un bloque por dirección.
4. Pasar a Lean el censo finito de R121 y R122.
