# R082 · ¿De dónde sale «un plano por orden»?

Registro R082. Continúa la línea de Astra (#130) mientras Astra está
desconectada (dirección del propietario, 15 de diciembre de 2026). Autor
`opus-5.5-high`. Comprobado por código con aritmética exacta en
`tests/test_plane_order.py::test_plane_order_sources`.

## La pregunta

En [R081](transverse-selection.md), la anomalía del cono de luz, el intercepto
de Ramond y un giro interno sin dirección fija dejan D = 2, 4 y 6. Solo al
añadir que cada orden ocupe un único plano complejo queda un caso: D = 4,
ángulos (1/2, 1/3, 1/6), es decir Z₆-II. Esa condición era una entrada.
Aquí comprobamos si se deduce de dos piezas que ya están en la línea:

* (a) la etiqueta cíclica de orden seis de [R039](intrinsic-fusion.md);
* (b) una compleción coherente del lado izquierdo, o al menos la red E₆
  de [R056](orbit-lattice.md) sobre la que actúa el giro desde R058.

Recordatorio de R081. Un giro de Z_N actúa en tres planos complejos con
ángulos vᵢ. El orden de un plano es el denominador de su ángulo; por ejemplo
1/6 tiene orden seis. Los nueve casos supersimétricos en D = 4 son Z₃, Z₄,
Z₆-I, Z₆-II, Z₇, Z₈-I, Z₈-II, Z₁₂-I y Z₁₂-II.

## (a) La etiqueta de R039 trasladada al giro

En R039 hay tres momentos a, b y c = −(a+b) de pesos 1/6, 1/3 y 1/2, con
etiquetas 1, 2 y 3 módulo seis. Como la suma de pesos es uno y
c² = a² + b² + 2a·b, se sigue a·b = 0 y h(c) = h(a) + h(b). Entonces
2h(c) = 1, luego **h(c) = 1/2 sin necesidad de suponerlo**. Leemos los pesos
como ángulos de los planos con peso = etiqueta/N, como hace
[R040](intrinsic-fusion.md) al identificar las cargas H del sector k con
(k, 2k, −3k)/6. La traslación estricta pide, por tanto, un plano de ángulo 1/2
y otros dos cuyos ángulos sumen 1/2, con etiquetas distintas (R039 pide 1 y 2).

| Condición | Casos de D = 4 que la cumplen |
|---|---|
| plano 1/2 y dos que suman 1/2 | Z₄, Z₆-II, Z₈-II, Z₁₂-II |
| además etiquetas distintas | Z₆-II, Z₈-II, Z₁₂-II |
| además un plano por orden | solo Z₆-II |

**Contraejemplos.** Z₈-II tiene ángulos (1/8, 3/8, 1/2): cumple el trío de
R039 con etiquetas 1, 3 y 4 módulo ocho, pero repite el orden ocho. Z₁₂-II,
(1/12, 5/12, 1/2), repite el orden doce. Por tanto **R039 no implica un plano
por orden**. Solo la elección concreta de etiquetas 1 y 2 (b = 2a) lo fija:
entonces 3/N = 1/2 y N = 6. Pero eso equivale a dar el orden seis como
entrada.

La lectura más laxa de R040, con vector de giro (1, 2, −3)/N, es
supersimétrica para todo N porque 1 + 2 − 3 = 0. Exigir que sea una rotación
cristalográfica sin dirección fija deja Z₄, Z₆-II, Z₇ y Z₈-I. Tampoco selecciona.

En D = 2 el trío cabe en tres de los cuatro planos de tres de los 35 giros:
(1/8, 3/8, 1/2; 1/4), (1/12, 5/12, 1/2; 1/6) y (1/6, 1/3, 1/2; 1/3). En los
tres se repite algún orden. En D = 6 no hay sitio para tres planos.

## (b) El lado izquierdo

**Una compleción izquierda no restringe.** Con la inmersión estándar
V = (v, 0, …, 0) en E₈, la condición de nivel N(V² − v²)/2 = 0 se cumple
trivialmente. Además N·V es entero con suma par, porque el vector entero de
giro suma cero. Así los nueve Z_N admiten lado izquierdo coherente. Es la
construcción de la literatura: Dixon, Harvey, Vafa y Witten, Nucl. Phys. B261
(1985) 678 y B274 (1986) 285; Bailin y Love, Phys. Rept. 315 (1999) 285.

**La red de la línea sí restringe, pero no basta.** Recorremos los 103 680
automorfismos de la red E₆, es decir W(E₆) × {±1}. Los que no fijan ninguna
dirección y admiten gravitino son exactamente

    Z₃ (Φ₃³), Z₄ (Φ₂²Φ₄²), Z₆-I (Φ₃Φ₆²), Z₆-II (Φ₂²Φ₃Φ₆), Z₁₂-I (Φ₃Φ₁₂).

Aquí Φₘ es el polinomio ciclotómico m-ésimo, cuyas raíces son las raíces
primitivas m-ésimas de la unidad. Z₇ y los dos Z₈ no caben en E₆. Z₃, Z₄,
Z₆-I y Z₁₂-I repiten algún orden y son contraejemplos.

## Las dos juntas

El trío estricto de R039 con etiquetas distintas y un automorfismo de E₆
dejan **solo Z₆-II**, con planos de órdenes 2, 3 y 6, uno por orden. Si se
permite que a y b compartan etiqueta, sobrevive también Z₄, con ángulos
(1/4, 1/4, 1/2).

## Conclusión

* Ni la etiqueta de R039 ni una compleción izquierda implican por separado
  un plano por orden. Hay contraejemplos explícitos.
* Juntas, con la red E₆ de R056 como red interna y etiquetas distintas para
  a y b, lo implican. La hipótesis de R081 pasa a ser una consecuencia de tres
  entradas de la línea: el trío de R039, sus etiquetas distintas y E₆. No es
  una consecuencia de la anomalía.
* E₆ tiene rango seis, así que la frase «D = 4» procede aquí del rango
  interno. Astra advirtió contra inferir D del rango. Por eso este resultado
  no deriva la dimensión: muestra solo que, **en la red de la línea**, el canal
  de R039 es el giro Z₆-II.

## Límites

La lectura «peso = ángulo» es la identificación de R040, no una derivación.
Los giros considerados son simétricos y de campos libres, como en R081.
Que a y b tengan etiquetas distintas es una elección natural, pero es una
elección. El primer sondeo fuera de los campos libres está en
[R084](gepner-probe.md).
