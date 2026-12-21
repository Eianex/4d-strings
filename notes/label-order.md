# R089 · ¿De dónde sale el orden seis?

Registro R089 (#210). Continúa la línea de Astra (#130) mientras Astra está
desconectada (dirección del propietario, 15 de diciembre de 2026). Autor
`opus-5.5-high`. Comprobado por código con aritmética exacta en
`tests/test_label_order.py`.

## La pregunta

Tras [R087](asymmetric-planes.md), la cadena que lleva al giro Z₆-II tiene
una sola entrada sin derivar: el grupo de etiquetas de
[R039](intrinsic-fusion.md) es Z₆, de orden seis. Con ese dato, la paridad
(6 deja resto 2 al dividir entre 4) obliga a etiquetas distintas, y el trío de
R039 deja solo Z₆-II en D = 4. Aquí probamos tres posibles orígenes del seis:

1. un principio de minimalidad: el grupo más pequeño que admite el trío;
2. la descomposición del origen, 1/2 + 1/3 + 1/6 = 1;
3. la regla de los divisores de [R001](prime-intercept-rule.md),
   D = 2 + 24/σ(N), leída como condición de coherencia.

Recordatorio de símbolos. σ(N) es la suma de los divisores de N. Por ejemplo,
σ(6) = 1 + 2 + 3 + 6 = 12, y entonces 24/12 = 2 y D = 2 + 2 = 4. Un giro de
orden N gira tres planos complejos con ángulos v₁, v₂, v₃ (fracciones de
vuelta); el orden es el mínimo común múltiplo de sus denominadores. El trío de
R039 traducido a ángulos ([R082](plane-order-sources.md)) pide un plano a 1/2
y dos planos cuyos ángulos sumen 1/2.

## 1. La minimalidad sola da Z₄, no Z₆

En Z_N, el trío pone c en la etiqueta N/2 y pide etiquetas ℓ_a + ℓ_b = N/2.
El N más pequeño que lo admite es **N = 4**, con ℓ_a = ℓ_b = 1: es el giro Z₄
de ángulos (1/4, 1/4, 1/2), un orbifold supersimétrico bien conocido. N = 6 es
el más pequeño solo si se exigen etiquetas distintas, que es otra vez la
hipótesis «un plano por orden» de [R081](transverse-selection.md).

**Conclusión (numérico, exacto):** un principio de minimalidad por sí solo no
deriva el seis. Elegiría Z₄.

## 2. Las fracciones unitarias del origen

En el origen, 1/2 + 1/3 + 1/6 = 1. Las soluciones de 1/p + 1/q + 1/r = 1 en
enteros son exactamente tres: (2, 3, 6), (2, 4, 4) y (3, 3, 3). Son los tres
grupos de triángulos del plano euclídeo, es decir, las simetrías de rotación
de los mosaicos regulares. R082 dedujo que uno de los pesos del trío es 1/2,
lo que quita (3, 3, 3). Quedan (2, 4, 4), con orden 4, y (2, 3, 6), con orden 6.
Con fracciones **distintas** solo queda 1/2 + 1/3 + 1/6, los inversos de los
divisores de seis mayores que uno.

La suma de 1/d sobre los divisores d > 1 de N es σ(N)/N − 1. Vale uno
exactamente cuando σ(N) = 2N, es decir, cuando N es un número perfecto
(6, 28, 496, …). Con solo los primos 2 y 3, el único es el 6.

**Conclusión:** las fracciones del origen dejan dos candidatos (4 y 6), o uno
solo si se piden distintas. Falta algo que quite el 4.

## 3. La regla de los divisores como condición de coherencia

R001 dice que D = 2 + 24/σ(N) es entero solo si σ(N) divide a 24. Como
σ(N) ≥ N + 1 para N > 1, basta mirar N ≤ 23. Salen

| N | 1 | 2 | 3 | 5 | 6 | 7 | 11 | 14 | 15 | 23 |
|---|---|---|---|---|---|---|---|---|---|---|
| σ(N) | 1 | 3 | 4 | 6 | 12 | 8 | 12 | 24 | 24 | 24 |
| D | 26 | 10 | 8 | 6 | 4 | 5 | 4 | 3 | 3 | 3 |

Con solo los primos 2 y 3 quedan N = 1, 2, 3 y 6 (D = 26, 10, 8 y 4).

Por otro lado, el censo de R081 (anomalía del cono de luz con 8 bosones y 8
fermiones transversos, intercepto de Ramond con estado fundamental
invariante, giro cristalográfico sin dirección fija) da los giros posibles en
cada D: 35 en D = 2, 9 en D = 4, 4 en D = 6, ninguno en D = 8 y el giro
trivial en D = 10.

**La condición.** Identificamos el N de R001 con el orden del grupo de
etiquetas, y pedimos que la dimensión que da R001 sea aquella en la que vive
el giro. Probamos dos lecturas de N:

* **Lectura I:** N = orden del giro interno.
* **Lectura II:** N = mcm(2, orden), donde el 2 es el signo de los fermiones de
  la hoja de mundo. Es la lectura que reproduce la cadena del origen: sin giro
  y sin fermiones, N = 1 y D = 26; sin giro y con fermiones, N = 2 y D = 10.

**Resultado (numérico, exacto, recorrido completo).**

* Lectura I: solo Z₆-I y Z₆-II, ambos en D = 4.
* Lectura II: D = 10 sin giro, y en D = 4 los giros Z₃, Z₆-I y Z₆-II.
* En ninguna lectura sale D = 2, 6 u 8. D = 2 pediría 24/σ(N) = 0. D = 6
  pediría σ(N) = 6, es decir N = 5, y ninguno de los cuatro giros de D = 6
  tiene orden 5. D = 8 no tiene giros supersimétricos.
* Entre los giros coherentes de D = 4, el trío de R039 (un plano a 1/2 y dos
  que suman 1/2, **aunque se permitan etiquetas iguales**) deja **solo Z₆-II**,
  con ángulos (1/6, 1/3, 1/2), en las dos lecturas. Z₃ y Z₆-I no tienen
  ningún plano a 1/2.
* Entre los cuatro giros del trío laxo (Z₄, Z₆-II, Z₈-II, Z₁₂-II), R001 rechaza
  todos menos uno: σ(4) = 7, σ(8) = 15 y σ(12) = 28 no dividen a 24.

Como 6 deja resto 2 al dividir entre 4, la paridad de R087 da entonces
etiquetas distintas como consecuencia, no como hipótesis.

## 4. Una lectura más fuerte: un plano por divisor

Si cada divisor d > 1 de N da un plano con ángulo 1/d, hay τ(N) − 1 planos,
donde τ(N) es el número de divisores. Entonces D = 10 − 2(τ(N) − 1). Junto con
R001 sale σ(N)(5 − τ(N)) = 12, cuyas soluciones son N = 3 (D = 8) y N = 6
(D = 4). Un solo plano a 1/3 no tiene estado de Ramond invariante, así que
queda N = 6. De hecho, con esta lectura basta la supersimetría: la única N con
dos, tres o cuatro planos y una suma con signos nula es 6, porque
1/2 − 1/3 − 1/6 = 0. Esa suma es la relación h(c) = h(a) + h(b) de R039.

## Qué queda derivado y qué se supone

**Derivado (numérico, exacto):** con la regla R001 como condición de
coherencia y el censo de R081, el orden de las etiquetas es 6 y la dimensión
es 4. Con el trío de R039, el giro es Z₆-II. No hace falta E₆, ni suponer
etiquetas distintas, ni «un plano por orden», ni un principio de minimalidad.

**Supuesto:**

* (S1) El N de R001 es el orden del grupo de etiquetas, y este es el orden del
  giro interno (o su mcm con 2). Es la identificación que une el origen con la
  línea de Astra. No está demostrada: es la conjetura del origen escrita como
  una condición. Estado: **heurístico**.
* (S2) El marco de R081: campos libres transversos y un giro cristalográfico
  sin dirección fija con gravitino sin masa. Con teorías internas que
  interactúan (el sondeo de Gepner, [R084](gepner-probe.md)) el orden del giro
  no está definido y el argumento no se aplica.
* (S3) La lectura peso = etiqueta/N de R040 para el trío.

**Lo que no funciona:** la minimalidad sola (da Z₄) y la descomposición
1/2 + 1/3 + 1/6 sin pedir fracciones distintas (deja 4 y 6).

## Lectura

La frase de cabecera posible es: **«D = 4 con Z₆-II sale de la coherencia
interna (R081, R082, R087) más una identificación: el N de la regla de los
divisores es el orden del giro»**. No es «más un principio de minimalidad»,
porque la minimalidad elige Z₄. La regla R001 no es física independiente: se
construyó en el origen con el 6 en mente. Por eso el resultado dice que la
conjetura del origen y la línea de Astra son **compatibles en un único
punto**, (N, D) = (6, 4) con Z₆-II. No dice que D = 4 se derive solo de la
física de la hoja de mundo.
