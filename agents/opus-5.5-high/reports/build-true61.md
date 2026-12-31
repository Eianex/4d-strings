# build-true61: M61 y M62 con sus acoplos verdaderos

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R17873 a R17879 y R17900 a R17909, solo propuestas.

## A. Escrito antes de calcular

**1. Qué giro tienen (leído de los ficheros de las dos cuerdas).** No es solo (1, 1, 2)/6. Hay dos giros que conmutan: uno de orden 6 y otro de orden 3. Los campos sin girar siguen siendo de un plano. Los girados llevan estos ángulos, en sextos, en los planos (1, 2, 3):

- medios: (3, 3, 0)
- tercios de tres planos: (2, 2, 2)
- tercios de dos planos: (4, 2, 0), (2, 4, 0), (2, 0, 4), (0, 2, 4), (0, 4, 2), (4, 0, 2)
- sextos: (1, 1, 4), (3, 1, 2), (1, 3, 2), (5, 1, 0), (1, 5, 0)

**2. Consecuencia a mano.** Tres campos girados se acoplan si sus ángulos suman 6 en cada plano. *Cada plano tiene entonces su propio triángulo.* Un 6 se parte en tres partes positivas de tres maneras, y no hay más:

- 2 + 2 + 2: triángulo de 60°, 60°, 60°
- 1 + 2 + 3: triángulo de 30°, 60°, 90°
- 1 + 1 + 4: triángulo de 30°, 30°, 120°

Con la fórmula A = π ∏ Γ(α) ÷ Γ(1 − α), sus áreas van como 1, ∛2, ∛4. *Simbólico: basta la duplicación de Γ.*

**3. Predicción para un campo sin girar del plano i.** Si en ese plano hay triángulo, el acoplo es (A ÷ 2π) por una constante izquierda y otra derecha. Si uno de los tres campos no gira en ese plano, no hay triángulo y el acoplo es *cero*.

**4. Para más de uno.** La regla exige que los campos sin girar vean el mismo triángulo, o que no se toquen entre sí por la izquierda. Si no, los polos entre ellos no se cancelan al promediar y hace falta integrar.

**5. La izquierda.** Aquí el medio es un giro de verdad: hay campos que no son ondas simples. La regla necesita que ningún campo sin girar tenga junto a uno girado un polo peor que el de su forma. Se mira caso por caso.

**6. Controles y qué es fallo.**

- La tabla exacta de cuatro campos de M62 (655 productos) y la de M61, calculadas antes por otra vía. *Falla la regla* si un producto de tres girados y uno sin girar no sale con el mismo tamaño, o si uno sin triángulo no es cero.
- Una integral de cinco campos.
- Si falla, se dice en qué clase y se para ahí.

**7. Cuándo cae una cuerda.** Cae el punto guardado si el top, una pareja de más, el par de Higgs ligero o una ecuación F = 0 descansan solo en productos que valen cero. Un producto con cuatro o más girados sin número no es un cero.
