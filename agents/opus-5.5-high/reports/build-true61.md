**Qué se ha construido:** la regla de los acoplos para cuerdas con dos giros, y la lista de productos de masa de M61 y M62 con sus ceros verdaderos.
**Qué predicción o elección cambia:** el punto guardado de M61 cae por las fuerzas, también si los acoplos largos son mucho menores que 1. En M62 un cero deja ligera una pareja que rompe el protón: caen seis de sus ocho puntos y quedan dos en tensión.
**Qué es nuevo y qué es comprobación:** nuevo, un triángulo por plano, el de 30°, 30° y 120°, y los ceros de M62 con su efecto. Comprobación: 127 acoplos antiguos de cuatro campos y el fallo de fuerzas de M61. **Elegido:** ningún vacío nuevo; tamaños sorteados donde no hay número.

# build-true61: M61 y M62 con sus acoplos verdaderos

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R17873 a R17879 y R17900 a R17903, solo propuestas. Un autor, sin lector, nivel árbol. Programa: [build_true61.py](../scripts/build_true61.py). Salidas: [build_true61.txt](../data/build_true61.txt), [build_true61.json](../data/build_true61.json). Viene de [build-rule6](build-rule6.md). M61 = 7FC8358B7819, M62 = 8F71D8187AE6.

## 0. Una página para el propietario

**Paso 1. Estas dos cuerdas giran dos veces.** M56 y M30 tienen un solo giro, de sexto. M61 y M62 tienen además otro de tercio. Por eso una partícula puede girar en dos planos y estar quieta en el tercero.

**Paso 2. Un triángulo en cada plano.** Tres partículas giradas chocan si sus giros suman 6 sextos en cada plano. Solo hay tres maneras de partir 6 en tres giros:

- 2 + 2 + 2: triángulo de 60°, 60° y 60°
- 1 + 2 + 3: triángulo de 30°, 60° y 90°
- 1 + 1 + 4: triángulo de 30°, 30° y 120°

**Paso 3. Sus tamaños.** Van en escalera, siempre por ∛2:

- 1
- ∛2 = 1,26
- ∛4 = 1,59

Si una de las tres no gira en ese plano, no hay triángulo, y una partícula sin girar de ese plano no se acopla.

**Paso 4. ¿Sale?** Sí. Los 12 productos de M62 sin triángulo son cero. En los demás, el tamaño antiguo es el del triángulo por un número sencillo.

**Paso 5. Para qué sirve aquí.** Para menos de lo esperado. En los puntos guardados, casi todas las masas llevan cuatro partículas giradas o más, y ahí la regla no da el número. Queda la prueba de cero, que sí es exacta.

**Paso 6. M61.** El top, el Higgs y las parejas cortas aguantan. Pero dos parejas pesan mucho y las fuerzas no se juntan. Quedaba una salida: que los acoplos largos fueran muy pequeños. *La he probado y no sirve:* al bajarlos, el fallo crece.

**Paso 7. M62.** Las fuerzas se juntan si los acoplos bajan con la longitud, como parece. El top sigue directo. *Lo que falla es otra cosa.* Un producto que daba masa a una pareja de quarks d de más vale cero. Esa pareja queda mucho más ligera, y es de las que pueden romper el protón. Para que el protón viva, las compañeras tendrían que pesar más de lo que admite el Higgs. *Los tamaños son sorteados; el cero es exacto.*

**Qué decide.** M61 baja a reserva: hace falta otro punto. M62 queda colgada de dos de sus ocho puntos.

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

## B. La regla con dos giros

**1. Clases que cierran** (orden `three`): 18 en M62 y 16 en M61. Ejemplos, con los sextos por plano:

| Tres campos girados | Plano 1 | Plano 2 | Plano 3 |
|---|---|---|---|
| (2,2,2) (2,2,2) (2,2,2) | 2 2 2 | 2 2 2 | 2 2 2 |
| (3,1,2) (1,3,2) (2,2,2) | 1 2 3 | 1 2 3 | 2 2 2 |
| (3,1,2) (3,1,2) (0,4,2) | ninguno | 1 1 4 | 2 2 2 |
| (4,2,0) (2,0,4) (0,4,2) | ninguno | ninguno | ninguno |

En la mayoría hay al menos un plano sin triángulo.

**2. Control** (orden `triangles`). |λ| dividido por A ÷ (2π√3), con A el del plano del campo sin girar:

| Triángulo | M62 | M61 |
|---|---|---|
| 2 2 2 | 1 (10), 2^(−1/2) (12), 2^(−1/6) (4) | 1 (8) |
| 1 2 3 | 2^(−2/3) (21), 2^(−7/6) (12), cero (6) | no sale |
| 1 1 4 | 2^(−3/2) (26) | 2^(−1/2) (2), 2^(−1) (10), 2^(−3/2) (4) |
| ninguno | **cero (12 de 12)** | no sale |

Los paréntesis son número de productos. Los exponentes son un ajuste a tres decimales. *Las áreas y el cero sin triángulo son simbólicos.* La constante que queda, izquierda por derecha, no la he derivado.

**3. Dónde no llega.**
- Con dos o más campos sin girar en planos de triángulos distintos no tengo argumento: los polos entre ellos no se cancelan al promediar. *No probado.*
- No he comprobado con números ningún caso de tres girados y dos sin girar en estas cuerdas.
- La derecha de esta regla sigue siendo la de build-rule6. No he buscado función cerrada.

## C. En qué descansan los puntos guardados

Prueba exacta de cero (R de `coefficient_rule_pictures`), con dos campos de tipo medio o menos. Con cuatro o más no hay prueba.

| | M61, 38 valores | M62, 34 valores |
|---|---|---|
| Productos vistos | 176, hasta cinco valores | 207; hasta cinco, los d hasta ocho y los Q hasta siete |
| De tres campos | 14 | 13 |
| **Cero exacto** | **54** | **18** |
| Permitidos, sin cero encontrado | 92 | 122 |
| Sin prueba | 16 | 54 |

La lista de M62 con ocho valores no está completa: el reloj la cortó.

**Punto por punto**

| | M61 | M62 |
|---|---|---|
| (a) Top | *en pie:* acoplo de tres campos, 34·118·11 | *en pie:* acoplo de tres campos, 124·29·21; 0,22 a 1 veces g tras mezclar |
| (b) Parejas de más | las d, las cuatro H y una de dos Q *en pie*; el resto, solo productos largos | *baja un escalón:* ver abajo |
| (c) Un Higgs ligero | ajustado a mano, como antes | ajustado a mano; la otra pareja, sin número (core-ratio62) |
| (d) F = 0 | hasta seis campos, ya calculado (R13364) | hasta siete, ya calculado (R13444), con un resto en 25.1 |
| (e) Protón | por debajo del techo, sin rehacer | **falla en seis puntos y tensa dos** |
| (f) Fuerzas ocultas | rotas todas, 22 de 22 | rotas todas, 20 de 20 |

Las ocho d de M61 pesan con productos de hasta ocho valores y coeficientes sorteados; hasta cinco valores el rango es seis, con y sin ceros. Las d de M61 no pierden rango por los ceros.

## D. M61: no hay salida por los acoplos

Los octetos no tienen producto hasta cinco valores. Con seis sí, todos con cuatro o seis campos de tipo medio: *sin número*. Los tripletes débiles pierden 10 de 12 productos, pero conservan los dos de tres campos.

**Las fuerzas** (orden `masses61`). `core-pairs61` halló un fallo de 1,7 a 2,2 con coeficientes de tamaño 1. Cabía pensar que los verdaderos fueran mucho menores. Pruebo un factor f por cada valor añadido:

| f | Pareja Q ligera | Fallo con margen 3 (se admite 0,5) | Pasan |
|---|---|---|---|
| 1 | 6 × 10¹³ GeV | 1,4 a 2,0 | 0 de 8 |
| 0,85 | 7 × 10¹² GeV | 1,5 a 2,1 | 0 de 8 |
| 0,7 | 6 × 10¹¹ GeV | 1,6 a 2,3 | 0 de 8 |
| 0,6 | 8 × 10¹⁰ GeV | 1,8 a 2,4 | 0 de 8 |

*Empeora porque bajan a la vez los octetos, los tripletes y los electrones pesados.* Ajuste del Higgs hecho quitando la pareja más ligera. **El punto de 38 valores queda descartado como candidato, con el corte y los gauginos de siempre.** La cuerda tiene otros repartos no mirados.

## E. M62: tres ceros con consecuencias

**1. La tercera pareja Q** (integral). Dependía de 33 · 124 con cinco valores, dos productos gemelos.

- Con la integral, cada uno da +0,0015 ± 0,0024 y −0,0010 ± 0,0022. *Compatible con cero; no es un cero demostrado.*
- Vecinos con el mismo programa: 99 · 32 da 0,280 ± 0,005 y 33 · 100 da −0,791 ± 0,002. Control conocido: −0,5607 ± 0,0004 frente a −0,561.
- Los otros diez productos cortos de Q que son cero lo son de forma exacta: tres de 33 · 128 y siete de 123 · 124.
- *No cae:* productos de seis valores y cuatro campos de tipo medio mantienen 10¹⁵ GeV o más, sin número propio.

**2. La pareja d que se queda ligera** (exacto). 93.1 · 111 con cuatro valores, 10.3 · 56 · 91 · 120, vale cero. Daba de 10¹⁵ a 10¹⁷ GeV.

- Por integral directa sale 0,000 ± 0,003. Un vecino permitido da 0,120 ± 0,001.
- El rango de las d hasta cinco valores baja de siete a seis, de ocho. Completarlo pide seis y siete valores.

**3. Por qué importa: el protón** (numérico, orden `proton62`). La paridad de materia separa las d en dos clases. Esta es de la clase que no la lleva, así que puede unir QQ con QL. Al quedarse ligera, la desintegración crece.

Mínimo de m_S que pide el protón, con gauginos a 3 TeV, mediana de seis sorteos. El Higgs pide 1,5 × 10⁸ GeV o menos, 2,4 × 10⁸ a dos errores.

| Punto | Solo cargas | Con los ceros, f = 1 | Con los ceros, f = 0,7 |
|---|---|---|---|
| 1 | 1,3 × 10⁸ | **1,9 × 10⁸** | 3,5 × 10⁸ |
| 5 | 1,8 × 10⁸ | **2,0 × 10⁸** | 3,2 × 10⁸ |
| 0 y 4 | 1,5 y 1,4 × 10⁸ | 6 y 4 × 10⁸ | 10 y 5 × 10⁸ |
| 2, 3, 6, 7 | 6 × 10⁸ a 3 × 10⁹ | 4 × 10⁹ a 1 × 10¹¹ | 7 × 10⁹ a 1 × 10¹¹ |

De 48 sorteos quedan bajo 1,5 × 10⁸ GeV: 3 con f = 1 y ninguno con f = 0,85 o 0,7. *`core-pairtest` daba 4 a 6 × 10⁷ en tres puntos, con otros topes de longitud. Mi columna «solo cargas» ya es más alta, de modo que el cociente entre columnas es más fiable que el valor absoluto.*

**4. Las fuerzas mejoran** (orden `masses62`, pareja de Higgs a 10¹³ GeV):

| f | Fallo con margen 3 | Pasan |
|---|---|---|
| 1 | 0,6 a 1,3 | 0 de 16 |
| 0,85 | 0,1 a 0,8 | 10 de 16 |
| 0,7 | 0 a 0,2 | 16 de 16 |

*¿Qué f es razonable?* Los coeficientes calculados bajan: mediana 0,71 con cuatro campos, 0,35 a 0,5 con seis y siete, 0,01 con doce. Eso da f entre 0,6 y 0,9. *Heurístico:* son pocos y no elegidos al azar. Las fuerzas y el protón tiran en sentidos contrarios.

## F. Veredicto

| | M61 | M62 |
|---|---|---|
| En pie | top, parejas H, F = 0 a seis campos | top directo, F = 0 a siete campos, fuerzas si los acoplos bajan con la longitud |
| Cae | las fuerzas, con f de 0,6 a 1 | el protón en los puntos 0, 2, 3, 4, 6 y 7 |
| Sin número | masas de octetos; dos Q y tres e con 10 a 15 valores | Q tercera, pareja de Higgs, protón fino en los puntos 1 y 5 |
| Candidata | **no, con este punto** | **solo con los puntos 1 y 5, en tensión** |

- **Recuento de la parte 462** (octetos, tripletes que quedan): M61, 2 y 3. M62, 0 y 0. M62 junta las fuerzas sin ellos porque sus parejas Q pesan 10¹⁵ GeV, no la escala de la cuerda.
- **Fuerza oculta y regla del coste:** en los dos puntos la parte oculta está rota entera. No queda ninguna que condense, así que no hay motor propio para romper la supersimetría ni coste que comparar. *Es un hueco de los dos puntos, no un éxito.*

## G. Límites

- Nivel árbol, un lazo en las fuerzas, un autor, puntos guardados. No he buscado vacíos.
- Donde no hay número, los coeficientes son sorteados de 0,5 a 1,5 por f. Los de cuatro campos de tipo medio cuentan como no nulos.
- El protón usa productos de masa hasta ocho valores y acoplos hasta seis, y no más: productos más largos podrían dar más masa a la pareja y bajar el suelo. La lista de ocho está cortada por el reloj.
- «Permitido» quiere decir que no he hallado un cero, no que no lo haya: 33 · 124 es el ejemplo.
- Los tamaños f no salen de la regla.
- Sin tests, Lean ni CI. Sí `ruff`.

## H. Fichas propuestas (en inglés, para el registro)

| ID | Título | Estado |
|---|---|---|
| R17873 | M61 and M62 have two commuting turns, of order six and three; three turned fields couple to an unturned one of plane i through the triangle of their angles in plane i, and not at all if one of them does not turn there | symbolic; 12 of 12 zeros in the exact table of M62 |
| R17874 | The three triangles with angles in sixths, (2,2,2), (1,2,3), (1,1,4), have weights 1, 2^(1/3), 2^(2/3) | symbolic |
| R17875 | All four-field couplings of M61 and M62 with one unturned field are that weight times a power of 2^(1/6), or zero | numerical fit, exponent to 0.001 |
| R17876 | At the stored point of M61, 54 of 176 mass products and Yukawas to five values vanish; no pair block loses rank | exact zero rule |
| R17877 | At the stored point of M61 the three forces miss by 1.3 or more for coefficients falling by 1 to 0.6 per further value | numerical, one loop, eight draws |
| R17878 | In M62 the five-value product of the third Q pair, 33.0 124.0, has coefficient 0.000 +- 0.002 | numerical |
| R17879 | In M62 the four-value product 93.1 111.0 10.3 56.0 91.0 120.0 vanishes, and the d pairs have rank six of eight up to five values | exact zero rule, integral 0.000 +- 0.003 |
| R17900 | That zero leaves light a colour triplet without matter parity; the proton then asks a larger m_S: 1.9e8 GeV or more in the median at every stored point of M62, against a Higgs ceiling of 1.5e8 (2.4e8 at two errors) | numerical, drawn coefficients |
| R17901 | With coefficients falling by 0.7 per further value the forces of M62 join within a factor 3 at the eight points | numerical, one loop |
| R17902 | M62 stands only at its points 1 and 5, in tension with the proton | verdict |
| R17903 | The point of 38 values of M61 is set aside; at both points the hidden forces are fully broken and nothing condenses | verdict; rank from earlier results |

R17904 a R17909 quedan libres.

## I. Siguiente paso exacto

*Lo que puede matar a M62:* el canal del protón en los puntos 1 y 5 con sus números. Hacen falta dos coeficientes. Uno es 93.1 · 111 con siete valores, 0.0 · 1.1 · 10.3 · 11.1 · 56 · 117 · 120: nueve campos y ninguno de tipo medio, así que es una integral de potencias puras. El otro es 84 · 125 con seis valores, 0.0 · 10.3 · 52.1 · 117 · 119 · 129. Si el producto de los dos no pasa de unas décimas, el suelo sube con la raíz y los dos puntos caen.

**Mapa**

| Modelo | Estado | Razón |
|---|---|---|
| M61 | apartada en su punto de 38 valores | las fuerzas no se juntan con ningún tamaño razonable de los acoplos |
| M62 | candidata débil, solo puntos 1 y 5 | un cero deja ligera una pareja que rompe el protón |
