**Qué se ha construido:** M69, una cuerda de tres familias con las dos uniones, el top de la regla y una SU(6) oculta que se rompe a SU(3). En su vacío los cinco tripletes ocultos pesan más que la fuerza oculta. Es la primera de la serie que lo cumple, pero *sus tres fuerzas no se encuentran* y no sustituye a M65.
**Qué elección cambia:** la fase de la tercera operación. En M65 las piezas de 15 de la SU(6) oculta van en dos tríos, y cada trío se da masa a sí mismo con un producto de tres campos. En las hijas de M65 la fase deja *una sola pieza de cada trío*. Por eso dos tripletes ocultos necesitan seis valores o más. La fase debe conservar cada trío entero o borrarlo entero.
**Qué es nuevo y qué es comprobación:** nuevos aquí, la ventana de masas dicha antes de mirar, el filtro en el vacío y la causa de los dos tripletes tardíos. Conocido: que octetos y tripletes ligeros pueden juntar las fuerzas en la escala de la cuerda (Bachas, Fabre y Yanagida, hep-th/9510094; abierto el resumen). Comprobación: la regla del momento de `build-color` ya se cumplía en nuestra lista.

# build-sixthree: SU(6) rota a SU(3), preguntando qué pesa en el vacío

> **Corrección (build-m70two, 31 de diciembre de 2026):** los ocho puntos guardados de M69 dejan entera una fuerza que toca nuestras cargas, una SU(2) en cinco y una SU(3) en tres. El programa la descartaba sin avisar, así que el desajuste de fuerzas publicado aquí está mal. La conclusión, que M69 no sustituye a M65, no cambia. Ver [build-m70two](build-m70two.md).

> **Nota (31 de diciembre de 2026, tras `build-const`):** con los productos de 6 a 8 campos el punto guardado de M69 deja de ser un vacío (F falla por 2 × 10⁻⁴). En los vacíos que `build-const` encuentra al resolver de nuevo siguen los mismos dos tripletes tardíos, sin masa hasta tres valores. Su masa con seis valores no se ha recalculado ahí.

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R17571 a R17576 y R17631 a R17637, solo propuestas. Un autor, un programa, sin lector. Programa: [build_sixthree.py](../scripts/build_sixthree.py). Salida: [build_sixthree.txt](../data/build_sixthree.txt). Vacíos del filtro: [build_sixthree_survey.json](../data/build_sixthree_survey.json). Puntos guardados: [build_sixthree_points.json](../data/build_sixthree_points.json).

**Elegido:** la tercera operación, la cuerda, la paridad, el top, el mínimo de 0,05 para una unión de cada tipo y el tope de 0,8 (0,6 en los puntos guardados). **Calculado:** qué campos se encienden, qué fuerzas quedan y qué parejas pesan. **No calculado:** los coeficientes de los acoplos. Se sortean entre 0,7 y 1,4, uno por cada producto invariante, y se ha hecho dos veces.

## 1. Una página

**Paso 1. Qué sobra de la unión.** Nuestro color sale de juntar dos copias de SU(3). De las piezas que las juntan queda un octeto de color, y de la fuerza débil, un triplete. Los bosones pesados se tragan uno de cada clase. Los demás necesitan una masa.

**Paso 2. La masa que piden las fuerzas, dicha antes de mirar.** Con supercompañeros a 10⁶–10⁸ GeV y gauginos a 3 TeV, el hipercargado fija él solo 1/α ≈ 25 y la cuerda a 5 × 10¹⁷ GeV. A la fuerza débil le sobran entonces 3,9 unidades de 1/α, y al color, 5,6. Un octeto a unos 5 × 10¹² GeV y un triplete a unos 3 × 10¹² GeV gastan justo eso.

- El octeto debe pesar 10⁻⁵ de la cuerda. Son unos 17 valores de 0,5, o 10 valores de 0,3.
- El triplete, 5 × 10⁻⁶. Son unos 18 valores de 0,5, o 10 de 0,3.

*Un octeto ligero no es un defecto si cae en esa ventana.* Las dos masas salen casi iguales, y eso es lo conocido.

**Paso 3. El filtro en el vacío.** He resuelto a la vez D = 0 y F = 0 en las cuatro clases, y he mirado qué tripletes ocultos quedan sin masa con tres valores o menos.

| Clase | Combinaciones de paridad y top | Con vacío | Tripletes ocultos sin masa, el mejor caso | Valor más grande en ese caso |
|---|---:|---:|---:|---:|
| Hija de M65, 53-5 (M69) | 8 | 8 | 2 | 0,42 |
| Hija de M65, 53-4 | 71 | 49 | 2 | 0,44 |
| Hija de M65, 53-1 | 18 | 16 | 2 | 0,63 |
| Hija de la hermana, 70-0 | 4 | 2 | 2 (un solo vacío de 31) | menos de 0,8 |
| M68, repetida | 39 | 1 | 4 | menos de 0,8 |

**Paso 4. Por qué son siempre dos.** La SU(6) oculta tiene dos piezas de 15 estados. Al romperse a SU(3), cada una deja un triplete propio que ningún bosón se traga. Para darle masa hay que cerrar tres piezas de 15. *En M65 eso está permitido con un producto de tres campos*: sus seis 15 van en dos tríos. Un trío tiene una 15 por plano. El otro vive en la clase que gira los tres planos. La tercera operación deja una 15 de cada trío, y dos piezas de tríos distintos ya no cierran. Entonces hacen falta seis valores o más.

**Paso 5. Aun así, en M69 pesan bastante.** Con seis valores, el tamaño sale entre 0,0009 y 0,002 de la cuerda, con las dos series de coeficientes. La fuerza oculta se hace fuerte hacia 0,0001. Los cinco tripletes quedan por encima, los dos últimos unas 8 a 18 veces. Se puede plantear el freno.

**Paso 6. El primer fallo: las tres fuerzas.** En M69 el octeto pesa 6 × 10⁻¹⁰ de la cuerda, no 10⁻⁵. Además hay una pareja de u a 2 × 10⁻¹¹ y varias de d, L y e entre 10⁻⁷ y 10⁻⁵. Todo eso pesa demasiado poco y añade 27, 25 y 33 unidades a los tres 1/α. Solo había unas 25 en total. Las fuerzas se vuelven intensas antes de llegar a la cuerda. Aquí paro, como pide el encargo.

**Qué me llevo.** Romper una SU(6) sirve para tener la fuerza oculta del freno. Lo que hay que cambiar es la tercera operación: debe dejar juntas las tres piezas de un trío, o ninguna.

## 2. La ventana (R17571, numérico con umbrales heurísticos)

El hipercargado (normalización 5/3) no siente ni octetos ni tripletes débiles, así que fija 1/α y la escala. La parte conocida va a dos lazos, y los pesos nuevos, a uno.

| Supercompañeros | Gauginos | 1/α | Sobra en la débil y en el color | Un octeto y un triplete (GeV) |
|---|---|---:|---|---|
| 10⁶ a 10⁸ GeV | 3 TeV | 24,2–25,8 | 3,9 y 5,5–5,7 | 4–5 × 10¹² y 2–3 × 10¹² |
| 10⁶ GeV | 10⁶ GeV | 24,6 | 5,4 y 7,1 | 2 × 10¹¹ y 3 × 10¹⁰ |
| 10⁸ GeV | 10⁸ GeV | 26,5 | 6,6 y 8,2 | 2 × 10¹⁰ y 6 × 10⁸ |

Con dos octetos y un triplete, los octetos suben a 1–2 × 10¹⁵ GeV. Las cifras con dos piezas son medias geométricas.

## 3. Quién da masa al octeto y al triplete (R17572, simbólico para los órdenes)

Menor número de valores permitido por cargas y planos, con todos los campos permitidos encendidos:

| Clase | Octetos | Triplete débil |
|---|---|---|
| 53-5 | dos piezas; una pareja con 1, las demás con 4 y 7 | tres piezas; 4 |
| 53-4 | dos piezas; 7 y 10 | tres piezas; 4 a 8 |
| 53-1 | dos piezas; 5 y 8 | cinco piezas; 1, 2 y de 4 a 10 |
| 70-0 | una pieza, que se tragan los bosones | cuatro piezas; 1, 2, 4 y 6 |
| M68 | tres piezas; 5, 6, 7 y 10 | dos piezas; 1, 4 y 6 |

- **No hay una regla que los mande siempre a nueve o más.** El orden depende de la clase.
- **La masa de un solo valor se anula sola en M69** (argumento a mano, comprobado en los dos puntos guardados). El término es S · O₁ · O₂, donde O₁ y O₂ son las dos piezas de la unión. La ecuación F de O₁ pide S · O₂ = 0. Si O₂ junta las copias, S tiene que apagarse. El campo S es el 349, y está apagado en los dos puntos.
- El mejor sitio para la ventana del paso 2 fue la clase 53-4, con órdenes altos. Antes de corregir el color dio un octeto a 6 × 10⁻⁷ y un triplete a 2 × 10⁻⁷ en un punto. *Ese punto no está rehecho* y no cuenta como resultado.

## 4. El sistema y dos correcciones mías

1. Las piezas de color de una unión deben valer lo mismo *salvo signos de la red*. Mi programa ataba el tamaño, pero no el signo ni la fase. Con dos uniones de color encendidas a la vez, el color se rompía sin avisar. Ahora los signos van atados, cada acoplo es invariante de toda la fuerza de la cuerda, y el filtro se ha repetido entero. Los signos cierran sin fallos.
2. El primer filtro de `build-quiet` contaba dos veces las parejas tragadas. La nota está puesta en ese informe.

La comprobación de fondo es que las direcciones tragadas no tengan masa. Se cumple con error máximo de 6 × 10⁻⁵, por los valores cortados en 10⁻⁴.

## 5. La regla del momento de `build-color` (R17573, simbólico)

**A mano.** Un campo de un plano lleva momento 1 en él. Una clase que gira un plano lleva 1/3 o 2/3, y una que no lo gira, 0. Tres campos deben sumar (1, 1, 1). Tres campos de una misma clase w, wt o wtt suman 0 en el plano quieto, así que están prohibidos. *La corrección es buena.* En términos más largos, cada campo de más añade una unidad entera.

**En nuestra lista** no entraba ninguno. En M65 hay 171 productos así con las cargas cerradas, y en cada clase, 81. Todos estaban ya fuera. Todos los términos de tres a seis campos usados en las clases cumplen la regla.

- **El top de primer orden de M65 y el de las cuatro clases no cambian. Las masas de los tripletes ocultos, tampoco.** M65 no pierde nada.
- El fallo sí estaba en `build_planefam.py`, y queda corregido. Los programas de las primeras pasadas que la usan (`build_onetop`, `build_partner`, `build_btau`) *no se han vuelto a pasar*. Sus puntos son anteriores a M65.

## 6. M69 hasta el primer fallo (R17574 a R17576, numérico)

M69 es la clase 53-5, primera combinación de paridad y top. Sus campos encendidos y sus tamaños están en `data/`.

| | Coeficientes 1 | Coeficientes 2 |
|---|---:|---:|
| Valor más grande | 0,60 | 0,50 |
| Campos encendidos | 50 | 45 |
| Fuerzas U(1) de más | 1 | 2 |
| Tripletes ocultos (cuerda = 1) | 0,5 · 0,4 · 0,05 · 0,002 · 0,0009 | 0,7 · 0,6 · 0,07 · 0,001 · 0,001 |
| P, factor del gravitino | 0,1 | 0,2 |
| Octeto | 6 × 10⁻¹⁰ | 5 × 10⁻¹⁵ |
| Tripletes débiles | 2 × 10⁻⁵ y 3 × 10⁻⁸ | 2 × 10⁻⁸ y 5 × 10⁻¹⁰ |
| Lo que añaden las parejas a 1/α | 27, 25 y 33 | 72, 61 y 63 |

- **Encuentro de las fuerzas: falla.** Al bajar 1/α hasta 3, el suelo del programa, aún faltan −5,7, 2,0 y −2,6 unidades con los primeros coeficientes. No hay un 1/α en el que parar. En los otros tres tipos de esta clase, con las dos series, tampoco.
- **Gravitino.** Con las cifras de `build-brake` (1/α de 22 a 26 y gravitino de 10⁶ a 10⁸ GeV sin rebaja), P lo deja entre 10⁵ y 2 × 10⁷ GeV. Es *condicional*, porque las fuerzas no se encuentran.
- **¿Entran en la rebaja campos sujetos solo por el freno?** Sí. D y F dejan 29 y 25 direcciones reales libres, quitados los giros de fase, y P cambia a lo largo de ellas. P no es una predicción de M69.
- **La constante** no se da aquí. La calcula `build-const`. No se debe contar por productos permitidos.

## 7. Qué fase hay que cambiar (R17631, simbólico para las listas, argumento a mano para la regla)

Las seis 15 de M65 llevan, además de la SU(6), los tres pesos de una SU(3) compañera. Son (2/3, −1/3, −1/3) y sus dos giros, y *suman cero*.

| Trío | Dónde vive cada 15 | Dónde está su SU(3) compañera |
|---|---|---|
| Primero | planos 0, 1 y 2 | E8 oculta, coordenadas 12 a 14 |
| Segundo | clase t, puntos fijos (0,2,1), (1,0,2) y (2,1,0) | primera E8, coordenadas 5 a 7 |

En los dos el producto 15 · 15 · 15 cierra cargas, SU(6) y momento. Los productos que mezclan los dos tríos, no.

**La regla.** La tercera operación multiplica cada 15 por una fase de orden tres, y sobrevive la que recibe fase cero.

1. Los tres pesos suman cero, así que las tres fases suman cero.
2. Tres fases de orden tres que suman cero solo pueden ser iguales, o ser 0, 1 y 2.
3. Si son 0, 1 y 2, sobrevive *exactamente una*. Si son iguales, sobreviven las tres o ninguna.

Todas las hijas de M65 miradas aquí están en el caso «una» en los dos tríos: les queda una 15 de un plano y una de la clase t. Cada una deja un triplete tardío.

**La clase de SU(6) queda con esta frase:** la ruptura de SU(6) a SU(3) sirve, pero la fase de la tercera operación tiene que ser la misma en las tres 15 de cada trío.

## 8. Límites

- Solo hay términos de hasta cinco campos en F, y se buscan soluciones con pocos arranques por combinación. «Sin vacío» quiere decir «no encontrado».
- La masa de los dos tripletes tardíos usa el término más grande de cada pareja, con coeficiente uno. Es una estimación por arriba y no ve cancelaciones.
- El tamaño de los tripletes tardíos cambia mucho de un punto a otro: en los otros tres tipos de la clase va de 4 × 10⁻⁷ a 4 × 10⁻³. M69 es el único tipo en que los dos superan a la fuerza oculta con las dos series.
- Las masas visibles usan un solo término por pareja y coeficientes sueltos. Son órdenes de magnitud.
- El encuentro de las fuerzas falla en los puntos hallados. No está demostrado que falle en toda la familia de vacíos.

## 9. Registro propuesto

| ID | Título | Estado |
|---|---|---|
| R17571 | Window for the leftovers of the joins: one octet near 5e12 GeV and one weak triplet near 3e12 GeV make the measured forces meet at the string | numerical, heuristic thresholds |
| R17572 | Least orders of the octet and weak triplet masses in the five classes, from 1 to 10; no common rule; the one-value octet mass of 53-5 is switched off by the F equation of the join | symbolic |
| R17573 | The right-moving momentum rule excludes three fields of one class w, wt, wtt; the terms used for M65 and for the four classes already obeyed it | symbolic |
| R17574 | In all vacua found for the three SU(6) classes at least two hidden triplets, one for each 15, have no mass up to three values | numerical |
| R17575 | M69: exact D = F = 0 point (terms up to five fields) with the five hidden triplets above the hidden scale, for two sets of couplings | numerical, late masses heuristic |
| R17576 | The three forces do not meet in the points found of M69: the light pairs add 25 to 33 units of 1/alpha | numerical |
| R17631 | The six 15s of M65 form two triples, each with an allowed 15 15 15; a third operation keeps three, one or none of a triple, and the daughters looked at keep one of each | symbolic |

R17632 a R17644 quedan libres.

## 10. Siguiente paso exacto

Construir *una* tercera operación sobre M65 con la misma fase en las tres 15 de cada trío: que conserve el trío de los planos y conserve o borre entero el de la clase t. Antes de resolver nada, comprobar a mano que quedan tres familias, las dos uniones y el top. El trío de la clase t está ligado a la primera E8, donde se separan las familias, así que ahí puede estar el conflicto. Si queda una, los tripletes tardíos pesan con un valor. Después, mirar el octeto y las parejas ligeras de u y de d, que son las que hoy estropean el encuentro.
