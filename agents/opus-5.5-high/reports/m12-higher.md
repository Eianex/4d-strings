# M12: los coeficientes de grado 5 y 6, y dónde se puede fiar uno de la serie

> **Nota de la integración 25 (27 de diciembre de 2026).** En M1 y M4 han aparecido ecuaciones nuevas desde grado 9 que quitan muchos ceros. La rama con campos apagados de la sección 4 está mirada hasta grado 8 (un caso, 9): puede pasarle lo mismo. Registrado como R8130 a R8139.

Tarea `m12-higher`, `opus-5.5-high` (Opus 5.6), 27 de diciembre de 2026. IDs propuestos R8130 a R8139. Sin PR. Un autor.
M12 = 681DC3917E31, carácter 3. Datos: `data/m12_higher.json`.

## Resultado

**1. Los ceros con los 73 campos encendidos no están bajo control, y siguen dependiendo del sorteo.** Con los coeficientes calculados dentro de W, el cero sigue existiendo (10 de 12 caminos llegan). Pero el grado 8 es el término mayor en cerca de la mitad de las ecuaciones, y cambiar un 10 % los números que faltan mueve los vevs entre un 7 y un 35 % (mediana). No es un vacío del modelo.

**2. Hay una razón, no es mala suerte.** Tres cúbicas no tienen quien las compense antes de grado 7 u 8. Con todo encendido, cada una de ellas tiene que ser igual a términos de grado 7 u 8, o anularse porque dos dobletes ocultos quedan paralelos.

**3. Hay otra rama donde la serie sí está bajo control.** Si se apagan unos 40 de los 73 campos, F se anula término a término hasta grado 8, y en un caso hasta grado 9, **sea cual sea el valor de los coeficientes** que no son cero exacto. El mayor vev es 0,18 a 0,22 y el oculto queda roto del todo. Ahí no hace falta ningún sorteo para tener V = 0.

**4. Esa rama no da todavía la materia.** Con siete vevs o menos tienen masa como mucho 13 de los 17 pares extra en los apoyos encontrados. Falta siempre alguno. Tampoco salen los tres rangos de Yukawa.

**5. Los 27 coeficientes: 25 calculados, faltan 2.** De los 228 números que se sorteaban, 153 tienen ya valor o son cero exacto. Quedan 75.

## 1. Los coeficientes

**Una regla nueva.** El coeficiente es una integral sobre las posiciones de los campos. Esa integral no cambia si se permutan los campos. Promedio el integrando sobre todas las permutaciones en un punto cualquiera. Si el promedio es cero, el coeficiente es cero. Si dos promedios son proporcionales en varios puntos, los coeficientes están en esa proporción. Sirve sin campos de torsión T y con dos. *Exacta si las integrales convergen; la igualdad se comprueba en tres puntos con precisión doble. Con dos T a grado 8 solo uso una parte del grupo, así que puede haber más ceros y relaciones.*

| control | casos | ceros vistos | ceros falsos | proporciones mal |
|---|---|---|---|---|
| cuárticas de M12 | 355 | 30 de 30 | 0 | 0 de 321 |
| M1, grado 5 | 10 | 1 de 1 | 0 | 0 de 4 |
| contenido 28, grado 5, sin T | 392 | 176 de 176 | 0 | 0 de 215 |
| contenido 28, grado 5, con dos T | 514 | 211 de 216 | 0 | 0 de 239 |

Los cinco que no ve son ceros guardados de aquel cálculo; la regla no los contradice, no los encuentra.

**Grado 5: los seis.** En unidades de Λ², c = −1/2, −1/√2, 1, 1/2 y 1/2 en forma cerrada (dos repartos, coinciden también en signo). El sexto, (5, 10, 22, 25, 71), da 0,5003 ± 0,0010 por integral; lo tomo como 1/2. *El número exacto de este último es una identificación, no una demostración.*

**Grado 6: 19 de 21.**

| qué | valor en unidades de Λ³ | cómo |
|---|---|---|
| productos sin T | 0, 1/6, 1/2 | forma cerrada |
| otros | 2^(−1/3) = 0,794; 2^(−7/6) = 0,445 | integral 0,793 ± 0,002 y 0,446 ± 0,003, número identificado |
| (0,5,10,18,20,64), (5,10,10,18,20,88), (10,10,13,18,20,76) | **cero exacto** | regla nueva |
| (22,33,36,37,38,48), dos T | igual que uno sin T: 1/6 | regla nueva |
| los dos invariantes de (18,22,47,76,84,92) | **faltan** | cuatro T: hace falta el toro |

Todos los valores cerrados coinciden con la integral dentro de 3,5 errores.

**Grado 7 y 8.** 116 productos con dos T o menos se reducen a 151 números independientes; uno más es cero exacto, (4,13,15,33,40,62,92,92). De esos 151 he integrado 127. *Numérico. El error va de 0,0005 a 0,09. Solo 41 de los 127 cumplen el 2 % del criterio 1; 84 están por debajo del 10 %. Los uso igual en W, porque los ceros de la sección 2 dependen de todos modos de números sorteados.* Dos observaciones:

* Los valores son menores de lo que se sorteaba (entre 1/8 y 1): la mediana es 0,14 a grado 7 y 0,07 a grado 8.
* Cinco grupos de grado 7 y veinte de grado 8 son compatibles con cero. *Candidatos, no ceros.*

**Lo que falta: 75 números.** 38 llevan cuatro T (2, 6 y 30 a grado 6, 7 y 8). Los otros 37 divergen en todos los repartos probados; la divergencia se tiene que cancelar entre piezas y no lo he hecho.

## 2. Los ceros con todo encendido

Sorteo los 75 que faltan, parto de un punto con todo encendido y sigo la solución hasta los coeficientes calculados.

| sorteo, camino | vevs: mediano, mayor | F de grado 3 | F de grado 8 | ecuaciones donde manda el grado 8 | mueve los vevs un 10 % en lo desconocido (mediana) |
|---|---|---|---|---|---|
| 0, 0 | 0,44, 1,5 | 5,7 | 12,6 | 34 de 73 | 13 % |
| 0, 1 | 0,51, 1,8 | 4,3 | 30,4 | 44 de 73 | 12 % |
| 0, 3 | 1,00, 7,0 | 87,1 | 9315 | 48 de 73 | 9 % |
| 1, 0 | 0,99, 5,7 | 46,7 | 2452 | 36 de 73 | 9 % |
| 1, 1 | 0,91, 4,1 | 30,5 | 1866 | 48 de 73 | 35 % |
| 1, 2 | 1,20, 8,0 | 147,1 | 7945 | 39 de 73 | 22 % |
| 1, 3 | 1,33, 9,7 | 102,8 | 100763 | 35 de 73 | 18 % |
| 2, 2 | 0,57, 3,2 | 16,1 | 159,2 | 34 de 73 | 7 % |

* **Sobreviven.** 10 de 12 caminos llegan; dos no, en el tiempo dado. En dos de los diez los vevs se disparan (hasta 35) y V no baja de 10⁻²⁰: no los cuento. Quedan ocho.
* Aislados: rango de W'' 53, órbita gauge 20. Los ocho repetidos con 90 cifras: V por debajo de 10⁻¹²⁰.
* **Entran los 75 desconocidos.** Los 75 aparecen en F, y entre 45 y 75 mueven algún vev de forma apreciable. En 11 a 36 de las 73 ecuaciones el término mayor es uno desconocido.
* **Grado 9.** Enciendo 604 términos nuevos, todos sorteados. Dos de cuatro ceros llegan (los de vevs menores); los otros dos no acabaron en cinco minutos (80 y 93 % del camino). En los que llegan, los vevs cambian de tamaño un 55 y un 74 % (mediana) y el grado 9 pesa tanto como el 8. El cero existe, pero **no converge**.

## 3. Por qué no hay control con todo encendido

Multiplico cada F por su campo y sumo con cargas. Cada suma tiene que dar cero, y eso ata productos enteros. *Álgebra exacta con los productos presentes.*

| W cortada a grado | productos que tienen que anularse solos |
|---|---|
| 5 | 14 |
| 6 | 6: (13,30,78), (52,78,86), (53,79,84) y tres de grado 6 |
| 7 | 1: (53,79,84) |
| 8 | 0 |

* φ53 aparece en una sola cúbica y en cuatro términos de grado 8. Así que (53,79,84) es igual a menos la suma de esos cuatro. Puede ser pequeño si 79 y 84 son casi paralelos.
* (36,37,38,58,76,84) = −(58,76,84) hasta grado 7: el producto φ36 φ37 φ38 queda fijado en torno a 6 en unidades de la serie. No puede ser pequeño.

**Corrección a R8106.** «A grado 7 no hay solución» vale para puntos generales. Si los dobletes 79 y 84 son paralelos, la cúbica (53,79,84) se anula y F = 0 tiene solución a grado 7 para coeficientes cercanos, con una dirección plana. Pero al llevarlos a los valores calculados los vevs se escapan: el mayor pasa de 1,4 a 6,6 y sigue. El motivo es otra relación exacta a ese grado,

(5,8,10,71,78,79) + (4,5,10,40,42,71,79) + (5,5,10,40,42,71,78) = 0,

donde los dos últimos coeficientes salen 0,0008 ± 0,0019 y 0,0015 ± 0,0018. Si son cero, a grado 7 no hay cero con todo encendido, salvo que el primer producto se anule también por alineación. *Las relaciones son exactas; el escape es numérico, en dos caminos.*

**¿Y con vevs pequeños?** El término FI permite un mayor vev de solo 0,075, luego D no es el obstáculo. Lo es F: un cero aislado fija los productos invariantes por cocientes de coeficientes, y esos cocientes no son pequeños. *Argumento físico.* La búsqueda directa desde vevs pequeños (12 arranques) no encontró ninguno.

## 4. La rama bajo control: apagar campos

Busco qué campos dejar encendidos para que en cada F **no quede ningún término**. Es un problema lineal con enteros: cada monomio de W necesita al menos dos campos apagados. D se impone a la vez.

| apoyo | nulo hasta grado | componentes encendidas | mayor vev | pares con masa posible (≤ 7 vevs) | faltan |
|---|---|---|---|---|---|
| 1 | 8 | 33 | 0,22 | 13 de 17 | un H-L, dos e, el par Q |
| 2 | 8 | 33 | 0,21 | 13 de 17 | lo mismo |
| 3 | 9 | 27 | 0,18 | 13 de 17 | tres e, el par Q |

* **Qué es exacto.** F = 0 hasta ese grado, para cualquier valor de los coeficientes. Usa los ceros exactos ya conocidos hasta grado 8; a grado 9 cuento todo lo que las cargas permiten. D = 0 con todos los generadores ocultos, resuelto con 90 cifras: V de D por debajo de 10⁻¹²⁰ en los tres. V de F: 10⁻¹⁸⁵ en el tercero y 10⁻³⁹ en los otros dos, que es el redondeo de los coeficientes (10⁻¹⁵); en el propio apoyo F no tiene ningún término.
* **Grupo oculto:** roto del todo (órbita 20). Quedan 19 o 20 direcciones planas; ahí los vevs son **libres**, no predichos.
* **El vev más pequeño posible** en un apoyo así es 0,10. Con el mayor en 0,2, el parámetro de la serie es 0,5 para ese campo y 0,08 para el mediano (0,03).
* **A grado 9** los dos primeros apoyos tienen 16 términos encendidos y dejan de ser nulos. El tercero no. A partir de 10 no lo he mirado: las cargas solas no lo prohíben.

**La materia ahí.** La tabla es una cota de emparejamientos: que haya un término no nulo por par. Con los vevs puestos y hasta seis vevs:

| | primer apoyo | tercer apoyo |
|---|---|---|
| pares extra sin masa | dos e, un par Q, un d, un H-L | dos e más uno, un par Q, un d, dos leptón-H y un H-L |
| Yukawa up | 0,707; 0; 0 | 0,707; 0,001; 0 |
| Yukawa down | 0,002; 0; 0 | 2·10⁻⁶; 0; 0 |
| Yukawa de leptones | ninguna | 0,9; 7·10⁻⁵; 0 |

* El 0,707 es una cúbica exacta: un quark up pesado y los otros dos muy por debajo, sin elegir su valor. Los demás valores usan coeficientes de materia sorteados.
* Ningún par falta por una regla: las cargas permiten un término para todos con más vevs (condición necesaria). Serían masas muy pequeñas.
* **¿Se puede tener todo?** Cada bloque por separado sí, con siete vevs. El par Q junto con los tres d no cabe con seis (cota cerrada del programa entero) y sí con siete. Los 17 a la vez, no encontrado: el mejor da 13. *No es una prueba de imposibilidad.*

## 5. Masas, μ y fuerzas

**No se dan.** El criterio pedía un cero con la serie bajo control y toda la materia. Los ceros de la sección 2 no tienen control; los de la sección 4 no tienen toda la materia.

**Elegidos contra reproducidos.** En la sección 2, 75 números sorteados y ninguna cantidad física reproducida que no estuviera ya. En la sección 4, ningún coeficiente elegido para V = 0, unos 20 vevs libres y el apoyo elegido por búsqueda; reproducido: V = 0 hasta grado 8 o 9 y una sola Yukawa up grande.

## 6. Límites

* Un autor y un código. La regla nueva está comprobada contra valores guardados, no por otra persona.
* «Nulo término a término» depende de cómo se orientan los multipletes ocultos. No cubre cancelaciones entre dos términos del mismo grado, que podrían dar más apoyos.
* Los ceros exactos por encima de grado 4 no se han puesto en las matrices de materia.
* Los números identificados (1/2, 2^(−1/3), 2^(−7/6)) no están demostrados.
* La búsqueda de la sección 4 es local: seis arranques, minutos cada uno.
* A grado 9 los 604 números están sorteados y no he quitado sus ceros exactos.

## 7. Títulos propuestos para el registro

* **R8130** (symbolic): A sphere amplitude with at most two order-2 twist fields is zero if its integrand averaged over all permutations of the fields vanishes, and two amplitudes with proportional averages have coefficients in that ratio; no false zero and no wrong ratio in 1271 stored amplitudes, 5 stored zeros not seen
* **R8131** (numerical): 681DC3917E31 (M12), character 3: 25 of the 27 unknown invariants of degree 5 and 6 are calculated, three of them exact zeros; the two of (18,22,47,76,84,92) have four twist fields and are missing
* **R8132** (numerical): Of the 228 invariants of degree 5 to 8 of M12 that were drawn, 153 now have a value or an exact zero; 38 of the other 75 have four twist fields and 37 have no convergent ordering
* **R8133** (numerical): With the calculated coefficients of M12 and the other 75 drawn, eight isolated zeros with all 73 fields on were found in three draws; V below 1e-120 in all; degree 8 is the largest term in 34 to 48 of the 73 F equations and all 75 unknown numbers enter
* **R8134** (numerical): Two of four degree 8 zeros of M12 were followed to degree 9 with 604 drawn coefficients: they survive with all fields on, but the vevs change by factors of 1.5 to 1.7 (median) and degree 9 weighs as much as degree 8; the other two did not finish
* **R8135** (symbolic): In any zero of M12 with W cut at degree 6 the products (13,30,78), (52,78,86) and (53,79,84) must vanish, and (53,79,84) is balanced only at degree 8; with all fields on each of these cubics is either cancelled by alignment of hidden doublets or equal to terms of degree 7 or 8
* **R8136** (numerical): Qualifies R8106: with the doublets 79 and 84 parallel M12 has zeros at degree 7 for nearby coefficients, and along two paths their vevs run away as the coefficients reach the calculated values, two of which are compatible with zero
* **R8137** (numerical): M12 has supports of about 30 components with D = 0 and every term of F absent up to degree 8, and in one case 9, for any coefficients, with largest vev 0.18 to 0.22 and the hidden group fully broken
* **R8138** (numerical): On the flat supports of M12 found so far at most 13 of the 17 extra pairs can have a mass with up to seven vevs, and the Yukawa ranks are not 3, 3, 3; no bound is proved
* **R8139** (numerical): By integer programming with a closed bound, on component supports of M12 flat to degree 8 the extra Q pair and the three d pairs of the even class cannot all be massive with up to six vevs; with seven they can

Nota para **R8106**: añadir «at general points; see R8136».

## 8. Paso siguiente

1. **Buscar el apoyo con los 17 pares**, permitiendo cancelaciones entre términos del mismo grado (cúbicas exactas) y ocho vevs. Es la vía con más futuro: no necesita ningún coeficiente nuevo para V = 0. Orden: `python scripts/m12_flat.py climb FILES 8 8 1.0 SEED 1800 OUT 36`.
2. Para el apoyo nulo a grado 9, decidir si lo es a todos los órdenes con las reglas completas, no solo con las cargas.
3. Las dos integrales de cuatro T solo importan para los ceros sin control. Las dejaría.

Órdenes: `m12_higher.py prints | classes | integrate | values | control`; `m12_higher_vacuum.py walks | report | certify | nine`; `m12_flat.py climb | points | certify | orders`; datos con `m12_higher_store.py`; prueba con `m12_higher_test.py`. Los argumentos están en cada cabecera o función.

## Criterios, escritos antes de calcular

1. **Coeficientes.** 27 invariantes: 6 de grado 5 (4 sin campos de torsión, 2 con dos) y 21 de grado 6 (12, 7 y 2 con cuatro). Un valor entra en W si (a) es una forma cerrada con dos repartos que coinciden, o (b) una integral Monte Carlo con error menor del 2 %, dos semillas y dos monomios o repartos distintos del mismo invariante que coinciden en 3σ. Control: el mismo programa sobre un coeficiente ya conocido de grado 5 y otro de grado 6 (M1), y sobre cuárticos de M12. Signos: solo se dan por fijados si dos repartos dan el mismo signo; se cuenta cuántos signos se pueden absorber redefiniendo fases de campos.
2. **Ceros de grado 7 y 8.** Solo cuenta la regla exacta (permutación) o la suma de niveles. La regla del término constante da candidatos, no ceros. Una relación es exacta solo si iguala dos integrales pieza a pieza.
3. **Ceros de F = D = 0.** V < 1e-50 con precisión extendida, todos los campos encendidos salvo que se diga, rangos contados allí. Cuántos números desconocidos entran en F: se cuentan módulo la libertad de reescalar.
4. **Serie bajo control** = en el cero, para cada ecuación F relevante, |términos de grado 8| < |términos de grado 3| y la suma por grado baja de 6 a 7 y de 7 a 8. Si a grado 7 no hay solución, se busca la razón (una ecuación sin término que la compense). Grado 9: el cero sigue si la continuación llega sin apagar campos.
5. Masas y fuerzas solo si sobrevive un cero con la serie bajo control; si no, no se dan.
