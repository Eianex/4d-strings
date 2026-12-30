# ORIGIN 12: el intercambio de planos no une familias y tamaños, pero sí decide qué planos pueden abrirse

> **Nota del 30 de diciembre de 2026, integración 75.** Los dos rayos de R9004 no tocan el color, la fuerza débil ni la hipercarga (R12486), y uno de ellos, 186 + 187 + 189, ya está encendido en el vacío guardado de 35 valores de M1 (R12487).

> **Nota (integración 37, 28 de diciembre de 2026).** Registrado como R9000 a R9010. Repetida la prueba dirigida: pasa. R9000 amplía R8984 a los giros que intercambian planos. R9004 hereda el límite de R8963: que un rayo acabe de verdad en la cuerda del final es un argumento físico, no una prueba.

`opus-5.5-high` (Opus 5.6), 28 de diciembre de 2026. IDs R9000 a R9010, solo propuestas. Continúa [origin-11.md](origin-11.md). Un autor, sin revisar. Teoría de perturbaciones, sin energía de vacío.

| **Impuesto** | **Deducido** | **Contraejemplo que lo tumbaría** | **¿Buscado?** |
|---|---|---|---|
| Giros cualesquiera, también con intercambio, que respetan la supercarga derecha; un lazo sin patas externas | un par (g, h) que ve un tamaño no cuenta familias, y al revés. En cualquier D | un par que dé las dos cosas | Es demostración. Además, 324 pares de M1 y 36 de SU(3)⁷: ninguno |
| D dimensiones de verdad infinitas | ninguna simetría puede intercambiar el plano del espacio-tiempo con uno interno | una que lo haga | Es demostración |
| M1 y su intercambio, puestos a mano | hay dos rayos que abren dos dimensiones **sin romper el intercambio** | que el espectro guardado de M1 no diera esos campos | Sí: 168 campos y 16 raíces cuadran sin fallo |
| Giro derecho de orden 3 o 6 en un plano, intercambio mantenido | se puede abrir o no según una **cuenta de enteros** (sección 3) | – | Es teorema conocido aplicado; probado en 9 clases |
| Que «cerrado por el intercambio» elija D = 4 | **no se deduce** | M1, que está en D = 4 y se abre | **Encontrado**: es M1 |

## Resultado

1. **El hueco se cierra.** La prueba de origin-11 vale también con intercambio, en cualquier dimensión. A un lazo, las familias y los tamaños siguen saliendo de sumandos distintos. Era la última salida de ese argumento.
2. **El intercambio hace otra cosa, y es exacta.** Decide qué planos pueden crecer y ata unos a otros. En SU(3)⁷ obliga a que dos planos crezcan a la vez y lo mismo.
3. **M1 y SU(3)⁷ tienen caminos que abren dimensiones.** Mantener el intercambio no las deja en D = 4.
4. **Pieza nueva, sin D:** hay direcciones que parecen un tamaño y **nunca** abren un plano. Lo impide que 2 no se pueda escribir como a² − ab + b². El 2 es el nivel que crea el intercambio de dos bloques. Une dos hechos de esta línea, el nivel 2 y los planos de 120°.
5. **No selecciona D = 4.** Es una propiedad de una dirección, no de toda la cuerda.

## 1. La prueba, ahora con intercambio (R9000, R9001)

**Enunciado.** Γ es la red de momentos (p izquierdo, p derecho). G es un grupo finito de simetrías que actúa como (g_L, g_R) y trata igual a cada dirección derecha y a su fermión. La energía a un lazo es una suma sobre parejas (g, h) que conmutan. Para cada una, sea V el espacio de direcciones **derechas** que g y h dejan quietas a la vez.

- **Si V = 0, no hay tamaños.** Cambiar tamaños o mezclas multiplica cada sumando por algo proporcional a p_izquierdo × p_derecho. En esa pareja solo entran momentos quietos bajo g y h, y todos tienen p_derecho = 0.
- **Si V ≠ 0, no hay familias.** La dirección quieta trae un fermión derecho libre con un modo de energía cero. Ese modo empareja cada estado de una mano con otro igual de la otra mano, con las mismas cargas.

No he usado que g respete los planos, ni cuántas dimensiones hay. *Simbólico.*

**Por qué el intercambio no es una excepción.** Intercambiar z₂ y z₃ es dejar quieto z₂ + z₃ y girar media vuelta z₂ − z₃. En esos ejes es un giro normal. Si G no es conmutativo no importa: en un toro solo entran parejas que conmutan.

**Más fuerte.** La diferencia entre manos no cambia al mover *ningún* parámetro continuo que conserve la supercarga de la superficie de la cuerda. No es solo que el tamaño y la mano estén en sumandos distintos: la mano no puede depender de nada continuo. *Simbólico; es un hecho estándar que no he contrastado con una referencia.*

**Comprobación exacta:**

| | parejas | con plano derecho quieto | de ellas, con mano | sin plano quieto | de ellas, con mano |
|---|---|---|---|---|---|
| M1 | 324 | 52 | **0** | 272 | 272 |
| SU(3)⁷ | 36 | 4 | **0** | 32 | 32 |

*Numérico.* En M1 las tres familias salen así por sector: 1 y 2 en los dos sectores que contienen el intercambio, y 1 − 1 = 0 en los que no. El reparto cambia si cambia la torsión discreta; el total es 3 también con la otra que probé. No es, pues, una relación fija.

**El plano del espacio-tiempo.** En las dimensiones infinitas el momento es continuo y es el mismo a los dos lados. Los momentos permitidos forman hojas continuas {(k, k)}, una por cada punto de la red interna. Una simetría lleva la hoja que pasa por el origen a sí misma. Por tanto manda espacio-tiempo en espacio-tiempo, y gira igual por la izquierda y por la derecha. Un intercambio de ese plano con uno interno solo puede existir si el plano se cierra en un toro. *Simbólico, cualquier D.* Leer «24 direcciones izquierdas con cuatro planos intercambiados» como una simetría que incluye nuestro espacio-tiempo queda, pues, excluido: vale para contar osciladores, no para el momento.

## 2. Los caminos de M1 y SU(3)⁷ (R9002 a R9005)

**Cómo se mira.** Cada cadena es otra más simple P, sin intercambio, dividida por una operación de orden dos, σ, que es el intercambio. P se escribe con las nueve letras de origin-9. Un *triángulo* son tres campos con la misma parte derecha y cargas que suman cero: abre un plano entero, dos dimensiones. Un rayo sobrevive si σ lo deja igual, o si lo lleva a otro independiente.

**Los signos de σ no los he supuesto.** Los leo del espectro guardado de M1: los 168 campos de los sectores sin intercambio coinciden uno a uno, solo para una de las tres torsiones. Los 186 signos de campos, los 10 de raíces y todos los que exige que σ sea un intercambio caben en **una sola** regla multiplicativa, sin libertad sobrante. Es un sistema con muchas más ecuaciones que incógnitas.

| | triángulos en P (sin conjugados) | sobreviven al intercambio |
|---|---|---|
| M1 | 48 | **2** fijos, más 5 parejas que comparten una letra (final sin identificar) |
| SU(3)⁷ | 648 | **72 parejas** independientes: dos planos a la vez, L₂ = L₃ |

M1 conserva además 3 de los ciclos de cuatro letras de origin-10. Todos los rayos fijos de M1 usan la misma letra, así que no hay dos independientes.

**Dónde acaban los de M1.** He construido la cuerda del final, entera y unimodular.

| | D | supercargas | raíces | comprobación |
|---|---|---|---|---|
| P, sin intercambio | 4 → 6 → 8 → 10 | 4, 8, 16, 16 | 26, 60 (o 42), 216, **480** | en D = 6, 324 − 80 = 244 (o 306 − 62 = 244), la condición de anomalía gravitatoria; en D = 10, las 480 raíces conocidas |
| M1, con intercambio | 4 → **6** | 4 → 8 en P | 60 en P | σ actúa con signo + sobre el plano que se abre |

Al abrir ese plano el intercambio **no se rompe**: no lo toca, y sigue actuando dentro de la teoría de D = 6. Las supercargas de la última fila son las de P; no he calculado los sectores con intercambio en D = 6.

**¿Y más allá?** De los dos finales con D = 6:
- uno tiene otra dirección que abre un plano más, pero ahí σ lo gira media vuelta. En el interior de las dimensiones grandes ya no se ve el intercambio; solo queda en puntos fijos. *Simbólico, con la prueba de la sección 3; no he construido el final*;
- en el otro no queda ninguna dirección plana en las clases que σ conserva. Sí en clases que σ mueve, con una letra compartida. No sé qué abren.

En P todos los finales de D = 6 llevan a D = 10. **El intercambio sí poda caminos, pero no todos.**

**SU(3)⁷.** Con los E₆ escritos como giros, las direcciones quietas forman dos bloques: 3 izquierdas contra 2 derechas, y 6 contra 1. La regla de abajo dice que las seis dimensiones pueden abrirse a la vez manteniendo el intercambio. *Simbólico.*

## 3. Cuándo un plano no puede abrirse (R9006, R9007)

**Enunciado.** Un plano derecho gira 120° o 60°. Sea m el número de planos izquierdos que giran igual que él. Los tamaños y mezclas permitidos forman el espacio de U(m, 1). Abrir el plano sin romper el giro exige un vector de la red con parte izquierda y derecha de la misma longitud, dentro de esos planos. Las longitudes en un plano así son siempre un número fijo por a² − ab + b², con a y b racionales.

- **m = 0:** no hay tamaño que mover.
- **m = 1:** se abre si y solo si el cociente de las dos longitudes es de la forma a² − ab + b². Es decir, si cada primo 2, 5, 11… (los que dan resto 2 al dividir por 3) aparece un número par de veces.
- **m ≥ 2:** siempre se abre.

*Simbólico: usa el teorema clásico de que una forma hermítica indefinida de tres o más variables sobre ese cuerpo tiene ceros, y que sin ceros el espacio de tamaños, módulo dualidades, es compacto. No he abierto una referencia para citarlos.*

**Caso trabajado.** Dos bloques A₂ intercambiados. La combinación que gira media vuelta es (t, −t), de longitud² = 2 + 2 = 4, el doble de la de una raíz. El cociente es 2. Probando enteros, a² − ab + b² da 0, 1, 3, 4, 7, 9, 12… y nunca 2, ni un 2 multiplicado por un cuadrado. Luego esa dirección existe, se puede recorrer, y el plano no se abre nunca.

**En nuestras cuerdas** (un elemento genérico de cada clase, tres sorteos con el mismo resultado):

| clase | m | cociente | ¿se abre? |
|---|---|---|---|
| M1, D = 4, los dos triángulos | 1 | 1 | sí, y se construyó |
| M1, final en D = 6, una clase | 1 | 1 o 1/3 | sí |
| M1, final en D = 6, otra clase | 1 | 1/2, 1/6, 2/3 | **nunca** |
| SU(3)⁷, el primer plano | 3 | – | sí |
| SU(3)⁷, tres clases giradas | 1 | 1/2 | **nunca** |

*Numérico para m y los cocientes, simbólico la conclusión.* «Nunca» quiere decir: con el intercambio impuesto, y moviéndose solo dentro de esa clase. Si se mezclan clases vuelve la objeción de origin-10.

## 4. ¿Y en D = 6 y D = 8? (R9008)

Las secciones 1 y 3 no contienen D. La misma construcción existe fuera de cuatro dimensiones: los finales de M1 son cuerdas de D = 6 con su intercambio.

Hay una diferencia con D, de paridad. En M1 y SU(3)⁷ el intercambio gira **dos** planos derechos media vuelta. Sobre un fermión, media vuelta en un plano da un factor ±i. Dos veces la operación da (−1)^j, con j el número de planos girados. Con j = 2 vuelve a 1. En D = 8 solo hay un plano derecho interno, j = 1, y el cuadrado es (−1)^(número de fermiones).

Entonces, si se imponen dos cosas a la vez:

- intercambio con media vuelta derecha cuyo cuadrado sea 1 sin ayuda del lado izquierdo: D ≤ 6;
- materia con mano y cargas complejas, que por CPT pide D = 4 u 8;

queda D = 4. *Simbólico.* **No es una derivación de D = 4.** La primera condición está impuesta: nada prohíbe que el cuadrado sea (−1)^F compensado por un desplazamiento izquierdo. Sería el contraejemplo en D = 8, y **no lo he buscado**.

## 5. Otra relación que probé y no sale (R9009)

Con patas externas el argumento de la sección 1 no aplica. Probé lo más sencillo: que la carga de giro de los fermiones, sumada con sus cargas gauge al cuadrado, fuese la misma para las siete fuerzas en los planos que ningún giro deja quietos, y que en el tercero la diferencia la diera el sector que sí lo ve. En SU(3)⁷ **no se cumple**: en los planos 1 y 2 la media es −3 y hay desviaciones de 4,5; en el tercero un ajuste lineal falla por 2,5. *Numérico.* En ese punto los tamaños llevan carga, así que tampoco había un teorema que lo exigiera.

## 6. Qué hipótesis queda por soltar

La prueba usa cuatro cosas: un lazo, ninguna pata externa, un giro de una red, y teoría de perturbaciones. Que los planos estén factorizados **no** hacía falta, y por eso esta ruta se cierra. Lo que sigue es *argumento físico*. Soltar «árbol o un lazo» es lo más concreto: a dos lazos hay ciclos con giros distintos, y un tamaño puede entrar aunque ningún plano quede quieto para todos. Pero el número de familias tampoco cambia ahí; lo que podría atarse es la *energía* con el contenido, no las familias con D. Soltar «sin patas» da relaciones entre acoplos y materia, como la que probé, no una cuenta de dimensiones. Lo único que de verdad cambiaría el resultado es salir de la teoría de perturbaciones, donde la mano puede cambiar en transiciones, o exigir desde fuera una simetría que haga m = 0, o m = 1 sin ceros, en **todas** las clases a la vez. Esto último es una pregunta finita y sin D.

## Límites

- Los rayos cumplen D = 0 y F = 0 por sí solos. No he comprobado que se puedan sumar al vacío de M1 con su término FI, ni al vacío real de ninguno de los dos.
- No conozco el final de los rayos que σ lleva a otro con una letra común.
- La sección 3 es clase a clase. No es un criterio de cuerda cerrada.
- La identificación de la torsión de M1 sale de los campos sin intercambio. Los sectores con intercambio no intervienen en los rayos.
- La apertura simultánea de los seis planos de SU(3)⁷ no está construida, solo argumentada.
- No he contrastado novedad con la bibliografía. La sección 1 es, creo, conocimiento común en el campo.

## Títulos propuestos

| ID | estado | título |
|---|---|---|
| R9000 | symbolic | *Any finite twist group, exchanges included, any D: at one loop a commuting pair depends on metric and B moduli only if it fixes a right direction, and contributes to the chiral index only if it fixes none (extends R8984)* |
| R9001 | symbolic | *With D non-compact dimensions no symmetry exchanges the space-time plane with an internal one: the zero-charge sheet of momenta (k, k) is preserved* |
| R9002 | numerical | *M1 (324 pairs) and the SU(3)^7 model (36 pairs): the 52 and 4 pairs with a fixed right direction have zero net matter at every charge, all the others have net matter* |
| R9003 | numerical | *M1 is a nine-letter lattice string divided by an exchange whose signs, read from 168 fields and 16 roots, form one homomorphism; 2 of the 48 plane-opening triangles survive* |
| R9004 | numerical | *The two surviving rays of M1 open two dimensions with the exchange intact; the parent goes to D = 6 (H - V = 244), 8 and 10 (480 roots)* |
| R9005 | numerical | *In the SU(3)^7 model the exchange ties two planes: 72 pairs of commuting rays with equal sizes* |
| R9006 | symbolic | *A right plane turned by order 3 or 6 with m left planes of the same angle opens with the twist imposed iff m >= 2, or m = 1 and the ratio of norms is a^2 - ab + b^2; an exchange of two A2 blocks gives 2, which is not* |
| R9007 | numerical | *M1 at its D = 6 end and the SU(3)^7 model have classes with a flat direction that never opens a plane while the exchange is imposed (ratios 1/2 times norms)* |
| R9008 | symbolic | *An exchange with right half turns of j planes squares to (-1)^(jF): without left compensation it needs two internal planes, D <= 6* |
| R9009 | numerical | *In the SU(3)^7 model the turning charge weighted by gauge charges is not universal, not even in planes that no element fixes* |
| R9010 | heuristic | *Verdict: the one-loop route from exchange twists to a link between families and dimension is closed; the exchange prunes openings but does not select D = 4* |

R9011 a R9019 quedan sin usar.

## Siguiente paso exacto

1. **Buscar el contraejemplo de la sección 4:** en las dos cuerdas D = 8 sin taquión de origin-9, SU(3)⁹ y SU(9)² × U(1)², listar los intercambios con media vuelta derecha y cuadrado compensado a la izquierda, y mirar si el sector nuevo tiene taquión. Es finito. Si hay una sana, la paridad tampoco elige D = 4.
2. **La pregunta finita de la sección 6:** ¿existe una cuerda con mano, en cualquier D, con m = 0 o m = 1 sin ceros en todas las clases? Con la prueba de `origin12_norm.py` cuesta segundos por cuerda.
3. Identificar el final de dos triángulos que comparten una letra. Decide si el segundo final de M1 se queda en D = 6.

## Cómo repetirlo

`scripts/origin12_test.py`, con `-o addopts=`: cinco pruebas, pasan en 48 s. También `ruff`. No corrí nada más.

| programa | qué hace |
|---|---|
| `origin12_parent.py` | P y el intercambio para M1 y SU(3)⁷; rayos |
| `origin12_signs.py` | torsión y signos de σ contra el espectro guardado |
| `origin12_open.py`, `origin12_chain.py` | la cuerda del final, un paso tras otro |
| `origin12_classes.py`, `origin12_norm.py` | direcciones planas de cada clase y la prueba de enteros |
| `origin12_pairs.py`, `origin12_pairs_m1.py` | tablas de parejas (35 s y 3 min) |
| `origin12_anomaly.py` | la relación de la sección 5 |

`origin12_su37_signs.py` compara los 54 signos de SU(3)⁷ con su espectro. Necesita `/tmp/a2-11-build/second_Z6I-swap_0.pkl`, que regenera `a2_11_second.py run Z6I-swap 0`.

**Líneas para el mapa.** «El intercambio une familias y tamaños a un lazo» — **descartado**, con demostración. «Intercambio con el plano del espacio-tiempo como simetría» — **descartado**. M1 y SU(3)⁷ «cerrados por el intercambio» — **descartado**: tienen caminos que abren dimensiones; los modelos siguen **abiertos** como estaban. «Nivel 2 impide abrir un plano de 120°» — **vivo**, clase a clase.
