# t3-screen: ¿el choque de S1 es una consecuencia de T3?

Sitio 4 de la prioridad, interacciones decisivas. 27 de diciembre de 2026. IDs reservados: R8360 a R8379.

## Resultado

1. **Fallo primero: ningún conjunto guardado de T3 pasa todas las exigencias.** Hay 16 605 conjuntos distintos. Quedan 129 al exigir por cargas top y bottom cúbicos sin Q d L ni u d d. De esos, 84 caen por una razón exacta. En los 45 que quedan, el top sale de un doblete Q y el bottom de otro.
2. **El choque de S1 no es una consecuencia general de T3, pero sí de la forma del bottom de S1.** Hay una regla exacta: si el quark d ligero lleva algo de d226 o d267, el bottom cúbico viene siempre con un Q d L del mismo tamaño, salvo que una de las dos combinaciones de L sea pesada. Si el quark d es d379, ese acompañante no existe.
3. **He resuelto dos familias de puntos que evitan la regla, GB y GE, y las dos vuelven a fallar por el protón.** Sus parejas d de más solo pueden pesar por K. Con una masa de K de 10¹⁵ GeV o más el protón mejora, pero el bottom baja a 0,03 o a 0,002. Con una masa menor el bottom vuelve, pero el intercambio de esa pareja excede la cota.
4. **GB1 y GE1 no son vacíos certificados.** Cumplen F = D = 0 con todos los términos hasta grado 7, pero solo fijan 23 de 33 y 13 de 28 condiciones.
5. **Las fuerzas fallan en los mismos puntos:** por 2,1 (GB1) y 2,8 (GE1) en el mejor caso con compañeros a 3 TeV, y por 6 o más con los compañeros que pide el protón. La medida del fallo es la mitad de la diferencia entre las 1/α en la escala de cuerdas.

## 1. La regla exacta

Palabras. *Cúbico*: término de W con tres campos, que en T3 vale g o cero. *Acompañante*: el Q d L que aparece junto al bottom. *Compañeros*: las superparejas. *K*: el potencial de Kähler, de donde salen masas que W prohíbe.

La materia de T3 se ordena en multipletes de Pati-Salam: tres F = (Q, l), cinco Fc = (u, d, e, neutrino), dos espejos, cinco bidobletes h = (H, L) y siete sextetes (d, D). Leyendo los 992 términos cúbicos, los únicos con dos fermiones F, Fc y un doblete son

W = g ( Σ F_a Fc_i h_ai + F_3 Fc_3 h_33 ), con a, i = 1, 2.

De aquí salen los cinco Q u H, los cinco Q d L y los cinco L L e, y ninguno más. **La L de un Q d L cúbico es siempre un doblete de tipo Higgs**, nunca la l de F.

Sea un quark d ligero con componentes x1 en d226, x2 en d267 y x3 en d379. Su matriz de acoplos con (Q, L) tiene tres valores singulares: **r, r y |x3|, con r² = |x1|² + |x2|²**, en unidades de g.

* **r distinto de cero.** Hay dos dobletes L independientes con el mismo acoplo r. El Higgs usa uno. El otro es un leptón y da Q d L de tamaño r. Rotar L con Hd no lo quita, porque son dos valores singulares iguales.
* **r = 0.** Solo acopla L283. Si es el Higgs, hay bottom y no hay acompañante.
* **Excepción.** Los cuatro campos neutros N_ai (44, 88, 91 y 15) dan masa N_ai h_33 h_ai. Eso hace pesada una de las dos combinaciones y deja el acompañante en **r · v3 / √(v3² + |N|²)**, con v3 el vev del neutrino 396. La fórmula coincide con el cálculo numérico de los signos exactos en tres casos.

En S1 el bottom de W sería del primer tipo. Por eso su coeficiente era el mismo que el de Q d L.

**Regla por cargas, a todos los órdenes.** Si la masa del Higgs viene de K, Q d L y Q d Hd están permitidos a la vez cuando L y Hd tienen la misma clase de cargas módulo los vevs. Para separarlos hace falta una simetría que distinga L de Hd.

**La paridad de materia ordinaria tampoco basta a orden cúbico.** Con los Fc pares y los sextetes impares, cualquier vev de neutrino da masa a dos o más quarks d pares con D impares, y los espejos solo devuelven uno. Uno de los tres d ligeros es entonces un sextete, y u d d vuelve a estar permitido. Se evitaría con una masa de W de más grado entre D11 y un d de sextete. No la he buscado.

## 2. La criba

Son conjuntos de vevs guardados por las tareas anteriores, sin sorteos nuevos. Elegir otro Higgs ligero dentro del mismo conjunto no es otro universo: cada conjunto cuenta una vez.

| Exigencia, una tras otra | Quedan |
|---|---:|
| Conjuntos guardados de T3 | 16 605 |
| Todas las parejas de más pueden pesar (W o K) | 5 413 |
| Una pareja de Higgs cuya masa solo sale de K | 3 704 |
| Top cúbico | 3 543 |
| Bottom cúbico con esa misma pareja | 1 385 |
| Sin Q d L cúbico entre los ligeros | 179 |
| Sin u d d cúbico entre los ligeros | 129 |
| Sin L L e cúbico, si también se exige | 99 |

Los 129, con los acoplos y las ecuaciones F exactas:

| Qué pasa | Conjuntos |
|---|---:|
| F = 0 obliga a apagar el neutrino que rompe B−L | 18 |
| El bottom es exactamente cero: la carga lo permite, pero el d ligero no lleva d226 ni d267 | 48 |
| El bottom es cero salvo una relación puesta a mano entre cuatro vevs (A·M = v3·vb2) | 18 |
| Queda bottom Q155 d379 L283, y el top es de Q65 o Q153 | 45 |

* **Los 45 piden además apagar A, B y N**, y ninguna simetría protege N = 0. Con N encendido el bottom cúbico desaparece.
* **El top y el bottom salen de dobletes distintos.** A orden cúbico el elemento V_tb de la mezcla es cero, y el medido es cercano a uno. Lo trato como fallo experimental.
* **La tercera familia completa** (top, bottom y tau iguales, los tres de F_3 Fc_3 h_33) es posible por cargas en 94 conjuntos. Solo 4 quedan sin Q d L, u d d ni L L e cúbicos, y en los cuatro F = 0 apaga el neutrino.

Los vacíos guardados:

| | Primera exigencia que falla |
|---|---|
| T1, T2 | Hipercarga: k_Y vale 8/3 y 11/3, no 5/3. T2 tampoco tiene Q d Hd cúbico |
| S1 | Q d L (y también u d d) |
| S2, S3, S4 | Bottom cúbico |

## 3. Los puntos que esquivan la regla

* **GB1:** bottom de d379. En W están prohibidos u d d, Q d L y L L e **a todos los órdenes**; solo aparecen a través de K. 64 vevs encendidos, D = 0 con los 54 generadores ocultos rotos.
* **GE1:** bottom del doblete con N encendido, la excepción de la regla. 55 vevs encendidos, 50 generadores rotos: **quedan cuatro sin romper**. En W están prohibidos u d d y u u d e a todos los órdenes en 8 conjuntos guardados de este tipo; el de GE1 es uno de ellos.

Una sola masa de K elegida para todas las parejas. Los demás números salen del punto. Son medianas de 20 sorteos de fases de los términos que no son cúbicos.

| Punto y masa de K (GeV) | Bottom / g | V_tb | Compañeros por encima de (GeV) | Intercambio de la d de más / cota | Fallo de las fuerzas, compañeros a 3 TeV / a 5·10¹⁴ GeV |
|---|---:|---:|---:|---:|---:|
| GB1, 10¹³ | 0,69 | 0,07 | 1,1·10¹⁴ | 520 | 4,9 / 7,6 |
| GB1, 10¹⁴ | 0,53 | 0,06 | 8·10¹⁴ | 100 | 4,7 / 7,6 |
| GB1, 10¹⁵ | 0,03 | 0,44 | 6·10¹⁴ | 4 | 3,8 / 7,2 |
| GB1, 10¹⁶ | 0,008 | 0,15 | 2·10¹⁴ | 0,16 | 2,7 / 6,0 |
| GE1, 10¹³ | 0,010 | 0,7 | 1,5·10¹³ | 7 400 | 3,0 / 6,6 |
| GE1, 10¹⁵ | 0,002 | 0,8 | 1,0·10¹³ | 0,8 | 3,5 / 6,7 |

* **Por qué se cierra la ventana.** Las familias son lo que queda sin masa. Al subir K, las parejas d de más dejan de ser las que W señala y el d que daba el bottom entra en una de ellas. Es lo mismo que pasaba en S1. Tres ejemplos no son una demostración.
* **Cotas del protón usadas:** p → ν K⁺ > 5,9·10³³ años (arXiv:1408.1195) y la fórmula de tasa de arXiv:2111.01608, sin evolución de los operadores. Los tamaños suman todos los sabores, así que son cotas por arriba. El 100 de GB1 puede bajar si la mezcla de sabores es pequeña.
* **Clase GA** (vevs 75 y 129): resuelta también a grado 7. En GA2 la pareja de Higgs más ligera no es la del bottom, y Q d L vuelve con tamaño 1.

**Ajustado:** la masa de K, la escala de los compañeros, el tamaño de los vevs y N = 0 en GB1. **Supuesto:** módulo uno para los coeficientes que no son cúbicos. **Reproducido:** tres familias y un top de tamaño g. **Predicho:** nada nuevo que coincida con un dato.

## 4. Corrección a un cálculo anterior

`t3_proton_family.py` usaba las mismas fases para los colores 2 y 3 de d, pero las dos listas de estados van en **distinto orden**. Eso inventaba un u d d de más. En S1, con K a 10⁸ GeV, u d d baja de 1,5·10⁻³ a 8·10⁻⁶. Con K a 10¹³ GeV o más los números coinciden con los publicados (9,2·10¹¹ frente a 9,6·10¹¹ GeV a 10¹⁴), así que la conclusión sobre S1 no cambia. `t3_screen_point.py` lo corrige y comprueba la antisimetría.

## 5. Qué cambio mínimo separaría el bottom de Q d L

1. **Un vev más, N_ai, con v3 pequeño.** Es la excepción de la regla: el acompañante baja como v3/|N|. Hay 37 conjuntos guardados con todos los campos necesarios. En 8 de ellos W prohíbe además u d d a todos los órdenes, y sin u d d el Q d L solo no rompe el protón a dimensión cuatro. Falta que F = 0 fije v3 mucho menor que N y que la pareja d de más pese por W con pocos vevs.
2. **La tercera familia completa**, con el neutrino 75 o 193 y el espejo 129. Da top, bottom y tau iguales en un solo doblete Q. He comprobado que W no cae en la red mínima de esos vevs, así que no hay prohibición de partida. Los 3 conjuntos guardados con el 75 y todas las parejas emparejables mueren porque F = 0 apaga el 422, y con él se pierden masas de K en los 12 puntos cúbicos probados en uno de ellos.
3. **Un bottom cuártico no arregla la regla por sí solo.** Si L y Hd tienen la misma clase, el Q d L cuártico está igual de permitido.

## Estado de cada afirmación

| Afirmación | Estado |
|---|---|
| Forma de Pati-Salam de todos los Q u H, Q d L y L L e cúbicos | `symbolic`, lista completa de 992 términos |
| Valores singulares r, r, \|x3\| y la excepción con N | `symbolic`, comprobado con los signos exactos |
| Rangos de la paridad de materia a orden cúbico | `symbolic`, comprobado neutrino a neutrino |
| Cuentas de la criba | `numerical`, números enteros; solo sobre los conjuntos guardados |
| GB1 y GE1 resuelven F = D = 0 hasta grado 7 | `numerical`, doble precisión, residuo < 10⁻¹³; coeficientes de grado 4 a 7 supuestos; no son vacíos |
| Acoplos, cotas y fuerzas de la tabla | `numerical` con módulo uno supuesto; cotas de orden de magnitud |
| La ventana de K se cierra siempre | `conjecture`, tres ejemplos |

## Límites

* La lista guardada no es todo T3: son los conjuntos que otras tareas buscaron, casi todos con simetrías de orden 2 y 3. Las listas largas estaban en `/tmp`, no en el repositorio.
* «Todo cúbico vale g» se ha calculado en el punto de T3. Una rama aún sin revisar (origin-5) encuentra una dirección en la que un plano interno crece. Las normalizaciones y los umbrales pueden cambiar a lo largo de ella. No supongo fijados los módulos geométricos.
* Una misma masa de K para todas las parejas, sin derivarla. Fuerzas a dos lazos sin umbrales de cuerda.
* Los cuatro generadores ocultos que GE1 deja sin romper no están estudiados.
* No he abierto una referencia para el valor medido de V_tb.

## Títulos propuestos para el registro (en inglés)

* R8360: In T3 every cubic Q d L is the partner of an up Yukawa; a light d with doublet part r couples to two independent doublets with the same strength r (`symbolic`)
* R8361: A cubic bottom of T3 from d226 or d267 brings a cubic Q d L of equal size, reduced only to v3 / sqrt(v3^2 + |N|^2) by the bidoublet masses (`symbolic`)
* R8362: The cubic bottom Q155 d379 L283 has no Q d L companion, but in all 45 stored sets that allow it the cubic top sits in another Q (`symbolic` and `numerical`)
* R8363: Of 16605 stored sets of T3 none has a cubic top and bottom in one Q, no cubic Q d L or u d d, and F = 0 without an extra relation (`numerical`)
* R8364: With ordinary matter parity and cubic masses only, at least one light d of T3 is a sextet state (`symbolic`)
* R8365: Points GB1 and GE1 avoid the rule and solve F = D = 0 to degree 7, not certified; the K mass that satisfies the proton bound removes the bottom (`numerical`)
* R8366: Correction: the u d d of S1 at K masses below 1e13 GeV was overestimated by a colour ordering error (`numerical`)

## Siguiente paso exacto

Tomar los 8 conjuntos con N, 255 y 279 en los que W prohíbe u d d. Escribir la masa de la pareja d de más (clase de 226, 357 y 369) y pedir, con las reglas exactas de `Couplings.deg`, un término de W con tres vevs o menos. Si no existe en ninguno, esta salida queda cerrada en la lista. Si existe, resolver ese conjunto a grado 9 y contar el rango.

## Archivos

Scripts: `t3_screen.py` (criba), `t3_screen_rule.py` (regla), `t3_screen_point.py` (acoplos en un punto), `t3_screen_test.py` (prueba). Datos: `data/t3_screen_table.json`, `t3_screen_rule.json`, `t3_screen_candidates.json`, `t3_screen_points.json`, `t3_screen_couplings.json`, `t3_screen_forces_GB1.json`, `t3_screen_forces_GE1.json`, `t3_screen_forces_heavy.json`.

## Línea del mapa

T3, bottom frente a Q d L: **regla exacta encontrada**. El choque es forzoso para el bottom de d226 o d267 y no para el de d379; ninguno de los 16 605 conjuntos guardados pasa todo, y los dos puntos que esquivan la regla fallan por el protón y las fuerzas.
