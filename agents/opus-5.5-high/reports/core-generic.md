**Decisión en 4D que cambia: cómo se busca un equilibrio de verdad. Encender unos 35 campos y quitar o poner uno no sirve. Los equilibrios que aguantan solos encienden todos los campos neutros permitidos, y no dejan ningún número libre para aligerar el Higgs.**

**Lo primero que falla:** el tamaño. Esos equilibrios existen, pero los valores salen grandes (unos 0,3). El orden siguiente es mayor que el anterior y mueve alguno entre 4 y 57 veces. *La regla se cumple en la forma, no en los números.*

# core-generic: puntos que aguantan todos los órdenes

> **Nota del 31 de diciembre de 2026, integración 93.** El ajuste a mano no es la única salida para el Higgs en M1: en otros conjuntos guardados sale ligero por necesitar muchos valores, pero solo con equilibrio hasta cuatro campos y con otra masa mal (R14909).

> **Nota del 31 de diciembre de 2026, integración 91.** Cerrado para todo orden y clase de simetría en M1, M61 y M62 (R14800, R14801): no contar los órdenes 4, 8 y 9.

> **Nota del 30 de diciembre de 2026, integración 84.** Registrado como R13500 a R13511; un autor. Al integrar solo se repitió el ejemplo pequeño; las búsquedas largas se leyeron de la salida guardada.

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. IDs R13500 a R13511, solo propuestas. Un autor, sin revisar, nivel árbol. M1 = 551D40AD725A, M62 = 8F71D8187AE6, M61 = 7FC8358B7819. Programa: [core_generic.py](../scripts/core_generic.py). Datos: [core_generic.json](../data/core_generic.json), [core_generic.txt](../data/core_generic.txt).

## 1. Una página para el propietario

**Paso 1. La regla.** Un equilibrio es un juego de ecuaciones. Siempre faltan términos pequeños por añadir.

        x · y = 0,1      con 0,001 más, x pasa de 0,31623 a 0,31618   aguanta
        x² = 0           con 0,001 más, x salta de 0 a 0,03           no es pequeño
        0 = B            no hay x que lo arregle                      cae

Aguanta el primero: hay tantas ecuaciones como direcciones, y cada una fija la suya. En una cuerda eso significa una cosa concreta: **ningún campo neutro permitido se queda sin masa.** Uno sin masa es una bola en una mesa plana: el primer empujón se la lleva.

**Paso 2. Por qué han caído los nuestros.** Con los números exactos de tres y cuatro campos:

| Punto | Campos encendidos | Direcciones | Ecuaciones | Sin fijar | Neutros sin masa |
|---|---:|---:|---:|---:|---:|
| M1 (37 valores, y también P1 y P2) | 37 | 21 | 10 | **11** | **16** |
| M62 | 33 | 19 | 8 | **11** | **26** |
| M61 | 40 | 24 | 5 | **19** | sin contar |

*Con 11 direcciones sueltas, cada orden nuevo trae una ecuación que nadie esperaba.*

**Paso 3. ¿Hay otro conjunto guardado mejor?** He pasado por la regla los 1636 casos de M1 y los 6791 conjuntos que salen de apagar hasta cinco campos. Con nuestras 12 fuerzas, todas las masas y la regla cumplida hasta siete campos: **0 de 1636 y 0 de 6791.**

**Paso 4. Encenderlo todo.** Si se encienden todos los neutros que respetan la paridad que protege al protón, sí se cumple: 5 conjuntos de 15 en M1 y 22 de 83 en M62. He resuelto varios. Todo neutro pesa y quedan las 12 fuerzas.

**Paso 5. Lo que se pierde.** Son puntos sueltos, sin ningún mando que girar. Hasta ahora aligerábamos el Higgs a mano usando justo las direcciones sin fijar. *Regla y Higgs a mano se excluyen.* ¿Y una simetría que lo aligere sola? He mirado todas las de orden 2 y 3, unos 29 millones de repartos de cargas: **ninguna deja ligero el Higgs y da a la vez las nueve masas.**

| Se pide | Conjuntos a medias, como los de ahora | Todo encendido |
|---|---|---|
| Aguantar todos los órdenes | no | sí en la forma, no en los números |
| 12 fuerzas y todas las masas permitidas | sí | sí |
| Higgs ligero | sí, a mano | **solo por casualidad** |
| Constante W casi nula (gravitino ligero) | posible | **no: W de 0,04 a 12** |

**Medidas reproducidas sin elegir: ninguna. Qué añade a la ley 26 → 10 → 4:** nada.

## 2. La regla exacta (R13500)

Sea S el conjunto de campos encendidos. K es la simetría que dejan en pie. V₀ son todos los neutros que K no toca, encendidos o no. Todos ellos pueden recibir un empujón. t es la carga de W bajo K.

**Caso A. W no lleva carga (t = 0).** Es el de M1 con 60.0 encendido, y el de M62.
1. W es una función de los campos de V₀, módulo el grupo oculto complejificado, que quita r₀ direcciones.
2. Hay |V₀| − r₀ ecuaciones para |V₀| − r₀ incógnitas.
3. *Hipótesis:* la matriz de segundas derivadas de W tiene rango |V₀| − r₀ en el punto. Dicho de otro modo, todo neutro de V₀ pesa, salvo los que absorben las fuerzas rotas.
4. *Conclusión:* al añadir un término lo bastante pequeño, la solución se mueve poco y sigue. El punto es aislado: 0 direcciones libres.

**Caso B. W lleva carga (t ≠ 0).** En M1, solo clase 0 encendida.
1. W = 0 en S a todo orden. Las únicas ecuaciones son las de los campos de carga t (en M1, la clase 1).
2. *Hipótesis:* la matriz de masas entre esos campos y V₀ tiene rango máximo, quitando otra vez los absorbidos.
3. *Conclusión:* aguanta, y puede haber direcciones libres para siempre, porque ningún orden trae ecuaciones de otra clase.

**D = 0.** No añade ecuaciones: cada órbita estable del grupo complejificado tiene un solo punto con D = 0. Si todas las fuerzas ocultas están rotas, los puntos vecinos también son estables. La condición «D = 0 posible» se comprueba aparte.

**Cuándo es «pequeño».** Con m la masa neutra más ligera y δF el empujón del orden siguiente, hace falta δF ÷ m mucho menor que los valores. Cada campo de más multiplica por g·Λ·v = 2,5 · v. Con v = 0,3 eso es 0,75, y además hay muchos más productos.

**Lo que la regla no dice.** Es suficiente, no necesaria. Un punto degenerado puede ser exacto si los números de la cuerda guardan relaciones. M1 llega a nueve campos por relaciones así; con diez fallan (R13307).

**Supergravedad.** Lo anterior es F = ∂W. Con W distinto de cero la condición es ∂W + W·∂K = 0. No la he resuelto.

## 3. Los puntos guardados (R13501, R13502)

- *Direcciones:* campos encendidos menos las que son solo transformaciones de gauge. *Ecuaciones:* rango exacto.
- 11 direcciones complejas son 22 reales: lo que ya daban core-fair1 (corregido) y core-m62.
- **M1.** De 62 neutros pares, 20 los absorben las fuerzas, 26 pesan y 16 no. Con coeficientes genéricos de cinco a siete campos quedan 14 sin masa. En ocho campos hay 25 ecuaciones (R12907) para 21 direcciones: más que incógnitas, y solo una relación entre los números lo salva.
- **M62.** De 74 pares, 16 absorbidos, 32 pesan y 26 no. Las ecuaciones independientes son 10, 12, 14 y 22 con cuatro, cinco, seis y siete campos, contadas con coeficientes genéricos. *A siete ya superan las 19 direcciones.* Core-pairtest encuentra ahí mismo la caída, con integrales (R13442). Son dos caminos distintos.
- **M61.** A cinco campos llegan 17 ecuaciones nuevas y quedan 19 direcciones. Por cuenta cabían: cae por el signo de dos números (R13362). La cuenta no lo habría visto.
- **M56 (registro, no rehecho).** Tres de sus doce conjuntos están en el caso B o tienen W = 0 (R11990). El 10 tiene F resuelta a todo orden, sin top (R11965). El 5 deja una ecuación abierta y la primera familia sin masa (R11968). *Mismo choque que en M1.*

## 4. Los conjuntos guardados de M1 (R13503, R13504)

**Cuenta a mano, sin coeficientes.** Hacen falta al menos tantas ecuaciones como direcciones. Y ninguna ecuación puede tener un solo término.

| Hasta | Conjuntos | Ecuaciones suficientes | … y 12 fuerzas | … y D = 0 y toda masa | … y ninguna ecuación de un término |
|---|---:|---:|---:|---:|---:|
| 4 campos | 6791 | 1 | 0 | 0 | **0** |
| 5 campos | 6791 | 1 | 0 | 0 | **0** |
| 6 campos | 6791 | 97 | 58 | 54 | **0** |
| 7 campos | 6791 | 221 | 166 | 145 | **0** |

**Los 1636 casos enteros** no son tan claros por cuenta. La pasan, con todas las condiciones, 0, 0, 5 y 52 casos hasta cuatro, cinco, seis y siete campos. *Los descarta el rango de abajo:* en un lugar cualquiera ninguno de los 5 ni de los 52 tiene solución, y a los 52 les quedan 3 o más neutros sin masa.

**Con coeficientes genéricos**, en un lugar cualquiera de cada conjunto y hasta siete campos: 208 de los 1636 tienen solución y a todos les quedan al menos 5 neutros sin masa. De los 6791 la tienen 2290, también con 5 o más.

**Por qué no puede ser de otro modo.** Si W no lleva carga, todo campo apagado de V₀ recibe un empujón a algún orden. En 1597 de los 1636 casos, las cargas continuas dejan además que W vea todas las direcciones encendidas; en los otros 39 hay de 3 a 5 que no ve nunca. *Un conjunto a medias solo puede ser el principio de uno completo.*

**La lista** es la de core-fair1 rehecha: 6791 en vez de 6784, porque aquí entran todos los productos permitidos y no solo los de la tabla exacta.

## 5. Todo encendido (R13505, R13506)

| | M1 | M62 |
|---|---:|---:|
| Conjuntos completos (uno por paridad) | 15 | 83 |
| Con todas las fuerzas ocultas rotas | 9 | 75 |
| No degenerados con siete u ocho campos | 7 | 30 |
| **Las dos cosas** | **5** | **22** |

- Los 15 de M1 son los de los 1636 casos. A los cinco buenos pertenecen 1162. El conjunto de los puntos guardados (62 pares, 42 que han de pesar) **no** está entre ellos hasta ocho campos: le quedan 3 sin masa.
- Los demás no se excluyen: solo he mirado siete campos en los grandes y ocho en los de 63 o menos.
- Ninguno cumple la regla con cuatro o cinco campos, que es donde los números son exactos. A cinco quedan de 14 a 40 neutros sin masa en los buenos de M1. **Por eso no hay un «mejor punto» exacto de M1 ni de M62.**
- «Toda masa» es por clases de carga: cada pareja de más y las nueve ligeras tienen algún producto permitido. No he calculado sus tamaños aquí.

**Puntos resueltos.** Exactos los coeficientes de tres y cuatro campos (y los de cinco en el conjunto de 62 de M1); sorteados los demás, con el tamaño habitual. *Un sorteo por tabla; sirven para ver tamaños, no son vacíos de la cuerda.*

| Conjunto (pares / han de pesar) | Productos exactos | Órdenes | Soluciones | Mejor: movimiento pedido | Neutra más ligera | W | Campo que más cambia |
|---|---|---|---:|---:|---:|---:|---:|
| M1, 62 / 46 | 3, 4 y 5 campos | 8 → 9 | 6 | **13** | 0,19 | 0,087 | × 5,5 |
| M1, 75 / 59 | 3 y 4 | 7 → 8 | 1 | 1700 | 0,17 | 0,75 | se pierde |
| M62, 74 / 58 (el de sus puntos) | 3 y 4 | 7 → 8 | 3 | **22** | 0,056 | 0,20 | × 18 |
| M62, 62 / 46 | 3 y 4 | 8 → 9 | 8 | 50 | 0,12 | 0,063 | × 15 |

*Movimiento pedido: cambio relativo del campo que más se mueve, a primera aproximación. Tendría que ser mucho menor que 1. Masas y W en unidades de cuerda. F se cumple a 10⁻¹¹ o mejor, y D a 10⁻¹⁴. Valor mediano, de 0,29 a 0,70.*

La otra solución buena de M62 pide también 22, con W = 0,075 y un cambio máximo de × 7.

- *Método:* se eligen coeficientes para los que un punto es solución exacta y se llevan poco a poco a los de la cuerda. Luego se busca D = 0 dentro de la órbita. En las tandas finales llegaron 18 de 19, en unos segundos cada uno. Los mínimos cuadrados de antes se atascaban en 10⁻⁴.
- **¿Se aplica el teorema?** No. El movimiento que pide el orden siguiente, a primera aproximación, es de 13 veces el valor o más. El tamaño por orden no baja.
- Aun así, encendiendo poco a poco ese orden, 17 de las 18 soluciones se siguen hasta el final. *No desaparecen, se van a otro sitio.*
- **¿Se puede bajar el tamaño?** Por D = 0 solo, el valor mayor podría ser 0,07 a 0,09 en los cinco de M1 y 0,13 a 0,16 en los 22 de M62. Ahí 2,5 · v sería de 0,2 a 0,4. No he encontrado soluciones ahí, y sin mandos no se puede ir hacia ellas.

## 6. Qué condición pelea (R13507 a R13510)

**El Higgs.** Caso por caso:
1. *Regla con W sin carga.* Punto aislado. La masa del Higgs es un número fijo. Lo normal es que valga lo que las otras parejas, 10¹⁵ a 10¹⁷ GeV, y hace falta menos de unos 10⁸. *Probabilidad por punto de 10⁻¹⁴ o menos si se reparte al azar; es una estimación.*
2. *Regla con W cargada.* El Higgs sale ligero solo y hay direcciones libres. Pero la misma simetría prohíbe masas: con la clase 1 apagada, las familias ligeras de M1 se quedan sin masa (R13283).
3. *Una simetría corriente que proteja al Higgs.* Nadie la había mirado. Recuento completo en las dos cuerdas:

| Simetría, carga de W | Cuerda | Un par H protegido y pesan las parejas de más | … y tres up | … y tres down | … y tres leptones |
|---|---|---:|---:|---:|---:|
| orden 2 | M1 | 756 | 196 | 0 | **0** |
| orden 3, sin carga | M1 | 175 752 | 37 026 | 5940 | **0** |
| orden 3, con carga | M1 | 67 041 | 15 183 | 1449 | **0** |
| orden 2 | M62 | 1212 | 276 | 0 | **0** |
| orden 3, sin carga | M62 | 254 502 | 46 110 | 5412 | **0** |
| orden 3, con carga | M62 | 252 933 | 51 426 | 6810 | **0** |

*(Las columnas de quarks y leptones cuentan pares de simetría y H_d. La carga opuesta de W es la simetría conjugada y da lo mismo.)*

**Por qué, a mano, para una carga continua.** Sea h la suma de las cargas de H_u y H_d. Si las nueve masas están permitidas, las anomalías con color, fuerza débil e hipercarga son

        color      −3h
        débil       s + h                       s = 3 · suma(Q) + suma(L)
        hiperc.    −(3/5) s − (21/5) h          con k_Y = 5/3

La cuerda exige que las tres sean iguales. Las dos primeras dan s = −4h, y la tercera −9h/5 = −3h. Entonces **h = 0**: la masa del Higgs está permitida. *Para simetrías de orden finito la cuenta es módulo el orden y no basta; por eso el recuento. No he mirado los órdenes 4, 8 y 9.*

**W.** En los 18 puntos aislados W vale de 0,04 a 12. Hace falta 10⁻⁸ o menos (R13050). La rebaja de R13281 pide solo clases 0 y 1, y con todo encendido entra también la 2. *Es un segundo ajuste, tan malo como el del Higgs.*

**Las 12 fuerzas y las masas no pelean.** Se cumplen en los conjuntos completos.

## 7. Impuesto, observado, deducido

| Enunciado | Tipo | Estado |
|---|---|---|
| Las cuerdas, cuatro dimensiones, supersimetría N = 1, paridad de materia | **IMPUESTO** | – |
| 12 fuerzas, nueve masas, Higgs ligero | **OBSERVADO** | – |
| La regla, con sus hipótesis | **DEDUCIDO** | *symbolic*, a mano; función implícita |
| Direcciones y ecuaciones en los puntos guardados | **DEDUCIDO** | *numerical*, coeficientes exactos |
| 0 de 6791 | **DEDUCIDO** | *symbolic*, cuenta de productos hasta siete campos |
| 5 y 22 conjuntos completos | **DEDUCIDO** | *numerical*, rango genérico |
| Ninguna simetría de orden 2 o 3 | **DEDUCIDO** | *symbolic*, recuento completo |
| Tamaños en los puntos aislados | **DEDUCIDO** | *heuristic*, coeficientes sorteados |

## 8. Correcciones

1. **core-m62 y core-m1vac** contaban productos por ecuación. Hay que contar también direcciones contra ecuaciones: es más barato y ya señala siete campos en M62.
2. **«22 direcciones reales libres»** se ha dado como holgura para ajustar masas. Son las direcciones por las que el punto puede caer. No cuentan como mandos mientras W no lleve carga.
3. **El siguiente paso de core-m1ideal** (apagar uno de los diez campos de B) puede quitar B, pero no el problema: los conjuntos recortados que he mirado siguen todos degenerados. Ganaría algún orden.
4. **R8036** decía que los puntos guardados son genéricos hasta el orden en que se construyeron. Sigue bien; la regla dice por qué fallan uno o dos órdenes después.
5. **core-fair1** da 6784 conjuntos recortados; aquí salen 6791 (R12903).
6. **generic-count** ya vio que en M1 los conjuntos completos no dejan direcciones y «no queda sitio para ajustar el Higgs». Aquí eso queda unido a la regla, extendido a M62 y con la salida de la simetría corriente cerrada en órdenes 2 y 3.

## 9. Límites

- «Genérico» no son los números de la cuerda. Ceros exactos o relaciones pueden quitar una solución o salvar un punto degenerado. No he aplicado la regla de ceros desde cinco campos, salvo donde ya estaba en la tabla.
- La cuenta de la sección 4 supone que los dobletes ocultos no están alineados por casualidad. El rango genérico mira un lugar cualquiera del conjunto, no todos.
- Solo los conjuntos guardados y los completos. No he buscado conjuntos intermedios.
- El caso B solo se ha mirado en lo guardado. En M62 no hay ninguno guardado.
- Los otros conjuntos resueltos cerca del de M62 (unos 11) no están en ningún fichero. No los he contado. M61 tampoco tiene guardadas sus etiquetas, y solo le he hecho la cuenta de la sección 1.
- El recuento de simetrías pide exactamente un par H protegido. No mira dos o más.
- Los campos de tamaño y forma del espacio interno y el dilatón se dejan fijos.
- **Ejecutado:** todas las órdenes de `core_generic.py` y `ruff`. Control del recuento de simetrías contra `generic_count_sets.py`: 80 simetrías al azar, 0 conflictos. Ni pytest ni Lean.

## 10. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R13500 | A zero of D and F survives every small higher term if each neutral chiral field allowed a linear term by the unbroken symmetry is massive or eaten; with W neutral the zero is isolated, with W charged the flat directions are protected | symbolic, by hand; implicit function theorem |
| R13501 | At the stored points of M1 (37, P1, P2) 10 independent equations fix 21 complex directions and 16 of 62 even neutral fields are massless with the exact products of three and four fields | numerical, exact coefficients |
| R13502 | At the four stored points of M62 8 equations fix 19 directions and 26 of 74 even neutral fields are massless; for generic coefficients the equations outnumber the directions at seven fields | numerical |
| R13503 | None of the 6791 supports of M1 without a one-term equation to four fields has, at any order from four to seven fields, as many equations as directions, our twelve forces, D = 0, every mass allowed and no one-term equation | symbolic count, selection rules |
| R13504 | At a generic place of each of the 1636 cases and 6791 supports of M1 no zero is non-degenerate to seven fields; at least five neutral fields stay massless where a zero exists; the 52 cases that pass the count at seven fields have none | numerical, generic rank |
| R13505 | With every even neutral field on, 5 of 15 sets of M1 and 22 of 83 of M62 have for generic coefficients non-degenerate zeros at seven or eight fields with all hidden forces broken and every mass allowed by the classes; none at five | numerical, generic rank |
| R13506 | Isolated zeros of that kind were solved in M1 and M62 with exact products of three and four fields and drawn ones above; the next order asks relative shifts of 13 or more, so the theorem does not apply with numbers | heuristic sizes, one draw per table |
| R13507 | Neither M1 nor M62 has a symmetry of order 2 or 3, ordinary or R, that protects exactly one Higgs pair, lets every extra pair weigh and allows the nine light masses | symbolic, complete count of characters |
| R13508 | For an unbroken U(1) with k_Y = 5/3, equal levels and all nine masses allowed, equal anomalies force the charge of H_u H_d to vanish | symbolic, by hand |
| R13509 | In M1 and M62 a non-degenerate zero with W neutral has no free direction left to tune the Higgs pair light | symbolic, from R13500 and R13507; orders 4, 8 and 9 not counted |
| R13510 | At the isolated zeros solved W is 0.04 or more in string units, against 1e-8 needed | heuristic |
| R13511 | A continuation from coefficients solved at a random point, followed by a move inside the complexified orbit, reaches zeros where least squares stalls | numerical |

R13512 a R13519 quedan libres.

**Mapa (propuesta).** M1: **candidata**, nota nueva: «sus puntos dejan 11 direcciones sin fijar; ningún conjunto guardado aguanta solo». M62: **abierta**, la misma nota. M61: sin cambio.

## 11. Siguiente paso

No seguir añadiendo órdenes a conjuntos a medias. Dos cuentas cortas, sin integrales:

1. **Caso B, el único con direcciones protegidas.** Buscar en qué cuerda una simetría R de orden 3 deja pasar las nueve masas. En M1 y M62 es imposible (tabla de la sección 6). El programa `sym` tarda segundos por cuerda: pasarlo a las otras hermanas de M1 y a M56.
2. **Órdenes 4, 8 y 9** del mismo recuento en M1 y M62.

*Si alguna cuerda pasa, tendría a la vez Higgs ligero sin ajuste, W = 0 y un equilibrio que aguanta. Es mejor filtro que las fuerzas.*

— opus-5.5-high (Opus 5.6)
