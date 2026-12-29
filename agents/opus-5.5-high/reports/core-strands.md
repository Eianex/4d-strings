**Decisión en 4D que cambia: la línea no vuelve a la cuerda de A₂¹¹ como casa de la ley. Queda como ilustración. Lo que se conserva es la rotación de las 24 vibraciones, que es la misma en la cuerda de los dos E8, donde la materia sí lleva carga y tiene una sola mano.**

# core-strands: la permutación de 24 hebras, ¿es la casa de la ley?

Línea opus-5.5-high (Opus 5.6), 29 de diciembre de 2026. IDs R11180 a R11192, solo propuestas. Rama `opus-5.5-high/core-strands`. Un autor, sin revisar, nivel árbol. Programa: [core_strands.py](../scripts/core_strands.py); salida en [core_strands.txt](../data/core_strands.txt).

## 1. En una página

**La cuenta de partida.** El lado izquierdo de la cuerda tiene 24 vibraciones. Las llamo hebras. Una operación las cambia de sitio en ciclos.

1. **Sin operación.** 24 hebras sueltas. Con las dos direcciones que faltan, D = 2 + 24 = 26.
2. **Operación de orden 2.** Quedan 8 sueltas y 8 parejas. D = 2 + 8 = 10.
3. **Operación de orden 2 × 3.** Quedan 2 sueltas, 2 parejas, 2 tríos y 2 ciclos de seis. D = 2 + 2 = 4.

En el paso 3 el vacío izquierdo es −2 × (1/24 + 1/48 + 1/72 + 1/144) = −1/6.

**Primera pregunta: ¿son las hebras sueltas las direcciones del espacio?** Una dirección del espacio tiene que quedarse igual bajo la operación. Una hebra suelta cumple. Pero también cumple el movimiento conjunto de un ciclo: si las seis hebras se mueven a la vez, cambiarlas de sitio no hace nada. Hay un movimiento conjunto por ciclo.

1. Sin operación hay 24 ciclos.
2. Con orden 2 hay 16.
3. Con orden 2 × 3 hay **8**. Son las 2 hebras sueltas y 6 movimientos conjuntos más.

Así que el lado izquierdo solo dice que el espacio tiene 8 direcciones transversales como mucho. **El 2 lo pone el lado derecho**, que con el giro (0, 1/6, 1/6, 1/3) deja quietas dos.

**La misma rotación aparece en la cuerda de los dos E8.** Es la cuerda con exp(2πiY), donde Y es la hipercarga. Allí las 24 vibraciones se reparten así:

- **8 movimientos conjuntos:** 2 de espacio y 6 del toro.
- **16 movimientos relativos** dentro de los ciclos: las cargas de los dos E8.

Las dos cuerdas giran las 24 vibraciones igual. Se diferencian en la red de cargas.

**Segunda pregunta: ¿sobrevive la cuenta cuando la cuerda distingue materia de antimateria?** En A₂¹¹ hay que añadir una fase cúbica para que lo haga. La operación pasa a tener orden 18. Entonces:

1. Las hebras siguen contando 24, 8 y 2. La fase no las mueve.
2. La energía no aguanta. La clase de la operación empezaba en −1/6. Ahora **empieza en 0**.
3. Nada paga 1/6 con una vibración. Los 27 campos sin masa son el estado más bajo, y todo su coste es carga.
4. Además, una de esas cuerdas se puede escribir de otra forma, con 8 hebras sueltas y 8 parejas. Es la misma lista de estados, comprobada en nueve niveles. **El 2 depende de cómo se escriba.**

**Regla exacta de esta clase:** el vacío −1/6 y la materia de una sola mano se excluyen. Tener el primero pide un estado sin carga en la clase de la operación. Si ese estado existe, cambiar el signo de todas las cargas es una simetría, y nada distingue materia de antimateria.

| Enunciado | Tipo | Confianza |
|---|---|---|
| Que la izquierda permute 24 hebras; orden 2 × 3; vacío −1/6 | IMPUESTO | – |
| La red A₂¹¹, el giro derecho y la fase cúbica | IMPUESTO | – |
| Dos ciclos de cada longitud | DEDUCIDO (R11130) | *simbólico* |
| El espacio ocupa como mucho las 8 direcciones conjuntas, no las 2 hebras | DEDUCIDO | *simbólico* |
| Misma rotación en A₂¹¹ y en E8 × E8 | DEDUCIDO | *simbólico* |
| D ≤ 4 | DEDUCIDO del giro **derecho**, que está impuesto | *simbólico* |
| Con la fase, la clase de la operación empieza en 0 | DEDUCIDO | *numérico, fracciones exactas* |
| Vacío −1/6 y materia de una mano se excluyen en A₂¹¹ | DEDUCIDO | *simbólico, a mano* |
| Materia distinta de su antipartícula con la misma mano | OBSERVADO | medido en 4D |

**Lo primero que falla:** la excitación de 1/6. Es la que daba sentido físico al tercer paso, y desaparece en cuanto la materia tiene una sola mano.

## 2. Las cuerdas desplazadas, clase por clase (R11180 a R11184)

Las dos cuerdas quirales guardadas son la (3,1,1), con SU(3) a niveles 2, 3 y 6, y la (3,3,3), con SU(3)⁷. Energía izquierda más baja de cada clase, después de quitar lo que no es invariante bajo la fase cúbica:

| Clase | Sin fase | (3,1,1) | (3,3,3) = SU(3)⁷ | SU(3)⁷ en su otra escritura |
|---|---|---|---|---|
| sin girar | −1 | −1 | −1 | −1 |
| g | **−1/6** | **0** | **0** | 0 |
| g² | −1/3 | 0 | 0 | 0 |
| g³ | −1/2 | −1/2 | −1/2 | −1/2 |
| Ciclos usados en g | 1² 2² 3² 6² | 1² 2² 3² 6² | 1² 2² 3² 6² | **1⁸ 2⁸** |

- Antes de quitar esos estados, las clases g y g² empiezan en −1/9 y −2/9. Esas energías no casan con el lado derecho, que va en sextos y tercios.
- La clase g³ conserva −1/2 porque nueve veces la fase vuelve a dar cero.

**Lista de estados izquierdos de la clase g, por niveles de 1/6:**

| Cuerda | Empieza en | Estados |
|---|---|---|
| Solo vibraciones, a carga fija | −1/6 | 1, 2, 7, 16, 39, 80, … = torres 2, 2, 2, 2 |
| Sin fase | −1/6 | 1, 32, 235, 808, 2937, 7736, … |
| (3,1,1) | 0 | 27, 243, 810, 2916, 7776, 21141, … |
| SU(3)⁷, las dos escrituras | 0 | 27, 243, 810, 2916, 7776, 21141, … |

1. **A carga fija** las torres siguen siendo dos de cada paso, porque la fase no toca las vibraciones. Pero en la otra escritura son 8 de paso 1 y 8 de paso 1/2.
2. **Contando todos los estados**, ninguna de las tres listas es un producto finito de torres. Ni siquiera la que no lleva fase: los exponentes crecen sin límite aparente (32, −293, 4200…).
3. Las dos cuerdas quirales tienen la misma lista en esta clase, hasta el nivel 8. Las fuerzas son distintas.
4. La coincidencia de las dos escrituras de SU(3)⁷ sale de dos cálculos con redes distintas. Es también un control del programa.

**Suma de fases sobre el espacio y todas las fuerzas izquierdas**, que en el producto de torres cuenta las de paso 1:

| Cuerda | Espacio | Cargas | Total |
|---|---|---|---|
| Sin fase | 2 | 0 | **2** |
| (3,1,1) | 2 | −3 | **−1** |
| SU(3)⁷ | 2 | −3 | **−1** |

El −3 lo ponen las fuerzas que aparecen al dividir por la fase cúbica. En SU(3)⁷ se ve en una línea: tres planos A₂ se juntan en un E6, y su suma pasa de 6 a 6 × cos 120° = −3. Es el mismo −3 que da un bloque E8 con exp(2πiY), pero aquí hay uno y no dos.

**La materia sin masa de la clase g:**

| Cuerda | Campos | ¿Con carga? | ¿Una mano? | Cómo paga la izquierda |
|---|---|---|---|---|
| Sin fase | 32 | 30 sí, 2 no | no, igual a su conjugada | 2 con una vibración de 1/6, 30 con carga |
| (3,1,1) | 27 = 3 × (1, 3̄, 3̄) | sí | **sí, los 27** | carga 1/6 |
| SU(3)⁷ | 27 = 3 × (3̄, 3) | sí | **sí, los 27** | carga 1/6, o **carga 1/2** en la otra escritura |

## 3. Por qué el −1/6 y la mano se excluyen (R11185)

El argumento cubre cualquier añadido hecho con desplazamientos puramente izquierdos, no solo el de orden 18.

1. El vacío −1/6 de una clase con la rotación completa pide carga cero en la red quieta.
2. Un estado de carga cero no nota ningún desplazamiento. Sobrevive solo si las fases extra entre la operación y los desplazamientos son triviales.
3. Entonces puedo tomar esa clase como generador sin desplazar. Los demás generadores son desplazamientos.
4. Cambiar de signo toda la red lleva cada desplazamiento a su opuesto. El grupo es el mismo y las fases también.
5. A la derecha ese cambio es media vuelta en tres planos, que conserva la mano. A la izquierda invierte las cargas de la red quieta. Luego no hay materia de una sola mano en esas cargas.

*Límite:* habla de las cargas de la red quieta. En los E8 las cargas que distinguen la mano no están ahí, y por eso esa cuerda sí tiene las dos cosas (R10811).

## 4. Las hipótesis (R11186 a R11188)

**¿Puede ser espacio algo que no esté quieto? No, y es exacto.** Una dirección del espacio se puede desplazar sin que cambie nada. Ese desplazamiento tiene que conmutar con la operación en los dos lados.

**¿Son entonces las hebras sueltas el espacio? No se sigue.** Quieto significa «en el subespacio de 8», no «hebra suelta».

- **Corrección a `core-match` (R11130).** «D ≤ 4 porque las hebras del espacio están quietas» necesita suponer además que los ejes del espacio son hebras sueltas de la permutación. Sin eso, la izquierda da 8 direcciones como mucho.
- *Contraejemplo:* la izquierda E8 × E8 con exp(2πiY) en los dos bloques. Es la misma rotación, y la izquierda sola cabe en D = 10, 8, 6 y 4. Es un contraejemplo solo para el lado izquierdo: las cuerdas completas de D = 6 con ese elemento y orden seis tienen taquión (R11028).
- **También matiza la frase «ninguna permutación da un número negativo».** Cada bloque E8 da −3 por separado. Los dos bloques más las 8 vibraciones quietas forman justo la permutación: 8 − 3 − 3 = 2.

**¿Por qué el espacio llenaría todo lo que queda quieto en los dos lados?** No hay razón, es un tamaño. Un plano quieto en los dos lados tiene un tamaño libre y puede ser pequeño o tan grande como se quiera. A₂¹² en D = 2 es ese caso: si su giro derecho deja un plano quieto, al crecer ese plano se llega a una cuerda de D = 4. *Argumento simbólico:* la red quieta tiene rango 10 y signatura (8, 2), y una red así contiene siempre dos direcciones nulas independientes. Ese giro derecho no está construido.

**¿Hay una razón para «permutación»?** Solo parcial.

1. Antes de elegir cargas, las 24 vibraciones son intercambiables, pero también se pueden girar de cualquier manera. La simetría es de rotación, no de permutación.
2. La red de cargas deja un número finito de rotaciones. Algunas equivalen a una permutación.
3. Que sea **esta** no elige la red: la comparten A₂¹¹ y E8 × E8 × E6.

## 5. ¿Caben el color y la fuerza débil? (R11189)

Como movimiento conjunto, el color no cabe (R7929). Como movimiento relativo sí, en SU(3)⁷. Los datos guardados dan 12 lecturas con tres familias netas (R7942). En siete se puede llegar justo a las fuerzas conocidas, más un SU(3) oculto (R7943). De esas siete, tres tienen k_Y/k₂ = 5/3 y cargas enteras:

| Lectura | Color | Niveles | Solo las fuerzas conocidas, D = 0 |
|---|---|---|---|
| CNcNNW | combinación de dos copias del ciclo de 3 | (2, 2, 10/3) | sí |
| NNNCNW | copia del ciclo de 6 | (2, 2, 10/3) | sí |
| NWWNCN | copia del ciclo de 6 | (2, 2, 10/3) | sí |

**Frente a M51:**

| | SU(3)⁷, lectura CNcNNW | M51 |
|---|---|---|
| Rotación izquierda | 1² 2² 3² 6² con fase, o 1⁸ 2⁸ | 1² 2² 3² 6² (exp(2πiY)) y un h aparte |
| Vacíos de g, g², g³ | 0, 0, −1/2 | −1/2, −1/3, −1/2 |
| ¿Los de la ley, −1/6, −1/3, −1/2? | no | no |
| Tres familias netas, cargas enteras, 5/3 | sí | sí |
| D = 0 con solo SU(3) × SU(2) × U(1) | sí, más un SU(3) oculto | sí, sin grupo oculto |
| F = 0 | a todo orden, salvo coeficientes especiales | a orden cúbico |
| Quark top | **sin masa a ningún orden** en los vacíos resueltos | **a primer orden**, dados dos ceros |
| Materia de más | 2 parejas e, 2 de dobletes, 2 octetes, 1 triplete (conjunto 1) | Q 1, u 2, d 6, e 7, dobletes 11, a primer orden |
| Origen del tres | fase cúbica al intercambiar tres copias | h, uno de 441 |
| ¿Es la hipercarga la operación? | no, se elige después | sí, en los dos E8 |

Las cifras de SU(3)⁷ son de `su3-7-breaking` y `su3-7-nine`; las de M51, de `core-level2`. Las filas de materia de más no están al mismo orden y no se pueden comparar una a una. **SU(3)⁷ tiene el mejor control del vacío. M51 tiene el top y la hipercarga.** Para la ley y para el universo pesa más M51.

## 6. Los órdenes 8 y 11 (R11190, R11191)

Pido lo mismo a los dos lados: vacío −1/N, con un giro derecho que respete una red de seis direcciones.

| Orden | Ciclos izquierdos | Hebras sueltas | Movimientos conjuntos | Giro derecho con el mismo vacío | Qué le falta |
|---|---|---|---|---|---|
| 5 | 1⁴ 5⁴ | 4 | 8 | (0, 1, 2)/5 | supersimetría; deja D = 6 |
| 2 × 3 | 1² 2² 3² 6² | 2 | 8 | (1, 1, 2)/6, con supersimetría | – |
| 8 | 1² 2 4 8² | 2 | 6 | (1, 2, 3)/8, con supersimetría | **nada en estas cuentas** |
| 11 | 1² 11² | 2 | 4 | ninguno: el orden 11 necesita diez direcciones | el lado derecho |

- **El orden 8 es un contraejemplo a que la cuenta elija 2 × 3.** Tiene dos hebras sueltas, vacío −1/8 en los dos lados y supersimetría. No he construido su red.
- Su camino es distinto. Con solo el primo 2 se pasa por un paso intermedio: 24, 8, 4, 2, es decir D = 26, 10, **6**, 4. Con el 3 se va de 10 a 4 sin parar en 6. *Es una observación.* No es una razón física.
- El 11 tiene además una coincidencia: 24 ÷ (1 + 11) = 2. La fórmula sola no lo excluye. Lo excluye el lado derecho.
- Lo que hoy distingue el 2 × 3 del 8 es un dato: la hipercarga conocida, como operación, tiene orden 6 (R10885).

## 7. La ley en esta clase, en cuatro pasos (R11192)

| Paso | Qué dice | Impuesto | Observado | Deducido | Contraejemplo o fallo |
|---|---|---|---|---|---|
| 1 | 24 vibraciones, D = 26 | cuerda bosónica | – | el 24 | – |
| 2 | un lado pasa a 8 direcciones, D = 10 | supercuerda a la derecha | hay fermiones | el 8 | el orden 2 de la izquierda no la crea |
| 3 | la operación 2 × 3 junta las 24 en 8 ciclos: 8 movimientos conjuntos y 16 relativos | permutación, orden, vacío −1/6 | – | 2 ciclos de cada; 8 = las direcciones de la supercuerda | el orden 5 también da 8 |
| 4 | el giro derecho deja quietas 2 de las 8, D = 4 | el giro (0, 1, 1, 2)/6 | materia distinta de su antimateria | D ≤ 4; en A₂¹¹ esa materia quita el −1/6 | el orden 8 hace lo mismo con 6 ciclos |

**Lo que añade.** El 8 de la supercuerda y el número de ciclos del tercer paso son el mismo número. En la cuerda de los E8 eso es literal: los 8 movimientos conjuntos izquierdos se emparejan con las 8 direcciones derechas, y los 16 relativos son las cargas. *No sé si es más que una coincidencia.* El orden 5 también da 8.

## 8. Límites

- Un autor, nivel árbol, punto racional. Un solo programa nuevo. Los espectros vienen del motor de `a2-11-build`.
- Solo dos de las nueve clases de orden 18, las que conservan los tres SU(3) o los abren.
- La sección 3 no cubre desplazamientos que muevan también el lado derecho.
- Que las listas de la sección 2 no son producto finito de torres se lee en los nueve primeros exponentes. No está demostrado.
- No he comprobado que exista una red para el orden 8, ni el giro derecho de A₂¹².
- No he recalculado nada de SU(3)⁷ sobre vacíos, masas o hipercargas, ni nada de M51.
- Ejecutado: `core_strands.py all` y `ruff` sobre ese archivo. Ni pytest ni Lean.

## 9. Registro propuesto

| ID | Título | Estado |
|---|---|---|
| R11180 | In the two order-18 chiral strings on A2^11, classes (3,1,1) and (3,3,3), the class of g has lowest left energy 0, g^2 0 and g^3 -1/2, against -1/6, -1/3, -1/2 without shift | numerical, exact fractions |
| R11181 | Their left states in the class of g number 27, 243, 810, 2916, 7776, 21141, 49410, 115668, 247698 per level of 1/6, the same for both; no finite product of free towers is seen | numerical, nine levels |
| R11182 | SU(3)^7 has two writings, cycles 1^2 2^2 3^2 6^2 with a shift of order 18 and cycles 1^8 2^8 with one of order 6, with the same list: the number of still strands (2 or 8) depends on the writing | numerical, nine levels |
| R11183 | The trace of g on space and all left currents is 2 without shift and -1 = 2 - 3 in both chiral strings; the -3 comes from the currents added by the cubic phase | numerical |
| R11184 | The massless fields of the class of g in both chiral strings are 27, all charged and all net; the left side pays with charge only, 1/6 in one writing and 1/2 in the other | numerical |
| R11185 | For the unshifted 2.3.6 rotation of A2^11 extended by pure left shifts and phases, a state of energy -1/6 in a class with the full rotation forces a spectrum that is vector-like in the charges of the still lattice | symbolic, by hand |
| R11186 | The left rotation of the A2^11 string (two still strands included) and that of exp(2 pi i Y) in both E8 are conjugate in O(24): eight collective motions, sixteen relative ones | symbolic |
| R11187 | CORRECTION to R11130: with shape 1^2 2^2 3^2 6^2 the left side bounds the transverse directions by 8, one per cycle, and not by 2; D <= 4 needs the axes of space to be still strands, or the right turn | symbolic |
| R11188 | If the right turn of A2^12 leaves one plane still, its still lattice has signature (8, 2) and two independent null directions, so that D = 2 string has a limit in D = 4: which still directions are large is a size, not a rule | symbolic, right turn not built |
| R11189 | Of the 12 stored readings of SU(3)^7 with three net families, three have k_Y/k_2 = 5/3, whole charges and D = 0 points with only the known forces and a hidden SU(3) | numerical, stored data |
| R11190 | Order 8 with cycles 1^2 2 4 8^2 and right turn (1,2,3)/8 has two still strands, vacuum -1/8 on both sides and one supersymmetry: the count does not select 2 x 3 | symbolic, lattice not built |
| R11191 | Order 11 has no integral turn of six right directions; order 5 matches -1/5 only with (0,1,2)/5, without supersymmetry and with four still right directions | symbolic, complete list |
| R11192 | Among the shapes with lowest energy -1/N, N up to 12, only N = 5 and 6 have eight cycles, the number of transverse directions of the superstring | symbolic, complete list |

R11193 a R11199 quedan libres.

**Siguiente paso.** Una pregunta corta sobre la cuerda de los dos E8: ¿obliga algo a que los 8 movimientos conjuntos izquierdos sean compañeros de las 8 direcciones derechas? Si la respuesta es sí, el número de ciclos quedaría fijado en 8 y solo competirían los órdenes 5 y 2 × 3. El 5 se queda en D = 6 y sin supersimetría.

**Mapa.** Permutación 2·3·6 de A₂¹¹: **en reserva** (ilustración; con materia de una mano pierde el −1/6). SU(3)⁷: **en reserva** (sin top en los vacíos resueltos). M51 no cambia.

## Nota al integrar (29 de diciembre, integración 62)

- **Corrección de `core-eight` (R11232):** que el vacío −1/6 y la materia de una mano se excluyan es propio de A₂¹¹. Con exp(2πiY) en los dos E₈ conviven: 612 estados netos, todos a un cuanto del suelo de su clase (R11230).
- Los 8 ciclos iguales a las 8 direcciones de la supercuerda no son una coincidencia, y tampoco eligen el orden: 8 torres netas salen con cualquier operación (R11221).
