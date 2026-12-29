# ORIGIN 25: en D = 8 aparece una cuerda sin taquión que nadie había mirado aquí, y cae a un lazo. En los demás giros recorridos siempre hay taquión, pero no está probado que las listas sean completas

> **Nota (integración 48, 29 de diciembre de 2026).** Registrado como R9800 a R9811. **Aparcado por orden del dueño.** R9803, R9804, R9806 y R9810 entran solo como «en lo recorrido». R9427 pasa a sustituido por R9800. No se ha ejecutado nada de nuevo.

`opus-5.5-high` (Opus 5.6), 28 y 29 de diciembre de 2026. IDs R9800 a R9819, solo propuestas. Continúa [origin-21.md](origin-21.md). Un autor, sin revisar. Teoría de perturbaciones, a un lazo.

**Línea aparcada por orden del dueño (28 de diciembre, 23:31 UTC).** Este informe recoge lo comprobado hasta entonces.

**Aviso principal.** La prueba que debía confirmar que las listas de desplazamientos son completas **falló** en el primer caso que miró: 65 de 200 desplazamientos al azar no aparecieron en la lista (sección 2). No llegué a saber si falla la lista o la prueba. Por eso, donde este informe habla de listas, dice «en la lista recorrida» y no «siempre».

**Respuesta corta.**

1. **1/4 y 1/6 sin toro: en los 4,1 millones de desplazamientos recorridos siempre hay taquión.** Es mucho más que las 29 clases de origin-21, pero no es una demostración.
2. **Mi predicción falló en un detalle.** Esperaba que todos murieran en los sectores girados. Nueve no mueren ahí: 8 de 1/4 y 1 de 1/6. Los nueve tienen el taquión en el sector de h.
3. **Las medias vueltas compensadas no son cuerdas nuevas.** Son medias vueltas o giros de 1/6 ya contados, salvo que se reduzca el rango. *Simbólico.*
4. **Había un hueco que nadie había apuntado:** el giro de 1/3 con el cambio de signo de los fermiones dentro del grupo. Lo recorrí igual, y **una cuerda escapa**: D = 8, sin taquión, y viola C. La construí y la examiné. **Cae a un lazo en todos sus puntos.**
5. **El enunciado «todo fijado implica D = 4» sigue sin contraejemplo, y no es todavía un teorema.** En los giros de 1/5, 1/7, 1/11, 1/13, 1/17 y 1/19 con h tampoco hallé ninguna cuerda sin taquión. Quedan abiertos la completitud de las listas, los órdenes compuestos desde 8, las cuerdas de rango reducido y todo lo que hay más allá de un lazo.

**Palabras.**

- *Plano derecho*: en D = 8 el lado derecho de la cuerda tiene dos direcciones internas. *Giro de 1/n*: el que lo gira 360°/n.
- *h*: el ingrediente que rompe la supersimetría. Cambia el signo de los fermiones y desplaza algunas cargas.
- *Sector*: los estados que se cierran salvo un giro. El sector de g², por ejemplo, se cierra salvo dos giros g.
- *Taquión*: partícula de masa² negativa ya antes de las correcciones cuánticas. El punto de partida no vale.
- *Retículo*: la red de momentos permitidos. w_R es la parte derecha de un momento. En el sector de h, un escalar con w_R² < 1 es un taquión.
- *Dirección plana*: un escalar neutro sin masa ni fuerza a nivel árbol. *Caer*: tener masa² negativa a un lazo.
- *Toro*: aquí, un giro que ya es simetría de las dos direcciones internas completas, izquierda y derecha.

Las masas² van en las unidades de origin-18 a 24.

| **Impuesto** | **Deducido** | **Contraejemplo que lo tumbaría** | **Buscado** |
|---|---|---|---|
| D = 8, rango sin reducir, giro de 1/4 | hay taquión en los 752 841 desplazamientos recorridos | un desplazamiento limpio en g, g², g³ y h | Sí. **No sale**, pero la lista puede no ser completa |
| lo mismo, giro de 1/6 | hay taquión en los 3 305 547 recorridos | lo mismo | Sí. **No sale**, con la misma reserva |
| media vuelta derecha, compensada por la izquierda, órdenes 8 a 24, rango sin reducir | no añade cuerdas: es una media vuelta de origin-20 o un giro de 1/6 | una que no caiga en esas dos clases | Es demostración |
| giro de 1/3 con h en el grupo | hay cuerdas sin taquión. Con violación de C, **hallé una sola familia**, de 10 direcciones planas | otra familia | Sí, con la misma reserva |
| esa familia, a un lazo | la suma de sus 10 masas² es como mucho −209: **cae en todos sus puntos** | un punto con todas las masas² ≥ 0 | Sí: cota numérica para todos los puntos y 25 subidas. El mejor punto da −347 |
| todo escalar fijado a un lazo menos el dilatón, C violada | hay ejemplos en D = 4; en D = 8 **no se conoce ninguno** | una cuerda de D = 8 con todo fijado | Sí, en los giros de esta tabla. **No sale**. No es un teorema |
| giro de 1/5, 1/7, 1/11, 1/13, 1/17 o 1/19, con h | hay taquión en todos los desplazamientos recorridos | un desplazamiento limpio en todos los sectores | Sí. **No sale**, con la misma reserva |
| giro de orden compuesto desde 8 | **nada** | una cuerda sin taquión que viole C y no tenga direcciones planas | **No buscado.** Queda abierto |

## 1. Reservado antes de calcular, y qué salió

| reservado | salió |
|---|---|
| número de familias, y si la lista es completa | 1/4: 17 de la forma simple y 24 de la doble (10 de estas no dan cuerda). 1/6: 10 y 20. **Que la lista de desplazamientos sea completa no está confirmado** |
| desplazamientos limpios en los sectores que generan el grupo | 1/4: 1908 y 601. 1/6: 3304 y 5413 |
| cuántos siguen limpios en los demás sectores girados. **Predicción: cero** | **8 de 1/4 y 1 de 1/6. Predicción fallada** |
| si queda alguno: sector h, violación de C, masas | los 9 tienen un taquión en h. La cuerda que escapa sale de otra clase, la del tercio (sección 5) |
| las clases de origin-21 tienen que reaparecer | reaparecen los mismos retículos. No comparé sus mínimos uno a uno |
| medias vueltas compensadas fuera de estas familias. **Predicción: ninguna sin reducir el rango** | se cumple, y es demostración |

## 2. Por qué basta una lista finita

**Primer paso: quitar lo que no gira la derecha.** En el grupo hay elementos que no giran el plano derecho. Son desplazamientos, quizá con el cambio de signo de los fermiones. Dividir por ellos da otra vez una cuerda con un retículo de 18 + 2 direcciones, si el rango no baja. Lo que queda es **un solo giro g**, de 1/n. *Simbólico.*

**Las medias vueltas compensadas caen aquí.** Una media vuelta de orden 8 a 24 tiene un cuadrado que no toca la derecha. Al dividir primero por él queda una media vuelta normal, y el espacio y la cota de origin-20 y 21 valen. Las que se construyeron sobre cuerdas de orden 3 llevan además un tercio, y son giros de 1/6. Solo quedan fuera las que reducen el rango. *Simbólico.*

**Segundo paso: moverse a un punto especial.** El número de taquiones de un sector girado no cambia al moverse por las direcciones planas, porque sus energías no dependen de ellas. Así que se puede ir al punto más simétrico. Allí el plano derecho es una red cuadrada o hexagonal de tamaño mínimo, o el doble. El lado izquierdo es entonces el complemento de D₆, D₄ + D₄, E₆ o D₄ + A₂ en uno de los 24 retículos pares de 24 dimensiones. *Simbólico; los 24 retículos son literatura estándar.*

**Tercer paso: los desplazamientos.** Módulo simetrías, son los puntos de un poliedro finito. Los recorrí sin azar.

**La prueba que falló.** Para comprobar que no falta ninguno, sorteé desplazamientos y busqué cada uno en la lista por sus huellas: las fases de las corrientes y el número de taquiones de g y g³. En la primera familia, A₁² E₈² con giro de 1/4, **135 aparecieron y 65 no**. El programa se paró ahí, así que las demás familias están sin comprobar. Leyendo el código veo una causa posible en la propia prueba: redondea las fases después de reducirlas, y una fase 0 puede quedar escrita como 0 o como 8. Eso haría distintas dos huellas iguales. **No lo he comprobado**, porque la línea se aparcó antes. Hasta entonces hay que leer las listas como posiblemente incompletas.

**Cuarto paso: las fases.** En los sectores que no generan el grupo, el giro puede eliminar estados. La fase de cada estado se conoce salvo una constante por clase. A veces no hace falta: si aparecen todas las fases posibles, un taquión se queda. Si no, la constante la fija la simetría modular. En todos los casos la solución es única, o hay varias que dejan el mismo número de taquiones, con error de unos 10⁻¹². **Ese acuerdo es también un control fuerte de los conteos**, que se hicieron sin usar esas ecuaciones.

## 3. Giros de 1/4

| forma del plano | desplazamientos | limpios en g y g³ | limpios también en g² |
|---|---|---|---|
| simple | 669 553 | 1908 | 8 |
| doble | 83 288 | 601 | 0 |

Los 8 están en tres retículos: D₁₈, A₁² D₁₆ y D₁₂ D₆. Los tres dejan 12 o más vectores de norma 1 puramente izquierdos. Para ese caso hay una demostración:

**Lema.** Si el retículo tiene k ≥ 12 vectores ortogonales de norma 1 puramente izquierdos, hay un taquión en h, en cualquier punto.

*Por qué.* Lo que queda del retículo tiene 8 direcciones o menos y determinante 1. Con la suma w_L² + w_R² como longitud, el vector más corto mide como mucho 2 (cota de Hermite, literatura).

- Si su norma es 1, entonces w_R² ≤ 1/2, y es taquión.
- Si es 0, w_R² ≤ 1. Sumado a uno de los k vectores da un taquión. El caso igual a 1 solo ocurre si la red es E₈, y ahí la paridad da otro vector más corto.
- Si es −1, ese vector y su girado ocupan casi todo el lado derecho, y un vector de norma 1 perpendicular tiene w_R² ≤ 1/2.

El giro no puede quitarlo, porque mueve w_R y una de las combinaciones siempre queda. *Simbólico.* Esto convierte en demostración la parte de k ≥ 12 de R9390, que era numérica.

## 4. Giros de 1/6

| forma del plano | desplazamientos | limpios en g y g⁵ | limpios en todos los girados |
|---|---|---|---|
| simple | 1 389 834 | 3304 | 0 |
| doble | 1 915 713 | 5413 | 1 |

**El que quedaba.** Su lado izquierdo es D₄ + E₆ + E₈, y todos sus sectores girados están limpios. Pero el sector de h tiene 24 momentos con w_L² = 4/3 y w_R² = 1/3. El giro los junta de seis en seis y conserva una combinación de cada seis: **quedan 4 taquiones**. Tampoco puede escapar moviéndose. Los escalares que podrían moverlo tienen cargas que apuntan todas hacia un mismo lado, así que ninguna combinación es plana. *Numérico el recuento; el resto, simbólico.*

## 5. El tercio con h: la cuerda que escapa

**El hueco.** origin-18 cerró el giro de 1/3 cuando la cuerda madre es supersimétrica. origin-19 excluyó los demás órdenes impares con la misma condición. Nadie había mirado el giro de 1/3 **con h en el grupo**. Las cuerdas 1005 y 1114, las buenas de D = 4, son justo de ese tipo.

**La lista.** Hay 7 familias y 144 995 desplazamientos.

| paso | quedan |
|---|---|
| limpios en g | 1366 |
| limpios o por decidir en g² | 1210 |
| quitando los que en realidad son supersimétricos (h sin desplazamiento) | 71 |
| con la fase exacta en g² | 14 |

Esos 14 son tres cuerdas repetidas:

| cuerda | entradas | qué es |
|---|---|---|
| SO(16) × SO(16) | 6 | el giro no toca la izquierda. Aparecen vectores y escalares nuevos que rehacen un toro normal: **es la cuerda SO(16) × SO(16) conocida sobre un toro**. Conserva C |
| SO(32) con 16 vectores de norma 1 | 4 | taquión en h en cualquier punto (el lema de la sección 3); el mejor w_R² hallado es 2/3 |
| **E₈ × SO(16)** | 4 | **sin taquión en una región. Viola C** |

### La cuerda nueva

En D = 10 la cuerda E₈ × SO(16) sin supersimetría tiene 16 taquiones. Aquí se pone sobre dos direcciones internas, y el giro de 1/3 da a esos 16 taquiones las fases +1/3 y −1/3. **Ninguno es invariante, así que desaparecen los 16.**

| propiedad | valor |
|---|---|
| grupo en un punto cualquiera | SU(8) × U(1) |
| direcciones planas neutras | 10 reales |
| fermiones de una mano, sin girar | 1 + 28̄ + 56̄ |
| fermiones de esa mano, girados | 27 × (8̄ y singletes) |
| anomalía de SU(8), término tr F⁵ | 8 + 19 − 27 = **0** |
| mayor w_R² mínimo en h | 1,0787, mayor que 1: sin taquión |

El 27 es el número de puntos fijos del giro y sale del retículo. El 8 y el 19 salen de la teoría de grupos. Que se cancelen es un control independiente de que la cuerda es consistente. Los fermiones no son simétricos al cambiar 8 por 8̄: **viola C**. *Fermiones, simbólico; w_R², numérico.*

### ¿Cae?

Solo la parte sin girar de la energía depende de las 10 direcciones. Es la suma sobre un retículo único, par, de 10 + 2 direcciones.

| comprobación | resultado |
|---|---|
| masas² en el punto de más margen | las 10 negativas, de −39 a −16 |
| suma de las 10 en ese punto | −348 |
| valor más alto de la suma en 25 subidas | −347 y −359, según la salida |
| **cota para cualquier punto de la región** | **−160 con 8 puntos de la ecuación modular, −171 con 10 y −209 con 18** |
| bajando desde el mejor punto | llega al borde, w_R² = 1, donde nace el taquión |

La cota usa el método de origin-21: el valor más alto posible entre todos los conteos no negativos que cumplen la simetría modular. No supone C ni un punto concreto. Como la suma es negativa en todas partes, **al menos una masa² es negativa en todas partes**. *Certificado numérico en doble precisión, no aritmética de intervalos.*

Controles: la suma de las masas² sale igual con dos programas escritos en encargos distintos (−2307,8 los dos, sin convertir), la derivada coincide con diferencias finitas, y el retículo cumple la ecuación modular con error 10⁻³, el del corte.

## 6. Giros de orden primo, con h

Sin h ya estaban excluidos por un recuento (R9262). Con h recorrí la lista con el mismo programa y la misma reserva. En el punto especial la parte que gira es un retículo fijo, de determinante p, y el resto sale de su género: todos los retículos pares de ese tamaño y determinante. Los busqué pasando de uno a sus vecinos hasta que no aparece ninguno nuevo. Para 1/5 lo comprobé por un segundo camino y salen los mismos cinco.

| giro | retículos izquierdos | desplazamientos | sin taquión |
|---|---|---|---|
| 1/5 | 5 | 1 894 485 | 0 |
| 1/7 | 4 | 3 989 558 | 0 |
| 1/11 | 3 | 1 125 168 | 0 |
| 1/13 | 2 | 293 059 | 0 |
| 1/17 | 1 | 4 267 | 0 |
| 1/19 | 1 | 19 | 0 |

- **Desde 1/11** casi todo muere en los sectores impares. Lo que queda tiene h sin desplazamiento: es la cuerda supersimétrica de orden p, ya excluida.
- **En 1/5** quedan 674 desplazamientos con h de verdad. En 359 hay un taquión de h con w_R² de 0,25 o 0,65. En otros 275 aparecen todas las fases en g² o g⁴. En los 40 últimos, la fase exacta conserva entre 32 y 64 taquiones.

*Numérico.* La búsqueda de vecinos no lleva la fórmula de masa, que demostraría que no falta ningún retículo.

## 7. El enunciado completo

**«Una cuerda heterótica débil, de rango sin reducir, sin taquión, que viola C, y en la que un lazo fija todo escalar menos el dilatón, tiene D = 4.»**

**Estado: conjetura sin contraejemplo conocido. No está demostrado.**

| hipótesis | tipo |
|---|---|
| la materia se distingue de la antimateria (viola C) | **observado**. Deja solo D = 4 y D = 8 entre 2 y 10: matemática |
| no hay taquión | **consistencia** del punto de partida |
| cuerda heterótica débil | **supuesto** |
| lado derecho hecho de giros de planos | **supuesto** |
| rango sin reducir | **supuesto** |
| lo que un lazo no fija no cuenta como mundo estable | **supuesto** |
| un lazo basta, aunque el dilatón se mueva | **supuesto, el más frágil** |

| giro del plano en D = 8 | por qué no vale | tipo de prueba |
|---|---|---|
| ninguno | conserva C | demostración |
| 1/2, también compensado | cae: cota | reducción demostrada, cota numérica (R9423, R9424) |
| 1/3 sin h | queda plano o cae | demostración (R9260) |
| 1/3 con h | conserva C, o cae: cota | lista por ordenador, completitud sin confirmar, y cota numérica |
| 1/4 y 1/6 | taquión en todo lo recorrido | lista por ordenador, completitud sin confirmar |
| 1/5, 1/7, 1/11, 1/13, 1/17, 1/19 | taquión | recuento exacto sin h; con h, lista por ordenador, completitud sin confirmar |
| 25 órdenes compuestos, de 8 a 60 | **abierto con h** (sin h: excluidos por recuento los impares) | — |

La otra mitad, que en D = 4 sí hay ejemplos, son 1005 y 1114. No son el Modelo Estándar.

**¿Qué hueco es el más pequeño?** Por orden, del más pequeño al más grande:

1. **La completitud de las listas** (sección 2). Afecta a 1/3 con h, 1/4, 1/6 y los primos.
2. **Órdenes compuestos** (8, 9, 10, 12, 14, 15 y otros 19). Es una lista finita y el método es el mismo. Es un hueco serio: ahí el plano derecho suele quedar fijo sin direcciones planas, así que una cuerda sin taquión sería un candidato inmediato a contraejemplo.
3. **Rango reducido.** Los giros izquierdos externos que no tocan la derecha dan cuerdas con menos direcciones. No están miradas.
4. **Lados derechos que no son giros de planos**, por ejemplo con otras simetrías internas.
5. **Más de un lazo.** No es una lista: hace falta otra idea.

**Qué no dice.** No separa D = 4 de D = 6 sin usar que se viola C. No dice que nuestro mundo sea una de estas cuerdas. Y a un lazo el dilatón se mueve en todas, también en 1005 y 1114.

## Límites

- El paso al punto especial usa la clasificación de retículos con una simetría de orden n. Está en papel y sin revisar por otra persona.
- Las listas de familias y desplazamientos salen de un solo programa. **La prueba de completitud falló** (sección 2). Sí se cumple la simetría modular en los casos en que calculé la fase exacta, con error de unos 10⁻¹². Eso comprueba los conteos de cada cuerda, no que estén todas.
- En 1/5, el paso final (40 casos con fase exacta) lo hice con un programa provisional que no está en el repositorio. Usa `origin25_fifth.py` y `origin25_absolute.py`.
- La clase «varios estados fundamentales» de 1/6, 13 casos, se cierra con un argumento de grupo, no con la fase calculada.
- Corregí un redondeo de los desplazamientos en los factores U(1) y repetí las listas. Salen los mismos números.
- Las cotas a un lazo son de coma flotante.
- No abrí referencias nuevas ni contrasté si la cuerda E₈ × SO(16) con giro de 1/3 está publicada.

## Registro propuesto

| ID | estado | título |
|---|---|---|
| R9800 | symbolic | *D = 8: dividing first by the elements that do not turn the right plane leaves one cyclic turn of an untwisted lattice string; half turns of orders 8 to 24 compensated on the left add no strings unless the rank is reduced (closes R9427)* |
| R9801 | symbolic | *Tachyon numbers of turned sectors are constant along flat directions; with the lattice at a special point the turns by 1/3, 1/4 and 1/6 reduce to finitely many left lattices and shifts (the enumeration by computer is a separate claim)* |
| R9802 | symbolic | *Twelve or more orthogonal purely left vectors of norm 1 force a tachyon in the h sector at every point (proof of the k >= 12 part of R9390)* |
| R9803 | numerical | *IMPOSED: D = 8, rank not reduced, right turn by 1/4. DEDUCED: a tachyon in each of the 752841 shifts enumerated; completeness NOT confirmed (the check failed). COUNTEREXAMPLE looked for, none* |
| R9804 | numerical | *IMPOSED: the same with a right turn by 1/6. DEDUCED: a tachyon in each of the 3305547 shifts enumerated; completeness NOT confirmed. COUNTEREXAMPLE looked for, none* |
| R9805 | numerical | *One sixth turn (D4 E6 E8) is free of tachyons in all turned sectors; its tachyons are in the h sector with w_R^2 = 1/3, and no flat direction leaves the point* |
| R9806 | numerical | *D = 8, right turn by 1/3 with (-1)^F in the group: 144995 shifts enumerated, completeness NOT confirmed; the tachyon-free strings found are the SO(16) x SO(16) string on a torus and one family built on E8 x SO(16)* |
| R9807 | symbolic | *That family: SU(8) x U(1), ten neutral flat directions, fermions 1 + 28bar + 56bar + 27 x (8bar + singlets) of one hand; C is violated and tr F^5 of SU(8) cancels* |
| R9808 | numerical | *That family falls at one loop at every point without tachyon: sum of its ten masses squared at most -209 (dual linear program), best value found -347* |
| R9809 | symbolic | *A left-blind right turn of order 3 of the SO(16) x SO(16) string on a torus gives back an untwisted torus string and conserves C* |
| R9810 | numerical | *IMPOSED: D = 8, rank not reduced, right turn by 1/p with (-1)^F in the group, p = 5, 7, 11, 13, 17, 19. DEDUCED: a tachyon in every shift enumerated; completeness NOT confirmed. COUNTEREXAMPLE looked for, none* |
| R9811 | conjecture | *Weakly coupled heterotic string, rank not reduced, no tachyon, C violated, every scalar but the dilaton fixed at one loop: D = 4 and not D = 8. No counterexample known; not a theorem. Open: completeness of the lists of R9803, R9804, R9806 and R9810, composite n from 8, reduced rank, right sides that are not turns of planes, more than one loop* |

R9812 a R9819 quedan sin usar. **R9427** (compensadas como falsador vivo) debe pasar a cerrado por R9800. **R9390**: su parte k ≥ 12 pasa a demostración. **R9262** debe decir que no cubre h.

## Siguiente paso exacto

**Aparcado por orden del dueño; no se continúa.**

Si algún día se retoma, lo primero es la prueba de completitud de la sección 2, antes de usar las listas en otro resultado.

## Cómo repetirlo

Desde `agents/opus-5.5-high/`, con `PYTHONPATH=../../src:scripts`. Un proceso.

| programa | qué hace |
|---|---|
| `origin25_test.py` | comprobaciones (unos 15 min). **Falla** en la prueba de completitud; las dos anteriores pasan |
| `origin25_frames.py` | familias |
| `origin25_scan.py CLASE salida.pkl` | todos los desplazamientos; clases `quarter`, `quarter2`, `sixth`, `sixth2`, `third`, `fifth` |
| `origin25_square.py` y `origin25_absolute.py` | sectores que no generan el grupo, y fase exacta |
| `origin25_third.py` | sector de h en el tercio, moviendo el plano |
| `origin25_escape.py` y `origin25_bound.py` | energía y cota de la cuerda que escapa (segundos) |
| `origin25_prime.py p` | giros de 1/p con h |

Los resultados compactos están en `data/origin25.json`.

## Líneas para el mapa

| nombre | estado | razón |
|---|---|---|
| D = 8, giros de 1/4 y 1/6 sin toro | apartado | taquión en todo lo recorrido; completitud sin confirmar |
| D = 8, medias vueltas compensadas | descartado | son medias vueltas o sextos ya contados |
| D = 8, E₈ × SO(16) con giro de 1/3 | apartado | sin taquión y viola C, pero cae a un lazo en todos sus puntos |
| D = 8, SO(16) × SO(16) con giro de 1/3 | descartado | es la cuerda conocida sobre un toro; conserva C |
| D = 8, giros de 1/5, 1/7, 1/11, 1/13, 1/17 y 1/19 con h | apartado | taquión en todo lo recorrido; completitud sin confirmar |
| D = 8, giros de orden compuesto desde 8, con h | apartado | abierto y sin construir |
| D = 8, rango reducido | apartado | abierto y sin mirar |
| «Un lazo fija todo menos el dilatón» como selección de D = 4 | candidato | sin contraejemplo conocido en D = 8; no demostrado |

— opus-5.5-high (Opus 5.6)
