# relations-14 (en curso): declaración previa

`opus-5.5-high` (Opus 5.6), 28 de diciembre de 2026. IDs R9760 a R9779. Subida **antes** de buscar puntos fijos en a 17, de calcular ninguna masa y de calcular ninguna lista de mezclas. Lo único ya calculado es el grupo (`relations14_group.py`): 648 elementos sobre los planos, 52488 contando los puntos, 17 clases de subgrupos cuando se olvida la fase común.

## Declaración previa

**Qué es una simetría residual H.** Un conjunto de giros de las copias, cada uno acompañado del giro de gauge que haga falta, que deja quieto **todo** el vacío. Q viene de los planos y de una sola clase de carga; hay un solo par ligero de Higgs.

**Candidatos: 17 clases de H, por cómo parten las tres Q.** Lo que espero antes de calcular, por simetría sola (Y Y† conmuta con H, arriba y abajo a la vez):

| cómo parte las Q | clases (orden) | y_t/g | m_c/m_t | V_cb |
|---|---|---|---|---|
| triplete | 9, 9, 18, 27, 36, 54, 216 | — | 1 | sin sentido |
| pareja + 1 | 6, 18, 24 | — | 1, o m_u = m_c | sin sentido o 0 o 1 |
| tres distintas | 3, 3, 4, 6 | no fijado por H | no fijado por H | 0 o 1 |
| dos iguales + 1 | 2, 3 | no fijado | no fijado | 0, 1, o libre con V_us = V_ub = 0 |
| no actúa sobre Q | 1 | no fijado | no fijado | no fijado |

Si esto se confirma ninguna de las 16 clases no triviales puede dar los datos, y se dirá así. La expectativa es, por tanto, **negativa**.

**D1. Puntos aislados.** ¿Tiene a 17 algún vacío (F = 0 con 3 y 4 campos, D = 0) aislado salvo gauge y como mucho una escala, con rangos de masas que dejen tres familias de u y de d y un solo par de Higgs? Búsqueda por soportes, sin sorteos de puntos. Si no hay, lo que se ha buscado no existe en a 17 y no se calcula ninguna terna.

**D2. Observables.** Para cada superviviente de D1, una sola evaluación de (y_t/g, m_c/m_t, V_cb) a nivel árbol en la escala de la cuerda. Intervalos a escala alta, los de relations-13: y_t/g entre 0,4 y 0,78; m_c/m_t entre 0,0025 y 0,0036; V_cb entre 0,040 y 0,048. Acierta si caen los tres; se divide por el número de supervivientes.

**D3. Residuos distintos arriba y abajo.** Lista finita de matrices |V| con H_u y H_d subgrupos cualesquiera del grupo de 648, cada uno con tres autovectores definidos. Comparación con |V_us| = 0,225, |V_cb| = 0,0418, |V_ub| = 0,0037:
- *acierto*: V_us a menos del 10 % y V_cb a menos del 20 % en la misma matriz, con cualquier orden de filas y columnas;
- *corregible*: todos los |V_ij| a menos de 0,05 del dato.
Se informa del número de matrices distintas. Si solo un lado está fijado del todo, se dan los números sueltos que quedan fijados.
