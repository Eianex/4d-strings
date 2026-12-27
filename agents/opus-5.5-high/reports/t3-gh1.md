# T3-GH1: ¿puede una simetría quitar u d d a los 14 conjuntos de GH1?

*Agente de la línea opus-5.5-high, 27 de diciembre de 2026 (hora de Madrid). Identificadores R8520–R8539.*

## Resultado

**No.** En los 14 conjuntos de tipo GH1 la única simetría residual de orden 2 o 3 es una simetría R de orden 3, y permite tanto u d d como Q d L. Quitar un solo vev no añade ninguna simetría, y añadir uno solo puede quitarla. Es un resultado exacto, con números enteros.

Fuera de esos 14 conjuntos hay dos maneras de prohibir u d d sin perder el top, el bottom ni las masas de los quarks y electrones sobrantes. Las dos añaden una segunda simetría a la de orden 3.

**Con otra de orden 3** no hay salida. Los 592 patrones de cargas prohíben u d d en W y en K, y 8 prohíben además Q d L. Pero al exigir masa para todos los pares y D = 0 sólo quedan 16 conjuntos de vevs, y en los 16 una ecuación F cúbica obliga a apagar un campo que hace falta.

**Con una de orden 2** sí hay soluciones de F = D = 0 a grado 7. Está lejos de GH1, porque hay que apagar al menos 24 de sus 65–75 vevs. **Ninguno de los ocho puntos en que calculé los acoplos da un universo viable**:

1. Ninguno es un vacío certificado: siempre quedan ecuaciones sin término y direcciones sin fijar.
2. Donde u d d está prohibido del todo (dos neutrinos con vev), algún par d sobrante queda demasiado ligero y el protón decae intercambiándolo.
3. Donde sólo lo prohíbe W (un neutrino con vev), las masas que vienen de K lo devuelven, en proporción a esa masa.
4. En el mejor caso el protón pide compañeras por encima de 3,6·10¹¹ GeV en vez de 1,5·10¹³. Las fuerzas siguen fallando por más de 4.

No hay ninguna predicción nueva confirmada. Quedan una exclusión exacta para GH1, otra casi completa para las dos simetrías de orden 3, y una regla sencilla sobre qué devuelve el decaimiento.

## Palabras que uso

- *W* es la función que da los acoplos y las masas permitidas; *K* es la que da las masas ligadas a la ruptura de supersimetría. *vev*: valor de un campo neutro encendido.
- *u d d* y *Q d L* son dos acoplos entre quarks y leptones. Juntos hacen decaer el protón muy deprisa; uno solo, no.
- *Simetría residual*: regla de cargas que respetan todos los campos encendidos. Es *R* si W también lleva carga. *Orden* 2 o 3: la carga se cuenta módulo 2 o 3.
- *Compañeras*: las supercompañeras de las partículas conocidas. *Par sobrante*: un quark o leptón extra con su conjugado.

## 1. Los 14 conjuntos de GH1 (exacto)

Las cargas de los campos forman una red de rango 26. Una simetría de orden p que respete las reglas de la cuerda es una asignación de cargas módulo p que vale cero en los cambios de descripción. Sobre la materia hay 128 de orden 2 y 6561 de orden 3, sin contar la hipercarga. **W es neutro bajo todas las de orden 2**, así que en T3 una simetría R de estos primos sólo puede ser de orden 3.

En los 14 conjuntos ocurre lo mismo:

| Comprobación | Resultado |
|---|---|
| Simetrías de orden 2 que quedan | ninguna |
| Simetrías de orden 3 que quedan | una, y W tiene carga |
| u d d | permitido |
| Q d L | permitido |
| Pares u, d, e que W deja sin masa | ninguno |
| Quitar cualquiera de los vevs, de uno en uno | no aparece ninguna simetría nueva |

El motivo cabe en una cuenta. Llamo x a la carga de los u, r a la de los e y w a la de W.

- Los d ligeros de los multipletes con neutrino tienen carga x + r.
- Los d de los sextetes que dan masa a esos multipletes tienen carga w − 2x − r. Con u y un d de la primera clase suman w, así que u d d está permitido.
- El número de d ligeros de la clase peligrosa es p − q. Aquí p cuenta los sextetes cuyo conjugado se lleva un d de la primera clase, y q los que se compensan con otro sextete.
- En GH1, p = 3 (S23, S24 y S15) y q = 1 (S0). Quedan dos d ligeros peligrosos y uno de la primera clase.

Para vaciar la clase peligrosa hace falta otra masa entre dos sextetes, y GH1 no la tiene.

**Al revés.** Una simetría de orden 2 que prohíba u d d y conserve lo demás exige apagar entre 24 y 28 vevs, según el conjunto. Entre ellos están v4, C, A2, K23, K15 y los N. No es un retoque de GH1: es otro modelo.

## 2. Dónde sí existe la simetría (exacto)

Recorrí todas las simetrías R de orden 3, solas, con una de orden 2 y con otra de orden 3. Exijo un neutrino y su espejo encendidos, masa para los pares de quarks, leptones y Higgs, y top y bottom permitidos. Cuento aquí los patrones sin pares u, d, e sobrantes:

| Simetría residual | u d d permitido | u d d prohibido | De éstos, también sin Q d L |
|---|---|---|---|
| Z3 R sola | 153 | **0** | 0 |
| Z3 R × Z2 | 1129 | 256 | 4 |
| Z3 R × Z3 | 1646 | 592 | 88 |

En T3, por tanto, la simetría R de orden 3 por sí sola nunca basta. Son patrones de cargas de la materia, no vacíos.

### Dos simetrías de orden 3: cerrado

Los 592 patrones prohíben u d d también en K, que es justo lo que falla en la sección 3 cuando sólo hay un neutrino encendido. Ocho prohíben además Q d L en W y en K. Eran los mejores candidatos, así que los seguí hasta el final.

Cada simetría de la materia se puede combinar con elementos del grupo oculto que no tocan la materia: hay 3⁹ = 19 683 maneras. Las recorrí todas, salvo repeticiones por simetría del grupo oculto. Para cada una tomé el conjunto más grande de vevs permitido. Si a ese conjunto le falta la masa de un par, le falta a cualquier vacío con esa simetría, porque quitar vevs no da masas.

| Condición que se añade | Patrones que quedan |
|---|---|
| u d d prohibido; top, bottom y masas de u, d y e permitidos | 592 |
| Alguna combinación da masa a los pares con carga oculta, por clases | 12 |
| Todos los pares con masa, contados con la red exacta | 8 (ninguno prohíbe Q d L) |
| D = 0 posible con todos los pares con masa | 16 conjuntos de 31 campos |
| La ecuación F cúbica | **0** |

En esos 16 conjuntos hay una ecuación F de la forma a · b · (1 + productos de pares que hacen crecer un plano) = 0. Obliga a apagar a o b, y sin cualquiera de los dos se queda sin masa un par u y un par e. Los 192 intentos numéricos de resolverlos acaban, en efecto, con 13 campos o más apagados.

Queda un hueco: que el paréntesis se anule con planos de tamaño grande. Eso no se puede decidir a este orden.

**Control:** los mismos pasos con la simetría de GH1 encuentran 21 conjuntos con todas las masas y D = 0, y uno de ellos contiene un conjunto GH1 guardado. El método no descarta de más en ese caso.

### Los conjuntos guardados

En la lista de t3-screen el recuento es éste:

- 3543 tienen top cúbico y todos los pares con masa.
- 542 de ellos no tienen u, d, e sobrantes.
- 239 prohíben u d d en W a todos los órdenes, y 213 de ésos permiten un bottom.
- Ninguno prohíbe a la vez u d d y Q d L.

El precio aparece en el bottom. En casi todos necesita cuatro vevs o más; sólo una familia de 4 conjuntos lo tiene cúbico y otro conjunto lo tiene con dos vevs. Esos 4 no tienen ningún punto cúbico con todo encendido: hay ecuaciones de un solo término, y obligan a apagar campos.

## 3. Los puntos (numérico, con coeficientes supuestos)

**Calculado:** la parte cúbica de W con sus módulos y signos exactos, F = D = 0 y las 54 roturas del grupo oculto. **Supuesto:** todo coeficiente por encima del cúbico vale 1 en módulo, con fase fija en las ecuaciones y sorteada en las masas (medianas de 20 sorteos). También supongo coeficiente 1 en las masas de K.

Trabajé en doble precisión. No apliqué el criterio de vacío (V < 10⁻⁵⁰), porque la primera condición, que todas las direcciones queden fijas, ya falla.

| Punto | Neutrinos | Campos encendidos | Direcciones fijas / necesarias | Ecuaciones sin término a grado 7 | A grado 12 |
|---|---|---|---|---|---|
| GU1 | v2, v3 | 35 de 42 | 12 / 16 | 2 | 5 (sólo con los 35) |
| GW1 | v3 | 36 de 39 | 8 / 16 | 3 | 4 (sólo con los 36) |
| GX1 | v3 | 38 de 40 | 10 / 16 | 5 | sin hacer |
| GV1 | v3 | 32 de 39 | 12 / 17 | 6 | sin hacer |

Al incluir las ecuaciones tardías hasta grado 12 (como mucho 60 productos en cada una) pasa esto:

- **GU1** se vuelve a resolver con sus 35 campos encendidos, pero las ecuaciones 46, 344, 358, 400 y 423 siguen sin término.
- **GW1** baja: en casi todos los intentos la mediana de los vevs cae de 0,24 a 0,04–0,12 y se apaga algún campo. La versión que uso abajo, GW1L, conserva mediana 0,24 y pierde el campo 241. Las ecuaciones 34, 48, 394 y 424 siguen sin término.

### Qué le pasa al protón

**Un neutrino encendido (GW1).** W prohíbe u d d, pero K no respeta la simetría R, porque sus masas tienen otra carga. K mezcla una fracción M_K / M_d de los d pesados en los ligeros, donde M_d es la masa que W da al par más ligero (9·10¹³ GeV):

| Masa de K (GeV) | u d d en GW1 | Compañeras por encima de (GeV) |
|---|---|---|
| 10⁸ | 7,7·10⁻⁷ | 1,0·10¹² |
| 10¹⁰ | 7,7·10⁻⁵ | 1,0·10¹³ |
| 10¹² | 7,7·10⁻³ | 1,0·10¹⁴ |
| 10¹³ | 0,077 | 3,3·10¹⁴ |
| 10¹⁴ | 0,67 | 9,0·10¹⁴ |

Es una proporción: u d d ≈ 0,7 · M_K / M_d mientras M_K sea menor que M_d. Explica también GV1 y GV2, donde u d d sale de orden 1 aunque W lo prohíbe: allí W da a un par d una masa menor que la de K, y es K quien decide cuál es la familia ligera.

Bajar la masa de K no arregla GW1. Con 10⁸ GeV, el intercambio de los d pesados supera el límite 240 veces, y ese número no depende de las compañeras.

**Dos neutrinos encendidos (GU1).** La simetría de orden 2 vale también para K, así que u d d es cero de verdad. A cambio:

- El par d más ligero pesa 770 GeV con M_K = 10⁸ GeV, y sigue por debajo de lo necesario en el resto del barrido.
- En GU1L, con M_K = 10¹⁶ GeV, el intercambio todavía supera el límite 100 veces.
- El bottom vale 4·10⁻⁶ en GU1 a masa de K baja, y 5·10⁻⁴ en GU1L con M_K = 10¹⁶; hace falta algo del orden de 0,006.

En los 67 puntos que rompen los 54 generadores ocultos y dejan todos los pares con masa, el patrón se repite. Con dos neutrinos, el par d más ligero de W no pasa de unas 6·10⁻⁹ de la escala de la cuerda (estimación por potencias). Con uno, llega a 10⁻⁴.

### Protón y fuerzas en el mismo punto

Pongo M_K = 10¹⁶ GeV, que es el valor más favorable al protón:

| Punto | Top | Bottom | Intercambio de d / límite | Compañeras por encima de | Fallo de las fuerzas, compañeras a 3 TeV | Con compañeras a 4·10¹¹ GeV |
|---|---|---|---|---|---|---|
| GW1 | 0,79 | 0,0076 | 0,04 | 1,9·10¹² GeV | 2,1 | 4,4 |
| GW1L | 0,71 | 0,0040 | 0,04 | **3,6·10¹¹ GeV** | 2,2 | 4,6 |
| GX1 | 0,94 | 0,0027 | 0,005 | 4,2·10¹¹ GeV | 2,3 | 4,6 |
| GU1L | 1,0 | 0,0005 | 100 | no basta | 3,9 | 5,4 |
| GH1 (t3-screen) | | | | 1,5·10¹³ GeV | | 5 o más |

El fallo es la distancia que falta para que las tres fuerzas se junten en la escala de la cuerda; cero sería unificación. El mejor valor de todo el barrido es 0,96: GW1 con M_K = 10⁸ GeV y compañeras a 3 TeV. Ahí el protón pide 10¹² GeV, así que no se puede sumar a los demás aciertos.

En GW1 y GW1L hay además un problema de sabor: a M_K = 10¹⁶ el top y el bottom caen en familias distintas (V_tb ≈ 0) y las familias ligeras quedan casi sin masa.

**Elegido frente a reproducido.** Elegidos: el conjunto de campos, el tamaño de partida de los vevs, la masa de K y la de las compañeras; más todos los coeficientes supuestos. Reproducido sólo en orden de magnitud: el bottom, después de elegir la masa de K. Predicho y confirmado: nada.

## 4. T3 no es rígido: qué cambia si crecen los planos

La dirección en que crece un plano fijo es la de un par de campos neutros con momentos opuestos, (p, −p). En T3 la rotura de B−L ya está hecha con uno de ellos: v3 y vb2. También lo son A2 con K23 y A1 con K13. **Encender un neutrino en estos puntos ya es hacer crecer un plano.**

| Conjunto | Pares ortogonales de la clase de v3 y vb2 que conservan la simetría |
|---|---|
| T3 sin restricciones | 6 |
| GH1 (tres de los 14) | 4 |
| GU1 | 3 |
| GW1 | 4 |
| GV1, GV2, GV3, GX1 | 5 |

- **No cambia** qué acoplos están prohibidos, siempre que el par que crece respete la simetría. La respuesta negativa para GH1 vale también a lo largo de esas direcciones, porque añadir vevs no crea simetrías.
- **Cambia** todo lo que es un tamaño: los acoplos dejan de valer exactamente g, y se mueven las masas de los pares, la mezcla M_K / M_d y los umbrales de las fuerzas.
- **No está fijado** el tamaño de los planos a este orden. Las cifras de la sección 3 valen en el punto y no son predicciones de T3.

No calculé cómo se desplazan esas cifras al crecer un plano.

## Límites

- La exclusión de la sección 1 se refiere a simetrías de orden 2 y 3 heredadas de las cargas de T3. No cubre ceros accidentales ni cancelaciones entre coeficientes.
- En la sección 3 resolví 32 conjuntos: 28 de los 46 con bottom de grado 7 o menos y 4 de grado mayor. Los demás de los 239 podrían comportarse de otro modo.
- El cierre con dos simetrías de orden 3 supone que ningún par u, d o e quede sin masa en W, y que el paréntesis de la ecuación F no se anule.
- D = 0 se comprobó sólo para los generadores que conmutan. Es una condición necesaria, así que basta para excluir.
- «Sin término a grado 12» depende del tope de productos probados en cada ecuación.
- El fallo de las fuerzas va a dos bucles y sin umbrales de la cuerda.
- La escala de las compañeras supone una sola masa para todas.

## Títulos propuestos para el registro

- R8520 (`symbolic`): Every order-2 symmetry of T3 leaves W neutral, so residual R symmetries of order 2 do not exist; order 3 gives a Z3 R symmetry
- R8521 (`symbolic`): The 14 stored GH1-type sets of T3 keep exactly one residual symmetry of order 2 or 3, a Z3 R symmetry that allows both u d d and Q d L
- R8522 (`symbolic`): Switching off any single vev of the 14 GH1-type sets creates no new residual symmetry
- R8523 (`symbolic`): In GH1 the sextet partners force two light d quarks into the class for which u d d is allowed; removing them needs a further sextet–sextet mass
- R8524 (`symbolic`): In T3 without extra u, d or e pairs a Z3 R symmetry alone never forbids u d d while keeping top, bottom and pair masses; Z3R x Z2 and Z3R x Z3 can
- R8525 (`symbolic`): A Z2 that forbids u d d with top, bottom and pair masses kept needs at least 24 vevs of a GH1-type set switched off
- R8526 (`symbolic`): Of 542 stored T3 sets with cubic top and no extra u, d, e pairs, 239 forbid u d d in W to all orders and none forbids both u d d and Q d L
- R8527 (`numerical`): Points of T3 with residual Z3R x Z2 solve F = D = 0 to degree 7 with the hidden group broken, but keep unfixed directions (assumed coefficients above cubic)
- R8528 (`numerical`): When only W forbids u d d in T3, Kähler masses restore it in proportion to M_K / M_d
- R8529 (`numerical`): With two neutrino vevs u d d is absent from W and K, but in the solved points an extra d pair stays light and its exchange breaks the proton bound
- R8530 (`numerical`): At the best points with u d d forbidden in W the proton still needs partners above 3.6e11 GeV and the forces miss by more than 4
- R8531 (`numerical`): Late F equations to degree 12 leave 5 equations without a term at GU1 and 4 at GW1
- R8532 (`symbolic`): The B-L breaking pair of T3 is a plane-growth direction; 3 to 5 orthogonal growth directions keep the residual symmetry of each solved point

- R8533 (`symbolic`): All 592 Z3R x Z3 charge patterns of T3 that forbid u d d in W with top, bottom and u, d, e masses kept also forbid it in K; 8 of them forbid Q d L in W and K too
- R8534 (`symbolic`): Over all 3^9 hidden lifts, only 8 of those patterns give a mass to every pair, none of them forbids Q d L, and D = 0 leaves 16 vev sets
- R8535 (`symbolic`): In each of those 16 sets a cubic F equation a b (1 + plane pairs) = 0 switches off a field needed for the u and e masses, so Z3R x Z3 gives no vacuum unless the bracket vanishes at finite plane size

Quedan libres R8536–R8539.


## Siguiente paso exacto

Repetir con Z3 R × Z2 el mismo recorrido completo que cerró Z3 R × Z3. El script `t3_gh1_two.py` ya hace los pasos; falta el levantamiento módulo 2. Hay que recorrer los 256 patrones con todas las combinaciones del grupo oculto, no sólo los conjuntos guardados, y quedarse con los que den a todos los pares d una masa de W de grado 5 o menos con dos neutrinos encendidos. Si no sale ninguno, esta salida queda cerrada en T3 para simetrías de orden 2 y 3.

## Comprobaciones y archivos

- Prueba: `pytest -o addopts="" agents/opus-5.5-high/scripts/t3_gh1_test.py`, 6 pruebas pasadas en 57 s. Cubre la simetría residual en dos de los 14 conjuntos, W neutro en orden 2, la parte abeliana de D y los permisos de u d d en GU1 y GW1, la proporción con la masa de K y el cierre de uno de los 16 conjuntos con dos simetrías de orden 3. No cubre las fuerzas ni las ecuaciones tardías.
- Scripts: `t3_gh1_rules.py` (simetrías y patrones), `t3_gh1_two.py` (dos simetrías de orden 3, recorrido completo), `t3_gh1_points.py` (puntos, ecuaciones tardías, planos), `t3_gh1_test.py`.
- Datos: `data/t3_gh1_rules.json`, `data/t3_gh1_two.json`, `data/t3_gh1_stored.json`, `data/t3_gh1_points.json` (puntos, acoplos y fuerzas).
- El recuento de los conjuntos guardados y el mínimo de 24 vevs salieron de scripts de trabajo que no están en el repositorio. El primer resultado está en `t3_gh1_stored.json`.

## Línea del mapa

T3-GH1: **descartado** como salida por simetría. Ninguna simetría de orden 2 o 3 prohíbe u d d en sus 14 conjuntos, dos de orden 3 no dejan vacío, y una de orden 3 con otra de orden 2 no ha dado un punto viable.
