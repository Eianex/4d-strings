**Decisión en 4D que cambia: «una familia pesada y dos ligeras» no se usa como señal a favor de la ley. No sale del tercer paso: es propio de M30 y de unas pocas cuerdas de su clase. Lo que sí queda es un criterio con causa, legible en el desplazamiento, para elegir cuerdas. Hay que leerlo junto con la paridad de materia.**

# core-heavy: ¿una familia pesada y dos ligeras, por el tercer paso?

Línea opus-5.5-high (Opus 5.6), 29 de diciembre de 2026. IDs R11400 a R11410, solo propuestas. Rama `opus-5.5-high/core-heavy`. Un autor, sin revisar, nivel árbol, con supersimetría. Programa: [core_heavy.py](../scripts/core_heavy.py), unos quince minutos; salida: [core_heavy.txt](../data/core_heavy.txt). Parte de `core-lines`, `core-441`, `core-source` y `core-pairs`. Ningún rastreo nuevo.

## 1. En una página

**La idea de partida.** En el tercer paso, la materia es la parte de una fuerza mayor que la operación rompe. Hay cuatro fuerzas mayores, una por **línea**. Una masa a primer orden une un quark zurdo Q, un quark diestro u y un Higgs, y los tres tienen que salir de la misma línea.

**Paso 1. Qué hace falta para pesar.** Veo cada trozo de fuerza como una flecha. Q, u y Higgs dan masa solo si sus tres flechas cierran un triángulo. Cada una lleva un tercio de vuelta: 1/3 + 1/3 + 1/3 = 1.

**Paso 2. El Q pesado de M30.** Sale de una fuerza SU(9), que son nueve hebras. El tercio de vuelta las parte en tres grupos de tres:

        [3 de color] → [2 débiles + 1] → [3 de otro tipo] → [3 de color]

La primera flecha es Q, la segunda es el Higgs y la tercera es u. El triángulo cierra. **Hay masa.**

**Paso 3. Los dos Q ligeros.** Salen de una fuerza E6. El mismo tercio la parte en tres SU(3), y uno de ellos es el color entero. Entonces las 27 flechas con un tercio de vuelta llevan color: 18 son Q y 9 son antiquarks d. Un Higgs no tiene color. **No hay ninguna flecha para él, y no hay masa.**

**Paso 4. Por qué son uno y dos.** La otra parte de la operación, la de orden 2, decide las copias. Ese Q de E6 lleva fase 1/6 y encaja en los dos planos iguales: sale dos veces. El de SU(9) sale una vez.

**Paso 5. ¿Pasa siempre?** No. Lo he contado en las cuerdas de tres familias ya guardadas:

| Q netos que pueden pesar | 0 | **1** | 2 | 3 |
|---|---|---|---|---|
| Lista de las 441 (3388 lecturas) | 74 % | **1,4 %** | 0,9 % | 24 % |
| Lo que daría el azar | 71 % | **1,9 %** | 1,5 % | 25 % |

**Y se entiende por qué.** En casi todas esas lecturas las tres familias son las tres caras de una misma simetría oculta. Comparten línea, así que pueden pesar las tres o ninguna. **Lo que en esas cuerdas da el número tres es lo que impide el «una y dos».**

| Enunciado | Tipo | Confianza |
|---|---|---|
| Supercuerda a la derecha, red E6, giro (1,1,2)/6, desplazamiento, lectura de las cargas | IMPUESTO | – |
| Tres familias; una mucho más pesada | OBSERVADO | medido |
| Causa del pesado y los ligeros en M30: SU(9) en tres grupos frente a E6 en tres SU(3) | DEDUCIDO del desplazamiento de M30 | *a mano; comprobado por código* |
| Un mismo multiplete oculto comparte línea: 0 o 3 | DEDUCIDO | *simbólico; 2010 de 2020 lecturas* |
| «Exactamente uno» sale más que por azar | **falso** en las dos listas | *numérico* |
| «Uno pesado» es consecuencia del tercer paso | **falso** | *contraejemplos abajo* |

**Contraejemplos.** M43: mismo giro y mismo reparto 2 + 1, pero el triángulo lo tiene la pareja, y hay dos up iguales y pesados. Cuerda de exp(2πiY): pesan todos.

**Lo primero que falla.** La sospecha misma, en el primer recuento: 1,4 % frente a 1,9 %.

## 2. La causa en M30, por pasos

Las fases son las de cada trozo de la fuerza de origen. Uso solo la parte de orden 3. A, B, C y D son las líneas de `core-lines`.

**Los dos Q ligeros, línea A.** La madre es E6³ × SU(3)².

1. El color y la fuerza débil están en el mismo E6.
2. La parte de orden 3 deja SU(3) × SU(3) × SU(3). El primero es el color. El segundo contiene la fuerza débil.
3. Las 72 flechas cargadas se reparten así: 18 de fase 0, 27 de fase 1/3 y 27 de fase 2/3.
4. Las 27 de fase 1/3 son un triplete de color por nueve opciones: 6 × 3 = 18 de tipo Q y 3 × 3 = 9 de tipo d*.
5. Tres de ellas suman cero solo como Q Q d*. **Nunca aparece Q u Higgs.**
6. Q lleva la etiqueta de orden 2 de esta madre. No pertenece a la otra madre de la línea A, así que no hay otra vía.

**El Q pesado, línea D.** La madre es SO(14) × E6 × SU(9) × U(1).

1. El color y la fuerza débil están en el SU(9).
2. La parte de orden 3 deja SU(3) × SU(3) × SU(3): los tres grupos de la página 1.
3. Las 27 flechas de una vuelta son 9 + 9 + 9: 6 Q y 3 d*; 6 Higgs y 3 e; 9 u. El término es Q u Higgs.
4. Las tres hebras del tercer grupo tienen todas la carga que hace un u. Si una tuviera otra carga, daría un d y una masa de tipo down.

La parte de orden 2 rompe después esos SU(3) y quita algunos trozos. No crea triángulos nuevos.

**Matiz a `core-lines`.** La línea A tiene una segunda madre, con un SO(14). Allí sí hay flechas con las cargas de u y de Higgs up. Pero sobreviven con la mano contraria: son el antiquark u y un doblete de tipo leptón. La conclusión no cambia.

## 3. La condición sobre el desplazamiento

Sea F el factor de la fuerza de origen donde está Q. Miro cómo lo parte el orden 3.

| Corte de F | ¿Cierran tres trozos de 1/3? | Ejemplo |
|---|---|---|
| En dos, con una sola carga | **nunca**: cada trozo lleva +1 y tres suman 3 | E6 → SO(10); SU(9) → SU(4) × SU(5) |
| En tres, con el color como un lado entero | sí, pero solo con tres trozos de color | E6 → SU(3)³, los ligeros de M30 |
| En tres, con color, débil y un tercer grupo | **Q u Higgs o Q d Higgs**, según la carga del tercer grupo | SU(9) → SU(3)³, el pesado |

*La primera fila la he comprobado con la lista completa de cortes en diez grupos, de SU(3) a E8.*

**Exactamente un Q pesado, a primer orden y por líneas, si y solo si:**

1. los tres Q netos están repartidos en más de una línea;
2. entre todas las líneas que tienen un u y un Higgs up hay un solo Q neto.

**De dónde viene cada condición.**

- **El tercio** hace las líneas. Una operación de orden 2 sola no puede: tres trozos de media vuelta suman 3/2, que no cierra.
- **El signo** decide las copias. Según la etiqueta de orden 2, un campo sale en pareja o suelto. Si el triángulo lo tiene el suelto, hay un pesado. Si lo tiene la pareja, hay dos.
- **La energía −1/6** no interviene. Depende de cómo se escriba la cuerda, y la línea no.

La relación con la ley es esa: el tercio *permite* separar familias. No dice cuál ni cuántas.

**Una regla sin fuerza de origen.** Dos campos sin masa de cargas p y q están en la misma línea si y solo si 2 p·q es entero. Coincide con las etiquetas de `core-lines` en M30 y en todas las parejas de campos de las 40 cuerdas de la lista.

## 4. El recuento en lo ya guardado

**Qué cuento.** Q netos por línea, es decir, Q menos espejos. Si en alguna línea sobran espejos, la lectura queda fuera de esta cuenta.

**Qué es el azar.** Dejo cada campo como está y barajo los nombres de las cuatro líneas, por separado para los u y para los Higgs. Son 576 casos y los sumo todos.

| Lista | Lecturas | 0 | **1** | 2 | 3 |
|---|---:|---:|---:|---:|---:|
| 441, todas | 3388 de 3909 | 2496 | **48** | 31 | 813 |
| azar | | 2410 | **66** | 50 | 862 |
| 441, un voto por cuerda (39) | | 42 % | **2 %** | 4 % | 52 % |
| azar | | 61 % | **6 %** | 6 % | 28 % |
| 441 sin ningún espejo de Q | 2151 | 1728 | **44** | 12 | 367 |
| Clase de M30 (`guarded-build`) | 290 de 334 | 123 | **86** | 62 | 19 |
| azar, si hay al menos uno | | – | **47 %** | 36 % | 17 % |

- **En las 441, «uno» sale en 3 cuerdas de 39:** filas 289, 295 y 307. En ninguna familia de cuerdas gana al azar.
- **La segunda lista está elegida de antemano** por tener una masa up. Por eso no es una muestra neutral. Aun así, «uno» es el 30 %, por debajo del 47 %.
- **Dónde están los tres Q.** En las 441, en una sola línea en 3209 lecturas de 3388. Si cada uno cayera por su cuenta, sería un 14 %.
- **La causa:** en 2010 de las 2020 lecturas de una línea sin espejos, los tres Q se cambian entre sí con una fuerza oculta sin romper, o son copias del mismo. Dos miembros de un multiplete se diferencian en la carga de una fuerza, y eso no cambia la línea.
- **Entre las 179 lecturas repartidas en varias líneas:** 48 con uno, y el azar da 66.

**«Poder» no es «tener».** Por líneas es necesario, no suficiente. En las 48 lecturas con un Q capaz, el término existe de verdad en 24.

**Con fuerzas que casan (k_Y/k₂ = 5/3) y D = 0 ya anotado:**

| De dónde | Q que pueden pesar | Resultado |
|---|---|---|
| 441, copias unidas, 96 lecturas de 12 filas | los tres, siempre | ninguna tiene el término a primer orden |
| 441, filas 289 y 295 a 5/3 | uno | ningún campo ligero une las copias, y no hay término: **no sirven** |
| M51 | uno en una línea y tres en otra; las dos los admiten | en contra de «uno» por líneas |
| **M30**, con su paridad | **uno** | una masa real |
| **M44**, con dos de sus cuatro paridades | **uno** | una masa real. Con las otras dos paridades pueden tres y hay dos |
| M43, con su paridad | dos | dos masas iguales |
| (30,0,3,64,34,1) y (54,2,53,240,4) | uno, sin fijar paridad | sin paridad guardada que lo confirme |
| (30,7,320,415,13), con su paridad | uno | dos masas: una es de una pareja de más |
| (29,0,292,285,6), con su paridad | uno | una masa real, pero k_Y = 2,67 |

**Aviso sobre el filtro.** `core-lines` proponía usar esta regla como filtro previo. Tal cual, falla. En 122 de las 123 cuerdas de la segunda lista con «cero» sí hay exactamente una masa up. El Q que pesa es uno que el recuento neto da por emparejado con un espejo. Cuál de los Q es familia y cuál es pareja de más lo deciden los valores encendidos. **El filtro solo sirve después de fijar la paridad, y ni así del todo: en 16 de las 26 cuerdas con paridad guardada, el quark pesado es de una pareja que el recuento neto quita.**

## 5. Bottom y tau

Pregunta: ¿comparten línea con el Higgs del top? Solo digo qué términos existen.

| | ¿Existe el término del bottom? | ¿En la línea del top? | ¿Existe el del tau? | ¿En la línea del top? |
|---|---|---|---|---|
| **M30** | sí, d 406 y 407 | **sí**, línea D | sí, e 352 | **no**, línea C |
| **M43** | no | – | no | – |
| 441 con top (540 lecturas) | 457 | 442 | **0** | – |
| Clase de M30 (334) | 248 | 82; azar 128 | 78 | 17; azar 31 |
| De ellas, con k_Y = 5/3 (32) | 26 | 14; azar 15 | 13 | 8; azar 5,5 |

1. **En las 441 el bottom comparte línea por una razón trivial:** usa el mismo Q que el top.
2. **En la clase de M30 no hay preferencia.** El bottom queda por debajo del azar.
3. **Bottom y tau se llevan mejor entre sí.** Cuando existen los dos (61 cuerdas), en 45 usan un mismo doblete.
4. **En M30 no lo hacen.** El bottom sale de D y el tau de C, con dobletes distintos. Es el problema que ya vio `m30-couplings`, ahora con causa: vienen de fuerzas de origen distintas.

**Frente a lo observado.** Bottom y tau pesan mucho menos que el top y más que sus hermanos ligeros. Las líneas no lo explican. Cuando los términos existen a primer orden, los tres tienen la misma intensidad. La diferencia tendría que salir de cómo se reparte el Higgs ligero, que es un dato del vacío.

## 6. ¿Qué da masa a las familias ligeras?

En M30 los Q ligeros están en A, y los u y los Higgs están en B, C y D. Con un campo oculto encendido la suma ya puede cerrar, y solo de dos formas: **los cuatro campos en las cuatro líneas distintas**, o u y Higgs juntos en B o en C y el campo oculto en A. De todos los campos ocultos permitidos solo valen siete: 176, 177, 281, 282, 379, 380 y 443. He calculado sus coeficientes exactos, y ninguna de las combinaciones permitidas es nula. El cociente con el top es del orden de 0,3 × g × √X, con g cerca de 0,7 y X el tamaño del campo oculto. Con X = 0,1 da un 7 %; con X = 0,0001, un 0,2 %. El charm es entre cien y trescientas veces más ligero que el top, según a qué energía se comparen. **Por tanto, «ligero» es natural y «tan ligero» no lo es con un solo campo:** hace falta que ese campo valga muy poco, o que los siete estén apagados y la masa llegue con dos campos (con X = 0,1, un 0,5 %). Los tres vacíos guardados de M30 tienen encendidos uno o dos de los siete. *Estimación física, sin mezclas ni la dirección del Higgs.*

## 7. Qué añade a la ley 26 → 10 → 4

| Paso | Impuesto | Observado | Deducido | Contraejemplo |
|---|---|---|---|---|
| 1. 24 ÷ 1 | cuerda bosónica | – | sin fuerzas rotas, sin familias | – |
| 2. 24 ÷ (1 + 2) | supercuerda, un signo | electrones | nada sobre familias | – |
| 3. 24 ÷ [(1 + 2) × (1 + 3)] | giro, red E6 | quarks | tres tercios cierran una masa; el signo da pareja o suelto | – |
| 4. Una pesada y dos ligeras | desplazamiento, lectura, paridad | una pesada, dos ligeras | en M30, sí, con causa | M43: dos pesadas; exp(2πiY): todas |

**Gana** una explicación física de cuándo una familia pesa, con solo tercios. **Pierde** la esperanza de que «una y dos» sea un rastro de la ley. **Señala una tensión:** en la lista de las 441 el tres sale casi siempre de una simetría entre familias, y esa simetría las trata igual.

## 8. Correcciones y límites

- **`core-lines`, siguiente paso:** el filtro propuesto descarta cuerdas buenas si no se fija antes la paridad (sección 4).
- **`core-lines`, R11348:** correcto. «La madre de los ligeros no contiene ningún u» necesita el matiz de la mano (sección 2).
- **`core-441`, R11252:** el 3209 de 3909 tiene causa: multipletes ocultos.
- El «azar» baraja nombres de líneas. No es la probabilidad de encontrar una cuerda.
- Las lecturas de una misma cuerda no son independientes. Por eso doy también un voto por cuerda.
- Quedan fuera 521 lecturas de las 441 y 44 de la clase de M30, con espejos de más en alguna línea.
- La segunda lista está preseleccionada. No permite decir con qué frecuencia sale un top en esa clase.
- La causa a mano es de M30. En las otras cuerdas he usado la regla, sin mirar cada fuerza de origen.
- D = 0 está tomado de lo guardado. No he resuelto ningún vacío, ni ajustado ninguna masa.
- El valor de charm entre top es de conocimiento general; no he abierto una fuente para él.
- Los cortes de grupos por un elemento de orden 3 son estándar. No he buscado si este criterio está publicado.
- Ejecutado: `core_heavy.py` con todas sus opciones y `ruff` sobre ese archivo. Ni pytest ni Lean.

## 9. Registro propuesto

| ID | Título | Estado |
|---|---|---|
| R11400 | M30: the light quark doublets are pieces of an E6 that the order-3 part breaks to SU(3)^3 with colour one whole factor; all its phase-1/3 pieces carry colour, so no Q u H term exists | symbolic, by hand; numerical check |
| R11401 | M30: the heavy quark doublet is a piece of an SU(9) broken to SU(3)^3 with colour, weak force and three strands of up charge in different blocks, which closes Q u H | symbolic, by hand; numerical check |
| R11402 | Three phase-1/3 pieces of a simple factor can add to zero unless the order-3 element leaves a single U(1) under which the pieces have charge one | symbolic argument; complete list for ten groups |
| R11403 | Two massless charged fields lie on the same order-3 line if and only if twice the product of their left charges is whole | symbolic; checked on M30 and on every pair of fields of 40 strings |
| R11404 | Members of one unbroken hidden multiplet share the line; in 2010 of the 2020 mirror-free readings of the 441 with one line the three net Q are such a multiplet or copies | symbolic; numerical |
| R11405 | Of 3388 readings of the 441 with defined net numbers, exactly one net Q can be heavy in 48, against 66 by shuffling the lines | numerical, complete list |
| R11406 | In the 290 preselected strings of guarded-build with defined net numbers exactly one net Q can be heavy in 86, against 47 per cent by shuffling | numerical, preselected list |
| R11407 | With k_Y / k_2 = 5/3, joined copies and defined net numbers, all 96 readings of the 441 have the three net Q on one line that allows all, and none has a first-order up term | numerical |
| R11408 | CORRECTION of scope: the line rule as a filter without matter parity rejects 122 strings that have exactly one first-order up mass, because the heavy Q belongs to a pair counted as extra | numerical |
| R11409 | In M30 the bottom term lies on the line of the top and the tau term on another; over the stored strings of that class neither prefers the line of the top | numerical |
| R11410 | In M30 one hidden value gives mass to the light Q only through seven fields, all with non-zero exact coefficients, with the four fields on four different lines or u and Higgs on one line and the value on the line of Q | numerical, complete list at four fields |

R11411 a R11419 quedan libres.

**Siguiente paso.** Buscar por qué el número tres y el «una y dos» se estorban. En la clase de M30 las familias se reparten en varias líneas (258 de 290), y ahí el tres no viene de un multiplete. La pregunta corta es qué suma por líneas da 3 en esas cuerdas: si cada línea aporta un número fijado por su fuerza de origen, 2 + 1 y 1 + 1 + 1 tendrían una causa.

**Mapa.** M30: candidato, sin cambio; gana una causa para el quark pesado. M43: candidato, sin cambio; causa de sus dos up iguales. M44: en reserva según lo guardado; con dos de sus paridades tiene un solo up pesado. M51: en reserva. Filas 289, 295 y 307 de las 441: apartadas.
