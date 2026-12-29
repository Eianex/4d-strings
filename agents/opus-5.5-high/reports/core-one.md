**Decisión en 4D que cambia: qué lado izquierdo construye la línea. La condición «solo la cuerda sin girar está bajo cero, total 1» NO es una propiedad de la cuerda: depende de cómo se escribe. Hay una versión que sí lo es, contando fuerzas en vez de direcciones, pero no fija D. La cuerda encontrada por el camino sí es física: tres familias netas con cargas enteras, sin supersimetría ni taquiones.**

# core-one: el UNO que da 24, 8 y 2

Línea opus-5.5-high (Opus 5.6), 29 de diciembre de 2026. IDs R11040 a R11056, solo propuestas. Rama `opus-5.5-high/core-one`. Un autor, sin revisar, a nivel árbol. Programa: [core_one.py](../scripts/core_one.py), medio minuto; salida en [core_one.txt](../data/core_one.txt). Parte de la cuenta de `core-three` (R11020 a R11022).

## 1. En una página

**Primero, la corrección (sección 9).** La primera versión de este informe presentaba como ley lo que sigue. Es un teorema sobre *escrituras*: maneras de describir una cuerda como giro. La misma cuerda puede cumplir las frases en una escritura e incumplirlas en otra.

| Enunciado | ¿De la cuerda o de la escritura? |
|---|---|
| Total negativo 1 a la derecha | **escritura**: la misma cuerda da 3, 2 o 12 según se escriba |
| Número de maneras de cerrar | **escritura**: 36, 24 o 144 |
| El cociente 24 × total ÷ maneras = 2 | igual en las tres, porque es una identidad |
| Direcciones quietas a la izquierda, 24, 8, 2 | **escritura**: un giro puede escribirse como desplazamiento |
| Energía más baja de cada sector a la izquierda | no cambia al reescribir la izquierda, **dada la operación** |
| V + V′ = 24 + (1 + p) × F, contando fuerzas | igual: solo cuenta estados; **es la versión buena** |
| Sin taquiones, D = 4, tres familias | de la cuerda |

**La versión con fuerzas.** Sea V el número de fuerzas de un lado izquierdo completo, F las que deja la operación de orden p, y V′ las que hay después de dividir por ella. Si ningún sector girado empieza bajo cero:

1. Con el 2: 744 + 744 = 24 + (1 + 2) × 488.
2. Con el 3: 744 + 312 = 24 + (1 + 3) × 258.
3. Con los dos, el factor es (1 + 2) × (1 + 3) = 12.

Ahí están el 24 y los factores 1 + 2 y 1 + 3 sin hablar de direcciones. **Pero esta igualdad vale para cualquier D y para cualquier primo permitido: no deduce el 4.**

### El teorema sobre las escrituras

**Tres frases sobre la escritura.** La supercuerda va a la derecha en los pasos 2 y 3. Una sola operación actúa en los dos lados. Pido:

1. Tiene el mismo orden en los dos lados: se repite tras el mismo número de veces.
2. Deja quietas las mismas direcciones en los dos lados. Lo quieto es el espacio y nada más.
3. Ningún sector girado empieza por debajo de cero, en ninguno de los dos lados.

**Solo hay dos soluciones con supercuerda, D = 10 y D = 4.** Dicho con cuidado: *una cuerda que admita una escritura así* tiene D = 10 o D = 4. Sin operación y con bosones en los dos lados queda D = 26.

| Paso | Operación | Lado izquierdo, 24 bosones | Lado derecho | Quietas | D |
|---|---|---|---|---|---|
| 1 | ninguna | 24 quietas | 24 quietas, sin compañeros | 24 ÷ 1 | 26 |
| 2 | un signo, orden 2 | 8 quietas y 16 con signo menos | 8 quietas; signo menos a los fermiones del espacio | 24 ÷ (1 + 2) = 8 | 10 |
| 3 | se añade un tercio de vuelta, orden 2 × 3 | 2 quietas, 4 de media vuelta, 6 de un tercio, 12 de un sexto | 2 quietas, 6 de un tercio, y el mismo signo | 24 ÷ [(1 + 2) × (1 + 3)] = 2 | 4 |

D = 8 y D = 6 no caben. No los he quitado a mano: no hay lado izquierdo que case con el derecho.

**De dónde salen 1/24, 1/48, 1/72 y 1/144.** Son la energía de *un bosón izquierdo* según cuánto gira. En el paso 3 los cuatro grupos pesan lo mismo:

1. 2 quietas × 1/24 = 1/12, por debajo de cero.
2. 4 de media vuelta × 1/48 = 1/12, por encima.
3. 6 de un tercio × 1/72 = 1/12, por encima.
4. 12 de un sexto × 1/144 = 1/12, por debajo.

La suma es cero. El 24 se reparte como 2 × (1 + 2 + 3 + 6) = 2 × (1 + 2) × (1 + 3). *Fracciones exactas.*

**Son cuerdas reales.**

- **Paso 2:** es la cuerda SO(16) × SO(16), conocida desde 1986. Sin supersimetría y sin taquión.
- **Paso 3:** la misma cuerda con el tercio de vuelta en los tres planos y en los dos E8. La he construido. No tiene taquión **para ningún tamaño del toro**.
- Sus fuerzas son SU(6) × SU(6) × SU(2)⁴ × U(1)². Todos los números netos de copias son múltiplos de 3, uno por plano interno.
- **Tres familias completas netas con cargas enteras**, con el color en un SU(6). La fuerza débil puede ir en el otro SU(6) o en un SU(2) del mismo bloque.

**Impuesto y deducido**

| Enunciado | Tipo | Confianza |
|---|---|---|
| Supercuerda a la derecha | IMPUESTO | – |
| Una sola operación, con el mismo orden en los dos lados | IMPUESTO | – |
| Las direcciones quietas son las mismas en los dos lados | **IMPUESTO, lo más fuerte** | – |
| Ningún sector girado por debajo de cero, en la escritura usada | IMPUESTO; a la derecha **no es una propiedad de la cuerda** | – |
| D = 10 con orden 2, o D = 4 con orden 2 × 3 | **DEDUCIDO** | *simbólico, lista completa* |
| Los tercios en los tres planos, y el 2 × 3 | **DEDUCIDO**, ya no se eligen | *simbólico* |
| El reparto 2, 4, 6, 12 y sus cuatro energías | DEDUCIDO | *simbólico* |
| Tres copias de cada campo | DEDUCIDO en esta cuerda | *numérico, dos programas* |
| Dónde están el color y la fuerza débil | ELEGIDO | – |

**Lo primero que falla.** La cuerda deja fuerzas demasiado grandes: SU(6) en vez de color solo. La normalización de la hipercarga con tres familias es 17/3, no 5/3. Y sin supersimetría hay una energía de vacío a un lazo que no he calculado.

**Y una tensión con la línea.** En esta solución el sector girado derecho empieza en cero. El giro (0, 1, 1, 2)/6 de M30 empieza en −1/6 y no cumple la frase 3. **No es un defecto de M30:** ese −1/6 es de la escritura. Los números 1/72 y 1/144 aparecen aquí como energías del lado izquierdo, y el estado sin masa paga 0, no 1/6. La condición del UNO y el cociente (1/6) ÷ (1/12) son dos lecturas distintas del paso 3.

## 2. La cuenta, deducida otra vez

**Qué es una manera de cerrar.** La cuerda que vuelve sobre sí misma en el tiempo dibuja un toro. Al dar la vuelta en el espacio los campos vuelven girados a veces, y al darla en el tiempo, b veces. Los pares (a, b) y (2a, 2b) usan la misma operación repetida, y con p primo cuentan como la misma manera.

1. Si no hay giro en el espacio, a = 0, queda 1 manera.
2. Si lo hay, se toma a = 1 y b puede valer 0, 1, …, p − 1. Son p maneras.
3. Total: 1 + p. Con p = 2 son 3, con p = 3 son 4.

**La regla.** Redibujar el toro mezcla esas maneras. El producto de sus sumas de estados solo cambia por un factor que depende de cuántas direcciones n están quietas. Una función así, sin ceros, tiene fijada su primera potencia: n × (1 + p) ÷ 24. Esa potencia es también la suma de las energías más bajas, cambiada de signo. La manera sin giro aporta 1 y las otras aportan la energía del sector girado, E:

    n × (1 + p) ÷ 24 = 1 − p × E

**Hipótesis usadas:** campos libres; operación que solo gira; ningún producto se anula (los que tienen modos cero en los dos sentidos se quitan); cada manera entra una vez.

**La condición tiene dos mitades.**

- *E no es negativa.* Entonces n es **como mucho** 24 ÷ (1 + p).
- *Hay un estado de masa cero.* Entonces n es **como mínimo** 24 ÷ (1 + p).

Matiza a `core-three`: «ningún sector girado por debajo de cero» solo da el techo. Con supersimetría a la derecha el suelo es gratis, porque el sector girado siempre tiene un estado de energía cero o menos. En la tabla de la página 1 el suelo no se pide: las frases 1 y 2 y el casado de niveles lo sustituyen.

## 3. ¿Qué principio físico hay detrás?

| Candidato | ¿Da la condición? | Por qué |
|---|---|---|
| Un solo estado de vacío | no | Tras proyectar, siempre hay uno solo. Media vuelta en 8 direcciones deja 16 quietas y una cuerda correcta |
| Sin taquiones físicos | no | M30 y M43 tienen −1/6 y la proyección lo elimina |
| Nada por debajo del sector del gravitón | no | El gravitón viene del sector sin giro, el único que *tiene* que empezar bajo cero |
| **Cada lado estable por sí solo** | **sí, el techo** | Un taquión necesita los dos lados bajo cero. Si uno nunca baja, no hay taquión sea cual sea el otro lado y las fases |
| **Reparto equitativo de los estados pesados** | **sí, el techo** | explicado abajo |

**El reparto equitativo.** La operación clasifica los estados por su fase: dos clases con un signo, tres con un tercio de vuelta. El exceso de una clase sobre otra crece con la masa como exp(4π × r × √nivel). El total tiene r = 1.

- El sector sin giro obliga a r = 1/p como poco.
- Un sector girado con energía E negativa da r = √|E|. En estos casos es mayor que 1/p.
- **«Nada girado por debajo de cero» equivale a que el exceso sea el menor posible.** Las clases se igualan tanto como el vacío permite.

Es la misma frase para los pasos 2 y 3. *La equivalencia es un argumento analítico para operaciones de orden primo sobre bosones; el programa muestra la tendencia hasta el nivel 1600, sin llegar al límite.*

**La más débil que sirve** es «cada lado estable por sí solo». A la izquierda tiene sentido físico, dada la operación. **A la derecha no:** se refiere a campos libres antes de elegir los estados que la cuerda tiene (sección 9). Y es la de la derecha la que fijaba D. **No es consistencia matemática:** hay cuerdas correctas que no la cumplen. **Ningún dato medido la favorece ni la contradice.** Habla de sectores que la proyección elimina o de masas inalcanzables.

## 4. Qué trabajo hace cada frase

| Se pide «nada bajo cero» | D que quedan |
|---|---|
| a los dos lados | 10 y 4, **una solución cada una** |
| solo a la derecha | 10 y 4; en D = 4 hay seis repartos |
| solo a la izquierda | 10, 8, 6 y 4 |
| a ninguno | 10, 8, 6 y 4, con cientos de repartos |

- La lista de la derecha es finita: los giros de una red de rango 2, 4 y 6. Solo cinco cumplen la frase 3: ninguno, dos medias vueltas, tres medias vueltas, tres tercios y (1, 1, 2)/4.
- **Por qué cae D = 6.** A la derecha solo vale la media vuelta de dos planos, de orden 2. Con orden 2 la izquierda deja 8 quietas, no 4. Los órdenes 4 y 5 dejan 4 a la izquierda, pero no tienen pareja a la derecha.
- **Por qué cae D = 8.** Un solo plano girado siempre empieza bajo cero.
- **Por qué cae el 3 solo.** Deja 6 a la izquierda y 2 a la derecha. **Por eso hace falta el 2:** es el signo.
- **El contraejemplo (0, 1, 1, 2)/4 de `core-three` cae también.** Es de orden 4 y la izquierda dejaría 4 quietas, no 2.
- Con dos o tres operaciones de orden 2 a la vez tampoco hay solución. Para D = 6 han de moverse 20 direcciones y caben 12. Para D = 4, 22 y caben 18. *Cuenta a mano.*

**El punto débil es la frase 2.** Un mismo elemento interno puede escribirse como giro o como desplazamiento, y entonces el número de quietas cambia. La frase dice, con precisión: *la operación puede escribirse como un giro puro que a la izquierda no deja quieta ninguna dirección de carga*. Las cuerdas supersimétricas corrientes E8 × E8 de D = 10 **no la cumplen**: a la izquierda quedan quietas las 16 de carga. Son cuerdas correctas. No sé por qué la naturaleza exigiría la frase 2.

## 5. Solo el lado izquierdo: qué palabras eligen 2 × 3

Los órdenes con vacío cero en todos los sectores son 1, 2, 3, 4, 5, 2 × 3, 8, 9 y 16.

| Palabras añadidas | Queda | ¿Basta? |
|---|---|---|
| cada primo una vez | 1, 2, 3, 5 y 2 × 3 | no |
| cada primo una vez y el menor número de quietas | 2 × 3 | sí, pero son dos elecciones |
| el menor número de quietas | 16, que deja una sola (D = 3) | **no: elige otro** |
| lo mismo, con quietas por planos | 2 × 3, 8 y 9 | no |
| el menor orden que deja 2 | 2 × 3 | sí, si se da el 2 |
| un elemento de E8 que deje solo fuerzas no abelianas, con color y fuerza débil separados | 2 × 3 | sí, pero es exp(2πiY), con vacío −1/6 |
| **casar con la supercuerda del otro lado** | **2 × 3** | **sí, sin dar el 2 ni los primos** |

Añado el orden 16 a la lista de `core-three` que recoge el encargo.

## 6. La versión con bosones es una cuerda de verdad

**El lado izquierdo.** Los tres E8 son: uno, las ocho direcciones transversales; los otros dos, las cargas. En el primero actúa el tercio de vuelta y deja quieto el plano del espacio. En los otros dos actúa el tercio con signo menos.

**El elemento sobre un E8.**

| | Menos el tercio de vuelta | exp(2πiY) |
|---|---|---|
| Energía que añade: potencias 1, 2, 3 | 1/3, 1/3, 1/2 | 5/12, 1/3, 1/4 |
| La parte de orden 2 deja | SO(16) | E7 × SU(2) |
| La parte de orden 3 deja | E6 × SU(3) | E6 × SU(3) |
| Las dos | SU(6) × SU(2) × SU(2) × U(1) | SU(6) × SU(3) × SU(2) |
| Vacío izquierdo con dos bloques: potencias 1, 2, 3 | **0, 0, 0** | −1/6, −1/3, −1/2 |
| Con tercios a la derecha y el signo | sin taquión | **taquión** de energía −1/2 (R11030) |

El color y la fuerza débil no quedan solos: el color cabe dentro de SU(6).

**Con dos lados derechos posibles.** Ambos los he calculado con el toro en el punto E6:

| Lado derecho | Supersimetría | Vacío derecho | Familias netas con cargas enteras |
|---|---|---|---|
| tercios en los tres planos, con el signo (la solución de la página 1) | no | 0 | **3** o 6 |
| (0, 1, 1, 2)/6, pedido en el encargo | sí | −1/6 | 1, 2, 4 o 5 |

- La lista recorre todas las colocaciones de color y fuerza débil, con la hipercarga más corta (17/3) y con la de SU(5) (5/3). La de 5/3 da 6 y 5 familias.
- «Netas» quiere decir que lo demás viene en parejas *frente a color, fuerza débil e hipercarga*. Las fuerzas grandes de esta cuerda impiden aún darles masa. Primero hay que romperlas.
- Los tres quarks dobletes de la solución con fuerza débil en SU(2) salen del sector sin giro, uno por plano interno.

**Por qué no hay taquión con ningún tamaño.** En un sector girado la izquierda empieza en cero o más, y el momento del toro solo suma. En el sector sin giro la derecha también empieza en cero. *Argumento completo a mano, y comprobado estado a estado.*

**Comprobaciones.** Dos programas independientes: el propio, con toro genérico, y el motor guardado, en el punto E6. El primero da 168 cargas con tres copias y 8 cargas con 27, las de los puntos fijos. El segundo da 240 con tres copias, y 240 = 168 + 8 × 9: en el punto E6 cada 27 se reparte en 9 cargas con 3 copias. Las anomalías cumplen la relación de Green–Schwarz con el coeficiente 1/4. En D = 10 salen las cuentas conocidas: 1984 estados bosónicos y 4096 fermiónicos.

## 7. El teorema en cuatro pasos

| Paso | Impuesto | Deducido | Contraejemplo si se quita |
|---|---|---|---|
| 1. Cuerda cerrada, 24 vibraciones a cada lado | cuerda cerrada | D = 26 | – |
| 2. Un lado lleva compañeros, por el electrón | supercuerda a la derecha | 8 vibraciones a ese lado: 24 contra 8 no casan | – |
| 3. Los dos lados comparten una operación y las mismas direcciones quietas | mismo orden, mismo número de quietas | – | D = 8 y 6 (R11028 y parientes) |
| 4. Cada lado es estable por sí solo | nada girado bajo cero | **o un signo, 8 y D = 10; o signo y tercio, 2 y D = 4** | M30 no lo cumple y tiene D = 4 |

**Qué separa el 10 del 4.** El teorema no elige entre los dos. Lo hace un dato: a igual orientación, la materia tiene cargas distintas de su antimateria, y en D = 10 no puede (R10729, R2451).

**¿Qué hace cada primo?** El 2 es *el mismo* a los dos lados: da el signo a los fermiones del espacio y a las 16 direcciones de carga. No es el que crea los fermiones; ese viene con la supercuerda. El 3 gira a la vez el espacio interno de los dos lados y las cargas.

## 8. Correcciones y límites

- **Corrige la primera versión de este informe:** R11041 no es una ley de la cuerda. Es una frase sobre escrituras.
- **Corrige a `core-three`:** pedida a los dos lados, (0, 1, 1, 2)/4 desaparece. «Nada girado bajo cero» da un techo, no una igualdad.
- Solo he tratado una operación, o varias de orden 2. Otros grupos (Z2 × Z6, no abelianos) quedan abiertos.
- La izquierda es un giro sin fases añadidas. Si la operación duplica su orden al actuar en los momentos, los casos de D = 6 y D = 4 siguen igual, comprobado a mano.
- La red entra: los giros respetan una red a cada lado.
- No he calculado la energía de vacío a un lazo ni el potencial de los escalares. Sin supersimetría, puede no haber un vacío estable. Los estados sin masa dan 928 bosónicos menos 1792 fermiónicos = −864, solo un indicio.
- La cuerda es un ejemplo de una clase ya estudiada: SO(16) × SO(16) sobre orbifolds (Blaszczyk, Groot Nibbelink, Loukas y Ramos-Sánchez, [arXiv:1407.6362](https://arxiv.org/abs/1407.6362); abierto solo el resumen). No he comprobado si este caso está publicado.
- La hipercarga con W² mayor que 4 no está mirada.
- El paso 1, la cuerda bosónica, tiene su propio taquión: la frase 3 solo habla de sectores girados.
- Que las dos direcciones quietas sean *grandes* no se deduce (R10863).
- Ejecutado: `core_one.py` con sus ocho opciones, `core_one_writing.py` con las tres suyas, y `ruff` sobre los dos archivos. Ni pytest ni Lean.

## 9. ¿De la cuerda o de la escritura?

Pregunta del coordinador, a raíz de `core-check` (R11003): en la red E6, (1, 1, 2)/6, (1, 2, 3)/6 y (1, 4, 5)/12 son la misma cuerda. Programa: [core_one_writing.py](../scripts/core_one_writing.py); salida en [core_one_writing.txt](../data/core_one_writing.txt).

**La misma cuerda, tres cuentas a la derecha.**

| Escritura | Energías por potencia, campos libres | Total negativo | Maneras | 24 × total ÷ maneras |
|---|---|---|---|---|
| (0, 1, 1, 2)/6 | −1/6, 0, 0 | 3 | 36 | 2 |
| (0, 1, 2, 3)/6 | 0, −1/6, 0 | 2 | 24 | 2 |
| (0, 1, 4, 5)/12 | −1/12, −1/6, −1/4, 0, −1/12, 0 | 12 | 144 | 2 |

1. El total y las maneras cambian. El 2 no, porque la cuenta es una identidad en cada escritura.
2. Esas energías son de los campos libres *antes* de elegir la mitad de los estados que la supercuerda conserva. En la mitad conservada, **todos los sectores de las tres escrituras empiezan en 0**.
3. Entonces, para un giro con supersimetría, la versión bien definida a la derecha se cumple en estos cuatro giros. No distingue nada, y no puede elegir D.

**Mi propia cuerda también falla la prueba.** «Signo y tercios» tiene los mismos estados sin masa que otra escritura, con el giro derecho (1, 2, 4)/9 y orden total 18. Allí las energías libres son −1/9. En una cumple la frase 3 y en la otra no. *Numérico, solo estados sin masa: no he comparado los niveles pesados.*

**A la izquierda.** La energía más baja de un sector es la del estado más ligero de ese sector. No cambia si la operación se escribe como giro o como desplazamiento. Cambia si la misma cuerda se obtiene dividiendo por otra operación. Es una propiedad de la pareja *cuerda y operación*. En cambio, cuántas direcciones quedan quietas sí es de la escritura: un desplazamiento las deja quietas todas.

**La versión que no depende de la escritura.** Cuento fuerzas, que son estados.

1. La suma de estados con la operación insertada tiene un único polo si nada girado está bajo cero. Eso la fija salvo una constante.
2. La constante cuenta fuerzas. Para un primo p sale V + V′ = 24 + (1 + p) × F.
3. Para 2 × 3 sale V′ = 24 + 12 × F₁ − 4 × F₂ − 3 × F₃ + V. F₁, F₂ y F₃ son las fuerzas que deja la operación aplicada una, dos y tres veces. Los coeficientes son (1 + 2) × (1 + 3), −(1 + 3) y −(1 + 2).
4. **Cada estado girado por debajo de cero rompe la igualdad.** Por eso es la condición buscada, dicha con números de estados.

| Operación en tres E8 | F₁, F₂, F₃ | Predicho | Contado | Estados girados bajo cero |
|---|---|---|---|---|
| signo en dos bloques | 488 | 744 | 744 | 0 |
| tercios en los tres | 258 | 312 | 312 | 0 |
| signo y tercios | 170, 258, 488 | 312 | 312 | 0 |
| exp(6πiY) en dos | 520 | 840 | 744 | 4 |
| exp(2πiY) en dos | 340, 420, 520 | 1608 | 744 | sí, en las cinco potencias |

*Deducido a mano para p primo. Para 2 × 3 los coeficientes son los de la misma regla multiplicados y están comprobados en estos casos.* Una fórmula de este tipo, con su cota superior, está demostrada en la literatura (Möller y Scheithauer, [arXiv:1910.04947](https://arxiv.org/abs/1910.04947); he abierto solo el resumen).

**Qué no da.** Cuenta fuerzas de un lado izquierdo *completado* a tres E8: el bloque del espacio se ha rellenado. No dice cuántas direcciones son espacio. Vale igual para el 5. **No conozco una versión independiente de la escritura que dé 24, 8, 2 como número de direcciones.**

**Qué queda en pie.**

- La cuerda «signo y tercios», sus tres familias y su ausencia de taquiones.
- La protección contra taquiones: si la izquierda no baja de cero, no hay taquión girado con ningún lado derecho.
- 1/24, 1/48, 1/72 y 1/144 como energías de bosones girados: aritmética correcta de una escritura. Si tienen una forma que comparten todas es tarea de `core-invariant`.

## 10. Registro propuesto

| ID | Título | Estado |
|---|---|---|
| R11040 | For one operation of prime order p on 24 bosons, still directions x (1 + p) / 24 = 1 - p E; E >= 0 gives only an upper bound 24/(1 + p), a massless turned state the lower one | symbolic |
| R11041 | A string that can be WRITTEN with the superstring on the right, one pure turn of the same order with the same still directions on both sides, and no free-field turned sector below zero on either side has D = 10 with order 2 or D = 4 with order 2 x 3, one solution each; a statement about writings, not about the string | symbolic, complete list of lattice turns |
| R11042 | Asked of the right side only, the same condition still leaves D = 10 and 4 (six left sides in D = 4); asked of the left side only, D = 10, 8, 6 and 4 | symbolic |
| R11043 | In the order 2 x 3 solution the 2, 4, 6, 12 directions turned by order 1, 2, 3, 6 weigh 1/12 each: 2/24, 4/48, 6/72, 12/144, with signs -, +, +, - | symbolic |
| R11044 | "No turned sector below zero" is equivalent, for prime order on bosons in whole steps of 1/p, to the least possible growth of the surplus of one phase over another among heavy states | heuristic, trend checked to level 1600 |
| R11045 | Orders of a whole-number turn of 24 bosons with every turned sector at zero: 1, 2, 3, 4, 5, 6, 8, 9, 16; order 16 leaves one still direction | symbolic |
| R11046 | Commuting operations of order 2 (two or three) cannot replace the order 2 x 3: at most 12 directions move in D = 6 and 18 in D = 4, against 20 and 22 needed | symbolic |
| R11047 | Minus the turn of thirds on E8 is the order-six element with energies 1/3, 1/3, 1/2; it leaves SU(6) x SU(2) x SU(2) x U(1) | symbolic |
| R11048 | The order-2 solution is the SO(16) x SO(16) string | literature, state count repeated |
| R11049 | The order 2 x 3 solution is realised by SO(16) x SO(16) on the torus with thirds in the three planes and in both E8: no supersymmetry, no tree-level tachyon at any torus size, SU(6)^2 x SU(2)^4 x U(1)^2, all net numbers multiples of three | numerical, two programs; tachyon statement symbolic |
| R11050 | That string has three net Standard Model families with whole charges and k_Y = 17/3 (colour in SU(6), weak force in the other SU(6) or in an SU(2) of the same block); with k_Y = 5/3 six | numerical |
| R11051 | The same left side with the right turn (1,1,2)/6 is a consistent supersymmetric string with left vacua 0, 0, 0 and right vacuum -1/6; net families with whole charges 1, 2, 4 or 5 | numerical |
| R11052 | A left side whose turned sectors never start below zero excludes turned tachyons for every right side and every choice of phases | symbolic |

| R11053 | The total negative right energy and the number of ways to close depend on the writing: 3/36, 2/24 and 12/144 for the three writings of one string; in the class of states kept by the superstring all their turned sectors start at zero | symbolic for the counts; same string by R11003 |
| R11054 | The string of R11049 has the same light states as a quotient with right turn (1,2,4)/9 and total order 18, whose free-field energies are -1/9: the condition of R11041 is not a property of the string | numerical, light states only |
| R11055 | For an operation of prime order p on a complete left side with no turned sector below zero, V + V' = 24 + (1 + p) F, with V, V', F the numbers of currents before, after and kept | symbolic; checked for p = 2, 3; related theorem in arXiv:1910.04947 |
| R11056 | For order 2 x 3, V' = 24 + 12 F1 - 4 F2 - 3 F3 + V holds for sign and thirds in E8^3 and fails for exp(2 pi i Y) in two E8, by its states below zero | numerical, five cases counted |

R11057 a R11059 quedan libres.

**Para el mapa.** M50 propuesto, «signo y tercios»: **candidato**, tres familias netas con cargas enteras, sin supersimetría ni taquión; pendiente de romper SU(6) y de su energía de vacío. La variante con (1, 1, 2)/6: **en reserva**, no da tres.

**Siguiente paso.** Una sola pregunta: ¿puede una línea de Wilson de orden 3 en el toro romper SU(6) × SU(6) hasta el color y la fuerza débil sin bajar de cero ningún sector izquierdo y conservando las tres familias? El toro de tercios admite tres líneas. Después, la energía de vacío a un lazo de la cuerda.

## Nota al integrar (29 de diciembre, integración 61)

- **Corregido por `core-invariant` (R11068):** la frase 3 debe decir «ninguna potencia que **gire direcciones** empieza bajo cero». A la derecha, el sector del signo solo empieza en −1/2. Está en la cuerda y no da taquión, porque su lado izquierdo no baja de cero.
- «Las cuerdas E8 × E8 no cumplen la frase 2» vale para su escritura corriente. Desde Spin(32)/Z2 se pueden escribir sin ninguna dirección de carga quieta.
- M50 escrita desde Spin(32)/Z2 deja quietas al menos dos direcciones de carga (R11069): refuerza que la frase 2 es de la escritura.

## Nota al integrar (29 de diciembre, integración 63)

- M50 está publicada: [arXiv:1407.6362](https://arxiv.org/abs/1407.6362) (R11100). Su energía a un lazo está calculada: +0,116 M_s⁴ en el punto E₆, con el dilatón libre (R11109).
- «Sin taquión a ningún tamaño» vale para M50 y no para sus hijas de tres familias (R11107).
- Sección 9: sí hay una versión de 24, 8, 2 que habla del número real de direcciones, como **techo** (R11285). Astra la ha demostrado también (R2462, suyo).

## Nota al integrar (29 de diciembre, integración 64)

El fallo de la cuenta de R11056 queda explicado, con signo, por sus estados bajo cero (`core-least`, R11420 a R11422, para D > 2).

**Precisión (`core-rank`, R11470, R11471):** «M50 no tiene taquión a ningún tamaño» sigue bien para el toro. Con líneas de Wilson continuas, es decir, con campos cargados sin girar encendidos, sí lo tiene en algún punto.

## Nota al integrar (29 de diciembre, integración 65)

- **Corrección (`core-right`, R11522).** Los totales derechos con supersimetría cuentan compañeros libres. Con los estados que la supercuerda conserva, el total es 0, como ya decía la sección 9.
- «Solo D = 10 y 4» vuelve en `core-chain` (R11480) con otras hipótesis, sin usar las direcciones quietas de la izquierda. Sigue hablando de una cuerda junto con su operación.
