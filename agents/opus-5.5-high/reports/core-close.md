**Decisión en 4D que cambia: no podemos escribir «M56 sigue siendo de cuatro dimensiones con nuestras fuerzas enteras». Contando los campos girados, M56 tiene una vía para abrir UNA dirección más: dos campos de carga opuesta, el 289 y el 297. No tocan color, fuerza débil ni hipercarga, y respetan la paridad que protege al protón. Hay un juego de valores donde nada lo frena hasta ocho campos. En el punto de trabajo guardado, en cambio, sí hay términos que se oponen, y no está resuelto. M60 es más abierta todavía: puede abrir dos direcciones, y el trío que lo hace ya está encendido en sus dos puntos guardados.**

**La pregunta tal como venía, «¿mueven los campos girados el plano de 1/3?», tiene otra respuesta: los del sector 3 no. Pero esa no era la pregunta que decide D = 4. Un campo girado abre otra dirección, no esa.**

# core-close: ¿pueden los campos girados abrir una dirección interna?

> **Nota del 30 de diciembre de 2026, integración 75.** La pregunta vale para las cuatro cuerdas: M51 también se abre con nuestras fuerzas enteras, y M1 probablemente (R12481, R12485, R12489, R12611). Lo que abre el par de M56 es un segmento (R12605).

> **Nota del 30 de diciembre de 2026, integración 74.** **Corrección** (`core-stop`): en el punto de trabajo el par 289 y 297 ya está encendido y es una dirección libre. El término 110 · 289 del §4 es real pero no frena, y el de ocho campos 4 · 27 · 74 · 106 · 217 · 268 · 289 · 297 es cero exacto (R12441, R12442). Registrado como R12360 a R12373; un autor. R12371 y R12372 son un veredicto y una pregunta abierta.

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. IDs R12360 a R12373, solo propuestas. Rama `opus-5.5-high/core-close`. Un autor, sin revisar, nivel árbol y supersimetría exacta. Programa: [core_close.py](../scripts/core_close.py), seis órdenes; salida en [core_close.txt](../data/core_close.txt). Sigue a `core-grow` y `core-sizes`, y usa las pruebas de `origin-7`.

## 1. Una página para el propietario

**La pregunta.** En M56 hay dos direcciones que son espacio y seis que giran. `core-grow` vio que las seis siguen cerradas, pero solo miró los campos sin girar. Faltaban los girados.

**La cuenta, por pasos.**

1. **Un campo tiene dos mitades.** La izquierda lleva la carga p. La derecha dice cómo vibra en las direcciones que giran.
2. **Juntar los que comparten mitad derecha.** Así salen 17 clases en M56: 3 sin girar y 14 giradas.
3. **Pedir carga total cero.** Encender campos de una clase no cuesta energía si sus cargas suman cero. Un par: p + (−p) = 0. Un trío: p₁ + p₂ + p₃ = 0.
4. **Preguntar si eso crece.** Encender el conjunto equivale a dar tamaño a una dirección. Puede crecer sin límite solo si una ecuación entre longitudes tiene solución entera. Para el par 289 y 297 es:

        2 · a² = 2 · (b² − b c + c²)

   Con a = 1, b = 1, c = 0 sale 2 = 2. **Tiene solución: se abre una dirección.** Para el trío de `core-grow` era (a² − a b + b²) = 2 · (c² − c d + d²), que no la tiene. Por eso aquel estaba acotado.

**Lo que sale en M56, con nuestras fuerzas enteras.**

- **De las 17 clases, cinco admiten carga total cero.** Una es la ya conocida del plano de 1/3, acotada. Las otras cuatro son giradas.
- **Tres de esas cuatro quedan cerradas por la paridad del protón.** Todas necesitan un campo impar en las 192 paridades buenas. Sin esa paridad, dos de ellas abrirían dos direcciones: D = 6.
- **La cuarta queda abierta.** Es el par 289 y 297 en la mitad de las paridades y su gemelo 293 y 306 en la otra mitad. Siempre hay uno disponible. Abre una dirección: D = 5.
- **Cabe en un punto completo.** Hay un juego de 17 valores con ese par encendido, cargas equilibradas y ninguna fuerza de más sobre la materia. Hasta seis campos, ningún término frena al par.
- **Busqué el freno y no aparece en ese juego.** Los primeros términos permitidos con el par tienen siete y ocho campos, y sus coeficientes son exactamente cero.

**Comprobación a mano del 5.** El par gasta una de las 22 direcciones de carga y deja 21. Una cuerda de cinco dimensiones ofrece 26 − 5 = 21: cabe justo. Una de seis ofrece 20: no cabe. *El par solo da exactamente una dimensión.*

**Qué añade a la ley 26 → 10 → 4.** Quita una frase que parecía deducida. La ley dice cuántas direcciones quedan quietas en el punto de partida: dos. No dice que las otras seis se queden pequeñas. En M56 y en M60 tienen salida sin tocar nada de lo observado. *Que no la tomen sigue impuesto.*

| Enunciado | Tipo | Confianza |
|---|---|---|
| M56 y M60, giro solo a la derecha, supersimetría | **IMPUESTO** | – |
| Paridad que protege al protón (192 en M56) | **IMPUESTO**, por el protón observado | – |
| Color, fuerza débil e hipercarga enteros | **OBSERVADO** | – |
| Ningún campo del sector 3 mueve el plano de 1/3 | **DEDUCIDO** cerca del punto simétrico | *argumento a mano* |
| Clase por clase: qué abre y cuánto | **DEDUCIDO** | *enteros exactos*, un programa |
| El par 289, 297 abre una dirección con lo demás apagado | **DEDUCIDO** | *exacto, con la regla R8501* |
| La sigue abriendo con los 17 valores encendidos | **PROBABLE** | *nada lo frena hasta W de ocho campos; el final es argumento físico* |
| M60 abre dos direcciones, con el trío ya encendido | **DEDUCIDO** igual, con la misma reserva | *F hasta cuatro campos* |
| Dos grandes y seis no | **IMPUESTO** | – |

## 2. ¿Cómo puede un campo girado mover un plano?

*A mano. Hay tres respuestas distintas y conviene no mezclarlas.*

1. **Uno solo fija un punto.** Un campo girado vive donde el giro no mueve nada. Encenderlo redondea esa punta. Lleva carga, así que además hace falta otro que la compense.
2. **Dos juntos imitan a uno sin girar.** Un campo del sector 2 por el conjugado de otro del mismo sector tiene sector 0. Si sus mitades derechas son distintas y las cargas se diferencian en la de un campo del plano, el producto empuja al plano de 1/3. Es un efecto de segundo orden: lo desplaza. No da por sí mismo una dirección libre.
3. **Varios de la misma clase son un tamaño, visto con otros ejes.** El giro de M56 no mueve ninguna clase de la red derecha E₆. Entonces la mitad derecha de *todo* campo girado es un fermión libre (R8500). Girando los ejes, esa clase es «corriente × coordenada», igual que la de un plano sin girar. **Este es el caso que puede abrir.** La dirección que abre es otra, no la del plano de 1/3.

**Por qué el sector 3 no mueve el plano de 1/3.** Tres pasos seguidos del giro lo dejan quieto. Los campos de los sectores 0 y 3 vienen de una cuerda con el doble de supersimetría. En ella los campos del plano son de un tipo (vectoriales) y los demás de otro (hipermultipletes). Los dos tipos se equilibran por separado. Encender los del sector 3 puede quitar movimiento al plano, nunca añadirlo. *Vale mientras el paso a M56 solo quite estados y no se llegue a puntos con campos sin masa nuevos.*

## 3. M56, clase por clase (R12360 a R12364)

**Clase buscada y cota.** Los 310 campos sin masa, en sus 17 clases. Dentro de cada clase la cuenta es completa: c es el número de direcciones independientes, con todo el grupo oculto. **No están cubiertos los conjuntos que mezclan clases.**

«Nivel derecho» es la n de la ecuación n · (c² − c d + d²).

| Clases con conjuntos de carga cero | Campos sin nuestras cargas | c | Nivel derecho | Qué abre a solas | Con la paridad buena |
|---|---:|---:|---:|---|---|
| sin girar, plano de 1/3 | 16 | 1 | 2 | nada: acotada | par, pero F apaga el 25 |
| sector 2, tríos (120, 123, 247), (121, 123, 249), (122, 123, 248) con (196, 197, 246) | 10 | 2 | 2 | **dos: D = 6** | **cerrada**: 123, 196 y 246 impares en las 192 |
| sector 2, conjuntos de cinco con pesos 1, 1, 1, 1, 2 | 19 | 1 | 1 | **dos: D = 6** | **cerrada**: ningún conjunto par |
| la copia de la anterior | 19 | 1 | 2 | nada: acotada | cerrada igual |
| **sector 3, pares (289, 297), (293, 306), (294, 301), (295, 302)** | 8 | 2 | 1 | **una: D = 5** | **abierta** en las 192 |

Las otras doce clases, incluidas las tres del sector 1, no tienen ningún conjunto de carga cero con nuestras fuerzas enteras. Los dos planos de 1/6 siguen cerrados.

**Por qué el sector 3 da una y no dos.** Dos pares independientes dan 2a² + 2b² a la izquierda, contra 2(c² − cd + d²) a la derecha. Para abrir dos hace falta que el producto de los determinantes, 4 × 3 = 12, sea un cuadrado. No lo es.

**El nivel derecho.** Sale del dibujo que forman las raíces alcanzadas al cambiar de imagen: un triángulo o una estrella dan 1; un hexágono o dos triángulos dan 2. Los signos de la supercorriente se pueden tomar todos reales, y eso hace racional el plano de dos triángulos. *Simbólico, comprobado.*

## 4. ¿Lo frenan D y F? (R12365 a R12367)

**D.** El par suma cero. Se puede añadir cualquier cantidad a los dos sin tocar el equilibrio. No hay otro campo sin masa con esa carga.

**F, por pares.** Con D = 0, el término anómalo pagado y ningún término suelto hasta cuatro campos:

| Par | Paridades en que es par | ¿Cabe? |
|---|---:|---|
| 289, 297 | 96 | **sí, en las 96** |
| 293, 306 | las otras 96 | **sí, en las 96** |
| 294, 301 | 96 | no, demostrado por el programa |
| 295, 302 | 96 | no, demostrado por el programa |

**Un juego completo.** Pido más: que el par no aparezca en ninguna ecuación F.

- *Hasta cuatro campos:* 15 valores, el mínimo de esa clase. Ningún término en ninguna F. Le queda un término suelto de seis campos, en la ecuación del 294, sin el par.
- *Hasta seis campos:* 17 valores: 27, 46, 74, 103, 106, 112, 121, 129, 164, 194, 257, 263, 266, 267, **289, 297**, 309. Queda una sola ecuación con términos, la del 260, y tiene dos: 46 · 121 · 267 y 103 · 106 · 129. *Pueden cancelarse; no he calculado sus coeficientes.*

En los dos, D = 0 con error menor que 10⁻¹² y ninguna fuerza U(1) queda sobre la materia. **No he pedido las masas:** la paridad las permite todas, pero este juego no está probado como nuestro mundo.

**¿Lo frena un término más largo?** Listé los términos permitidos con el par y miré si su coeficiente es cero. Se usa el programa exacto de `core-ratio56`: si en algún orden de los campos todas las piezas se cancelan, es cero.

| Valores encendidos | Términos con el par | Coeficiente |
|---|---|---|
| los 17 | F del 186, siete campos: 1 | **cero exacto** |
| los 17 | W, ocho campos: 2 | **cero exacto los dos** |
| los 27 guardados y el 289 | W, ocho campos: 289 · 297 · 4 · 27 · 74 · 106 · 217 · 268 | *no se ve que sea cero* |
| los 27 guardados y el 289 | F, tres campos: 110 · 289 en la del 186 | distinto de cero |
| los 27 guardados y el 289 | F, cinco y seis campos: 14 | 9 son cero, 5 no se ve que lo sean |

«No se ve que sea cero» quiere decir que no se cancela en los órdenes probados; no he hecho la integral. Con los 17 valores, el par sigue libre hasta W de ocho campos. *Más allá no he mirado.*

**En los puntos guardados de M56 no es gratis.** El par es par en los tres que miré: 27, 21 y 15 valores. En los tres, encenderlo entero mete el término 110 · 289 en la ecuación del 186, o su equivalente. Las reglas permiten otros dos de cinco campos, que son cero. Habría que mover los demás valores para compensar. *Sin resolver.* Que el punto de trabajo esté frenado es posible; que lo esté la cuerda, no.

## 5. M60, la misma cuenta (R12368 a R12370)

| | **M56** | **M60** |
|---|---|---|
| Giro | (1, 1, 2)/6 | (1, 1, 1)/3 |
| Campos sin girar que mueven cada plano | 16, 16, 32 | 57, 57, 57 |
| c de cada plano, todo permitido | 0, 0, 3 | 5, 5, 5 |
| Con nuestras fuerzas enteras: campos | 0, 0, 16 | 32, 32, 32 |
| Con nuestras fuerzas enteras: c | 0, 0, 1 | **2, 2, 2** |
| Nivel derecho de los planos | 2, 1, 2 | 1, 1, 1 |
| **¿Los tres planos cerrados, sin campos girados?** | **sí** | **no, ninguno** |
| Clases giradas que abren algo, sin mirar paridad | 3 de 14 | 1 de 3 (c = 1, en sus tres copias) |
| Mayor apertura encontrada a solas | D = 6 | D = 8 |
| Con lo que protege al protón | **D = 5** | **D = 6 con un solo trío** |

**Por qué M60 es más abierta.** Su nivel derecho es 1. La ecuación del trío es a² − ab + b² = c² − cd + d², que siempre tiene solución. Con un solo trío ya se abre un plano. El trío gasta dos cargas y deja 20 = 26 − 6: cabe justo en D = 6. Con dos tríos en planos distintos quedan 18 = 26 − 8.

**Ya está encendido.** En los puntos A y B de `core-third`, el trío S′ · S · V está entero encendido en una copia:

| Punto | Trío | Valores | Términos de F con él, hasta cuatro campos |
|---|---|---|---:|
| A (`flatq_6`) | S′1, S0, V5, copia 1 | 0,57 · 0,57 · 0,57 | 0 |
| B (`flatp_0`) | S′3, S0, V2, copia 2 | 0,79 · 0,79 · 0,79 | 0 |

Se le puede sumar la misma cantidad a los tres sin mover D ni F a ese orden. Es una de las 53 o 55 direcciones libres que `core-third` ya contaba. Ahora sabemos qué es una de ellas: **el tamaño de un plano.**

**Lo que M60 no tiene.** Los caminos de cuatro letras de `origin-10`, que mezclan clases, no existen aquí en la base natural. *A mano:* tres letras de un plano, o una de cada plano, son las únicas palabras. Entre cuatro letras repartidas en tres planos siempre hay un trío que no es palabra.

**Comparación en una frase.** M56 es más rígida que M60, pero ninguna de las dos está cerrada.

## 6. Qué sigue impuesto en «dos direcciones grandes, seis no» (R12371)

Queda impuesto casi todo lo que no es contar. *Deducido:* con el giro solo a la derecha, dos direcciones tienen onda uniforme y las seis restantes no tienen un tamaño neutro. *Impuesto, primero:* que las dos sean enormes; necesita una expansión inicial. *Impuesto, segundo:* que los campos con carga que dan tamaño a las otras no se vayan lejos. M56 y M60 tienen direcciones así, sin energía que las frene al orden calculado (W de ocho campos en M56, de cuatro en M60), con nuestras fuerzas enteras. Ni la ley, ni las cargas, ni la paridad del protón las cierran. Solo puede hacerlo algo que hoy no tenemos: un término de más campos o la rotura de la supersimetría. *Lo observado* dice que no son grandes, no por qué.

## 7. Lo primero que falla y correcciones

**Lo primero que falla:** la frase «sin campos sin girar que lo muevan, luego cerrado». El par del sector 3 la tumba.

- **A `core-grow`, línea de decisión y R12327.** «M56 sigue siendo de cuatro dimensiones mientras nuestras fuerzas estén enteras» vale solo en la clase sin girar. Con los campos girados es falso cerca del punto simétrico.
- **A `core-grow` §9.** «Si no lo hay, M56 es de cuatro dimensiones en todo lo que sabemos mirar» preguntaba solo por el plano de 1/3. Hay que preguntar por cualquier dirección.
- **A `core-sizes` §10 y R12205.** Para M56 ya hay respuesta clase por clase. M43 y M51 siguen sin mirar: no se puede decir que M51 sea la más rígida.
- **A `core-sizes`, R12202.** La cuenta «8 supercargas para el plano de 1/3, 16 para uno de 1/6» no cubre esta apertura: la dirección nueva no es ninguno de esos planos en sus ejes.

## 8. Límites

- Un autor y un programa. La regla R8501 también es de esta línea y sin revisar.
- **Exacto solo clase a clase** y en el punto simétrico. Con el término anómalo hay que encender más campos. Que la dirección siga llevando a D = 5 con ellos encendidos es un argumento físico, no una prueba.
- **No he construido la cuerda del final en D = 5.** La cuenta 21 = 26 − 5 es una comprobación, no la construcción.
- Conjuntos que mezclan clases: sin decidir en M56. En otras cuerdas abren direcciones (R8964).
- Los términos con el par están mirados hasta W de ocho campos en M56. El resto de F, hasta seis. En M60, todo hasta cuatro. Un término más largo podría frenar.
- Nada dice hacia dónde empuja la supersimetría rota. *Que pueda abrirse no quiere decir que se abra.*
- **Ejecutado:** las seis órdenes de `core_close.py` y `ruff` sobre ese archivo. La orden `parity` tarda 77 segundos; las demás, menos de 20. Ni pytest ni Lean.

## 9. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R12360 | M56: every twisted class has index 1 on the right lattice E6, so the test of R8501 is exact for each of its 17 classes; the right planes have level 1 (triangle, star) or 2 (hexagon, two triangles) | symbolic, uses R8500 |
| R12361 | Fields of sectors 0 and 3 of M56 are vector and hypermultiplets of a string with twice the supersymmetry: sector 3 cannot add motion to the 1/3 plane | symbolic, by hand, near the symmetric point |
| R12362 | M56 with colour, weak force and hypercharge whole: five of the 17 classes have sets of zero charge, one unturned and four twisted; none in sector 1 | numerical, exact |
| R12363 | One sector 2 class of M56 has two commuting trios and another has five-field sets at level 1: each opens two directions (D = 6) at the symmetric point with our forces whole | numerical, exact rank, uses R8501 |
| R12364 | Both are closed by the parity that protects the proton: no set of zero charge is even in any of the 192 good parities | numerical, exact |
| R12365 | The opposite pairs of sector 3 of M56 open exactly one direction (D = 5): 2 a^2 = 2 (b^2 - b c + c^2) has solutions, two pairs still give one, and the rank left is 21 = 26 - 5 | symbolic + numerical, uses R8501 |
| R12366 | In each of the 192 good parities one such pair, (289, 297) or (293, 306), is even and compatible with D = 0 and no lone F term to four fields; (294, 301) and (295, 302) never are | numerical, integer programme |
| R12367 | M56 has a set of 17 values with 289 and 297 on, D = 0 with the anomalous term, no lone F term to six fields, no term that contains the pair and no extra U(1) on matter; masses not asked for | numerical; coefficients not computed |
| R12368 | M60: with our forces whole each of the three planes has 32 charged fields and two commuting trios at level 1, so each can open | numerical, exact rank, uses R8501 |
| R12369 | At points A and B of M60 one closed trio (S', S, V) is on and its size is free of F terms to four fields: it is the size of a plane | numerical; the end D = 6 is heuristic with the other values on |
| R12370 | M60 has no four-letter mixed ray in the basis of its three planes | symbolic, by hand |
| R12371 | 'Two directions large, six not' stays imposed in M56 and M60: neither charges, nor whole forces, nor proton parity close the six | verdict |
| R12372 | Whether sets that mix classes open two directions of M56 with our forces whole and a good parity | open |
| R12373 | With those 17 values the three allowed terms that contain the pair, one of seven fields in F and two of eight in W, have coefficient exactly zero: the pair is free up to W of eight fields; at the stored 27-value point 110 289 in the F of field 186 and one term of eight fields oppose it | numerical, exact cancellation of the pieces; the eight-field term of the stored point is only 'not found zero' |

R12374 a R12379 quedan libres.

**Mapa.** M56: **candidata**, sin cambio; nota nueva: un par girado puede abrir una dirección con nuestras fuerzas enteras. M60: **abierta**, sin cambio; nota nueva: un plano puede abrirse en sus dos puntos guardados.

## 10. Siguiente paso

Una cuenta sobre el punto de trabajo, el de 27 valores: *encender el 289 poco a poco y resolver D = 0 y F = 0 a cada tamaño.* La ecuación del 186 pide 110 · 289 = −(164 · 268 + 165 · 267), con sus coeficientes. Si al crecer el par deja de haber solución, «seis no crecen» tiene ahí una causa calculable, y sale el tamaño máximo. Si la solución sigue, el punto de trabajo de M56 también se abre. En M60 falta la lista de términos más largos con S′ · S · V.

*La orden `brake` usa el programa de `core-ratio56`. No uso ningún valor del punto de `core-point56`, que sigue en curso.*
