# ORIGIN 4: ¿hay algo que elija cuatro dimensiones, y no solo que las permita?

> **Nota (integración 39, 28 de diciembre de 2026).** El tope de las dos superficies (R8424) no actúa sobre los planos internos si la materia distingue manos: ahí no hay vueltas que se conserven sin límite (R9221, R9228, [origin-17.md](origin-17.md)).

`opus-5.5-high` (Opus 5.6), 27 de diciembre de 2026. IDs R8420 a R8430, solo propuestas. Continúa [origin-2.md](origin-2.md), [origin-3.md](origin-3.md) y [origin-review.md](origin-review.md). Un autor, sin revisar.

> **Corrección del 27 de diciembre de 2026 (integración 28).** Donde este informe dice que en T3 los planos internos «no pueden crecer» o que T3 está «congelado del todo», léase **solo por campos sin girar**. Los campos girados sí abren un plano hasta D = 6, con el Modelo Estándar intacto ([origin-5.md](origin-5.md), R8468 y R8469; comprobado con un segundo programa en [origin-6.md](origin-6.md)). Para M1 la pregunta sigue abierta (R8489). El punto 2 del argumento de las dos superficies cae para T3; el veredicto, que nada de esto elige D = 4, se mantiene.

## Resultado

**Ninguno de los tres mecanismos elige D = 4 dentro de nuestro marco.** Cada uno se queda en otro sitio:

| mecanismo | veredicto | por qué |
|---|---|---|
| **A.** Dos cuerdas solo se encuentran si 2 + 2 ≥ D | **no se puede decidir aquí**; en los planos internos de T3 y M1 pierde el sentido | da un tope, D ≤ 4, pero necesita una cosmología que no tenemos. En T3 y M1 los planos internos no pueden crecer, se encuentren o no las cuerdas |
| **B.** El campo B y el término D | **falla como necesidad** | T3 y SU(3)⁷ llegan al grupo del Modelo Estándar sin ese término. Solo es propio de D = 4 que *obligue* a moverse |
| **C.** Un enunciado sobre la teoría interna sola | **solo es compatible** | sale D = 4 con supersimetría y violación de C, pero D entra como «lo que queda» de la dimensión crítica |

**Lo que falta es un tope.** La materia observada da el suelo: si la fuerza débil distingue quark de antiquark a igual mano, D es 4 u 8. Cualquier principio que diga **D ≤ 4** lo cierra, y entonces ni siquiera hace falta la cancelación de anomalías que descartaba D = 8. Los candidatos A y B dan los dos ese tope, y por la misma razón: la cuerda barre una superficie de dimensión 2, y 2 + 2 = 4.

**Resultado nuevo de cálculo.** He medido si los planos internos «congelados» pueden crecer. En T3 y M1, no. En SU(3)⁷ sí, los tres, pero **solo rompiendo el color o la fuerza débil o la hipercarga**.

## A. ¿Pueden crecer los planos internos?

### La idea y sus críticas

Brandenberger y Vafa parten de un universo con todas las direcciones enrolladas y pequeñas. Las cuerdas que dan la vuelta a una dirección la frenan. Para que crezca, tienen que encontrarse con otras de vuelta contraria y anularse. Cada cuerda barre una superficie, y dos superficies se cruzan de forma genérica solo si 2 + 2 ≥ D. Por eso crecerían como mucho tres direcciones de espacio.

Las cuentas publicadas no lo confirman del todo:

- Con acoplo débil las cuerdas dejan de encontrarse **sea cual sea** el número de direcciones que crecen (hep-th/0409162). Los autores ven improbable que el mecanismo explique el número de dimensiones.
- Una simulación con condiciones iniciales al azar puede dar tres, pero no es lo más probable (hep-th/0409121).
- Si las cuerdas están diluidas, sí hay supresión exponencial por encima de tres. Pero antes el universo suele quedarse atrapado en la fase caliente (arXiv:0908.0955). Salir pide fluctuaciones rápidas y un acoplo no muy pequeño, sin demostrar (arXiv:1212.2115).
- En un toro dividido por giros no hay vueltas que se conserven. Aun así, las cuerdas largas pueden durar bastante y frenar igual (hep-th/0204099, simulación).

El original de 1989 no está en arXiv y no lo he abierto; lo cito por estos trabajos.

### Qué significa «crecer» en nuestros modelos

El tamaño de un plano es un campo sin masa que se puede mover sin coste. Un giro asimétrico, que actúa distinto en el lado izquierdo y en el derecho, lo elimina. Queda una vía menos obvia: un campo sin masa **con carga** puede hacer el mismo papel. Es una corriente izquierda cuya fase compensa el giro del plano. Encender varias que conmutan entre sí equivale a elegir otro toro de cargas, y es un cambio exacto de la red. En la descripción nueva el giro ya es simétrico en ese plano, y el plano tiene tamaño.

Para el plano j llamo V al espacio de esos campos y c al número de direcciones complejas en que todos conmutan:

    c = (dimensión de V) − (dimensión de la órbita genérica bajo el grupo gauge)

La fórmula es conocida en matemáticas (álgebras graduadas, Vinberg; no he abierto el original). Si c = 0, ningún campo con carga del sector sin girar hace crecer el plano.

### Lo que sale

| modelo | campos por plano | c por plano | c sin romper el Modelo Estándar |
|---|---|---|---|
| **T3**, D = 4 | 0, 0, 0 | **0, 0, 0** | 0, 0, 0 |
| **M1** (551D40AD725A), D = 4 | 9, 9, 3 | **0, 0, 0** | 0, 0, 0 (con 9, 6 y 2 campos neutros) |
| **SU(3)⁷**, D = 4 | 27, 27, 54 | **3, 3, 6** | **0, 0, 0** (con 6, 6 y 9 campos neutros) |
| control: D = 8, SU(9)² × U(1)² | 171 | 9 | – |
| control: D = 6, E₇ × E₈ × U(1) | 63, 63 | 3, 3 | – |
| control: D = 8, SO(10)³ × U(1)³ | 48 | **0** | – |

*Numérico*: rangos de matrices con las álgebras completas. El número de campos por plano coincide con los espectros guardados.

- **T3 está congelado del todo** en este sector: no tiene ni un campo sin girar.
- **M1 tiene campos, pero ninguno sirve.** Encender uno siempre cuesta energía, salvo que lo compense la U(1) anómala, y esa compensación tiene tamaño fijo.
- **SU(3)⁷ no es rígido.** Sus tres planos pueden crecer a la vez, hasta D = 10. Es un punto especial del espacio de una construcción simétrica corriente. Los planos 1 y 2 comparten las mismas tres direcciones izquierdas; el 3 usa otras seis. Existe siempre un camino de tamaño infinito (*simbólico*: las redes con el giro de orden 3 o 6 son formas hermíticas de rango 5 y 7 y signo mixto, y desde rango 3 siempre tienen vectores nulos). Con el Modelo Estándar intacto, c baja a 0.
- **Congelar no es propio de D = 4.** El último control es un modelo de D = 8 con el plano congelado y materia que distingue partícula de antipartícula. Cumple la ley de sumas de carga. Eso sí, tiene taquiones a nivel árbol.

### ¿Y el argumento de las dos superficies?

1. **En los planos internos no hay vueltas que proteger.** El giro mezcla vuelta y momento. Lo único conservado es la carga izquierda, que es una carga de fuerza. En M1 las cargas de los estados sin masa generan todas las demás. En T3 y SU(3)⁷ falta un factor de orden 3, y es exactamente la carga de color de un SU(3) oculto que no toca la materia. Un estado enrollado no tiene ninguna carga gauge propia que le impida deshacerse en estados ligeros. *Numérico, exacto en enteros.* No he calculado cuánto tarda.
2. **En T3 y M1 el argumento no elige nada ahí:** esos planos no crecen en ninguna dimensión. El número de direcciones que pueden crecer es D − 1 = 3 porque el giro ha tomado las otras seis. **Eso lo ponemos nosotros.**
3. **En SU(3)⁷ el tope tampoco dice cuáles.** Tres direcciones grandes pueden ser las tres sin girar, o una sin girar y un plano interno.
4. **Donde sí muerde es en los controles.** Un modelo de D = 8 tiene siete direcciones libres y el tope deja crecer tres. Las otras cuatro quedan como círculos pequeños sin giro, y ahí la materia aparece siempre con su espejo. Con el tope, un modelo de D = 8 nunca da un mundo como el nuestro; uno de D = 4, sí. *Argumento físico, condicionado al tope.*

**Veredicto.** Da D ≤ 4, no D = 4, y depende de una fase caliente que las cuentas publicadas no controlan. Nuestros espectros no lo deciden.

## B. El campo B

El campo B es el que cancela las anomalías. En D dimensiones su socio a un lazo tiene D − 2 índices, o sea la fuerza F elevada a n = D/2 − 1, el número de planos de espacio.

| | D = 4 | D = 6 | D = 8 |
|---|---|---|---|
| término a un lazo | B · F | B · F² | B · F³ |
| efecto | **masa para una U(1) y un término D distinto de cero** | corrige la fuerza de los acoplos | un choque entre partículas |
| B equivale a | un escalar | otro B | un campo de 4 índices |
| fuente magnética de B (dimensión D − 4) | un instantón | una cuerda | un objeto de 4 dimensiones |
| ¿hay término D lineal? | sí, aunque todo esté en el origen | solo tras mover escalares neutros de los puntos fijos | no hay versión supersimétrica con materia |

Que en D = 4 ese término sale a un lazo, proporcional a la suma de cargas, está en hep-th/9711178 (ec. 6). El caso de D = 6, en hep-th/9605184 (ecs. 2.4 a 2.6 y 2.9), escrito allí para cuerdas de tipo I. La dimensión D − 4, en hep-th/9412184. La potencia n es la primera suma libre de origin-2, la de peso 12.

**¿Hace falta para llegar al Modelo Estándar? No.**

| modelo | suma lineal de cargas | ¿llega al Modelo Estándar? |
|---|---|---|
| T3 | **0** | sí: punto X, exacto a todo orden, con SU(5) × SU(3) ocultos |
| SU(3)⁷ | **0** | sí: su vacío exacto, con un SU(3) oculto |
| M1 | distinta de 0 | sí, y ahí sí arranca los valores de campo |

La frase «ese término D arranca todos los valores de campo» vale para M1 y los que tienen U(1) anómala. **No vale para T3 ni SU(3)⁷.** Tampoco en D = 8 hace falta: la cuerda SU(9)² tiene escalares que por grupos rompen hasta color y fuerza débil (R8313; su potencial no está calculado).

**Lo que sí es exclusivo de D = 4:** con una U(1) anómala, el punto simétrico deja de ser un vacío. Eso explica por qué la simetría se rompe en M1. No explica por qué D = 4, porque nada compara su energía con la de un modelo de D = 6 u 8.

**La otra pista.** El instantón solo cabe en un punto si D = 4. En D = 6 u 8 la fuente magnética es una cuerda o un objeto mayor, y en espacio plano infinito su acción es infinita. Así que un potencial de este origen para la intensidad del acoplo solo puede aparecer en D ≤ 4. *Argumento físico.* Con 1/α ≈ 23, el efecto de un instantón es del orden de e⁻¹⁴⁴: existe, pero no fija nada por sí solo.

**Veredicto.** Como «algo necesario», falla con dos contraejemplos propios. Como «algo que solo ocurre en D = 4», es cierto, pero no selecciona.

## C. Un solo enunciado sobre la teoría interna

**El intento más limpio.** Sea k el número de planos derechos internos: k = 4 − n, o D = 10 − 2k. Cuento con signo los estados internos de energía derecha cero, para cada carga. Al cambiar carga por anticarga, ese recuento se multiplica por (−1)ᵏ. Es CPT vista desde dentro. Entonces:

- materia que distingue partícula de antipartícula ⇒ **k impar**: k = 1 o 3;
- si además hay supersimetría en el espacio, con k = 1 la parte derecha es un plano libre y el recuento es cero ⇒ **k = 3**.

En una frase: *la parte derecha interna tiene supersimetría N = 2 con cargas enteras y un índice no nulo que cambia de signo con la carga.* De ahí salen a la vez k = 3, dos direcciones transversales, violación de C y un número neto. *Simbólico.*

| k | D | direcciones transversales, 8 − 2k | ¿índice impar en la carga? | ¿con supersimetría? |
|---|---|---|---|---|
| 0 | 10 | 8 | no | no |
| 1 | 8 | 6 | sí | no: índice cero |
| 2 | 6 | 4 | no | no |
| **3** | **4** | **2** | **sí** | **sí** |
| 4 | 2 | 0 | no | no |

**Lo que se mete a mano, y es mucho:**

- **La dimensión crítica.** El enunciado da k = 3. Que queden dos direcciones es 8 − 6, lo que sobra tras girar seis. Sin el 8, k = 5 también serviría.
- **La supersimetría en el espacio**, que no exigimos. Sin ella k = 1 vuelve, y los modelos de D = 8 con materia quiral lo prueban.
- **La violación de C**, que es el dato observado.
- **El número neto** queda libre: no sale el 3.

Es R8226 dicho en el lenguaje de la teoría interna. No añade selección.

**El 4 = 8 (1 − ½) no ayuda.** «Planos de carga = planos de espacio + 4» tiene solución en todas las D: SO(16) en D = 10, SO(14) en 8, SO(12) en 6, SO(10) en 4. Los cinco planos eligen D = 4 porque son cinco, y eso se observa. Este 4 tampoco es el 2 + 2 de A y B: uno viene de energías de vacío; el otro, de la dimensión de una superficie. No encuentro relación entre los dos.

**El intercambio de cuatro planos de M1.** Invierte cuatro direcciones izquierdas y deja 18 internas quietas, así que no sabe cuántas quedan fuera. El mismo marco de cargas existe en D = 8, 6, 4 y 2 (R7694).

**La permutación literal de los primos 2 y 3.** Con el mismo número de ciclos de cada longitud que divide a N, D − 2 = 24 / (suma de los divisores de N):

| N | suma de divisores | D | sin desplazamiento, ¿materia que distinga antipartícula? |
|---|---|---|---|
| 1 | 1 | 26 | no hay fermiones |
| 2 | 1 + 2 = 3 | 10 | no, por CPT |
| 3 | 1 + 3 = 4 | 8 | **no**: E₆ a nivel 3 y solo adjuntos |
| 6 | 1 + 2 + 3 + 6 = 12 | 4 | **no** (R7921) |

El caso N = 3 lo he hecho a mano en su versión sencilla, E₆³ permutado en ciclo: materia sin girar, un 78; girada, tres copias de 72 + 6 = 78. *Simbólico.* La regla da D = 4 solo al elegir N = 6. Para tener materia como la nuestra hay que añadir en todos los casos un desplazamiento, que la permutación no fija.

## Por qué este marco no puede elegir

1. **Cada D tiene sus propios vacíos coherentes.** Los de D = 6, 8 y 10 cumplen las mismas reglas.
2. **La consistencia solo filtra materia.** Ya está agotada: deja el suelo D ≥ 4 y quita D = 8.
3. **Sin dinámica no se comparan dimensiones.** Pasar de una a otra es hacer crecer un plano hasta el infinito, y con supersimetría eso no cuesta energía en ningún sentido. T3 y M1 ni siquiera tienen esa puerta en el sector sin girar.

## El principio extra más débil

**«D ≤ 4», por la razón que sea.** Con la frase observada «a igual mano, la fuerza débil distingue quark de antiquark» deja solo D = 4. Con la frase alternativa de la revisión, que admitía D = 6 y 10, también las quita; ahí queda por cerrar D = 2.

| de dónde saldría el tope | qué es | ¿calculable con nuestras herramientas? |
|---|---|---|
| Las fuerzas se vuelven intensas a distancias grandes. El acoplo efectivo va como g² · (energía)^(D − 4), y por encima de D = 4 se apaga | dato observado y recuento de dimensiones. **Es el más débil**, pero es una observación, no una selección | sí, una línea. Supone acoplo débil a la escala de la cuerda |
| El acoplo debe poder fijarse con el instantón de B | pide que ese potencial exista y baste | en parte: la condensación oculta ya está estudiada, sin mínimo estable propio |
| Encuentro de cuerdas en la fase caliente | **el único que selecciona de verdad** | solo un trozo: tenemos espectro y acoplo; faltan las ecuaciones del universo caliente, y la bibliografía muestra que el resultado depende de ellas |

## Impuesto y deducido

| se impone | se observa | se deduce |
|---|---|---|
| cuerda heterótica perturbativa, 2 ≤ D ≤ 10 | la fuerza débil distingue quark de antiquark | D = 4 u 8 |
| **D ≤ 4** (principio extra, sin derivar) | – | D = 4 |
| los giros de T3, SU(3)⁷ y M1 | – | T3 y M1 no pueden crecer por campos sin girar; SU(3)⁷ solo rompiendo el Modelo Estándar |

## Límites

- «Congelado» se refiere a campos **sin girar**. T3 tiene 171 campos neutros girados y direcciones planas entre ellos. Alguna podría equivaler, en otra descripción, a un tamaño que crece. No lo he mirado.
- La pregunta de A está contestada en los modelos, no en su historia térmica.
- El modelo de D = 8 congelado tiene taquiones; no busqué uno sin ellos. Su energía de vacío no está calculada.
- El «no» de C es sobre los enunciados que he probado. No prueba que no exista otro.
- **No afirmo novedad.** Tampoco he buscado si la cuenta de A ya está publicada para giros asimétricos.

## Títulos propuestos

| ID | estado | título |
|---|---|---|
| R8420 | numerical | *Number of commuting charged untwisted currents per right plane: T3 has 0, 0, 0 (no untwisted field at all), 551D40AD725A 0, 0, 0 (9, 9, 3 fields), SU(3)^7 3, 3, 6: the first two have no untwisted direction in which an internal plane grows* |
| R8421 | numerical | *In SU(3)^7 all three planes can grow at once, up to D = 10, and none can with currents neutral under the Standard Model group (6, 6, 9 fields, c = 0)* |
| R8422 | numerical | *A D = 8 string, E6^3 glued with a Z3 shift to SO(10)^3 x U(1)^3, has a frozen plane and matter with C violation: freezing is not special to D = 4; it has tachyons at tree level* |
| R8423 | numerical | *The charges of the massless states generate the whole charge lattice in 551D40AD725A and an index 3 sublattice in T3 and SU(3)^7, the triality of a hidden SU(3) that no matter field carries beyond adjoints: no gauge charge protects a string wound on an internal plane* |
| R8424 | heuristic | *The Brandenberger-Vafa count gives at most D = 4; with C violation it leaves D = 4 alone without anomaly cancellation, but it depends on a hot phase that is not controlled* |
| R8425 | symbolic | *The one-loop partner of B is F^(D/2 - 1): a mass and a D term at the symmetric point appear only in D = 4, where B is dual to a scalar and its magnetic source is an instanton* |
| R8426 | symbolic | *That D term is not needed to reach the Standard Model group: T3 and SU(3)^7 have zero linear charge sum and reach it* |
| R8427 | symbolic | *The internal index changes by (-1)^k under charge conjugation, k right planes; with integral N = 2 charges and a non-zero odd index k = 3 is the only case with k <= 4: D = 4 follows from the critical dimension, supersymmetry and C violation* |
| R8428 | symbolic | *Charge planes = space planes + 4 has a solution in D = 10, 8, 6 and 4; it does not select D* |
| R8429 | symbolic | *The literal exchange with N = 3 in D = 8 (E6^3 permuted, no shift) has E6 at level 3 and only adjoints; with N = 1, 2, 3, 6 the rule gives D = 26, 10, 8, 4 and never matter with C violation without a shift* |
| R8430 | heuristic | *The weakest extra principle that selects D = 4 with the observed C violation is an upper bound D <= 4; perturbative consistency does not give it* |

R8431 a R8439 quedan sin usar.

## Siguiente paso exacto

1. **Cerrar la puerta que queda en T3.** Tomar las direcciones planas del punto X y mirar en su límite infinito si aparece una torre de estados ligeros. Si ninguna la tiene, T3 sería un vacío de D = 4 sin salida a más dimensiones. Bastan las cargas y las reglas ya guardadas para listar las direcciones; la torre pide calcular masas a segundo orden.
2. **No seguir con argumentos de compatibilidad.** Si se quiere una selección de verdad, el siguiente cálculo es la fase caliente: una ecuación de equilibrio para cuerdas enrolladas en tres frente a siete direcciones, con el acoplo de T3. Aviso: la bibliografía ya dice que el resultado depende de las condiciones iniciales.

## Cómo repetirlo

`scripts/origin4_planes.py` (dos minutos), `scripts/origin4_frozen8.py`, `scripts/origin4_charges.py` y `scripts/origin4_table.py` (segundos cada uno). Prueba dirigida `scripts/origin4_test.py`: ocho pruebas, pasan en 8 s con `-o addopts=`. No corrí nada más, salvo `ruff`.
