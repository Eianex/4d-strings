**Decisión en 4D que cambia: el 3 del último paso no se deduce de la materia con mano. La ley se escribe con dos caminos de 10 a 4: un tercio de vuelta, o dos medias vueltas. Lo común a los dos son los tres planos y la cuenta 8 − 6 = 2.**

**Ningún hecho observado de los probados elige entre los dos caminos.** El que más se acerca, un solo quark up muy pesado, no favorece al 3: va contra el tercio *solo* en su casa más simple.

# core-halves: dos medias vueltas o un tercio

> **Nota del 31 de diciembre de 2026, integración 90.** **AVISO a R12183, sin comprobar por código:** sobre A3 + A3 las dos medias vueltas conmutan salvo un signo en las clases impares (`core-tetra`, sección 6).

> **Nota del 30 de diciembre de 2026, integración 73.** En la tabla del §3, «D6: 2, 2 y 2» vale para una manera de colocar las medias vueltas. Según cómo giren, las copias son 2, 2, 2; 1, 2, 1; o 1, 1, 1 (R12308). Con 2, 2, 2 no caben tres familias (R12309).

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. CORE-75. IDs R12180 a R12191, solo propuestas. Rama `opus-5.5-high/core-halves`. Un autor, sin revisar, a nivel árbol y con supersimetría en el espacio. Programa: [core_halves.py](../scripts/core_halves.py), minuto y medio, fracciones exactas; salida en [core_halves.txt](../data/core_halves.txt). Parte de R8391 (Astra, `eda0aab4`), que no repito.

## 1. En una página

**De dónde sale la pregunta.** Astra demuestra que la materia con mano pide dos operaciones que conmuten y que no dejen ningún plano interno quieto a la vez. Con supersimetría hay dos maneras: una de ellas gira los tres planos, como el tercio, o las dos son medias vueltas y cada una deja quieto un plano distinto.

**El camino de las medias vueltas, por pasos.** Cada paso empieza donde acaba el anterior. El 2 que se suma es siempre el mismo: el tiempo y la dirección en que avanza la cuerda.

1. **D = 26.** Vibran 24 direcciones. 24 + 2 = 26.
2. **D = 10.** Entra el espín. 24 ÷ (1 + 2) = 8, y 8 + 2 = 10.
3. **D = 6.** Primera media vuelta. Mueve 4 de las 8. Quedan 4, y 4 + 2 = 6.
4. **D = 4.** Segunda media vuelta. Mueve 2 de las 4 que quedaban. Quedan 2, y 2 + 2 = 4.

La regla de los pasos 3 y 4: **cada media vuelta deja la mitad.** 8, 4, 2.

**El camino del tercio.** Los pasos 1 y 2 son iguales. El 3 es una sola operación que mueve 6 de las 8. Quedan 2, y D = 4. No pasa por 6.

**¿Hay una división de 24 que dé 2 con medias vueltas?** Sí, y con los mismos números, pero con otro significado:

        2 = 24 ÷ [(1 + 2) × (1 + 3)]

- **Con el tercio,** 1 + 3 son *maneras de cerrar la cuerda*: 1 sin giro y 3 con giro.
- **Con medias vueltas,** 1 + 3 son *los elementos del grupo*: no hacer nada, y las tres medias vueltas (la primera, la segunda y las dos seguidas).

En los dos casos dice lo mismo sobre la energía: *una dirección que gira no paga nada en total, y una de espacio paga 1/16 las cuatro veces.* **Pero 1/72 y 1/144 no aparecen con medias vueltas.** Ahí solo hay 1/24 y 1/48. La forma con 1/24 + 1/48 + 1/72 + 1/144 es propia de los giros que contienen un tercio.

| Enunciado | Tipo | Límite o contraejemplo |
|---|---|---|
| Supercuerda a la derecha, supersimetría en el espacio, campos libres | IMPUESTO | sin supersimetría hay más giros (`core-classes`, media vuelta en tres planos) |
| Materia y antimateria distintas a igual mano | OBSERVADO | medido en 4D |
| Los tres planos giran, 8 − 6 = 2, D = 4 | **DEDUCIDO** en los dos caminos | es R11820 y R8391 |
| Un tercio en vez de dos medias vueltas | **IMPUESTO** | T⁶/(Z₂ × Z₂): materia con mano y ningún 3 en el giro |
| «Una sola operación» | IMPUESTO | es la frase que quita las medias vueltas |
| Que cada clase o cada punto dé una familia | IMPUESTO en los dos | 48, 24 o 36 familias sin más cortes |
| El top pesa mucho más que el charm | OBSERVADO | permite medias vueltas y 2 × 3; estorba al tercio solo en E6 |

**Lo primero que falla.** Con medias vueltas la regla no se para en 4. Una tercera que conmute deja 8 ÷ 2 ÷ 2 ÷ 2 = 1 dirección, D = 3 (ya estaba en R11822). Lo que la para es el dato: en D = 3 no hay manos. El camino pasa además por 6.

## 2. Las clases, una a una (R12180, R12181)

**Lo que paga una dirección a la derecha,** con su compañero de espín:

| Dirección | Posición | Compañero | Suma |
|---|---|---|---|
| quieta | −1/24 | −1/48 | **−1/16** |
| girada media vuelta | +1/48 | +1/24 | **+1/16** |
| girada un tercio | +1/72 | +1/144 | **+1/48** |

La media vuelta devuelve *todo* lo que paga una quieta, y los dos números se cambian el sitio. El tercio devuelve un tercio. Por eso el vacío queda en cero con una quieta por cada girada en un caso, y con una por cada tres en el otro.

| | Dos medias vueltas | Un tercio |
|---|---|---|
| Operaciones que hay que poner | 2 | 1 |
| Clases giradas | 3 | 2: el tercio y su inverso, partícula y antipartícula |
| Planos quietos en cada clase girada, contando el espacio | 2: espacio y uno interno | 1: solo el espacio |
| Vacío derecho, clase sin girar | −8/16 = −1/2 | −1/2 |
| Vacío derecho, clase girada | −4/16 + 4/16 = **0** | −2/16 + 6/48 = **0** |
| Primera vibración de un plano girado: posición | 1/2 | 1/3 |
| La misma, del compañero | 0: no cuesta nada | 1/6 |
| Vacío izquierdo, giro geométrico habitual | −1 + 1/4 + 1/4 = **−1/2** | −1 + 1/3 + 1/3 = **−1/3** |
| Vacío izquierdo, solo fases en las cargas | múltiplo de 1/2 | múltiplo de 1/3 |
| Supercargas: de 8 pesos quedan | 4 tras la primera, **2** tras la segunda | **2** de golpe |
| Cuatro términos 1/24, 1/48, 1/72, 1/144 | **no**: solo dos | sí |
| ¿Hay materia con mano en la clase sin girar? | **no** | sí |

*Simbólico; comprobado por código. «Giro geométrico habitual» es el que gira igual las posiciones a los dos lados y lo copia en un E8.*

**El 1/6 del tercio no paga el vacío.** Con (1, 1, 1)/3 el vacío ya es 0 y ese 1/6 es solo la primera vibración con masa. El 1/6 que paga −1/6 es de (1, 1, 2)/6, que contiene además un 2.

### La cuenta de la energía, entera

Sumo los cuatro elementos del grupo de medias vueltas: −1/2 + 0 + 0 + 0 = **−1/2**.

1. Una dirección interna está quieta en dos elementos y girada en otros dos: −2/16 + 2/16 = 0.
2. Una dirección de espacio está quieta en los cuatro: −4/16.
3. Luego 1/2 = (direcciones de espacio) × 4/16, y salen **2**.

Con más medias vueltas que conmuten vale lo mismo: 8 ÷ 2 por cada una, siempre que solo la clase sin girar empiece bajo cero.

Para el tercio se cuentan maneras: 1 sin girar y 3 con giro. Una dirección interna suma −1/16 + 3/48 = 0. Una de espacio, −4/16. **La misma división, 8 ÷ 4.** No conozco una razón común. Son dos cuentas distintas y no las doy por la misma ley.

**Lo que no se puede importar.** El tope de la versión A, (D − 2) × maneras ≤ 24, usa la clase sin girar. Con dos medias vueltas las parejas que dan mano forman un grupo de 6 maneras donde esa clase no entra. El número 24 ÷ 6 = 4 no es entonces un tope. **No hay aquí un 2 deducido del lado izquierdo.** `core-nine` obtiene 26, 10, 6, 4 solo con el 2, pero para *una* operación de orden 8, que es otra cosa.

## 3. ¿Pueden quedarse quietas las cargas izquierdas? (R12182, R12183)

**Sí, en los dos caminos.** Pido que el giro actúe solo a la derecha. Entonces no puede mover las clases de la red derecha en su dual.

Llamo L a esa red y x a un vector de la dual. Los tres giros dan (1 − h₁)x + (1 − h₂)x + (1 − h₃)x = 4x, y todo eso está en L. **Luego el número de clases de L es una potencia de 2.** El tercio pedía 3 (E6) o 27 (tres A2), R12040. *Ninguna red derecha sirve para los dos caminos.*

| Casa derecha | Clases | Copias por clase girada |
|---|---|---|
| D6 | 4 | 2, 2 y 2 |
| D4 + A1 + A1 | 16 | 1, 1 y 2 |
| A3 + A3 | 16 | 1, 1 y 1 |
| seis A1 | 64 | 1, 1 y 1 |
| *para comparar:* E6, tercio | 3 | 3 |
| *para comparar:* tres A2, tercio | 27 | 1 |

*Ejemplos, no una lista completa. «Copias» es lo que multiplica el lado derecho antes de proyectar.*

**Ya existe una cuerda así, y es la de libro.** En el punto SU(2)⁶ del toro, girar media vuelta una posición izquierda es lo mismo que darle una fase a su carga: rotar un SU(2) media vuelta es rotarlo media vuelta alrededor de otro eje. Los 16 puntos fijos de cada clase son 2⁴ = 16 cargas izquierdas distintas por **1** copia derecha. En el punto SO(12) son 4 × 2 = 8. En el tercio, 27 × 1 o 9 × 3. Los 16 y 8 coinciden con lo publicado (sección 4).

## 4. ¿De dónde sale el número tres? (R12184, R12185)

**De ninguno sin elegir.** Lo que hay que poner:

| | Dos medias vueltas | Un tercio |
|---|---|---|
| Sin más cortes, giro habitual | 3 × 16 = 48, o 3 × 8 = 24 | 27 + 9 = 36 |
| De dónde viene un 3 | hay tres planos, y cada clase deja quieto uno | 3 copias iguales en E6, o 3 puntos por plano |
| Cómo se llega a tres familias | 16 → 8 → 4 → 2 → 1 por clase, y 1 + 1 + 1 | 27 → 9 → 3 con dos líneas; o una sola clase de Q en E6 |
| Qué se impone | **cuatro** cortes, y que las tres clases acaben con lo mismo | la casa E6 y **una** clase de Q; o dos líneas |
| ¿Las tres son iguales? | no: cada una tiene su plano y sus cargas | en E6 sí, copias exactas |

**Las medias vueltas ofrecen la imagen más bonita: una familia por plano.** El 3 sería (8 − 2) ÷ 2, el mismo que da D = 4. Pero el paso de 16 a 1 está puesto a mano. Con otros cortes salen otros números (sección de literatura).

**Literatura, abierta para este informe:**

- [Donagi y Faraggi, hep-th/0403272](https://arxiv.org/abs/hep-th/0403272), texto: (51, 3) y 48 familias en un toro general; (27, 3) y 24 en el punto SO(12), ocho por clase. Los modelos realistas usan cuatro vectores que dejan cada uno la mitad y acaban en una familia por clase. Con desplazamientos simétricos solos **no se llega a tres**; hace falta uno asimétrico.
- [Faraggi, hep-th/9708112](https://arxiv.org/abs/hep-th/9708112), texto: las tres familias se atribuyen a la estructura Z₂ × Z₂, pero los cortes pueden dejar más de una en una clase y ninguna en otras. La hipercarga es la habitual de SO(10).
- [Faraggi, Kounnas, Nooij y Rizos, hep-th/0606144](https://arxiv.org/abs/hep-th/0606144), solo el resumen: entre más de 10¹⁰ modelos, lo más frecuente es cero familias netas y alrededor de un 15 % tiene tres.

Juntas: *tres es posible y corriente, no obligado.* Ya estaba en R8553.

## 5. ¿Un hecho que los separe? Tres candidatos (R12186 a R12189)

### 5.1 Un quark up muy pesado y dos ligeros

Cada campo lleva a la derecha una carga por plano, y en un término de tres campos la suma tiene que ser (1, 1, 1). Con medias vueltas quedan cinco términos: los tres campos sin girar de planos distintos; un campo sin girar con dos de la clase que deja quieto *su* plano, uno por cada plano; y uno de cada clase girada.

Pongo una Q y una u en cada clase, como en los modelos publicados:

| El Higgs ligero viene de | Masas a primer orden |
|---|---|
| un plano sin girar | **(m, 0, 0)**: un pesado y dos ligeros |
| una clase girada | (m, m, 0) si los dos coeficientes son iguales |
| *tercio solo en E6, cualquier Higgs* | (m, m, 0), R12042 |

- **A favor de las medias vueltas:** un solo pesado está permitido sin romper ninguna igualdad. Faraggi usa ese mecanismo para el top.
- **No obligado:** un Higgs mezcla de dos planos da dos pesados. En el modelo de la tabla 3.5 de Faraggi hay dos términos de tipo up, para dos familias y con Higgs distintos.
- **No separa los caminos enteros:** el tercio en tres A2, y 2 × 3, también permiten un solo pesado. *Quita una casa del tercio, no el tercio.*

### 5.2 Color y fuerza débil separados, k_Y = 5/3, nivel 1

En un E8, con giros que actúan como fases:

| | Medias vueltas | Tercios |
|---|---|---|
| Solo con las operaciones del camino | dos: quedan E6, D6 + 2 A1, A7 o D4 + D4. **Nunca SU(3) justo** | una: nunca los dos juntos (R11780) |
| Elementos para dejar SU(3) × SU(2) en un mismo E8 | **5**: las dos y tres líneas | **3**: una y dos líneas (R11785) |

*Las dos medias vueltas: lista completa por código. El 5 ya estaba (R11786); doy otra demostración en el programa, con las clases de E8 módulo 2.*

Los dos caminos necesitan líneas de Wilson y los dos llegan. Con medias vueltas, además, los modelos publicados usan una fase de un cuarto. La hipercarga de SO(10) da k_Y = 5/3 en ellos, y el tercio lo da en M21 y en las 14 cuerdas de `core-second2`. El giro derecho no toca el nivel: es 1 en los dos mientras no se junten copias. **No separa.** Que un camino gaste 5 elementos y otro 3 es una cuestión de brevedad.

### 5.3 Materia distinta de antimateria, mirada por dentro

Los dos la dan, pero de otra manera, y esto sí es una diferencia real:

1. **Tercio.** Una fase, 1/3 o 2/3, separa ya en la clase sin girar.
2. **Medias vueltas.** En la clase sin girar un escalar y su conjugado tienen las mismas fases, 0 o 1/2. No hay mano neta. Aparece solo en las giradas: en la clase de la primera, la segunda da 1/4 a los fermiones de una mano y 3/4 a los de la otra.

**Consecuencia:** con medias vueltas *toda* familia vive en una cuerda girada y pegada a dos planos. Con el tercio puede haber familias sueltas por los tres. No es un hecho observable hoy. No he encontrado nada medido que diga dónde vive un quark.

**El protón** no lo he calculado. Lo deciden las cargas izquierdas y qué campos se encienden, no el giro derecho (R10940 a R10953 lo dicen para 2 × 3; no lo he probado aquí).

**Veredicto: ninguno los separa.**

## 6. La ley, con dos caminos (R12190)

1. *Hay una cuerda.* 24 + 2 = **26**.
2. *Hay electrones.* 8 + 2 = **10**.
3. *La materia no es el espejo de la antimateria.* Los tres planos internos giran. 8 − 6 = 2, y 2 + 2 = **4**.

El tercer paso se puede hacer:

- **de una vez,** con un tercio de vuelta en los tres planos; o
- **en dos,** con dos medias vueltas, pasando por 6.

*El primo 2 está en los dos caminos, en el espín. El primo 3 como giro está solo en el primero.* Los tres planos están en los dos: 8 = 2 + 3 + 3 no depende del camino. Ese 3 cuenta planos y no es el tercio.

**Quien quiera el tercio tiene que escribir una frase más.** La más corta es «una sola operación». Con ella caen las medias vueltas, y con «la más corta sobre los espinores» queda el tercio (R11161). Ninguna de las dos está observada.

## 7. Correcciones

- **A «el 3 es el primer orden que separa materia de antimateria»** (R11161 y parte 29): vale para *una* operación. Dos de orden 2 también separan. Cada una por sí sola no puede; la pareja sí.
- **A R12031 (`core-classes`):** se mantiene, porque habla de tres *planos*. No es una razón para el giro de un tercio.
- **A `core-second2`:** «la ley termina en un tercio de vuelta en tres planos» pasa a «termina en tres planos que giran». El tercio es la forma con una sola operación.
- **Al encargo:** «con el tercio, 27 puntos». Son 27 puntos y además 9 familias sin girar con el giro habitual. Con medias vueltas las sin girar no suman.

## 8. Límites

- No he construido ninguna cuerda nueva. Que las casas derechas sirvan no dice qué cargas quedan a la izquierda.
- Un solo Higgs, una Q y una u por clase: es la situación de los modelos publicados, no un teorema.
- Masas solo a primer orden, sin tamaños.
- Todo con supersimetría. Sin ella R8391 deja más parejas.
- La suma de energías es de la escritura (NS, cada giro entre 0 y 1/2). No le doy sentido físico propio.
- No he mirado si existe una cuerda de medias vueltas con mano, tres familias y ninguna clase girada bajo cero a la izquierda. El giro habitual empieza en −1/2 y no lo cumple.
- Ejecutado: `core_halves.py` entero y `ruff` sobre él. Ni pytest ni Lean.

## 9. Registro propuesto

| ID | Título | Estado |
|---|---|---|
| R12180 | A direction turned by half gives back +1/16, all that a still one costs, with 1/48 and 1/24 exchanged; a third gives back +1/48 = 1/72 + 1/144: every turned class of both roads has right NS vacuum 0, and 1/72 and 1/144 never appear with half turns | symbolic; checked by code |
| R12181 | With commuting half turns and only the unturned right class below zero, D - 2 = 8 / (number of elements): 8, 4, 2, then 1; 24 / [(1 + 2)(1 + 3)] = 2 holds in both roads, but 1 + 3 counts group elements for half turns and ways of closing for the third | symbolic; no common reason known |
| R12182 | A right-only pair of half turns needs a right lattice whose number of classes is a power of 2, so it shares none with the right-only third (3 or 27) | symbolic |
| R12183 | Right-only half turns fit on D6 (2, 2, 2 copies), D4 + A1 + A1 (1, 1, 2), A3 + A3 and A1^6 (1, 1, 1); the 16 points per class of T^6/(Z2 x Z2) at the SU(2)^6 point are 2^4 left weights times one right copy, and 4 x 2 = 8 at SO(12) | symbolic; examples, not a classification |
| R12184 | Neither road gives three families without a choice: half turns need 16 -> 1 in each of three classes (four halvings), the third needs the E6 house with one class of Q or two lines | symbolic, with literature hep-th/0403272, hep-th/9708112 |
| R12185 | Symmetric shifts alone do not give three generations in Z2 x Z2 orbifolds; free-fermion models with one generation per class use an asymmetric one | literature, hep-th/0403272 |
| R12186 | With one Q and one u in each half-turn class, a Higgs from an unturned plane gives first-order masses (m, 0, 0) and one from a turned class (m, m', 0): one heavy up is allowed, not forced | symbolic, right charges only |
| R12187 | Two half turns acting as phases on E8 leave E6, D6 + 2 A1, A7 or D4 + D4 as root systems: never a whole SU(3), so like the third they need Wilson lines | symbolic, complete list |
| R12188 | Second proof of R11786: root classes of E8 mod 2 leave a whole A2 only with 4, 5 or 6 independent elements of order two (A2 + A2, A2 + A1, A2) | symbolic |
| R12189 | With two half turns the unturned class has no net hand, and in each turned class the other half turn has phases 1/4 and 3/4 on the two hands; with a third the unturned class can be handed | symbolic; checked by code; pairs from R8391 |
| R12190 | Step three of the law has two roads, one third of a turn or two half turns; three turned planes and 8 - 6 = 2 are common, the prime 3 of the turn is a choice equivalent to asking for a single shortest operation | verdict, uses R8391 and R11820 |
| R12191 | None of three candidate facts (one heavy up, separate forces with k_Y = 5/3 at level 1, matter unlike antimatter) separates the two roads; the first only disfavours the third alone on E6 at first order | verdict |

R12192 a R12199 quedan libres.

**Mapa.** Vía «dos medias vueltas»: **abierta**, segunda forma del paso 3; no es candidata porque aquí no hay cuerda. Vía «el 3 sale de la materia con mano»: **apartada**. M56 no cambia.

## 10. Siguiente paso

La diferencia que queda es «una operación o dos». Una comprobación corta a mano: ¿hay alguna razón de consistencia, no de gusto, para que la operación sea una sola? Una pista: con dos que conmutan aparece un signo libre entre ellas (la torsión), que cambia 48 familias por 48 antifamilias; con una sola operación no hay signo que elegir. Si eso no lleva a nada, la ley queda con dos caminos y no conviene insistir.
