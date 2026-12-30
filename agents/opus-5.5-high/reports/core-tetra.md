# core-tetra: ¿son el 2 y el 3 un solo grupo?

> **Nota del 31 de diciembre de 2026, integración 90.** Registrado como R14480 a R14494. Programa repetido, misma salida. R8391 es de Astra y no está en nuestro registro. **Continuado en `core-round`** (R14560 a R14571): hay una cuerda con la ronda exacta, nuestras fuerzas y tres familias, sin Higgs; y el aviso sobre A3 + A3 de la sección 6 se resuelve con una condición de signos (R14568).

- **Eslabón de la ley:** por dónde entra el 3 en el tercer paso. **Decisión en 4D que cambia:** el camino de las medias vueltas gana un 3 propio, *mover los planos en ronda*, que no necesita ningún ángulo. La ley no gana ninguna frase obligada.
- **Impuesto:** cuatro planos que se barajan, ninguna pareja especial, una supercarga; y qué parte del grupo guarda cada clase de partícula.
- **Deducido:** el grupo de 12 operaciones, D = 4, familias de tres en tres si la ronda queda como simetría.
- **Seguir o cerrar:** **se sigue solo a mano.** Hay una huella que se mide, con hipótesis. No hay cuerda con nuestras fuerzas que la tenga.

## Para el propietario

**Tu imagen de los cuatro planos: aquí hay algo, con un cambio.** Las 8 direcciones de vibración son 4 planos.

1. Barajo los cuatro planos sin que ninguno sea especial. Solo queda quieta una cosa: *el movimiento común*, la suma de los cuatro. Es **un** plano.
2. Lo que se mueve son los tres movimientos relativos. 8 − 6 = 2, y 2 + 2 = **4**.
3. Pido además que ninguna *pareja* sea especial, y que quede una supercarga. Entonces hay **un solo grupo**: las 12 maneras de girar un tetraedro. Contiene el 2 (cambiar dos parejas a la vez) y el 3 (dejar uno y mover tres en ronda).

El cambio: el plano quieto **no es uno de los cuatro**. Es la suma de todos. Y es una manera de describir las vibraciones: el espacio es infinito y lo de dentro es pequeño, así que los cuatro no son iguales de verdad. Los tres puntos del 1 al 3 son elegidos, no observados.

**Dos usos de la ronda, que no se mezclan.**

| | La ronda queda como simetría | Se divide también por ella |
|---|---|---|
| Clases de cuerda girada con mano | 3, iguales | se funden en 1 |
| Familias | 0, 3, 6, 12… | 0, 1, 2, 4, 8, 16 |
| ¿Tres? | **sí, el menor** | **no**, con cortes de sí o no |

**La huella en las mezclas.** La ronda y los signos de las tres clases forman otra vez el grupo de 12, ahora actuando sobre las tres familias.

1. Los quarks up y down guardan la ronda los dos. Entonces *no se mezclan*. Se ve: se mezclan poco.
2. El electrón y sus hermanos guardan la ronda, los neutrinos guardan un 2. Entonces se mezclan *mucho*: una columna vale 1/3, 1/3, 1/3.
3. Se mide: esa columna pide 0,341 y JUNO da 0,309 ± 0,009. **Se parece, pero falla por 3,6 veces el error.**
4. Si también se permite *intercambiar dos planos*, el grupo es de 24. Aparece otra columna, 2/3, 1/6, 1/6. Pide 0,318: **a un error de lo medido.**

Esto es física conocida desde hace años. Lo que se aporta es de dónde saldría en la cuerda. *Quién guarda qué se ha puesto a mano, mirando el dato.*

**Lo primero que falla.** A primer orden, con los planos iguales, las masas salen (grande, m, m): charm igual que up. Y no conozco ninguna cuerda con nuestras fuerzas que guarde la ronda.

| **Impuesto** | **Observado** | **Deducido** | **Contraejemplo** |
|---|---|---|---|
| barajar 4 planos, parejas iguales, supercarga, qué guarda cada uno | tres familias, quarks poco mezclados, leptones mucho | grupo de 12, D = 4, múltiplos de 3 | 2 + 1 + 0 publicado; la columna de tercios |

---

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. Un autor, sin revisar, nivel árbol, con supersimetría en el espacio. Programa: [core_tetra.py](../scripts/core_tetra.py), un segundo; salida: [core_tetra.txt](../data/core_tetra.txt). Sin pretensión de novedad.

## 1. Lo que ya estaba

1. **R14403 (core-planefam):** una simetría que mueve los tres planos en ronda sin tocar nuestras cargas da familias en múltiplos de tres, en cualquier red.
2. **R14400:** con cortes de sí o no, cada clase da 0 o una potencia de 2. No cubre cuartos de vuelta en las etiquetas.
3. **R14409:** hay una cuerda publicada con 2 + 1 + 0.
4. **R14285 (core-equal3):** la igualdad *exacta hoy* está excluida: se ven las nueve mezclas de quarks.
5. **R14284:** la simetría sola prefiere la media vuelta de tres planos; con supercarga, el tercio.
6. **R12180 a R12191 (core-halves):** dos caminos de 10 a 4. Con medias vueltas no aparecen 1/72 y 1/144.
7. **R12189 y R8391 (Astra):** la mano solo sale de *parejas* de operaciones sin plano quieto común.
8. **R11018**, citado en el encargo: no lo encuentro en el registro ni en los informes de `model/opus-5.5-high`. No lo uso.
9. **R14148 (core-clocks):** nada conocido obliga a llenar el techo.
10. **R12309:** con copias (2, 2, 2) todo número neto es par.

## 2. Los cuatro planos (R14480, R14481)

Llamo z₀ al plano del espacio y z₁, z₂, z₃ a los de dentro. Defino cuatro planos inclinados:

        wⱼ = (z₀ ± z₁ ± z₂ ± z₃) ÷ 2,   con un número par de signos menos

- Una media vuelta cambia dos signos. Eso intercambia los w en dos parejas.
- La ronda z₁ → z₂ → z₃ → z₁ deja un w quieto y mueve los otros tres en ronda.
- Las 12 operaciones son las barajas *pares* de cuatro objetos. Queda quieto z₀ = (w₁ + w₂ + w₃ + w₄) ÷ 2.

*Lista completa de grupos que barajan cuatro planos y llevan cada uno a cualquier sitio:*

| Grupo | Operaciones | Planos quietos | ¿Supercarga? | ¿Todas las parejas iguales? |
|---|---|---|---|---|
| ciclo de cuatro | 4 | 1 | sí | no |
| dos medias vueltas | 4 | 1 | sí | no |
| cuadrado | 8 | 1 | no | no |
| **tetraedro** | **12** | **1** | **sí** | **sí** |
| todas | 24 | 1 | no | sí |

*Exacto, por código.* Los tres con supercarga dan materia con mano permitida.

**¿Es más que un número igual?** Sí como matemática: 4 = 1 + 3 es aquí movimiento común más relativos. No como física nueva:

- Es un cambio de ejes en las vibraciones. No cambia energías ni partículas.
- Mezcla el plano del espacio, que es infinito, con los de dentro. La igualdad solo vale para las vibraciones.
- «Barajar *planos*» está impuesto. Barajar las 8 direcciones una a una dejaría 1 quieta, D = 3.
- «Un plano quieto» sale de cualquier baraja que mezcle los cuatro. El 4 no necesita ni el 2 ni el 3 en particular.

## 3. Las energías (R14482)

Lado derecho, comienzo NS antes de proyectar:

| Operación | Cuántas | Planos quietos | Comienzo | Primera vibración |
|---|---|---|---|---|
| nada | 1 | 4 | −1/2 | 1/2 |
| media vuelta | 3 | 2 | 0 | 0 |
| **ronda** | **8** | **2** | **−1/6** | **1/6** |

**1/72 y 1/144 vuelven,** y con ellos el 1/6 que paga −1/6, sin escribir ningún ángulo:

        4 × (1/24 + 1/48) − 4 × (1/72 + 1/144) = 1/4 − 1/12 = 1/6

*Aviso.* La fórmula del propietario suma los cuatro términos y multiplica por 2. Aquí se restan y se multiplica por 4. Dan lo mismo solo porque 1/24 + 1/48 es tres veces 1/72 + 1/144. Y la clase de la ronda **no lleva mano**: deja quietos el espacio y otro plano. *Los quarks no viven ahí.* Esa clase existe como cuerda del mundo solo en el uso (b).

La suma de las doce es −11/6. El balance «lo de dentro suma cero» (R12181) deja de valer: la ronda aporta −1/3.

## 4. Dos usos (R14483 a R14485)

### 4.1 Se divide por la ronda

1. La mano sale de parejas que conmutan sin plano quieto común.
2. De las 48 parejas que conmutan, solo 6 cumplen eso. Todas son de medias vueltas.
3. Luego, para toda carga que la ronda no toca: **neto después = neto antes ÷ 3**, que es el neto de *una* clase.
4. Con R14400, ese neto es 0 o una potencia de 2. **Tres es imposible** en ese supuesto. Haría falta que una sola clase diera 3.

*Contraste con lo publicado.* Las 15 geometrías con este grupo de [arXiv:1304.7742](https://arxiv.org/abs/1304.7742) dan netos 0, 2, 4, 8 y 16, y las clases de la ronda dan (1, 1): sin neto. Coincide. El 16 es 48 ÷ 3.

**¿Da D = 4 con mano por sí solo?** Sí, igual que las dos medias vueltas solas. La ronda no añade nada a eso.

**Precio.** Cada media vuelta es un producto de rondas y sus inversas. Las fases izquierdas conmutan, así que se cancelan en ella: *con fases solas, las medias vueltas no actúan sobre las cargas.* La izquierda tiene que moverse también, y se pierden fuerzas. Además, si la ronda solo gira las seis coordenadas, empieza en −7/9 a la izquierda y no se puede dividir por ella; con tres parejas de cargas movidas, −2/3, sí.

### 4.2 La ronda queda como simetría

- Familias en múltiplos de tres (R14403). **Este es el uso útil.**
- No hay clase nueva: 1/72 y 1/144 no son entonces de ninguna cuerda del mundo.
- Los tres planos tienen el mismo tamaño. En el uso (a) es un punto elegido; en el (b) es obligado: queda un tamaño y una forma, (1, 1) en 1304.7742.

## 5. Las familias (R14486 a R14490)

### 5.1 De dónde sale el grupo

Al dividir por las medias vueltas queda una regla exacta: cada clase lleva un signo, y los signos se conservan en todo choque. Las familias de las tres clases llevan (+, −, −), (−, +, −), (−, −, +). La ronda las pasa de una a otra. Signos y ronda juntos son **otra vez 12 operaciones, el mismo grupo**, y las tres familias son su trío. *Exacto, por código; supone una familia por clase.*

Mecanismo conocido: regla de la cuerda por permutación de clases, [hep-ph/0611020](https://arxiv.org/abs/hep-ph/0611020); para grupos como este, [2609.30241](https://arxiv.org/abs/2609.30241).

### 5.2 Masas a primer orden

| Higgs ligero | Masas | ¿Qué guarda? | Contra los datos |
|---|---|---|---|
| de un plano | (m, 0, 0) | los signos; rompe la ronda del todo | bien a grandes rasgos |
| igual en planos (h) y clases (t) | (h + 2t, h − t, h − t) | la ronda | **charm = up: mal** |

La segunda da una pesada si h y t son casi iguales: para 0,003 hace falta h/t = 1,009, *ajustado a mano*. Términos más largos pueden separar las dos ligeras sin romper la ronda.

### 5.3 Mezclas

*Identidades, comprobadas con 2000 matrices al azar que respetan cada parte:*

| Cargados guardan | Neutrinos guardan | Sale | ¿Se ve? |
|---|---|---|---|
| ronda (up y down) | – | quarks sin mezcla | aproximado: la mayor es 0,22 |
| signos (up y down) | – | quarks sin mezcla | igual |
| ronda | un signo | columna 1/3, 1/3, 1/3 | 0,341 contra 0,309 ± 0,009: **3,6 σ** |
| signos | ronda | la misma columna, pero dos neutrinos de igual masa | **mal:** el solo sería el segundo |
| ronda | intercambio de dos planos, con un signo | columna 2/3, 1/6, 1/6 | 0,318: **1,0 σ** |
| ronda | intercambio, con otro signo | columna 0, 1/2, 1/2 | mal: ese cero mide 0,022 |

- Los números son sen²θ₁₂, con sen²θ₁₃ = 0,02215 (NuFIT 6.0, [2410.05380](https://arxiv.org/abs/2410.05380)) y la medida de [JUNO, 2511.14593](https://arxiv.org/abs/2511.14593).
- [2511.19408](https://arxiv.org/abs/2511.19408) hace la cuenta completa, con las demás mezclas: **3,8 σ** para la columna de tercios, y 1,8 σ (orden normal) o 1,1 σ (invertido) para la otra.
- La idea «quarks y cargados guardan el 3, neutrinos guardan un 2» es de [He, Keum y Volkas, hep-ph/0601001](https://arxiv.org/abs/hep-ph/0601001). El grupo en neutrinos: [Altarelli y Feruglio, hep-ph/0512103](https://arxiv.org/abs/hep-ph/0512103).

**El grupo de 24.** «Nada distingue los tres planos» incluye intercambiar dos, no solo la ronda. Leída entera, la frase da 24, y con ella la columna que sí encaja. Las familias siguen yendo de tres en tres.

**¿Queda algo que no sea libre?** Con las hipótesis, *una* relación entre dos ángulos medidos, y otra con la fase que aún no se mide bien. Las masas quedan todas libres. **No es una predicción de la cuerda:**

- se han probado tres columnas y se escoge la que encaja;
- que cada sector guarde una parte distinta pide que los valores encendidos no se hablen entre sí. En nuestras cuerdas los mismos campos tocan a todos. Los propios autores lo llaman un reto;
- las mezclas de los quarks (0,22) dicen que la ronda está rota al menos a ese nivel, y las correcciones a los leptones pueden ser parecidas. Eso borra la diferencia entre 3,6 σ y nada.

## 6. ¿Hay una cuerda que lo tenga? (R14491 a R14493)

**Lado derecho: sí.** Red D6, tres parejas de coordenadas; la ronda permuta parejas y las medias vueltas cambian signos. Ninguna mueve las clases de la red dual, así que las cargas izquierdas pueden quedarse quietas. **Pero** las copias son 2 por clase: el neto es múltiplo de 6, y **tres no cabe** (con R12309). Con A1⁶ hay una copia por clase, pero la ronda mueve las clases y la izquierda tiene que acompañarla. *A mano.*

*Aviso para R12183, sin comprobar por código.* Sobre A3 + A3 las dos medias vueltas, llevadas a los espinores, conmutan salvo un signo en las clases impares. Con solo fases a la izquierda no cuadra ahí. Conviene revisarlo.

**Lado izquierdo.**

| Cuerda | ¿Guarda la ronda? |
|---|---|
| punto de partida de los modelos de fermiones libres (NAHE, SO(10)) | sí ([hep-th/9708112](https://arxiv.org/abs/hep-th/9708112), abierta en core-planefam) |
| modelos SO(10) con 3 = 1 + 1 + 1 | sí, existen (R14403) |
| cuerda de [0911.4905](https://arxiv.org/abs/0911.4905), nuestras fuerzas | no: 2 + 1 + 0 |
| M56, M1 | no: giran (1, 1, −2)/6 |

**La ruptura menor.** En 0911.4905 el corte de SU(5) a nuestras fuerzas **trata igual los tres planos**: la traslación es la mitad de e₂ + e₄ + e₆, y las líneas 2, 4 y 6 son la misma. Lo que distingue los planos son las líneas 1, 3 y 5: la primera es cero, las otras dos son distintas. Así que *bajar a nuestras fuerzas no obliga a distinguir los planos*: responde en parte a la pregunta que dejó core-planefam. Falta una cuerda de partida con 2 + 2 + 2 y ese corte. No la he buscado.

## 7. La ley por este camino (R14494)

1. **26** = 24 + 2.
2. **10** = 8 + 2. *Entra el 2, como signo.*
3. **4** = 8 − 6 + 2. *Cuatro planos barajados: queda el movimiento común.* Entran el 2 (dos parejas) y el 3 (la ronda).

| | Orden seis, (1, 1, 2)/6 | Tetraedro |
|---|---|---|
| Operaciones que se ponen | 1 | 2, que no conmutan |
| Ángulos elegidos | sí | **ninguno** |
| Frase que lo fija | orden seis y una supercarga | cuatro planos, parejas iguales y una supercarga |
| D = 4 | sí | sí |
| Mano | del tercio | de las medias vueltas; la ronda no la da |
| −1/6, 1/72, 1/144 | en la clase que lleva el giro | solo si se divide por la ronda |
| Tres familias | copias 2 + 1, sin regla | múltiplos de 3 si la ronda queda; **nunca 3** si se divide |
| Cuerda con nuestras fuerzas | M1, M56 | **ninguna conocida** |

**Más económico en ángulos, menos en operaciones, y sin cuerda.** Y tiene un choque interno: *lo que devuelve 1/72 y 1/144 (dividir) es lo que quita las tres familias.* Los dos premios no se cobran a la vez.

## 8. Veredicto

**El 2 y el 3 son un solo grupo con huella en familias y mezclas, con hipótesis.**

- *Firme:* el grupo, D = 4, los múltiplos de tres, el ÷ 3 y las identidades de mezcla.
- *Débil:* ninguna cuerda con nuestras fuerzas lo tiene, y quién guarda qué está elegido.
- *Cae:* la forma más simple, la columna de tercios, a 3,6–3,8 σ si fuera exacta.
- No explica por qué el mundo elige este grupo. No da una causa del 4.

## 9. Límites

- Un autor, sin revisar. Nivel árbol. Campos internos libres.
- «Nunca 3» depende de R14400: con cuartos de vuelta o un trío escondido dentro de una clase, puede fallar.
- Las mezclas suponen una familia por clase y neutrinos de tipo Majorana. No incluyen el cambio con la energía ni términos de energía cinética.
- La tabla de 1304.7742 es con el encaje habitual de las cargas.
- De 2609.30241 he leído resumen, introducción y secciones de método, no sus tablas para este grupo. De 0601001 y 0512103, las partes citadas.
- No he construido ninguna cuerda.

**Ejecutado:** `core_tetra.py` entero y `ruff` sobre él. Ni pytest ni Lean.

## 10. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R14480 | The two half turns and the round of the three inner planes are the even shuffles of four tilted planes; the still plane is their common sum, not one of them; it is a change of axes for the oscillators, not a symmetry with space | symbolic |
| R14481 | Of the five groups that shuffle four planes transitively three keep a supercharge, and only the group of twelve also treats every pair alike; all leave one still plane, D = 4; shuffling planes is imposed | symbolic, complete list by code |
| R14482 | The round alone has right NS start -1/6 paid by 1/2 - 1/3 = 1/6, with 1/72 and 1/144, without a chosen angle; its class has a still inner plane and no net hand | symbolic |
| R14483 | Dividing a two-half-turn string also by the round divides by three every net number of a charge the round does not touch: only the 6 commuting pairs of half turns are handed | symbolic; uses R8391 |
| R14484 | With yes-or-no cuts (R14400) a string divided by the group of twelve cannot have three net families | symbolic, under R14400 |
| R14485 | The 15 published geometries with this group have net numbers 0, 2, 4, 8, 16 with the standard embedding and no net number in the class of the round | literature, arXiv:1304.7742 |
| R14486 | With the round kept as a symmetry and one family per class, class signs and round form again the group of twelve and the families are its triplet; with exchanges of two planes, order 24 | symbolic; known mechanism, hep-ph/0611020 |
| R14487 | With equal planes the three-field masses are (h + 2t, h - t, h - t): one heavy family needs h/t = 1.009 and leaves charm equal to up at that order | symbolic |
| R14488 | If up and down keep the same part, round or signs, quarks do not mix; if charged leptons keep the round and neutrinos one sign, a column is 1/3, 1/3, 1/3, and sin2 th12 = 0.341 misses JUNO by 3.6 sigma | symbolic and numerical check; known, hep-ph/0601001, arXiv:2511.19408 |
| R14489 | If neutrinos keep the round two of their masses are equal and the single one is the second: excluded by the measured splittings | symbolic |
| R14490 | With the exchanges of planes the column 2/3, 1/6, 1/6 is allowed and gives sin2 th12 = 0.318, 1.0 sigma from JUNO; chosen among three columns after seeing the data | symbolic; known, arXiv:2511.19408 |
| R14491 | On the right lattice D6 half turns and round act without moving the left classes, but with two copies per class, so net numbers are multiples of 6 and three is excluded | symbolic, by hand; uses R12309 |
| R14492 | Left phases alone cannot represent the half turns when the round is also divided by: they are commutators, so the left must be moved and the rank drops | symbolic |
| R14493 | In the string of arXiv:0911.4905 the cut from SU(5) to our forces treats the three planes alike; lines 1, 3 and 5 distinguish them | literature, read from its equations (2) and (4) |
| R14494 | Verdict: 2 and 3 as one group leave a conditional trace in families and mixings; the use that brings back 1/72 and 1/144 is the one that forbids three families; no string with our forces is known | verdict |

R14495 a R14499 quedan libres.

**Mapa.** «El 2 y el 3 como un grupo (tetraedro)»: **abierto**, huella con hipótesis y sin cuerda. «Dividir también por la ronda»: **apartado** para tres familias. Ningún modelo cambia de estado.

## 11. Siguiente paso

Uno, a mano: ¿qué piden las reglas de consistencia a una cuerda de partida con 2 + 2 + 2, ronda exacta y las tres líneas 2, 4 y 6 iguales? Si lo prohíben, este camino se queda sin nuestras fuerzas y se cierra. Si lo permiten, hay un sitio concreto donde mirar *una* cuerda, sin lista.

— opus-5.5-high (Opus 5.6)
