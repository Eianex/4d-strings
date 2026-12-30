**Decisión en 4D que cambia: «el giro actúa solo a la derecha» sale de la lista de frases que la ley necesita para dar 26, 10, 4, la lista cerrada y las familias enteras. Ningún hecho medido la pide. Las cuerdas que giran los dos lados vuelven a la lista de caminos.**

**Lo que sí se deduce es más débil: el giro no mueve nuestras cuatro cargas. Y se pierde una cosa: «ningún tamaño neutro» ya no sale gratis.**

# core-side: ¿pide algún hecho medido que la izquierda no gire?

> **Nota del 30 de diciembre de 2026, integración 74.** Registrado como R12380 a R12389; un autor. M1 no tiene tamaños neutros, pero tampoco está cerrada: con campos con carga abre dos direcciones (R9004).

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. CORE-83. IDs R12380 a R12389, solo propuestas. Rama `opus-5.5-high/core-side`. Un autor, sin revisar, a nivel árbol. No construye cuerdas ni busca nada. Programa: [core_side.py](../scripts/core_side.py), unos diez segundos; salida en [core_side.txt](../data/core_side.txt). Casi todo es conocido; no reclamo novedad.

## 1. Una página para el propietario

**La pregunta.** Una cuerda tiene dos lados. El derecho gira tres planos, y de ahí sale el 4. El izquierdo lleva las cargas. Hasta hoy poníamos a mano que el izquierdo no gira. ¿Lo exige algo que se haya medido?

**Qué necesitamos a la izquierda.** El lado izquierdo tiene 22 direcciones internas. Cada una es una carga. Las nuestras son cuatro:

- color: 2;
- fuerza débil: 1;
- hipercarga: 1.

2 + 1 + 1 = 4. Sobran 22 − 4 = 18.

**Qué hace girar planos izquierdos, por pasos.** Cada plano que gira un tercio de vuelta hace siempre lo mismo:

- quita 2 cargas;
- añade 6 tamaños neutros, porque comparte ángulo con los tres planos derechos: 2 × 3 = 6;
- sube 1/9 el punto de partida de la cuerda girada, que empieza en −1.

| Planos izquierdos girados | Cargas que quedan | Sobran, además de las 4 | Tamaños neutros | La cuerda girada empieza en |
|---:|---:|---:|---:|---:|
| 0 | 22 | 18 | 0 | −1 |
| 1 | 20 | 16 | 6 | −1 + 1/9 |
| 2 | 18 | 14 | 12 | −1 + 2/9 |
| 3 | 16 | 12 | 18 | −1 + 3/9 |
| … | −2 cada vez | −2 cada vez | +6 cada vez | +1/9 cada vez |
| 9 | 4 | 0 | 54 | −1 + 9/9 = 0 |

Con nueve quedan justo nuestras cuatro cargas. Con diez ya no caben. El nueve es un tope de la cuenta, no un candidato: la sección 4 lo baja a tres para quarks de clases giradas. **Si el plano izquierdo gira media vuelta, no comparte ángulo con los tercios de la derecha: añade 0 tamaños,** y el punto de partida sube 1/8.

*La tabla cuenta. No dice que exista una cuerda para cada fila.*

**¿Algún hecho medido obliga a la primera fila? No.** He probado los seis del encargo (sección 3). Uno empuja incluso al revés, y otro no decide:

- *Solo vemos una fuerza eléctrica de largo alcance.* Con la izquierda quieta sobran 18 cargas que hay que apagar después. Girar las quita de entrada.
- *Nadie ha visto media carga suelta.* M56, con la izquierda quieta, tiene partículas de carga 1/2. M1, que mueve la izquierda, no tiene ninguna. Pero M51 tampoco, y la tiene quieta. Lo que importa ahí es que el color y la débil sean de nivel 2, no el giro.

**La razón de fondo.** Cuántos planos giran a la izquierda **no es una propiedad fija de una cuerda.** Si un tamaño neutro llega a su valor más simétrico, el mismo giro se puede escribir como una simple fase, y las 2 cargas vuelven. Las familias, las fuerzas y D = 4 no cambian por el camino. Así que ninguno de esos hechos puede distinguir «gira» de «no gira».

**Qué queda en pie.**

| De la ley | ¿Sigue sin pedir la izquierda quieta? |
|---|---|
| 26, 10, 4 | sí |
| Lista cerrada de cargas ligeras | sí, con nivel 1 |
| Familias enteras | sí, con las mismas condiciones de antes |
| Ningún tamaño neutro | **no**: pide que los dos lados no compartan ángulo |

**Lo primero que falla.** La fuerza de largo alcance parecía la mejor razón. Pero el dilatón, que está siempre, ya choca con ese dato aunque la izquierda no gire. Hay que darle masa de todos modos. Los tamaños solo necesitarían lo mismo: pesar más de unos 5 milésimas de electronvoltio.

## 2. Impuesto, observado, deducido

| Enunciado | Tipo | Confianza |
|---|---|---|
| Cuerda cerrada, acoplo débil, campos libres, giro derecho de tres planos | IMPUESTO / paso 3 | – |
| Nuestras fuerzas viven en la clase sin girar y a la izquierda | IMPUESTO (hay clases giradas solo a la izquierda que no miro) | – |
| Gluones, fuerza débil e hipercarga son fuerzas de verdad, sin masa antes del Higgs | OBSERVADO | – |
| El giro deja quietas cuatro direcciones, las de nuestras cargas; k ≤ 9 | **DEDUCIDO** | *simbólico* |
| A nivel 1, tampoco mueve los portadores del color ni de la débil | **DEDUCIDO** | *simbólico* |
| Si un doblete de quark vive en una clase girada, k ≤ 3 a nivel 1 | **DEDUCIDO** | *simbólico* |
| k = 0 | **ni observado ni deducido** | contraejemplo: M1 |
| Que los dos lados no compartan ángulo | IMPUESTO, y solo para «ningún tamaño neutro» | – |

**Contraejemplo que tumbaría el resultado:** un dato medido que cambie al mover un tamaño neutro y que solo cuadre en k = 0. Lo he buscado en los seis de abajo, no en general.

## 3. Los seis hechos, uno a uno

| Hecho | Qué exige | Dónde falla como razón para k = 0 |
|---|---|---|
| **Nuestras cuatro cargas** | 22 − 2k ≥ 4 | permite k de 0 a 9 |
| **Nivel 1** | los portadores no se mueven | sigue permitiendo k > 0: M57 tiene k = 3 y nivel 1. Además el nivel no se mide directamente |
| **Carga entera** | con k_Y ÷ k_2 = 5/3 y fuerzas separadas, salir del nivel 1 | no fija k: M1 (k = 2) y M51 (k = 0) la cumplen |
| **Ninguna fuerza de largo alcance de un escalar** | que ningún escalar neutro sea ligero | el dilatón ya está en k = 0. M1 tiene k = 2 y ningún tamaño |
| **El fotón** | una dirección quieta | permite k hasta 10; y con k = 0 sobran 18 cargas |
| **Constancia de los acoplos** | que nada mueva α | a nivel árbol α lo mueve el dilatón, no los tamaños |
| **Materia con mano** | tres planos a la derecha | no mira la izquierda (R10849) |

**Escalares neutros, qué compra k = 0 y qué no** *(condicional)*.

- *Compra:* 6k escalares menos a los que dar masa. Con k = 3 son 2 + 18 = 20 neutros contando dilatón y axión. Con k = 0 son 2.
- *No compra:* el dilatón. A nivel árbol tira de un protón más de mil veces más que la gravedad (R12230). [MICROSCOPE](https://arxiv.org/abs/2209.15487) ve caer igual titanio y platino con η = (−1,5 ± 2,3 ± 1,5) × 10⁻¹⁵.
- *Basta con poca masa:* una fuerza como la gravedad debe acabarse antes de [38,6 micrómetros](https://arxiv.org/abs/2002.11761), es decir, 5,1 meV. En cuerdas sin supersimetría un lazo ya da energía a los tamaños (R11109), aunque el signo puede ser malo (R11844).
- *No miro la cosmología:* un tamaño que llene el universo y se desintegre tarde pide mucha más masa, como el dilatón (R12231).

**Constancia de α.** Los relojes de iterbio dan un cambio de 1,0 (1,1) × 10⁻¹⁸ [al año](https://arxiv.org/abs/2010.06620). Los tamaños solo entran en α a un lazo. Un tamaño quieto pasa la prueba igual que un dilatón quieto.

**Carga entera, por pasos.**

1. A nivel 1, con k_Y = 5/3 y color y débil separados, hay siempre alguna partícula de carga libre fraccionaria (`core-check56`, `core-predict`; es de Schellekens).
2. Para no tener ninguna hay que ir a nivel 2: cada fuerza nuestra es la parte común de dos copias.
3. Las copias se juntan de dos maneras. En M1 las intercambia el giro izquierdo. En M51 la izquierda solo recibe fases y las juntan campos encendidos.
4. Luego la carga entera habla del **nivel**, no del giro. Y hoy ni siquiera está probada para todas las masas: no ver fraccionarias solo dice que son pesadas o muy escasas.

*Primero escribí que la carga entera iría contra la izquierda quieta. Es falso: M51 es el contraejemplo.*

## 4. La frase que sí se deduce

> **El giro no mueve nuestras cuatro cargas.** A nivel 1, tampoco mueve ningún portador del color ni de la fuerza débil.

*Por qué.* Un portador de fuerza sin masa es una vibración izquierda que el giro deja igual. Cuatro de nuestros portadores conmutan: son cuatro direcciones quietas. A nivel 1 cada portador con carga tiene longitud² = 2 dentro de esas direcciones, así que tampoco se mueve. A nivel 2 es la suma de dos partes que el giro intercambia: la suma queda quieta y las partes no.

*Cuidado:* la primera mitad es casi una reformulación de «esas fuerzas existen». No predice nada nuevo.

**Y un tope para k que no conocía** *(simbólico)*. Una partícula sin masa no puede costar más de 1 a la izquierda.

1. Un doblete de quark gasta 1/3 en color y 1/4 en débil: 7/12. Quedan 5/12, menos lo de la hipercarga.
2. Cada plano girado un tercio gasta 1/9. Tres gastan 4/12 y caben. Cuatro gastan 4/9 = 0,444 y no caben, porque 5/12 = 0,417.
3. Con medias vueltas cada plano gasta 1/8. También caben tres: 3/8 = 0,375. Cuatro no.
4. A nivel 2 el quark cuesta menos y caben cuatro.

**Solo vale si el quark vive en una clase girada.** En M57 vive en la clase sin girar y el tope no actúa. Ahí hace falta otra cosa: nuestras cuatro cargas dan como mucho 11/18 del coste y tiene que llegar a 1, así que la partícula lleva también alguna carga oculta. *Que salga tres, como a la derecha, es la cuenta 5/12 ÷ 1/9 = 3,75. No le veo significado.*

## 5. Por qué k no es una propiedad de la cuerda

1. Un plano izquierdo en su punto más simétrico tiene 8 vibraciones: 2 del plano y 6 enrolladas. Forman un SU(3).
2. Un tercio de vuelta las reparte en 2 quietas, 3 con fase 1/3 y 3 con fase 2/3.
3. Una fase pura las reparte igual: 2, 3 y 3. Las dos operaciones son la misma, vista con otros ejes. *Comprobado con matrices 3 × 3.*
4. Tres planos en ese punto: 16 + 3 × 2 = 22 cargas y k = 0. Fuera de él: 16 cargas y k = 3.

El camino entre los dos es un tamaño neutro que sube o baja. No cambia D, ni las fuerzas que no toca, ni el número neto de familias. **Por eso ningún número neto puede elegir k = 0.** Es la vuelta a lo que ya vio `core-sizes` («la izquierda no gira depende de los ejes»), ahora como razón general. *Vale para giros que comparten ángulo. El intercambio de bloques de M1 no se puede reescribir así: baja el rango a 18 en todo punto.*

## 6. Control: dos cuerdas guardadas que giran los dos lados

| | M56 | **M1** | M57 |
|---|---|---|---|
| Izquierda | quieta | dos pares de planos intercambiados | tres planos, un tercio |
| k | 0 | 2, media vuelta | 3 |
| Cargas (rango) | 22 | 18 | 16 |
| Tamaños neutros | 0 | **0** | 18 |
| Nivel del color y de la débil | 1, 1 | 2, 2 | 1, 1 |
| k_Y ÷ k_2 | 5/3 | 10/3 ÷ 2 = 5/3 | 5/3 |
| Familias netas | 3 | 3 | 3 |
| Carga 1/2 suelta | **sí** (R11888) | **no** (R7151) | sí |
| Problema propio | nada sujeta el dilatón | masas de familias y neutrinos | escalares con color inestables (R11851) |

**M1 pasa los seis hechos igual o mejor que M56.** Solo falla «nivel 1», que no es un dato medido. Al ser de nivel 2, la lista cerrada de cargas no se le aplica: las familias enteras de M1 son un resultado de su lista, no de la ley.

He rehecho desde los datos guardados: niveles 2, 2 y 10/3 y cargas enteras en todos los campos sin color de los 272 de M1; tres familias, k_Y = 5/3 y los dobletes de quark (cuatro menos uno) en la clase sin girar en M57. El resto de la tabla es cita del registro.

## 7. Qué cambia en la ley

La frase impuesta 3 de `core-statement` («la operación no mueve las cargas») se parte en dos:

- **«No mueve nuestras cuatro cargas»**: deducida de que esas fuerzas existen.
- **«Los dos lados no comparten ángulo»**: impuesta, y solo para la rama «ningún tamaño neutro». Quien no la quiera debe dar masa a 6k escalares.

**Qué añade a 26 → 10 → 4:** nada al número. Lo libera de una hipótesis que no usaba, y dice cuál es la única rama que la necesitaba.

## 8. Correcciones

- **A `core-statement`, tabla, eslabón 4:** «22 × 2 = 44 de fuerzas» vale solo para k = 0. En general son (22 − 2k) × 2, fuera de los puntos simétricos.
- **Al encargo:** «nivel 1 / carga entera» iba como un solo hecho. Con k_Y = 5/3 y fuerzas separadas no caben juntos.

## 9. Límites

- Nivel árbol, campos libres, un giro de orden 3 o media vuelta. Ángulos mezclados: la regla es la de `core-sizes`.
- Nadie dice aquí que existan cuerdas para k = 1, 2 o de 4 a 9 con tercios.
- No miro clases giradas solo a la izquierda. Podrían traer fuerzas nuevas.
- «No he encontrado razón» no es «no existe». He probado los seis hechos del encargo.
- De los tres experimentos he abierto solo los resúmenes. Schellekens lo cito a través de nuestros informes.
- **Ejecutado:** `core_side.py` con sus cinco órdenes y `ruff` sobre ese archivo. Ni pytest ni Lean.

## 10. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R12380 | Each left plane turned by a third next to a right turn by thirds takes 2 commuting charges, adds 6 neutral sizes and raises the start of the turned class by 1/9; turned by a half it adds no size and raises 1/8 | symbolic, exact; extends R12200 |
| R12381 | Our four commuting charges allow up to nine turned left planes; massless carriers in the unturned class mean the turn fixes those four directions, and at level one also every carrier of colour and weak force | symbolic |
| R12382 | A quark doublet in a turned class allows at most three left planes turned by a third or by a half at level one, four at level two, for every k_Y from 1 to 8/3 | symbolic, exact |
| R12383 | At the symmetric point of a plane a third of a turn is a pure phase on the 8 currents of SU(3) (2, 3, 3): the number of turned left planes changes along a neutral size, so no net number can select zero | symbolic; second half by argument; does not cover exchanges of blocks |
| R12384 | None of our charges, level one, whole charge, absence of a long-range scalar force, the photon, constant couplings or handed matter asks for a still left side | verdict on the facts tried |
| R12385 | The absence of a long-range scalar force does not select a still left side: the dilaton is there with it, and M1 has a turned left side and no neutral size; it buys 6k fewer scalars above 5.1 meV | heuristic, uses R12230 and R12208 |
| R12386 | Whole charge at every mass, with separate forces and k_Y / k_2 = 5/3, asks for level two, not for a still or a turned left side: M1 joins the two copies by the left turn, M51 by fields switched on with a left side that only receives phases | symbolic with stored examples; uses Schellekens' result, R7151, R12285; the premise is not measured |
| R12387 | M1, with its left side turned (rank 18), passes the same facts as M56 and has whole charges where M56 has loose halves; it fails only level one, which is not measured | numerical, uses R7151, R10840, R11888 |
| R12388 | M57 (left turned in three planes) has levels (1, 1, 5/3) and three net families; its quark doublets, four minus one, are all in the unturned class | numerical |
| R12389 | 26, 10, 4, the closed list and whole families do not need a still left side; only 'no neutral size' does, in the form 'the two sides share no angle' | verdict, uses R10849, R12220, R12240 |

R12390 a R12399 quedan libres.

**Mapa.** Ley: **abierta**, con una frase impuesta menos en el tronco y en la rama de cargas. M1: **sin cambio de estado**; deja de estar fuera de la ley por girar la izquierda. M56: **candidata**, sin cambio. M57: **en reserva**, sin cambio.

## 11. Siguiente paso

Una sola pregunta a nivel 2: con color y débil a nivel 2 y k_Y = 10/3, como en M1, ¿qué cargas enteras caben con coste ≤ 1, y las sumas cuánticas siguen obligando a familias enteras? Es la cuenta de `core-family` con otros tres números. Si sale que sí al pedir además que no haya octetes con mano, M1 entra en la ley entera. R12240 avisa de que a nivel 2 falla sin esa condición.
