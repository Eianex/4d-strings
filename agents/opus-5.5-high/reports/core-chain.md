**Decisión en 4D que cambia: la condición que hay que explicar es una sola, «ninguna cuerda girada empieza bajo cero por el lado de las cargas». Antes de buscarle una causa conviene ver si cabe en nuestro mundo: todas las cuerdas con tres familias que la cumplen tienen hoy una hipercarga demasiado débil.**

# core-chain: la ley 26 → 10 → 4 dicha una sola vez

> **Nota del 30 de diciembre de 2026, integración 89.** **CORRECCIÓN a la nota de la integración 88:** el orden 8 cae para cualquier lado izquierdo, sin suponer el toro girado igual (R8399, de Astra; R14340, R14343). Los tres planos iguales se deducen de las cinco frases.

> **Nota del 30 de diciembre de 2026, integración 88.** Deducida otra vez por la misma línea (`core-review8`, R14260): se mantiene con hipótesis. **Faltaba una:** el orden 8 llena el sitio, 2 × 12 = 24, y solo se excluye si el toro gira igual en los dos lados. D no cambia. Ninguna de las cinco frases sobra (R14262), y la más débil es la de «nada bajo cero».

> **Nota del 30 de diciembre de 2026, integración 84.** «Una D impar deja una dirección interna quieta» vale con **una** operación; con varias se llega a D = 3 (R11822). D = 2 cae solo por el argumento de la mano, y R12520 cubre de 3 a 10. Hay que decir las dos cosas juntas.

Línea opus-5.5-high (Opus 5.6), 29 de diciembre de 2026. IDs R11480 a R11492, solo propuestas. Rama `opus-5.5-high/core-chain`. Un autor, sin revisar, a nivel árbol. Programa: [core_chain.py](../scripts/core_chain.py), menos de tres minutos; salida en [core_chain.txt](../data/core_chain.txt).

## 1. En una página

**La idea.** Una cuerda cerrada tiene dos lados. El derecho lleva el espín y el izquierdo las cargas. La cuerda puede cerrarse tal cual o después de aplicarle una operación. Cada dirección de espacio gasta 1/24 de energía en cada *manera de cerrar*, y hay 1 para gastar.

1. **Paso 1. Sin operación.** Hay 1 manera. Caben 24 ÷ 1 = 24 direcciones. D = 24 + 2 = 26.
2. **Paso 2. Un signo** que separa bosones de fermiones. Hay 1 + 2 maneras. Caben 24 ÷ (1 + 2) = 8. D = 8 + 2 = 10.
3. **Paso 3. Se añade un tercio de vuelta** en todo lo que no es espacio. Hay (1 + 2) × (1 + 3) maneras. Caben 24 ÷ [(1 + 2) × (1 + 3)] = 2. D = 2 + 2 = 4.

**Lo que se supone.** Son cinco frases, con nombre:

| Nombre | Frase |
|---|---|
| **Espín** | El lado derecho es el de la supercuerda. Lo sugieren los electrones |
| **Una** | Actúa una sola operación, sobre las cargas E8 × E8 y un toro |
| **Todo gira** | Lo que no es espacio gira. No quedan direcciones internas quietas |
| **Peldaño** | El signo es un paso propio: al repetir la operación aparece el signo solo |
| **Cero** | Ninguna cuerda girada empieza bajo cero por el lado izquierdo |

**Lo que sale.** Si hay espacio, solo caben tres casos:

| D | Operación | Maneras | ¿Llena el sitio? |
|---|---|---|---|
| 10 | el signo | 3 | sí: 8 × 3 = 24 |
| 4 | media vuelta en los tres planos, orden 4 | 6 | no: 2 × 6 = 12 |
| **4** | **un tercio de vuelta en los tres planos, orden 2 × 3** | **12** | **sí: 2 × 12 = 24** |

**D = 8 y D = 6 caen sin mirar la materia.** *Demostrado a mano, a partir de la cota de Astra.*

**Y sale algo que no se había puesto.** En los dos casos de D = 4 la materia es distinta de la antimateria a igual mano. Hasta ahora ese hecho entraba como dato. Aquí es una consecuencia. *Demostrado a mano, sin líneas de Wilson.*

**Qué decide entre los tres casos.** Dos hechos observados:

1. La materia se distingue de la antimateria a igual mano. En D = 10 no puede. Queda D = 4.
2. Hay tres familias. La media vuelta da copias de cuatro en cuatro. El tercio, de tres en tres. Queda el 2 × 3.

**La única condición por explicar es Cero.** En el paso 2 significa «la cuerda es estable». En el paso 3 no. He construido tres cuerdas de **D = 6** con el signo y el tercio, sin taquión a ningún tamaño del toro. Cumplen todo menos Cero.

| | Qué |
|---|---|
| **Impuesto** | Espín, Una, Todo gira, Peldaño, Cero |
| **Observado y usado** | hay espacio; materia distinta de antimateria (quita D = 10); tres familias (quita la media vuelta) |
| **Deducido** | D = 4; el 3; los tres planos iguales; materia con mano; ninguna supersimetría en el espacio; 24 ÷ 12 = 2 como igualdad |
| **Falta** | una causa para Cero en el paso 3; la fuerza de la hipercarga; las masas; una energía de vacío pequeña |

**Lo primero que falla.** La hipercarga. Las cuerdas de esta ley con tres familias tienen k_Y = 17/3. Las fuerzas medidas piden cerca de 1,3 a la escala de la cuerda.

**La pregunta abierta, en una línea.** *¿Hay alguna cuerda que cumpla Cero, tenga tres familias y tenga k_Y = 5/3 o menos?* La sección 6 dice cómo calcularlo.

## 2. La demostración, y dónde entra cada frase

Llamo s a las direcciones de espacio sin contar la de propagación: s = D − 2.

1. **Cero, Una y Todo gira** dan el techo: s × (maneras) ≤ 24. Es la cota de Astra (R2462) y de `core-zero` (R11285). Supone que los recuentos se cierran salvo fases.
2. **Peldaño** obliga a que el orden sea par. Las maneras son 3 para el orden 2, 6 para el 4, 12 para el 6, 12 para el 8 y 18 para el 10.
3. **D = 8.** El techo deja 24 ÷ 6 = 4 maneras. Solo cabe el orden 2, que es el signo solo. No gira el plano interno. Choca con Todo gira.
4. **D = 6.** El techo deja 24 ÷ 4 = 6 maneras. Caben los órdenes 2 y 4.
   - El 2 es el signo solo y no gira nada.
   - El 4 pide que la operación repetida sea el signo. Son dos planos de media vuelta, y repetida da dos vueltas enteras. Cada vuelta entera es un signo, y dos signos se anulan. No sirve.
5. **D = 4.** El techo deja 24 ÷ 2 = 12 maneras. Caben 2, 4, 6 y 8.
   - El 2 no gira nada.
   - El 4 son tres medias vueltas. Repetida da tres vueltas, un número impar. Sirve.
   - El 6 son tres tercios. Sirve.
   - El 8 cae por la cuenta de fuerzas de `core-tension` (R11328): saldrían 61, y ese número tiene que ser par.
6. **D = 10.** No hay nada que girar. Queda el signo.
7. Una D impar deja una dirección interna quieta. En D = 2 el techo no dice nada. Por eso hace falta «hay espacio». ∎

**Respuesta a la pregunta del encargo.** «Usar las 12 maneras» no hace falta como exigencia. Con D = 4 y el signo dentro, el sitio que queda es 12 ÷ 3 = 4 maneras. Un primo nuevo p ocupa 1 + p. Entonces 1 + p ≤ 4, y **p = 3 es el único, y llena el sitio justo**. Lo que sí hace falta es decir «un primo nuevo», o usar las tres familias. Si no, queda la media vuelta.

**Qué hace cada frase si se quita.**

| Se quita | Qué vuelve |
|---|---|
| Espín | la cuerda bosónica, D = 26, con taquión y sin electrones |
| Todo gira | SO(16) × SO(16) enrollada en un toro, con cualquier D |
| Peldaño | D = 8 y 6 (`core-one`, sección 4); en D = 4, órdenes 8 y 9, y M52 |
| **Cero** | **D = 6 con 2 × 3 y sin taquión: sección 4** |

### Materia distinta de antimateria, deducida

1. Una mano lleva cuatro estados internos. Con la media vuelta sus fases son 3/4, 3/4, 3/4 y 3/4. Con el tercio, 1/2, 5/6, 5/6 y 5/6. La otra mano lleva las fases contrarias.
2. Tomo una carga izquierda de longitud² 2, de las que cambian de signo. Si su fase solo casa con una mano, aparece en ella 4 veces con la media vuelta y 3 con el tercio. Su opuesta aparece en la otra mano.
3. Nada más puede llevar esa carga. En los puntos fijos las cargas miden menos: 4/3 como mucho con el tercio y 5/4 con la media vuelta. En la clase del signo son vectores distintos.
4. ¿Existen esas cargas? Hay 256 que cambian de signo. Con la media vuelta, la mitad: 128. Con el tercio, si se cumple Cero, 256 = 88 + 84 + 84, y son 84. ∎

*Alcance:* materia distinta frente a las fuerzas que quedan. Que esa diferencia la note la fuerza débil depende de qué fuerza se llame débil. Con líneas de Wilson hay que volver a contar.

**Sin supersimetría.** El signo quita al compañero del gravitón en la clase sin girar. Por la clase del signo no vuelve, porque Cero obliga al signo a tocar las cargas.

## 3. Circularidades y mezclas

**¿Algún eslabón usa D = 4 para dar D = 4?**

| Eslabón | ¿Circular? |
|---|---|
| Techo: s × maneras ≤ 24 | no; vale para cualquier D mayor que 2 |
| «La materia se distingue, luego D = 4» (R10729, R11086) | es un dato medido en 4D: encaja, no explica |
| «D = 4, luego 12 maneras, luego 24 ÷ 12 = 2» | **sí, si se presenta como explicación de D** |
| La cadena de la sección 2 | no: D = 4 sale antes de mirar la materia. El dato solo quita el 10 |

**El 10 no se predice.** Lo trae la frase Espín: con supercuerda a la derecha, D ≤ 10 desde el principio. El techo da el mismo 8 por el otro lado. Son dos cuentas distintas con el mismo número. De los tres números, **solo el 4 se deduce**.

**Resultados de cuerdas distintas que se habían juntado.**

| Pieza | De qué cuerda es | ¿Entra en esta cadena? |
|---|---|---|
| Giro (0, 1, 1, 2)/6 y vacío derecho −1/6 | con supersimetría, giro solo a la derecha (M30, M51) | no |
| Estado sin masa que paga 1/6 | las mismas | no: aquí la materia de los puntos fijos paga 0 |
| exp(2πiY) en los dos E8 | incumple Cero: −1/6, −1/3 y −1/2 | no |
| Balance, 84 fuerzas, 896 fermiones | M50 y sus parientes | sí |
| Puntos fijos sin peso | M50 | es una propiedad, no un motivo |

**1/72 y 1/144 tienen tres lecturas, y son de cosas distintas:**

1. Parte 24: energía de una vibración izquierda de M50 que gira 1/3 o 1/6.
2. Parte 26: vibraciones de paso 1/3 y 1/6 en la cuerda de exp(2πiY).
3. Parte 40: lo que gasta *una dirección de espacio* en dos clases de cuerda cerrada de M50.

La cuenta de la ley es la tercera. La fórmula (1/6) ÷ (1/24 + 1/48 + 1/72 + 1/144) es 24 ÷ 12 con todo dividido entre 6. Ese 1/6 es la profundidad 1 repartida, no una partícula.

**Correcciones al LEAD.**

- **Partes 1 a 14:** «el giro de la ley es (0, 1, 1, 2)/6». En la cadena que llega al techo sin supersimetría es (0, 1, 1, 1)/3 con el signo.
- **Parte 24:** «solo D = 10 y 4» se había rebajado a una frase sobre maneras de escribir. Vuelve con otras hipótesis. Ya no usa las direcciones quietas de la izquierda. Sigue hablando de una pareja, cuerda de partida y operación, no de toda cuerda.
- **Parte 25:** para quitar D = 8 no hacen falta anomalías ni supersimetría si se aceptan Peldaño y Cero.
- **Parte 35:** «los órdenes 8, 9 y 11 dan el mismo techo». Con Peldaño caen los tres, y el rival que queda es el 4.
- **Parte 43:** «tres familias no seleccionan el 3». Cierto en su clase, giro solo a la derecha con supersimetría. En esta clase sí separan el 3 del 4, con el límite de la sección 5.
- **Parte 45:** coincide. Mi control de D = 6 añade que sin Cero también se pierde la dimensión.

## 4. El control de D = 6

Por qué la estabilidad no basta. Tomo el signo y el tercio, pero en dos planos. Dejo que la clase del tercio empiece en −1/3 por la izquierda. El balance cuadra:

1. Espacio: 4 direcciones × 12 maneras ÷ 24 = 2.
2. Energía: 1 de la cuerda sin girar + 3 × 1/3 de la clase del tercio = 2.

| Clase | Izquierda | Derecha | ¿Los dos bajo cero? |
|---|---|---|---|
| signo y tercio | 0 | −1/6 | no |
| tercio | **−1/3** | 0 | no |
| signo | 0 | −1/2 | no |

**No hay taquión a ningún tamaño del toro.** Hay tres parejas de elementos de E8 así. He contado su materia:

| Fuerzas de los dos E8 | Fermiones de una mano | De la otra |
|---|---|---|
| 160 | 784 | 784 |
| 106 | 676 | 676 |
| 88 | 640 | 640 |

La gravedad en seis dimensiones pide que las dos columnas coincidan. No lo usé para construirlas. La anomalía de las fuerzas también se puede compensar: la suma de cargas a la cuarta da 0,5 × (tamaño)² × (suma de cuadrados) en cuatro direcciones al azar. *Numérico.*

En ellas cada carga tiene su opuesta a igual mano. **El dato de la materia las quita; la estabilidad no.** No he mirado líneas de Wilson. No digo que sean nuevas y no se siguen estudiando.

## 5. ¿El 3 o la media vuelta?

El número neto de copias de cualquier partícula es:

- **media vuelta, orden 4:** 4 × a + (64 ÷ 2^k) × b, con k líneas de Wilson independientes, de orden 2;
- **tercio, orden 2 × 3, sin líneas:** 3 × a + 27 × b.

Con hasta cuatro líneas la media vuelta da múltiplos de 4. Con cinco, números pares. **Para tener tres hacen falta seis**, todas las que admite el toro. *Simbólico.*

Con seis líneas Cero todavía se puede cumplir. He probado 1500 grupos de seis líneas al azar que respetan un SU(3) × SU(2). El número neto de dobletes de quark fue 0 en todos. Con cinco salió 0, 4 u 8. *Muestra al azar, no demostración.* El contraejemplo sería un grupo de seis líneas con tres familias.

Con el tercio, `core-m50` guarda 25 cuerdas de una línea y 112 de dos que cumplen Cero y tienen tres familias. M50 las tiene sin ninguna.

## 6. Dos versiones, y la pregunta

| | A: los hechos dan el 2 × 3 | B: el 2 × 3 da D = 4 |
|---|---|---|
| Impuesto | Espín, Una, Peldaño, Cero: **cuatro** | Espín, Una, Todo gira, Cero, y la operación «signo por tercio»: **cinco** |
| Observado y usado | materia distinta de antimateria; tres familias | hay espacio |
| Deducido | Todo gira; D = 4; el 3; los tres planos iguales | D = 4; materia distinta de antimateria; copias de tres en tres |
| ¿Predice algo observado que no se puso? | no | **sí: D = 4 y la materia con mano** |

**A supone menos. B predice más.** La versión de la sección 1 está en medio. No pone el 3: lo cambia por Peldaño, y las tres familias eligen. Es la que recomiendo.

**Qué predice el paso 3 que puede salir mal.**

| Predicción | Frente a lo observado |
|---|---|
| Sin líneas: 84 fuerzas, 896 fermiones, 369 + 9 escalares | se conocen 12 fuerzas y 45 fermiones sin contar neutrinos diestros. Sobra casi todo; con dos líneas quedan de 26 a 34 fuerzas |
| Sin supersimetría hasta la escala de la cuerda | compatible: no se han visto supercompañeros. El Higgs ligero queda sin protección |
| **Cargas enteras y color y débil separados: k_Y ≥ 17/3** | **en contra.** La fuerza débil y la hipercarga darían sin² θ = 1 ÷ (1 + 17/3) = 0,15 a la escala de la cuerda. Con las partículas conocidas hace falta cerca de 0,43 |
| Tres planos iguales: masas (m, m, 0) a primer orden | **en contra** del dibujo observado, una grande y dos pequeñas. Campos encendidos o líneas pueden cambiarlo |
| Escala de la cuerda, unas 10¹⁸ GeV | fuera de alcance directo |
| Energía de vacío +0,116 M_s⁴ en M50 y dilatón que se escapa | **en contra.** Lo observado es unas 10¹¹⁷ veces menor |

*La materia extra no contradice nada si gana masa. Las otras tres líneas en contra son problemas de verdad.*

**Por qué sale 17/3.** Con desplazamientos sobre E8 × E8 las fuerzas están siempre a nivel 1. Ahí, si toda carga de la cuerda es entera, k_Y = 5/3 deja SU(5) entero (`core-m50`, R11104). Separados el color y la débil, lo siguiente es 17/3. **Quedan dos salidas:** admitir cargas fraccionarias que una fuerza oculta mantenga encerradas, o subir de nivel cambiando la operación.

### La pregunta que queda

**Cero es la condición sin causa.** Ya se han probado tres:

1. *Estabilidad:* vale en el paso 2 y no en el 3 (`core-rank` y la sección 4).
2. *Puntos fijos sin peso:* no es lo que mide un observador (`core-nine`).
3. *Energía total:* abierta; la calcula `core-min`.

Antes de buscar otra, hay que saber si nuestro mundo la cumple:

> **¿Existe una cuerda con todas las clases giradas en cero o más por la izquierda, tres familias netas, color y fuerza débil separados y k_Y ≤ 5/3?**

**Cómo calcularlo.** `core-m50` ya hizo la lista completa de dos líneas que cumplen Cero: 1829 clases, y 404 separan color y débil. Allí solo se buscaron hipercargas con cargas enteras. Con una línea sí se probaron 480 hipercargas con 5/3 y ninguna dio familias completas (R11104). Falta hacerlo en las 404: leer k_Y = 5/3, admitir cargas fraccionarias y comprobar que todas sientan una fuerza oculta que las encierre. El programa `core_m50.py` rehace la lista; guardadas con detalle solo están 112.

- **Si sale que sí,** hay un candidato que cumple la ley entera.
- **Si sale que no,** Cero no describe nuestro mundo en esa clase. Habría que cambiar la operación o soltar la condición. M30 y M51 tienen 5/3 y la incumplen.

## 7. Límites

- La cota se cita, con sus dos demostraciones. No la he rehecho. La exclusión del orden 8 viene de `core-tension` y usa el toro girado igual en los dos lados.
- Una sola operación. Con varias la tabla de la sección 1 no está demostrada.
- Cero y Peldaño son de la pareja cuerda y operación. Una misma cuerda puede escribirse de otra forma.
- «Tres familias» es la cuenta neta. No he comprobado masas ni vacíos.
- La sección 5 cuenta dobletes de quark, no familias completas. Al azar y solo con seis líneas entra una muestra.
- El cálculo de D = 6 es un control para decidir si la estabilidad explica Cero. No abre una línea en seis dimensiones.
- k_Y ≈ 1,3 y la escala de la cuerda son estimaciones a un lazo de `core-m50` y `core-nine`.
- Nada se presenta como nuevo. No he buscado en la literatura las tres cuerdas de D = 6 ni la cadena.
- Ejecutado: `core_chain.py all` y `ruff` sobre ese archivo. Ni pytest ni Lean.

## 8. Registro propuesto

| ID | Título | Estado |
|---|---|---|
| R11480 | Superstring on the right, one operation, every inner direction turned, the sign a power of the operation, nothing turned below zero on the left, D > 2: only D = 10 with the sign, and D = 4 with a half turn (order 4) or a third (order 2 x 3) in the three planes | symbolic; uses R2462 or R11285, and R11328 for order 8 |
| R11481 | In that class D = 8 and D = 6 fall without anomalies, supersymmetry or observed matter | symbolic, from R11480 |
| R11482 | The two D = 4 cases without Wilson lines have matter different from antimatter at equal handedness: weights of length squared 2 with net number 4 (half turn, 128 weights) or 3 (third, 84 weights at the ceiling) | symbolic |
| R11483 | In that class no gravitino survives: the sign removes it and the sign class cannot bring it back if it starts at zero or above | symbolic |
| R11484 | CONTROL: three D = 6 strings with sign x third in two planes, left energies (0, -1/3, 0), have no tachyon at any torus size; fermions 784 + 784, 676 + 676, 640 + 640 and factorised gauge anomaly | numerical; no tachyon by hand |
| R11485 | Hence absence of tachyons at every torus size cannot replace 'nothing turned below zero' when the third step fixes the dimension | symbolic, by R11484 |
| R11486 | Half turn, order 4: net copies are 4a + (64/2^k) b with k independent lines of order 2, a multiple of 4 up to k = 4 and even at k = 5; three families need six lines | symbolic |
| R11487 | Six independent lines can keep every fixed point at zero or above; in 1500 random sets that respect an SU(3) x SU(2) the net number of quark doublets is 0 | numerical, random sample |
| R11488 | SCOPE of R11260-R11271: three families do separate order 2 x 3 from order 4 inside the class of R11480 with at most five lines | symbolic, by R11486 and stored strings of core-m50 |
| R11489 | Of the three numbers only 4 is deduced: 26 and 10 are given by the kind of string, and 24/(1+2) = 8 repeats on the left what the superstring fixes on the right | verdict |
| R11490 | The readings of 1/72 and 1/144 in R11040-R11056, R11060-R11070 and R11383 refer to different quantities, and the second to a different string; they cannot be added in one chain | verdict |
| R11491 | With shifts on E8 x E8 the forces are at level 1, so whole charges with separate colour and weak force give k_Y >= 17/3 in every string of the class | symbolic, by R11104 |
| R11492 | The one condition left without a cause is 'nothing turned below zero on the left'; the next test is whether a string obeying it can have three families and k_Y <= 5/3 | verdict |

R11493 a R11499 quedan libres.

**Mapa.** Cuerdas de D = 6 con signo por tercio: **apartadas**, controles. M50: **laboratorio**, sin cambio. M30 y M51: sin cambio; están fuera de esta cadena.

**Siguiente paso.** El cálculo de la sección 6, empezando por las 404 clases de dos líneas que separan color y fuerza débil, con k_Y = 5/3 y cargas fraccionarias encerradas.

## Nota al integrar (29 de diciembre, integración 65)

Correcciones de la revisión de **Astra** (suyas), hechas sobre este informe antes de registrarlo:

1. **«Tres familias, luego 2 × 3» pide más de lo que se observa.** Lo que separa el tercio de la media vuelta es un número neto **impar** de copias de una misma representación, sin líneas de Wilson o con cinco como mucho. Ver tres familias ligeras no obliga a eso. En la tabla de la sección 1, «tres familias» debe leerse así, y «deducido: el 3» depende de esa condición (R11488).
2. **Hay otra condición que también quita la media vuelta: la traza.** En la cuerda con 504 estados de peso uno, la suma de fases de la operación es +1 para el orden 2 × 3. Para el orden 4 es 2 × (número de estados fijos) − 248, siempre múltiplo de 4. Pedir una traza impar excluye todos los órdenes que son potencia de 2, sin pedir que se llene el sitio. Es una condición añadida, no un hecho observado.
3. **La operación tiene que actuar en la derecha con su orden completo.** Si no, alguna potencia actuaría solo en la izquierda y la demostración no la excluye (R11480).
4. **«Todo gira» se refiere a las direcciones internas de la derecha.**

Lo demás queda igual. En particular, D = 8 y 6 siguen cayendo a mano, y D = 4 sale antes de usar las familias.

- R11488 se ha registrado con el título cambiado para recoger el punto 1.
- La pregunta final de la sección 6 está contestada, que no, para la clase de M52 (`core-m52`, R11446 a R11453). Para las 404 clases de dos líneas de M50 sigue abierta (`core-hyper`, en marcha).
- `core_chain.py` se ha repetido entero al integrar: misma salida.

## Nota al integrar (30 de diciembre, integración 66)

- **Corrección.** La sección 6 dice «M30 y M51 tienen 5/3». **M30 tiene k_Y = 3.** M51 sí tiene 5/3.
- **La pregunta de la sección 6 está contestada, que sí** (`core-hyper`, R11543 y R11544): 44 hijas de M50 cumplen las cinco frases, con tres familias, color y fuerza débil separados y k_Y = 5/3. A todas les sobra una fuerza sin masa sobre la materia (`core-m53`, R11645), así que ninguna sirve. La mejor era M53, apartada.
- «La hipercarga es demasiado débil en todas» vale solo con cargas enteras y fuerzas de una sola copia. Con dos copias de color y de débil sale 5/3 con cargas enteras, en M55 (`core-diag`, R11584).
- Esta es ahora la **versión A** de la ley. La versión B (`core-replace`, R11604) deja también solo D = 4, sin Cero, pero impone el 2 × 3.
