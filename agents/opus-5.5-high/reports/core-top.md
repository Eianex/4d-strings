**Decisión en 4D que cambia: el Higgs del quark top no sirve para justificar el estado sin masa de 1/6. La ley no lo necesita: 1/72, 1/144 y D = 4 ya salen de la parte de orden tres del giro.**

# core-top: ¿pone el top pesado al Higgs en el sector que paga 1/6?

Línea opus-5.5-high (Opus 5.6), 29 de diciembre de 2026. IDs R10920 a R10929, solo propuestas. Rama `opus-5.5-high/core-top`. Un autor, sin revisar. Programa: [core_top.py](../scripts/core_top.py), cinco minutos; salida en [core_top.txt](../data/core_top.txt). R2451, R2454 y R2455 son de Astra y se citan como suyos.

## 1. En una página

**Resultado.** No. Un top pesado no obliga al Higgs a estar en el sector del propio giro. En la cuerda donde el giro izquierdo es exp(2πiY), con el color y la fuerza débil que ese elemento deja, ese Higgs ni siquiera cabe ahí. A cambio aparece una forma más barata del paso 3.

**Palabras.** *Potencia*: cuántas veces se aplica el giro en un sector de la cuerda. El giro es (0, 1/6, 1/6, 1/3) de vuelta en los cuatro planos. *Acoplo directo*: un término con solo tres campos, Q, u y Higgs. *Dirección quieta*: la que no gira.

**El top, por pasos.**

1. El top pesa tanto como permite el campo de Higgs. Lo más sencillo es un acoplo directo. **Es una hipótesis**, con una salida que explico en el punto 4.
2. En un acoplo directo las tres potencias suman 0 o 6. El Higgs está en la potencia 1 solo si Q y u vienen de la 2 y la 3.
3. Nada de lo que he probado obliga a eso. En nuestras cuerdas guardadas lo normal es otra cosa: Q, u y Higgs los tres en la potencia 2.
4. La salida: si un campo neutro vale mucho, un término de cuatro campos también da un top pesado. Entonces la regla del punto 2 no se aplica.

**Lo que sale a cambio, por pasos.** Miro la potencia 2, donde los tres planos giran 1/3.

1. Una dirección quieta aporta −(1/24 + 1/48) = −1/16: su bosón y su compañero.
2. Una dirección girada 1/3 aporta +(1/72 + 1/144) = +1/48. **Devuelve justo un tercio.**
3. Cada dirección quieta se compensa con tres giradas. Hay 8 direcciones y se reparten en grupos de 1 + 3.
4. Direcciones quietas: 8 ÷ (1 + 3) = 2. Es D = 2 + 24 ÷ [(1 + 2) × (1 + 3)] = 4.

El factor (1 + 3) de la fórmula del dueño es entonces una cuenta de direcciones: **una quieta por cada tres giradas**. El bosón 1/24 se convierte en 1/72, y su compañero 1/48 en 1/144, con el signo cambiado. Que una dirección girada 1/p devuelva exactamente 1/p de una quieta solo pasa con p = 3, porque 4/p − 1 = 1/p.

En esa potencia el vacío vale 0. Un Higgs allí tiene masa cero **sin gastar ninguna vibración**. Ese es el Higgs del top en M30, M33, M35, M36, M37 y M38.

| Enunciado | Tipo | Confianza |
|---|---|---|
| Supercuerda a la derecha: 8 direcciones con sus compañeros | IMPUESTO aquí (paso 2 de la ley) | – |
| El top recibe su masa de un acoplo directo | IMPUESTO; el dato observado solo lo sugiere | – |
| Entonces: Higgs en la potencia 1 ⇔ Q y u en la 2 y la 3 | DEDUCIDO | *simbólico* |
| Q y u del top están en la 2 y la 3 | **ni necesario ni deducido** | *contraejemplos, numérico* |
| Con exp(2πiY) en los dos E8 y las fuerzas que él deja, no hay Higgs en la potencia 1 | DEDUCIDO | *simbólico* |
| Un giro de orden 3, él solo | IMPUESTO | – |
| Materia distinta de la antimateria a igual mano | observado | – |
| De esas dos: un plano quieto, D = 4, y aparecen 1/72 y 1/144 | **DEDUCIDO**, con R2451 y R10729 | *simbólico* |
| En esos sectores el vacío es 0 si y solo si D = 4 | DEDUCIDO | *simbólico* |
| El 2 y el 3 juntos en el **mismo** giro | IMPUESTO; nada observado lo pide aquí | – |

**Lo primero que falla.** El dato del top no fija la potencia. Hay cuerdas con los cuatro casos, así que no puede sustituir la hipótesis de R2454. Y en la versión nueva sigue impuesto el orden 3: hay cuerdas de D = 4 con materia de una mano sin él, como el giro (0, 1, 1, 2)/4 o la media vuelta de R9591.

## 2. Qué parejas de potencias

Se cuentan los campos de una mano, con sus momentos derechos. Solo existen en las potencias 0, 1, 2 y 3. Los términos directos posibles son cuatro: 0-0-0, 0-3-3, 1-2-3 y 2-2-2.

| Potencia del Higgs | Potencias de Q y u | Qué paga el Higgs | ¿Ve 1/72 + 1/144? |
|---|---|---|---|
| 0 | 0 y 0, o 3 y 3 | 1/2, el fermión de un plano interno | no |
| **1** | **2 y 3** | **1/6, el fermión del plano de 1/3** | **sí, los cuatro términos sumando −1/6** |
| 2 | 2 y 2, o 1 y 3 | **0** | **sí, compensándose: 2 × (1/24 + 1/48) = 6 × (1/72 + 1/144)** |
| 3 | 1 y 2, o 0 y 3 | 0, con modos de energía cero | no; ahí salen 1/48 y 1/24 |

En los cuatro casos la carga común del Higgs es 1 y gasta 1/6, si los tres planos suman una vuelta y los dos quarks son de la misma mitad (R10903). Eso no distingue potencias. *Simbólico.*

## 3. ¿Algo fuerza Q y u a las potencias 2 y 3?

**Dos argumentos exactos, y los dos van en contra.**

**Primero, cargas enteras en la red.** Uso el vector X = Y + peso de color + peso débil (Astra, R2455; en R720 estaba la misma cuenta). Vale un entero sobre toda partícula de carga eléctrica normal. Si X es un vector de la red izquierda, un campo así solo puede estar en la potencia k si k × (X·V) es entero, donde V es el desplazamiento. Astra lo aplicó al Higgs. Vale igual para Q y u:

| Orden de X·V | Potencias con partículas normales | Dónde puede estar el Higgs del top |
|---|---|---|
| 2 | 0 y 2 | 0 o 2 |
| 3 | 0 y 3 | 0 o 3 |
| 6 | 0 | 0 |
| 1 | todas | cualquiera |

En el orden 1, con un solo generador y a nivel 1 con k_Y = 5/3, X es una fuerza sin masa y las fuerzas conocidas quedan dentro de un SU(5) (Astra; no rehago su prueba). A k_Y = 17/3, X es más largo y eso no ocurre (R720, `core-families`). *Simbólico.*

**Segundo, el elemento de los cuatro términos.** Tomo g = exp(2πiY) en los dos bloques E8, sin otro desplazamiento. Cada bloque deja SU(6) × SU(3) × SU(2). Leo el color y la fuerza débil en ese SU(3) y ese SU(2). Los estados sin masa y sin carga del SU(6) son:

1. Potencia 1: triplete **y** doblete, como Q. Siente el 2 y el 3.
2. Potencia 2: solo triplete, como u o d. Siente el 3.
3. Potencia 3: solo doblete, como el Higgs o L. Siente el 2.

Un doblete sin color en la potencia 1 no cabe, aunque se le deje carga del SU(6): su longitud pasa de lo que admite un estado sin masa. Así que un acoplo directo entre campos girados y sin esa carga es **Q en la 1, triplete en la 2, doblete en la 3**. Es 1/6 + 1/3 + 1/2 = 1, y el Higgs lleva el 1/2. El estado de 1/6 × 1/6 de `core-both` se parece a un Q, no a un Higgs. *Simbólico.* La hipercarga no sale del mismo bloque: la da el SU(6) del otro. Si el color se lee dentro de un SU(6), como en `core-families`, este argumento no vale.

**Lo que no ayuda.** Las energías izquierdas permiten el doblete de Higgs en cualquier potencia. La anomalía suma todas las potencias y no fija cada una. La potencia 1 tiene un solo punto fijo a la derecha, lo que limita copias pero no obliga a nada.

## 4. Las cuerdas guardadas

Reconstruí todas las listas guardadas con el giro (0, 1, 1, 2)/6 supersimétrico que traen su desplazamiento, su color y su hipercarga: **1 164 casos en 684 desplazamientos**. No hay búsqueda nueva. «Permitido» es una regla exacta de cargas y momentos; el coeficiente no está calculado.

| | Casos |
|---|---|
| Con algún acoplo directo de quark up | 844 |
| Su Higgs puede estar en la potencia 0 | 121 |
| **en la 1** | **128 (15 %)** |
| en la 2 | 618 (73 %) |
| en la 3 | 129 |
| **solo** en la potencia 1 | 48 (6 %) |
| Con un doblete de Higgs en la potencia 1, lo use el top o no | 378 de 1 164 |

Un caso puede contar en varias filas. **Estas fracciones no dicen nada de la naturaleza.** Las listas se eligieron por tener tres familias, pocas parejas de más y, muchas, un solo up pesado. Hay varias hipercargas por cuerda.

**Las cuerdas con nombre.** Potencias en el orden Q, u, Higgs.

| Cuerda | Acoplos directos del up | ¿Higgs en la 1? |
|---|---|---|
| M30, M33, M35, M36, M37, M38 | 2-2-2 | no |
| M34, M40 | 0-0-0 | no |
| M31 | 0-3-3 | no |
| M39 | 2-2-2 | no |
| M43 | 2-2-2, 3-1-2, 3-3-0 | no |
| **M44** | 2-2-2, 3-0-3, **3-2-1** | **uno de los permitidos** |
| M27, sin supersimetría | 1-2-3 | no, aunque ahí hay un doblete |
| 610, giro (0, 1, 2, 3)/6 | 3-3-0, 0-3-3, 3-0-3 | no |
| M1, dos giros | sectores (3,1,2), (2,2,2), (1,3,2) en sextos | no: su Higgs gira (1/6, 1/2, 1/3), con vacío 0 |
| M41 y M42, con un valor neutro | 2-2-0 y 2-2-2 | no |
| **M46 y M47, con un valor neutro** | **1-2-1** y un campo neutro de la 2 | **sí, y no es un acoplo directo** |

M46 y M47 enseñan la salida del punto 4 de la primera página. Su Higgs del top está en la potencia 1 con Q y u en la 1 y la 2.

**Una regularidad a favor de la potencia 1.** En los 128 casos, un Higgs de la potencia 1 da masa a **un solo** quark up. Desde la potencia 2 pueden ser uno, dos o tres. Observamos uno. *Numérico, sin demostración.* La potencia 3 hace lo mismo en 128 de 129.

**El filtro de Astra (R2455).** En ninguno de los 1 164 casos X es un vector de la red. Los 128 con Higgs en la potencia 1 no la contradicen: seis tienen k_Y = 5/3 a nivel 1, y en los seis falla la cuantización normal de la red. En el resto k_Y no es 5/3 y X tiene una longitud que la red no admite.

**M27 tampoco es contraejemplo.** Tiene k_Y = 5/3, niveles 1 y un doblete en la potencia 1. Lo que no cumple es la cuantización: X se reparte entre un E8 y el E6, tiene longitud 2 y no es una raíz. Ya hay estados sin masa **sin girar** con carga fraccionaria (X = 1/2). X·V sale 0, pero no hay ninguna fuerza que lo acompañe. *Numérico.*

## 5. La parte de orden 3

**Cuenta general.** Un sector donde todo lo que gira lo hace 1/3, con D dimensiones, tiene vacío −(D − 4) ÷ 12.

| D | Vacío | Lo que paga un escalar sin masa |
|---|---|---|
| 10 | −1/2 | 1/2 |
| 8 | −1/3 | 1/3 |
| 6 | −1/6 | 1/6 |
| **4** | **0** | **nada** |

El escalón es siempre 1/6, el primer modo del compañero, 1/2 − 1/3. Por eso «cuesta 1/6» no elige D = 4 por sí solo: en tercios, 1/6 es D = 6. Lo que elige D = 4 es el equilibrio exacto.

**La deducción, sin suponer un estado sin masa.**

1. Un solo generador de orden 3. Todo plano que gira lo hace 1/3.
2. Con dos planos quietos o más, cada partícula aparece con las dos manos y las mismas cargas (R2451, el mismo argumento con cualquier fase). Se observa lo contrario.
3. Con cero planos quietos no hay espacio.
4. Queda uno: D = 4, tres planos a 1/3, y las energías 1/24, 1/48, 1/72 y 1/144 aparecen solas.

**Frente a R2454.** Allí se suponen el orden 6 exacto y un estado sin masa con vibración positiva. Aquí basta el orden 3. Se pierde el vacío −1/6 y el gasto de 1/6. Las cuentas son distintas y dan el mismo 2:

- Potencia 1: (1/6) ÷ (1/24 + 1/48 + 1/72 + 1/144) = 2.
- Potencia 2: 8 ÷ (1 + 3) = 2.

En una cuerda con el giro de orden 2 × 3 están las dos. En M20 y M21, que giran con orden 3, solo la segunda.

**¿Y el 2?** Ya está en el paso anterior: es el signo que trae los compañeros. `core-both` vio que ese 2 no es el del giro. Con esta lectura no hace falta que lo sea. El 2 da el paso 26 → 10 y el 3 da el paso 10 → 4.

## 6. La ley, en cinco pasos

1. **Cuerda cerrada.** 24 vibraciones a cada lado, D = 26. *Impuesto.*
2. **Hay electrones.** Una operación de orden 2 da compañeros a un lado. Cada dirección pesa 1 + 1/2 y quedan 24 ÷ (1 + 2) = 8. D = 10. *Deducido, si el espín 1/2 viene de ahí.*
3. **Hay quarks.** El otro lado conserva los 24. *Deducido (R10844).*
4. **Un giro de orden 3 en el lado de 8, y materia distinta de la antimateria.** Una dirección quieta por cada tres giradas: 8 ÷ (1 + 3) = 2. D = 4. *El orden 3 y que actúe él solo se imponen; el dato es observado; el reparto se deduce.* Contraejemplos sin el 3: (0, 1, 1, 2)/4 y R9591.
5. **Si el 2 y el 3 van en el mismo giro,** hay además un sector con vacío −1/6 que se paga con 1/6. *Impuesto.* El Higgs puede estar ahí y nada observado lo obliga. Contraejemplos: M30, M27 y 610.

**Qué gana el dueño.** El paso 4 se lee igual que el paso 2. Primero se cuenta cuánto pesa cada dirección, 1 + 2. Después, en grupos de cuántas se reparten, 1 + 3.

## 7. Correcciones y límites

- **Matiza la pista de la primera parte.** El bosón 1/24 pasa a 1/72 sin cambiar de tipo si el giro es 1/3. El cambio de tipo (1/24 a un compañero de 1/72) es propio de 1/6. Son dos lecturas de los mismos números.
- **Matiza `core-nosusy`, sección 5.** Decía que el Higgs en la potencia 2 no informa. No restringe los giros de orden 6, pero es el que ve el equilibrio 1 + 3 cuando los tres planos giran 1/3.
- **Qué estaba ya visto.** `core-two` sabía que (0, 1, 1, 1)/3 deja también dos direcciones, y `core-both` que la potencia 2 tiene vacío 0. Lo nuevo es leer ahí 1/72 y 1/144, el tercio exacto, el grupo 1 + 3 y que no haga falta pedir un estado sin masa.
- El paso 4 no explica por qué actúa un giro de orden 3 ni por qué uno solo. Con una segunda operación que distinga los planos quietos, R2451 no se aplica. Usa un dato medido en cuatro dimensiones.
- El orden 3 solo fija cuántas direcciones pueden ser grandes, no que lo sean (R10863).
- La cuenta por sectores es a nivel árbol. No protege la masa del Higgs a un lazo.
- En M44 hay varios Higgs permitidos; no sé cuál queda ligero. Los rangos son cotas por emparejamiento, sin signos.
- Fuera de la cuenta: las 1 129 filas de N(A4⁶) con SU(4) oculto y los hijos de M30 y M31, guardados sin color o en otra base; una fila de N(E6⁴); y M45, M48 y M49, de otros motores.
- Hay un solo código para los sectores. En las cuerdas con nombre los tipos coinciden con lo guardado en `sixth-susy` y `m27-higgs`.
- Ejecutado: `core_top.py` (rule, block, thirds, strings, tally, m27, s610, m1, value) y `ruff` sobre ese archivo. Ni pytest ni Lean.

## 8. Registro propuesto

| ID | Título | Estado |
|---|---|---|
| R10920 | With the turn (0,1,1,2)/6 the direct couplings join powers 0-0-0, 0-3-3, 1-2-3 and 2-2-2, so the Higgs of a directly coupled top sits in the generator's own sector if and only if Q and u come from powers 2 and 3 | symbolic |
| R10921 | If X = Y + colour weight + weak weight is a vector of the left lattice, all fields of standard charge sit in powers k with k X.V whole: 0 and 2, 0 and 3, or 0 alone for X.V of order 2, 3, 6; then no directly coupled top has its Higgs in power 1 (extends R2455 from the Higgs to Q and u, uses R720) | symbolic |
| R10922 | With g = exp(2 pi i Y) in both E8 and colour and weak force read in the SU(3) x SU(2) it leaves, SU(6)-neutral massless fields are (3,2) in power 1, triplets in power 2, doublets in power 3, and no colourless weak doublet fits in power 1 | symbolic |
| R10923 | In 1164 stored cases (684 shifts) with the supersymmetric turn (0,1,1,2)/6, 844 have an allowed direct up coupling; its Higgs can sit in power 0, 1, 2, 3 in 121, 128, 618, 129 of them, only in power 1 in 48; pre-selected lists, no evidence about nature | numerical |
| R10924 | In none of the 1164 cases is X a lattice vector; the six with k_Y = 5/3 and an up Higgs in power 1, and M27, fail the hypothesis of standard charges in the parent lattice, not level or k_Y | numerical |
| R10925 | In the 128 cases with an up Higgs of power 1, one such Higgs field gives a direct mass to exactly one up quark; from power 2 it can be one, two or three | numerical |
| R10926 | Up Higgs of the named strings: power 2 in M30, M33, M35 to M39, power 0 in M34 and M40, power 3 in M27 and M31, a zero-vacuum sector of order 6 in M1; power 1 is one allowed option in M44 and needs a neutral value in M46 and M47 | numerical |
| R10927 | The four energies 1/24, 1/48, 1/72, 1/144 add to -1/6 in power 1 and cancel in power 2, 2(1/24 + 1/48) = 6(1/72 + 1/144), where the massless Higgs spends no oscillator; powers 0 and 3 do not contain 1/72 and 1/144 | symbolic |
| R10928 | In a right NS sector where every turned plane turns 1/3 the vacuum is -(D - 4)/12; a turned direction gives back one third of a still one, so it vanishes only for 8/(1 + 3) = 2 still directions; a turn by 1/p gives back 1/p only for p = 3 | symbolic |
| R10929 | A single right generator of order three and matter whose charges differ from its antiparticle's at equal handedness leave one still plane, D = 4, and the energies 1/72 and 1/144, without assuming a massless state, order six or supersymmetry | symbolic, uses R2451, R10729 and R8380 |

R10930 a R10939 quedan libres.

## Nota al integrar (29 de diciembre, integración 60)

- `core-three` (R11021): el vacío cero no es propio de los tercios. El giro (0, 1, 1, 2)/4 tiene la misma energía total y el mismo número de maneras de cerrar. Lo propio del 3 es que una dirección girada devuelva justo un tercio.
- El orden seis en espinores del puente de Astra lo da la red si la izquierda no gira (R11029).

**Siguiente paso.** Una pregunta: ¿qué obliga a un giro de orden 3 en el lado de 8 direcciones? Primera prueba concreta: ver si la carga común W, A, Ā (el 3 que ya existe en toda cuerda de 4D con supersimetría a la derecha) y el giro de orden 3 son el mismo 3, usando M1 y M20, que lo tienen de las dos formas, y R9591, que no lo tiene.

## Nota al integrar (29 de diciembre, integración 61)

- El «una quieta por cada tres giradas» (R10928) es una cuenta correcta dentro de una escritura. La misma cuerda, escrita con otro giro, puede dar otras energías (R11053, R11054).
