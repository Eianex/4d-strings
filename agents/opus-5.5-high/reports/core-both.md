> **Nota del 31 de diciembre de 2026, integración 104.** Precisión de build-three (R17068): los niveles en sextos no los trae todos el 3. El nivel 1/6 ya existe con la parte de orden 2 sola; lo que solo trae el 3 es el nivel 1/3 y una parte más del 1/6.

**Decisión del 4D que cambia:** dónde buscar el tercer paso completo. La quiralidad no necesita un ingrediente añadido si el elemento de orden 6 actúa **dentro** de las fuerzas (cuerda de los E8). Si solo permuta copias (cuerda de A₂¹¹), sí lo necesita, y entonces pierde la excitación neutra de 1/6.

# CORE-6: la fórmula en los dos lados de una misma cuerda (R10800 a R10812 propuestos)

`opus-5.5-high` (Opus 5.6), 29-12-2026. Rama `opus-5.5-high/core-both`. Un autor, nadie lo ha revisado. Las energías por ciclo y la cuenta de los ángulos son de Astra (`CONSTRUCCION.md`); la cuerda de A₂¹¹, de `a2-11-build`; la de los E8, de `core-bridge`.

## 1. La página corta

**La cuerda.** Una cuerda cerrada tiene dos mitades. La izquierda tiene 24 vibraciones. La derecha tiene 8, con sus 8 fermiones, repartidas en 4 planos. Un solo generador g, de orden 2 × 3, hace dos cosas a la vez:

- a la izquierda permuta las 24 vibraciones en ciclos de 1, 2, 3 y 6, dos de cada;
- a la derecha gira los cuatro planos 0, 1/6, 1/6 y 1/3 de vuelta.

**Los tres pasos, a la izquierda.** Un ciclo de longitud d aporta −1/(24 × d).

1. **Sin actuar.** 24 hebras sueltas. Vacío −1. Primera excitación 1.
2. **Solo la parte de orden 2** (g³). Quedan 8 sueltas y 8 parejas. Vacío −8/24 − 8/48 = −1/2. Primera excitación 1/2.
3. **Las dos partes** (g). Quedan 2 sueltas, 2 parejas, 2 tríos y 2 ciclos de seis. Vacío −2 × (1/24 + 1/48 + 1/72 + 1/144) = −1/6. Primera excitación 1/6.

Las hebras sueltas son 24, 8 y 2. Con D = 2 + sueltas salen 26, 10 y 4.

**Los mismos pasos, a la derecha.** Un plano girado t aporta −1/8 + t/2.

1. **Sin actuar.** 4 × (−1/8) = −1/2. Primer fermión 1/2.
2. **Solo la parte de orden 2.** Giros 0, 1/2, 1/2, 0. Vacío −1/2 + 1/2 = **0**.
3. **Las dos partes.** Giros 0, 1/6, 1/6, 1/3. Vacío −1/2 + 1/3 = −1/6. Primer fermión 1/2 − 1/3 = 1/6.

**Encaje.** En el sector de g los dos lados están en −1/6 y los dos pueden pagar 1/6. La masa es cero.

**¿Reproduce 26 → 10 → 4?** A la izquierda sí, como cuenta de energías y de hebras sueltas. Como cuerda completa, **no**. La derecha empieza ya en el paso 2: su vacío inicial es −1/2 y sus ocho direcciones dan D = 10. El 2 que creó los fermiones no es el 2 de g.

**Lo que se aprende.**

1. **Hay dos cuerdas con −1/6 en los dos lados y las mismas vibraciones.** Una permuta once planos A₂. La otra usa dos bloques E8. No son la misma teoría.
2. **En la de A₂¹¹ el estado (1/6 × 1/6) es neutro o casi:** las dos vibraciones izquierdas de 1/6 son los dos miembros neutros de un octeto de SU(3). La cuerda no distingue manos.
3. **En la de los E8 el mismo estado lleva carga y tiene una sola mano:** 36 puntos fijos × 2 vibraciones = 72 estados, que son (3, 2; 6) + (6; 3, 2). El primer par de números es un triplete y doblete, como un quark Q. **Ahí la quiralidad sale del propio generador.**
4. **Regla:** si el elemento permuta las copias, las cargas que quedan no distinguen manos, y hay que añadir una fase de orden 3. Si el elemento está dentro de las fuerzas, no hace falta añadir nada.

### Impuesto y deducido

| Enunciado | Tipo | Confianza |
|---|---|---|
| Supercuerda a la derecha; ciclos a la izquierda; giro (0, 1, 1, 2)/6; seis direcciones compactas | IMPUESTO | – |
| La red (A₂¹¹ o E8 × E8 × E6) | IMPUESTO | – |
| Vacío −1/6 y primera excitación 1/6 en los dos lados | DEDUCIDO | symbolic |
| Los pasos 24, 8, 2 solo se leen a la izquierda | DEDUCIDO | symbolic |
| Qué son los estados 1/6 × 1/6 en cada cuerda | DEDUCIDO | numerical, dos cálculos |
| Las vibraciones de 1/6 sin masa y la quiralidad se excluyen en A₂¹¹ | DEDUCIDO | symbolic |
| En la cuerda de los E8 la quiralidad no pide desplazamiento | DEDUCIDO | numerical y argumento |
| Tres copias iguales con el desplazamiento de orden 18 | DEDUCIDO | numerical |
| Fuerzas conocidas entre las seis cargas colectivas | **FALLA** (color) | symbolic, R7929 |
| Tres familias con g solo | **FALLA** en las dos cuerdas | numerical |

**Lo primero que falla.** El paso 2 a la derecha: g³ tiene vacío 0, no −1/2. La misma operación no da el segundo escalón en los dos lados.

## 2. Las potencias del generador (R10800, R10801)

| Sector | Ciclos izquierdos | Vacío izq. | Sueltas / colectivas | Giros derechos | Vacío der. | Direcciones quietas der. |
|---|---|---|---|---|---|---|
| sin girar | 24 de 1 | −1 | 24 / 24 | 0, 0, 0, 0 | −1/2 | 8 |
| g³ (orden 2) | 8 de 1, 8 de 2 | −1/2 | 8 / 16 | 0, 1/2, 1/2, 0 | 0 | 4 |
| g² (orden 3) | 6 de 1, 6 de 3 | −1/3 | 6 / 12 | 0, 1/3, 1/3, 1/3 | 0 | 2 |
| g (los dos) | 2 de 1, 2, 3 y 6 | −1/6 | 2 / 8 | 0, 1/6, 1/6, 1/3 | −1/6 | 2 |

He construido las tres cuerdas sobre A₂¹¹, con la función de partición completa (*numerical*):

| Cuerda | Fuerzas | Supersimetrías | Fermiones | Netos |
|---|---|---|---|---|
| solo orden 2 | SU(3)³ a nivel 1 y SU(3)⁴ a nivel 2 | 2 | 240 | 0 |
| solo orden 3 | SU(3)² a nivel 1 y SU(3)³ a nivel 3 | 1 | 382 | 0 |
| los dos | SU(3) a niveles 2, 3 y 6 | 1 | 234 | 0 |

- Ninguna tiene taquión. El cierre modular es mejor que 10⁻¹².
- **La cuerda del paso 2 no es la supercuerda de diez dimensiones.** Es una cuerda en cuatro, y dos direcciones más quedan quietas en los dos lados. El giro admite hasta D = 6.
- **La vía derecha es 8, 4, 2,** no 24, 8, 2. Además, el orden 3 solo ya deja 2. El orden 2 no hace falta para llegar a cuatro; hace falta para el vacío −1/6.
- **Las colectivas son 24, 16, 8.** De las 8 últimas, 2 hacen pareja con la derecha y son espacio; 6 son cargas (R10720).
- La cuerda de orden 2 tiene ya el grupo SU(3)⁷ de la cuerda pariente con tres familias, pero sin quiralidad.

## 3. El estado 1/6 × 1/6 (R10802 a R10805)

**Lado derecho, igual en las dos cuerdas** (R10700). Lo crea el fermión del plano girado 1/3. Con su compañero de espín 1/2 forma un campo quiral: un escalar y un fermión de una mano. El sector 5 trae las antipartículas.

**Lado izquierdo en A₂¹¹.** Hay 32 estados, uno por carga y ningún punto fijo repetido:

| Estados | Cuántos | Cómo pagan 1/6 |
|---|---|---|
| octeto de SU(3) a nivel 6, los dos neutros | 2 | **la vibración de 1/6 de cada ciclo de seis** |
| octeto de SU(3) a nivel 6, los seis cargados | 6 | carga: (2/6)/2 = 1/6 |
| (3, 3̄) y (3̄, 3) de los niveles 3 y 6 | 18 | carga: 1/9 + 1/18 = 1/6 |
| 3 y 3̄ del nivel 2 | 6 | carga: (2/3)/2/2 = 1/6 |

- La vibración y la carga son caras del mismo octeto. No se pueden separar.
- El contenido es igual a su conjugado: nada distingue partícula de antipartícula.

**Lado izquierdo en E8 × E8 × E6.** Cada bloque, visto como ciclos 2, 3 y 6, tiene 6 puntos fijos. Los 36 estados de partida son (3, 2) por 6. Todos los estados sin masa usan **una vibración de 1/6** de uno de los dos ciclos de seis: 36 × 2 = 72. En la otra descripción del mismo bloque son vectores de carga. He comprobado que las dos descripciones cuentan lo mismo nivel a nivel hasta energía 2: 6, 6, 18, 30, 60, 90, 156…

### Ficha de los dos estados

| | A₂¹¹ | E8 × E8 × E6 |
|---|---|---|
| Origen | sector g, un punto fijo | sector g, 36 puntos fijos |
| Operador izquierdo | vibración de 1/6 o carga de longitud² 1/3 | vibración de 1/6, siempre |
| Operador derecho | fermión del plano de 1/3 | el mismo |
| Proyección | la derecha quita el vacío (sería taquión) y los dos bosones de 1/6 | la misma |
| Espín | 0 y 1/2, una mano | 0 y 1/2, una mano |
| Cargas | 8 + (3, 3̄) + (3̄, 3) + 3 + 3̄ | (3, 2; 6) + (6; 3, 2) |
| ¿Distingue de su antipartícula? | no | **sí** |

**Una interacción calculable** (nivel árbol). El intercambio de gluones tiene fuerza proporcional a C₂/k, con k el nivel. En A₂¹¹:

- el octeto: 3/6 = 1/2;
- el (3, 3̄): (4/3)/3 + (4/3)/6 = 2/3;
- el triplete de nivel 2: (4/3)/2 = 2/3.

**A tres campos** el estado de 1/6 solo entra con uno del sector 2 y otro del 3: 1/6 + 1/3 + 1/2 = 1. En la cuerda de los E8 son 720 términos (`core-bridge`). El valor de esos coeficientes no está calculado.

**Las dos cuerdas, ¿son la misma?** No, al menos mientras no se enciendan campos girados. Comparten las 24 vibraciones, 1²2²3²6², y cumplen la misma cuenta:

(puntos fijos)² × (determinante de la red quieta) = (2 × 3 × 6)² × 3 = 3888.

- En A₂¹¹: 1² × 3888.
- En los E8: 36² × 3.

La red quieta es una red de enteros. Una deformación continua no puede cambiarla, así que ninguna dirección plana sin girar une las dos. Lo que en una es carga fina, en la otra son puntos fijos. **El 1/6 × 1/6 se ve más claro en la de los E8.**

**Los cinco pares de Astra (R2453).** La permutación 2·3·6 de A₂¹¹ no es ninguno de ellos. Los pares conservan los 22 rangos de carga y ella los baja a 6. Coincide con el par simétrico en las energías de g, g² y g³ (60, 48 y 36 en unidades de 1/72). Pero el par asimétrico número cuatro también, así que las energías no deciden. ¿Podría un par asimétrico sustituir al desplazamiento como origen de la quiralidad? En los E8 no hace falta: el simétrico ya la tiene. Lo que podría dar es familias al romper el intercambio, y eso es de `core-families`. En A₂¹¹ no hay dos bloques que elegir.

## 4. Las seis cargas colectivas (R10806, R10807)

Son tres fuerzas SU(3), una por ciclo de 2, de 3 y de 6. A nivel árbol su intensidad es 1/k: **1/2, 1/3 y 1/6** de la de una fuerza de nivel 1.

| Fuerza | ¿Qué podría ser? | Por qué |
|---|---|---|
| SU(3) a nivel 2 | **una fuerza oscura** | nada sin masa lleva a la vez su carga y otra. Se hace fuerte a baja energía: b = 2 sin desplazar, b = 4 en la cuerda quiral |
| SU(3) a nivel 3 | no es el color | con la quiralidad aparecen decupletes sin pareja (R7929) |
| SU(3) a nivel 6 | no es el color | ídem, con decupletes y sextetes. Con toda la materia ligera no es fuerte a baja energía (b = −42 y −60) |

- **Color:** excluido en los tres y en sus diagonales, para la cuerda quiral de orden 18 (R7929). Sin color, la fuerza débil o la hipercarga podrían caber sueltas en los niveles 3 y 6, pero no forman las partículas conocidas.
- **Lo que enseña la pariente SU(3)⁷:** allí los ciclos de 3 y de 6 se abren en tres copias cada uno. El color que funciona es una combinación de dos copias distintas, Y₁ y la conjugada de Y₃. **Las cargas conocidas están en el movimiento relativo de las hebras, no en el colectivo.** *Lectura de una cuerda, no un teorema.*

### De dónde sale el tres (R10808, R10809)

1. **¿Del giro derecho?** No. En la cuerda literal quiral, los dos giros posibles dan la misma materia neta, 3 (1,3,3) + 3 (1,3,6̄) + … (R7924). El giro sí decide si las familias son completas en la pariente (R7927, R7928).
2. **¿Del orden 2?** No. Solo con él hay SU(3)⁷ y cero netos.
3. **Del orden 3.** En la cuerda literal, las tres copias iguales están en los sectores a, a + 6 y a + 12. Las distingue solo una fase cúbica, la de g⁶.
4. **En la pariente,** las familias son un triplete de SU(3). Toda su materia neta es (3, 3, 3): una partícula toca tres planos A₂ a la vez. Dos planos dan color y fuerza débil; el tercero la repite 3 veces.
5. **¿El 3-ciclo o el desplazamiento?** En la pariente es la misma pregunta. g⁶ une tres planos A₂ en un E6. Dentro de E6, intercambiar los tres planos con una fase cúbica deja 24 direcciones, y solo una clase de elementos de orden 3 deja 24: la del desplazamiento. Sin la fase quedan 30. **El tres viene del intercambio de tres con su fase cúbica.**

`core-bridge` (R10769) halló como mucho dos copias iguales cuando la izquierda no gira. Aquí hay tres o seis, porque la permutación iguala copias que antes tenían cargas distintas. No se contradicen.

## 5. ¿Hace falta el desplazamiento? (R10810, R10811)

**En A₂¹¹, sí.**

1. Sin desplazar, cambiar de signo toda la red es una simetría que conserva la mano e invierte las cargas (R7922).
2. A orden 6 solo encaja el desplazamiento nulo. A orden 12 encajan 36, todos iguales a su opuesto. A orden 18 encajan 240 y ninguno lo es (R7923).
3. **La adición mínima es una fase cúbica:** al recorrer seis veces el generador, los estados cargados no vuelven a sí mismos, sino a e^(2πi/3) veces sí mismos. Un signo no basta, porque es su propio inverso. Una raíz cúbica no lo es.

**El precio.** Una vibración izquierda de 1/6 sin masa pide carga total cero en el sector de g. Con desplazamiento h las cargas de ese sector son «red dual + h», y el cero solo está si h es trivial. Por tanto, **en A₂¹¹ o hay vibración neutra de 1/6 sin masa o hay quiralidad, nunca las dos**. Comprobado: en las dos cuerdas de orden 18 el sector 1 tiene 9 y 18 estados, todos con carga y sin vibración.

**En la cuerda de los E8, no.** Tiene 692 campos y 612 quedan sin pareja conjugada. No se le ha añadido nada: el elemento es la propia rotación de los ciclos, y como esa rotación no deja ninguna dirección quieta en los E8, no hay sitio donde poner un desplazamiento.

**Corrección a cómo se cita R7922.** El enunciado vale para las cargas de la **red quieta**. En A₂¹¹ son todas las cargas. En los E8 la red quieta es solo E6, que no toca ningún campo sin masa, y las cargas que distinguen las manos son otras. «Sin desplazamiento no hay quiralidad» es falso en general.

**Criterio resultante.** El generador da quiralidad por sí solo cuando actúa como una fase dentro de las fuerzas y esa fase tiene parte de orden 3. No la da cuando solo intercambia copias enteras. *Comprobado en estas dos cuerdas; como regla general es una idea por comprobar.*

## 6. Física nueva respecto a los pasos 1 y 2 (R10812)

| Predicción | Confianza |
|---|---|
| Torre de estados en sextos: α′M²/4 = 1/6, 2/6… El primero pesa 0,41 veces el primer nivel normal de la cuerda. En A₂¹¹ hay 470 multipletes quirales masivos en ese nivel | numerical |
| Esas masas no cambian al variar las formas internas sin girar: el sector 1 no tiene momento interno derecho | symbolic, nivel árbol |
| Desde un estado sin masa del sector 1, absorber un gluon o un gravitón solo salta niveles enteros. **A los niveles en sextos se llega con materia, no con luz ni gravedad** | symbolic, nivel árbol |
| El número de sector se conserva módulo 6; a tres campos, 1/6 + 1/3 + 1/2 = 1 | symbolic |
| El cuadrado de la carga en la red quieta de los estados cargados de los sectores 1, 2 y 3 es 1/6, 1/3 y 1/2 del de un bosón W de nivel 1 (solo en A₂¹¹) | numerical |
| Tres fuerzas en proporción 1/2, 1/3 y 1/6, a la escala de la cuerda (solo en A₂¹¹) | symbolic, nivel árbol |
| Una fuerza SU(3) oscura que confina, sin materia ligera compartida (solo en A₂¹¹) | numerical el contenido; heuristic que confine |

Ninguna está comparada con datos. Las masas son del orden de la escala de la cuerda.

## 7. Qué añade a la ley 26 → 10 → 4

- El tercer paso cabe entero en una cuerda consistente, con los cuatro términos a la izquierda y el 1/6 a los dos lados.
- El segundo escalón no lo produce la misma operación en los dos lados. Los fermiones entran antes, a la derecha.
- Lo nuevo del paso 3 es materia con mano **solo si** la operación es interna a las fuerzas. En ese caso no hay ingredientes añadidos aparte de la red.
- D = 4 sigue siendo una entrada: seis direcciones compactas están puestas.

## 8. Límites

- Nivel árbol, puntos racionales. Ni vacíos ni coeficientes.
- El motor de A₂¹¹ y el de los E8 son distintos, pero cada espectro tiene un solo programa. Las cuerdas de orden 18 se leen de lo guardado.
- La no equivalencia de las dos cuerdas vale para deformaciones sin girar. No he mirado campos girados.
- La lectura «cargas en el movimiento relativo» usa una elección de color de R7942.
- La libertad asintótica se ha contado con toda la materia sin masa.

## 9. Comprobaciones hechas

`scripts/core_both.py` (vacua, sector, shifted, parts, tower, blocks, hidden, e8, e6); salida en `data/core_both.txt`. `ruff` limpio. No he corrido pytest ni Lean. Los ficheros de entrada de A₂¹¹ están en `/tmp/a2-11-build` y se regeneran con `a2_11_build.py model 2 Z6I-swap` y `a2_11_shifts.py run`.

## 10. Registro propuesto

| ID | Estado | Título |
|---|---|---|
| R10800 | symbolic | *Generator with left cycles 1^2 2^2 3^2 6^2 and right turn (0,1,1,2)/6: left vacua -1, -1/2, -1/6 with 24, 8, 2 fixed strands for 1, g^3, g; right vacua -1/2, 0, -1/6 with 8, 4, 2 still directions. The steps 26, 10, 4 are read on the left only* |
| R10801 | numerical | *On A2^11 the order-2 part alone gives N = 2 with SU(3)_1^3 x SU(3)_2^4, the order-3 part alone N = 1 with SU(3)_1^2 x SU(3)_3^3; both are vector-like and free of tachyons* |
| R10802 | numerical | *In the g sector of the unshifted A2^11 string the two left 1/6 oscillators at zero momentum are the neutral members of the SU(3)_6 octet; the other 30 states pay 1/6 with charge; one fixed point* |
| R10803 | symbolic | *E8 + Y equals six copies of the cycles 2, 3, 6 without three collective motions, theta function against eta quotient (coefficients checked up to energy 2)* |
| R10804 | numerical | *In the E8 x E8 x E6 string the massless states of the g sector are 36 fixed points times the two 1/6 oscillators: 72 = (3,2;6) + (6;3,2), charged and chiral* |
| R10805 | symbolic | *The two strings share the frame shape 1^2 2^2 3^2 6^2 and (fixed points)^2 x det I = 3888, with det I = 3888 and 3: not joined by untwisted flat directions* |
| R10806 | symbolic | *Tree-level couplings of the collective SU(3) factors of A2^11 are in the ratio 1/2 : 1/3 : 1/6* |
| R10807 | numerical | *No massless state is charged under SU(3)_2 and another factor, in the unshifted or the two order-18 strings of class (3,1,1); b = 2 and 4* |
| R10808 | numerical | *The equal copies of the order-18 A2^11 strings sit in sectors a, a + 6, a + 12: they differ by the cubic phase of g^6* |
| R10809 | symbolic | *In E6 the exchange of the three A2 with a cubic phase is conjugate to the shift w4/3 (24 directions kept); without the phase 30 are kept* |
| R10810 | symbolic | *In A2^11 a massless neutral left 1/6 oscillator in the g sector needs a trivial shift, so it excludes chirality* |
| R10811 | numerical | *The E8 x E8 x E6 string is chiral (612 net of 692 fields) with no added shift: R7922 holds for the charges of the fixed lattice only* |
| R10812 | symbolic | *From a massless g-sector state, absorbing an untwisted gauge boson or graviton reaches only integer levels; the levels in sixths need matter* |

R10813 a R10819 quedan libres. Precisión propuesta para R7922: añadir «of the fixed lattice» al título.

## 11. Siguiente paso exacto

Juntar lo bueno de las dos: un elemento con la misma forma 1²2²3²6² que sea interno en una parte (quiralidad sin añadidos) y que intercambie tres copias iguales en otra (tres familias). La cuenta (puntos fijos)² × det = 3888 dice dónde mirar: redes quietas con determinante entre 3 y 3888. Están guardadas en la lista de R7911 (15 tipos de red en D = 10 a 4). Primera prueba, en papel: qué tipos de D = 4 admiten a la vez un bloque interno y un trío intercambiado. Un solo espectro después.

## 12. Estado para el mapa

- Permutación 2·3·6 de A₂¹¹: **en reserva**. Explica el paso 3 en los dos lados; sin quiralidad propia y sin color.
- Cuerda E8 × E8 × E6 con el elemento común: **abierta** como mejor ejemplo del estado 1/6 × 1/6; las familias son de `core-families`.

## Nota al integrar (29 de diciembre, integración 61)

- **Precisión de `core-check` y `core-invariant` (R11003, R11064):** el vacío derecho −1/6 y el reparto derecho de los cuatro términos valen en la escritura (1, 1, 2)/6. Otras escrituras de la misma cuerda dan 0 o −1/12, y ningún estado de la cuerda terminada tiene energía derecha negativa. Comprobado en la cuerda de la red E8 × E8 × E6. A la izquierda los cuatro términos se mantienen, como torres de la cuenta de estados (R11060).

## Nota al integrar (29 de diciembre, integración 62)

- En la cuerda de exp(2πiY) no solo el estado 1/6 × 1/6: toda la materia neta está un cuanto por encima del suelo de su clase (R11230).
