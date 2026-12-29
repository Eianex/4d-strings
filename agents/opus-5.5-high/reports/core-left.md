**Decisión en 4D que cambia: la ley deja de pedir que el lado izquierdo esté quieto. Se escribe con la mano de la materia. La línea puede seguir usando cuerdas que giran o intercambian bloques a la izquierda, como M1.**

# core-left: por qué la izquierda se queda en el paso 1, y para qué hacen falta el 2 y el 3

Línea opus-5.5-high (Opus 5.6), 29 de diciembre de 2026. IDs R10840 a R10849, solo propuestas. Rama `opus-5.5-high/core-left`. Un autor, sin revisar. Programa: [core_left.py](../scripts/core_left.py), unos segundos.

## 1. En una página

**Resultado.** De los dos puntos que core-complete dejó impuestos, uno cae y el otro se cambia por algo mejor.

- **«Solo gira el lado derecho» no es necesario.** La cuerda M1 gira también a la izquierda, tiene D = 4, gravedad y tres familias, y ningún campo sin girar mueve un plano interno.
- **«La izquierda se queda en el paso 1» sí se deduce,** en otro sentido: no puede subir al paso 2. Si subiera, no cabrían los quarks.
- **El 3 no hace falta en el giro.** En D = 4 el 3 aparece solo: es el número de planos internos.

**Qué quiere decir subir.** Un lado sube al paso 2 cuando cada vibración recibe un compañero fermiónico en la superficie de la cuerda. Girar no es subir: un giro a la izquierda reordena 24 bosones y no añade compañeros.

**La ley, por pasos.**

1. **Hay electrones.** Una vuelta de 360° les cambia el signo. Eso es una operación de orden 2, y 24 bosones solos no la dan. Un lado tiene que subir al paso 2: 24 ÷ (1 + 2) = 8 direcciones, D = 10. Es el lado derecho.
2. **Hay quarks.** Un lado que está en el paso 2 tiene en cuatro dimensiones 9 unidades libres para las cargas. El color con tripletes pide 6, la fuerza débil con dobletes 2,5 y la hipercarga 1,5. Total: 10. **No caben, por una unidad.** El otro lado se queda en el paso 1, con 22 unidades, y ahí las mismas fuerzas piden solo 4.
3. **Partícula y antipartícula de igual mano llevan cargas distintas.** En D = 10 y D = 6 eso no puede pasar. Queda D = 4 (R8220, R10729). De las 8 direcciones quedan 2, y las otras 6 forman **tres** planos.
4. **Los tres planos giran a la vez con una carga común.** Un campo de materia usa un tercio de esa carga. Le cuesta (1/2) ÷ 3 = 1/6. El vacío de las dos direcciones, sus compañeros y la carga común es −1/6. El resto suma cero. La cuenta del tercer paso sale igual: (1/6) ÷ (1/24 + 1/48 + 1/48) = 2, y D = 4.
5. **Los cuatro términos por separado piden algo más.** El último 1/48 del punto 4 vale 1/72 + 1/144. Para verlos uno a uno, el giro tiene que ser (0, 1/6, 1/6, 1/3). Es el de vacío más bajo de los nueve giros posibles. Que la naturaleza elija ese **se impone**.

**Lo nuevo del punto 4.** core-complete lo vio en el sector girado de un giro concreto. Vale para **toda** cuerda de 4D con supersimetría a la derecha, gire como gire. No depende de que el giro use el 2 y el 3.

| Enunciado | Tipo | Confianza |
|---|---|---|
| Cuerda cerrada, a orden perturbativo, con las fuerzas dentro de la cuerda | IMPUESTO | – |
| Existen los electrones | observado | – |
| Un lado sube al paso 2 | deducido, si el espín 1/2 viene de compañeros en la superficie | *simbólico* |
| Existe el quark, con color, fuerza débil e hipercarga | observado | – |
| El otro lado no sube al paso 2 | **DEDUCIDO** | *literatura, cuenta repetida* |
| Partícula y antipartícula distintas a igual mano | observado (R8220 lo formula como hipótesis) | – |
| D = 4 y tres planos internos | DEDUCIDO de lo anterior, con las hipótesis de R8220 o de R10729 | *simbólico* |
| Supersimetría en el lado derecho | IMPUESTO | – |
| Coste 1/6 y vacío −1/6 | DEDUCIDO | *simbólico* |
| El giro de vacío más bajo | IMPUESTO | – |
| Entonces (0, 1/6, 1/6, 1/3) y orden 2 × 3 | DEDUCIDO | *lista completa, código* |
| La izquierda no gira | **ni necesario ni deducido** | *contraejemplo, código* |

**Lo primero que falla.** Ningún hecho observado que haya probado obliga a que el **giro** use los dos primos. Con el 2 solo hay ya cuerdas de 4D con materia de una mano y con tres generaciones. La partición de 1/48 en 1/72 y 1/144 sigue sin causa.

**Una línea.** La izquierda sin compañeros lleva las cargas, porque es la única con sitio. La gravedad necesita los dos lados: el gravitón tiene espín 2, y cada lado aporta una dirección de espacio, 1 + 1.

## 2. ¿Hace falta el 2? ¿Hace falta el 3?

| Implicación | ¿Exacta? | Contraejemplo |
|---|---|---|
| Fermiones del espacio ⇒ una operación de orden 2 | **sí**: exp(2πi J) = −1 | ninguno |
| Fermiones ⇒ el **giro** tiene orden par | no | (0, 1, 1, 1)/3: M20 y M21, tres familias (four-planes, sección 2) |
| Materia de una mano ⇒ una etiqueta módulo 3 | **sí** en 4D con supersimetría a la derecha: es W, A, Ā (R10782) | ninguno |
| Materia de una mano ⇒ el **giro** usa el 3 | **no** | (0, 1, 1, 2)/4 y los de orden 8 |
| Tres generaciones ⇒ el giro usa el 3 | **no** | [Z8](https://arxiv.org/abs/1308.5145) y [Z2 × Z2](https://arxiv.org/abs/0911.4905) |
| Color ⇒ un 3 | sí, el centro de SU(3), en la **red** izquierda | no dice nada del giro |

**El 2 solo, a mano.** Se copia el giro en las cargas (E6, construcción estándar). El número neto de familias es la mitad del número de Euler:

    χ = (1/N) × suma, sobre pares de potencias del giro, de los puntos fijos comunes

1. Giro (1, 1, 2)/4. Doce pares generan el grupo entero, con 16 puntos cada uno. Los otros dejan un plano fijo y cuentan cero.
2. χ = 12 × 16 ÷ 4 = 48. Familias netas: 24.
3. Con el 3 solo: 8 × 27 ÷ 3 = 72, o sea 36 familias. Con 2 × 3: 24.

*Simbólico.* Los tres giros de orden 4 y 8 dan 24. No es un defecto que sean 24: basta para que haya mano.

**Los nueve giros posibles.** Lista completa de giros de una red de rango 6, con un solo plano quieto y una carga de cada clase.

| Vacío | Tres planos | det(1 − g) | Orden |
|---|---|---|---|
| **−1/6** | **1/6, 1/6, 1/3** | **3** | 2 × 3 |
| −1/8 | 1/8, 1/4, 3/8 | 4 | 8 |
| −1/12 | 1/12, 1/3, 5/12 | 3 | 12 |
| −1/14 | 1/7, 2/7, 3/7 | 7 | 7 |
| 0 | 1/12, 5/12, 1/2 | 4 | 12 |
| 0 | 1/8, 3/8, 1/2 | 8 | 8 |
| 0 | 1/6, 1/3, 1/2 | 12 | 2 × 3 |
| 0 | 1/4, 1/4, 1/2 | 16 | 4 |
| 0 | 1/3, 1/3, 1/3 | 27 | 3 |

El vacío es menos el primer modo fermiónico, 1/2 − (ángulo mayor). El más bajo es el del ángulo mayor más pequeño: el giro menos brusco que cabe en una red. Con esa sola frase, usar el 2 **y** el 3 deja de ser una elección aparte. Es un criterio, no una ley: todos los vacíos dan materia sin masa. El número 3 de clases no lo distingue, porque el giro (1, 4, 5)/12 también lo tiene.

## 3. Por qué la izquierda no sube

El resultado es de Dixon, Kaplunovsky y Vafa (1987). No he abierto el original. Lo leí en la sección 2 de [Erler y Shiu](https://arxiv.org/abs/hep-th/0108230), que lo resume y repite la cuenta: 20/3 frente a 6 en unidades de 3/2. Son 10 frente a 9. Rehíce los pasos:

*Corrección del 29-12-2026, integración 61 (`core-check`, R11000):* el original ya está abierto, SLAC-PUB-4282, ecuación (4.10): 6⅔ frente a 6 en unidades de 3/2. La cuenta se refuerza: color y débil solos ya excluyen el doblete de quarks, que costaría 7/12 o 25/48, más que 1/2.

1. En un lado con compañeros, una fuerza con n bosones trae n fermiones. Gastan n/2.
2. El resto de la fuerza tiene nivel k′. Con k′ = 0 solo existen estados con la carga de los propios bosones, sin tripletes ni dobletes. Hace falta k′ = 1 o más.
3. Color: 8/2 + 8/4 = 6. Débil: 3/2 + 3/3 = 5/2. Hipercarga: 1/2 + 1 = 3/2. Suma: 10.
4. ¿Y si el color va a un lado y la débil al otro? Tampoco. Una fuerza no abeliana en un lado da masa a todos los espinores de ese lado: les falta |ρ|²/(2k) > 0. Con una en cada lado no queda ningún fermión sin masa.

*Literatura; pasos 1 a 3 con fracciones exactas, paso 4 a mano con comprobación de la fórmula hasta nivel 39.* No cubre D-branas ni cuerdas de acoplo fuerte.

**Consecuencia.** «Una mitad en el paso 1 y la otra en el paso 2» no hay que imponerlo. Lo piden el electrón y el quark juntos. Con las dos mitades en el paso 1 no hay electrones. Con las dos en el paso 2 no hay quarks.

## 4. ¿Puede girar la izquierda?

**La prueba pedida:** ningún tamaño interno libre + materia de una mano + gravitón. ¿Obliga a girar solo la derecha? **No.**

Un plano interno puede cambiar de tamaño por dos vías sin girar: un campo neutro, o varios campos con carga que conmutan (la cuenta c de R8420). «Rango» es el número de cargas que conmutan; 22 es el máximo. Si baja, el giro izquierdo es real y no se puede reescribir como un desplazamiento.

| Cuerda | Izquierda | Rango | Campos neutros que mueven un plano | c por plano | Familias |
|---|---|---|---|---|---|
| M36, M41 | quieta | 22 | no | 0, 0, 0 | tres |
| M30, M31 | quieta | 22 | no | el plano de 1/3 se mueve | tres |
| **M1** | **intercambia dos pares de planos (orden 2)** | **18** | **no** | **0, 0, 0** | **tres** |
| SU(3)⁷ | intercambia dos E6 y dos A2 (orden 2) | 14 | no | 3, 3, 6 | tres |
| M26 | ciclo de tres E6 (orden 3) | 10 | no | se mueve uno, por el A2 desplazado | tres |
| A2¹¹ con ciclos 2, 3 y 6 | orden 2 × 3 | 6 | **sí, 16 reales** | – | sin tres familias |

- **M1 es el contraejemplo.** Repetí la cuenta con el programa guardado y sus pruebas (8 de 8). Usa dos giros: uno de orden 2 × 3 y otro de orden 3 que solo actúa a la derecha.
- **Las cuatro combinaciones existen:** quieta o girada, con planos fijos o sueltos. Las dos preguntas son independientes. Lo que suelta un plano es que los dos lados giren con el **mismo** ángulo en alguna descripción.
- **Con un solo giro (0, 1, 1, 2)/6** hay una regla (R7983): la izquierda puede girar, pero como mucho con orden 2. El 3 le daría el ángulo 1/3, que ya usa la derecha, y habría un tamaño libre. Por eso la permutación completa 2, 3, 6 no sirve si se piden tamaños fijos.
- **Con un solo giro y orden 2** miré las 16 cuerdas guardadas. En 15 hay materia de una mano. En las 16 sobra un camino con carga: el par de E6 que deja SU(3) × SU(3) × SU(3) siempre tiene c = 3. Para evitarlo ese par tendría que dejar SO(10) × U(1) o E6 entero, que tienen c = 0. No he construido ninguna así.

**Lo que no está mirado.** Los campos girados pueden abrir un plano. En M1 no llevan a D = 8 ni a D = 10, y D = 6 solo se excluye con un argumento físico (R8503 a R8505). En M36 y M41 nadie lo ha mirado.

**Qué compra un giro solo a la derecha.** No es una ley, pero ordena mucho:

- Cargas: conserva las 22, todas a nivel 1.
- Copias: un solo vacío en el sector 1 (raíz de 3 ÷ 3) y como mucho dos copias iguales de un campo (core-bridge).
- Red: la izquierda es una red de rango 24 sin un plano hexagonal.
- **Coste:** a nivel 1, con todas las cargas eléctricas enteras, k_Y vale 5/3 solo dentro de un SU(5) entero, y si no 17/3 o más (R720). M1 evita ese cepo porque su color y su fuerza débil tienen nivel 2, y eso lo da el intercambio.

## 5. Las dos rutas a D = 4

| | Cuenta de la red, det 1 frente a 3 | Mano de la materia |
|---|---|---|
| Pide | supercuerda a la derecha; una imagen girada 1/6 por plano quieto; supersimetría; red libre; **izquierda quieta** | supercuerda a la derecha; cargas distintas a igual mano; y o bien S y Q con un solo giro (R10729), o bien las hipótesis de color de R8220, sin giro ni supersimetría |
| Observado | nada | las cargas distintas |
| Condición sobre la izquierda | sí, y tiene contraejemplos | ninguna |
| Da los ángulos | sí | no |

**Gana la segunda.** Usa menos hipótesis y ninguna es falsa en nuestras cuerdas. La primera sigue siendo un teorema útil dentro de la clase que no gira la izquierda.

## 6. La ley en cinco pasos

1. Un modo entero frente a 1/24: 24 direcciones, D = 26. *Punto de partida.*
2. El electrón pide un signo de orden 2: un lado baja a 8 direcciones, D = 10. *Deducido, con compañeros en la superficie.*
3. El quark no cabe en un lado así (10 > 9): el otro lado conserva sus 24. *Deducido.*
4. Materia y antimateria distintas a igual mano: quedan 2 direcciones y 3 planos, D = 4. La materia cuesta (1/2) ÷ 3 = 1/6. *Deducido con el dato y supersimetría a la derecha.*
5. El giro menos brusco que cabe en una red reparte el vacío en 1/24 + 1/48 + 1/72 + 1/144. *El criterio se impone; el reparto se deduce.*

## 7. Correcciones y límites

- **Corrige a core-complete.** «La izquierda no gira» no hace falta para D = 4. Su paso 3 se cambia por el paso 3 de arriba. La cuenta det(1 − g) sigue bien.
- **Matiza a core-complete.** Pedir que espacio, compañeros y carga común basten para la materia (R10786) no es una hipótesis extra en 4D con supersimetría: es una identidad. No elige D: en D = 6 la suma es −1/24 y el resto la compensa con +1/24.
- El paso 4 usa datos medidos en cuatro dimensiones. Dice que esos datos y D = 4 van juntos. No dice por qué el mundo es así. R7914 sigue en pie.
- «Los fermiones piden el paso 2» supone que el espín 1/2 nace de compañeros en la superficie. La operación de orden 2 es exacta; el mecanismo, no.
- M30, M31, M36 y M41 se citan de core-two (R10726, R10727) sin repetirlas. De M26 solo miré los campos sin girar.
- Las familias de Z8 y Z2 × Z2 son literatura. De Z8 leí el resumen y las tablas de generaciones; de Z2 × Z2, el resumen. Esas cuerdas tienen tamaños libres.
- Ejecutado: `core_left.py` (turns, type2, chiral, split, cycle, flat), `origin4_test.py` (8 pruebas) y `ruff`. Ni la batería completa de pytest ni Lean.

## 8. Registro propuesto

| ID | Título | Estado |
|---|---|---|
| R10840 | No free internal size from untwisted fields, one-handed matter and a graviton do not force a right-only turn: 551D40AD725A (M1) turns the left side (rank 18) and has all three | numerical |
| R10841 | With the single right turn (0,1,1,2)/6 and no neutral internal size the left side turns with order at most 2; a left cycle of order 3 needs a second generator (M26) | symbolic, uses R7983 |
| R10842 | In the 16 stored one-generator Z6-I strings with two exchanged E6 every plane has charged commuting untwisted fields (3 from the pair that leaves SU(3)^3); 15 have net matter | numerical |
| R10843 | An order-3 element of E6 has no commuting field at phase 1/3 only if it leaves SO(10) x U(1) or E6 | numerical |
| R10844 | A side of the string with world-sheet partners has 9 inner units in D = 4 and colour, weak force and hypercharge with quarks need 10: the left side stays at step 1 | literature (Dixon-Kaplunovsky-Vafa, via hep-th/0108230) |
| R10845 | Electrons and quarks together ask for one side at step 2 and one at step 1, in perturbative closed strings with world-sheet partners as the origin of spin 1/2 | symbolic, under those hypotheses |
| R10846 | Neither handed matter nor three generations need the prime 3 in the turn: orders 4 and 8 give net 24 families in the standard embedding | symbolic; three generations from literature |
| R10847 | Nine lattice turns keep one still plane and one charge of each kind; (1/6,1/6,1/3) alone has the lowest vacuum, -1/6; det 3 is shared with (1/12,1/3,5/12) | symbolic |
| R10848 | In every D = 4 string with right supersymmetry matter costs 1/6 in the common charge and space, partners and that charge give -1/6, whatever the turn: the 3 is the number of inner planes | symbolic, extends R10787 |
| R10849 | The handedness route to D = 4 needs no condition on the left side; the det(1 - g) route needs a right-only turn, which stored strings violate | symbolic |

R10850 a R10859 quedan libres.

**Siguiente paso.** Buscar una razón física para el paso 5. Pregunta concreta: en las cuerdas de 4D con el giro (1/6, 1/6, 1/3) y con el (1/3, 1/3, 1/3), ¿qué observable distingue el reparto 1/72 + 1/144 de la carga común sin repartir? Si ninguno lo hace, los cuatro términos son una descripción de la carga común y la ley termina en el paso 4.

## Nota al integrar (29 de diciembre, integración 59)

- En el paso 4, repartir la carga común entre dos direcciones (1/48 cada una) usa ya que quedan dos. La cuenta (1/6) ÷ (1/24 + 1/48 + 1/48) = 2 comprueba D = 4, no lo deduce. Lo que lo ata es la materia distinta de su antipartícula.
- Paso 5 sin supersimetría: Astra llega a los mismos ángulos pidiendo orden seis y un estado sin masa concreto (su R2454, en su rama), en vez del vacío más bajo.
- Corregido por `core-nosusy`: la lista de nueve giros supone supersimetría; sin ella son cuarenta y el más bajo es (1/6, 1/6, 1/6) (R10907). Y sin supersimetría no toda la materia cuesta 1/6; lo paga el Higgs que une dos fermiones de la misma mitad (R10903, R10906).

## Nota al integrar (29 de diciembre, integración 60)

- **Corregido por `core-split` (R10891):** «el giro de vacío más bajo» no tiene razón física. La energía del sector depende de cómo se escriba la cuerda: −1/6 con orden 6 y −1/12 con orden 12, la misma cuerda. El criterio se retira. La lista de nueve giros sigue bien.
- `core-top` (R10929) llega a D = 4 y a 1/72 y 1/144 con un giro de orden 3 y la materia distinta de su antimateria, sin el paso 5. El orden 3 sigue impuesto.
