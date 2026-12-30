**Decisión en 4D que cambia: los cuatro planos y el cuarto color quedan como dos usos distintos del 3 + 1 en M56. Se tocan en un solo bloque de la red, y ahí el color ocupa justo las direcciones que el giro de los cuatro planos rompería. El marco de cuatro planos no llega a M56, se elija como se elija entre sus bloques.**

# core-bridge4: revisión del nexo de Astra entre «tres planos + uno» y «tres colores + leptón»

> **Nota del 30 de diciembre de 2026, integración 73.** Resultados registrados. R8393 es de Astra y se cita por su enlace; no está en este registro. La revisión no encuentra errores de cálculo y no repite sus controles de 81 y 1296 asignaciones.

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. IDs R12340 a R12349, solo propuestas. Rama `opus-5.5-high/core-bridge4`. Revisa R8393 de Astra (`astra/four-bridge` @ f73a7165, PR #1129, ya fusionado en su rama). Código propio, sin importar nada del suyo: [core_bridge4.py](../scripts/core_bridge4.py). Salida: [core_bridge4.txt](../data/core_bridge4.txt). Un autor, a nivel árbol. Ninguna afirmación de novedad.

## 1. En una página

**La pregunta.** En nuestras cuerdas el 3 + 1 sale dos veces. Tres planos internos y uno que es nuestro espacio. Tres colores y un leptón que hace de cuarto. ¿Es lo mismo?

**Respuesta corta.** Salen de la misma red, pero no son lo mismo. El trabajo de Astra es correcto en sus cálculos y ya avisaba de esto. Aquí lo compruebo por otro camino y lo cierro un poco más.

**Paso a paso.**

1. *La red de partida* tiene seis bloques iguales de cuatro direcciones cada uno: 6 × 4 = 24.
2. *Un bloque se parte en dos planos.* Al girar un tercio de vuelta tres de sus ejes, un plano gira y otro queda quieto. 4 = 2 + 2.
3. *Los cuatro planos* son el plano quieto de cuatro bloques **distintos**.
4. *El color de M56* vive en el plano que gira de **un solo** bloque. El plano quieto de ese bloque lleva la carga que separa quark de leptón.
5. Así, tres colores y un leptón caben enteros en un bloque. Tres planos y uno necesitan cuatro bloques. **No se corresponden uno a uno.**
6. *Y chocan.* El giro que define los cuatro planos deja solo 2 de los 8 gluones. M56 los conserva todos porque no hace ese giro: solo pone fases.

**Los cinco puntos.**

| Punto | Veredicto | En una frase |
|---|---|---|
| 1. ¿El plano es el mismo? | **Confirmado, con precisión** | Es el mismo después de alinear; y la alineación siempre existe, para cualquier color puesto en un bloque así. No es una señal de M56 |
| 2. ¿El mismo pegado? | **Confirmado** | Hay un mapa explícito, y es exacto |
| 3. ¿Las fases eligen el eje del leptón? | **Confirmado, con precisión** | Lo elige la parte de orden 3. La parte de orden 2 elige **otro** eje. Las fases están puestas a mano |
| 4. ¿1/6 + 1/3 = 1/2 es especial? | **Corregida la formulación del encargo** | Ni es de M56 ni es del «cuarto color» solo: es de los tres ejes de un bloque. Y no es obligatorio: 12 casos de 20 |
| 5. ¿Los gluones? | **Confirmado; consecuencias añadidas** | Ciclo de colores: 2. Ciclo de tres bloques: 8, a nivel 3. El nivel 3 tira nuestra lista de cargas ligeras y pide otra fuerza débil |

**Impuesto, observado, deducido.**

| Enunciado | Tipo |
|---|---|
| Red N(D4⁶), vector de cambio d, fases W, giro derecho | IMPUESTO |
| Qué campos se llaman Q, u, e; tres familias | OBSERVADO, usado para elegir M56 |
| El complemento del color en su bloque es un plano A2(2), sea cual sea el color | DEDUCIDO |
| Con esas fases, g² deja un solo «cuarto color», y la hipercarga local está en su eje | DEDUCIDO de lo impuesto y de las nueve Q, u, e |
| En M56 solo tres de los seis bloques conservan algún plano entero | DEDUCIDO |
| «Tres planos + uno» = «tres colores + leptón» | **FALSO** como igualdad en M56 |
| Hay una causa común de los dos en otra cuerda | NO DECIDIDO |

**Lo primero que falla.** El cuarto plano. Un marco pide cuatro bloques con su plano entero. En M56 quedan tres.

**Qué añade a la ley 26 → 10 → 4.** Ninguna razón nueva para el 4. Quita una pista: que D = 4 y las familias salgan de que el leptón sea un cuarto color. Aclara además que las partes de orden 3 y de orden 2 señalan ejes distintos.

## 2. Punto 1: el plano y la alineación (R12340 a R12342)

Dentro de un D4 hay 16 sistemas A2, es decir, 16 sitios para un color.

1. Los 16 se llevan unos a otros con las reflexiones del bloque (192 en total). Una sola clase.
2. El complemento de cada uno es siempre el mismo plano, con productos 4, −2, 4. Es A2(2).
3. El giro de `front_a7`, llevado a M56 con el mapa del punto 2 y sin tocar nada más, mueve **otro** A2, no el color. Los planos no coinciden literalmente.
4. De las 192 simetrías del bloque, 12 los hacen coincidir. No tocan los otros cinco bloques y conservan la red de partida.

Así que «es exactamente el plano» es cierto *tras elegir la alineación*, como dice Astra. Pero cualquier color en un bloque D4 pasa la misma prueba. La coincidencia es del D4 y no dice nada propio de M56. *Exacto, enteros.*

**Los papeles están cambiados.** En `front-b-43` se retira como espacio un plano quieto, A2(2). En M56 lo que se retira para llegar a 22 direcciones es un A2, el plano que giraría, y el quieto de ese bloque se queda como carga. El espacio de M56 no es uno de los cuatro planos del marco.

**Lo que Astra dejaba abierto.** Decía que su marco no pasa intacto y que no excluía otros. He mirado los 16 planos de cada bloque:

| Bloque | 0 (color) | 1 | 2 | 3 (débil) | 4 | 5 |
|---|---|---|---|---|---|---|
| Planos A2(2) enteros en M56 | 16 | 16 | 0 | 0 | 0 | 1 |

Hacen falta cuatro bloques y hay tres. Ninguno de los 15 grupos de cuatro bloques sirve. *Exacto, lista completa.* **Límite:** no excluye cuatro planos inclinados que mezclen bloques.

## 3. Punto 2: el mapa del pegado (R12343)

Las dos convenciones tienen 64 palabras y son el mismo código.

- *Bloques.* Las componentes (a, b, c, f(1), f(ω), f(ω²)) de `front-b-43` van a los bloques (4, 5, 0, 1, 2, 3) de M56.
- *Clases.* 1 → 1, 2 → 2, 3 → 3, sin cambiar etiquetas.
- *Raíces.* e1−e2, e2−e3, e3−e4, e3+e4 van a los nodos 2, 0, 3, 1 (0 es el centro).

Comprobado con las redes de 24 dimensiones enteras, no solo con las palabras: es una isometría que lleva una red sobre la otra. Con una misma regla de etiquetas en los seis bloques hay 144 mapas de este tipo.

**Una precisión.** El marco *literal* de `front-b-43` usa las componentes a, b, c, f(1): los bloques 4, 5, 0 y 1 de M56. Astra usa los bloques 0, 1, 2 y 3. Son equivalentes en la red de partida (los 15 grupos de cuatro valen). En M56 no lo son, y no sirve ninguno.

## 4. Punto 3: el eje del leptón (R12344, R12345)

En un D4 hay 12 sistemas A3, el grupo SU(4) de «color y leptón». Tres contienen el color dado, uno por eje. Las fases de M56:

| Eje | Fase con g | con g² (orden 3) | con g³ (orden 2) | ¿Está ahí la hipercarga local? |
|---|---|---|---|---|
| 1 | 1/6 | 1/3 | 1/2 | no |
| 2 | 1/3 | 2/3 | **0** | no |
| 3 | 1/2 | **0** | 1/2 | **sí** |

- La operación entera no conserva ningún SU(4). La parte de orden 3 conserva el del eje 3. La de orden 2 conserva el del eje 2. *Exacto; la columna g³ es a mano.*
- **¿Elegido o puesto?** Las fases están puestas: salen de una búsqueda. Dadas ellas, el eje de g² es consecuencia.
- **La hipercarga no se puso en ese eje.** Pido solo que las nueve Q, u, e tengan sus cargas. Quedan 6 direcciones libres, 2 de ellas visibles en el plano. La hipercarga más corta es la guardada, con k_Y = 5/3 y su parte local en el eje 3. Al fijar también las cargas de los d y anti-d, la parte del plano ya no tiene libertad.
- **El círculo que queda:** qué campos se llaman Q, u y e se decidió buscando tres familias.
- No es una ley. `core-fourth` ya vio este patrón en 20 de 473 cuerdas.

## 5. Punto 4: 1/6 + 1/3 = 1/2 (R12346)

1. Fuera del color, las raíces de un D4 forman tres parejas de tríos opuestos, una por eje.
2. Las tres direcciones suman cero con los signos adecuados. Luego sus fases también, módulo 1.
3. Un A3 solo tiene **un** eje. La suma no está en el cuarto color: está en el D4 que lo contiene.

¿Son obligatorias 1/6, 1/3 y 1/2? He listado las fases en sextos que dejan justo SU(3) × U(1)² en el bloque. Son 20:

| Fases, sin signo | Casos | ¿g² deja un cuarto color? |
|---|---|---|
| 1/6, 1/3, 1/2 | 12 | sí, uno |
| 1/6, 1/6, 1/3 | 6 | no |
| 1/3, 1/3, 1/3 | 2 | no |

Si se pide que g² una quark y leptón, entonces sí: solo queda 1/6, 1/3, 1/2. Coincide con la condición que pone Astra. Son fases de cargas, no las energías 1/6 y 1/3 del paso 3. La misma aritmética no hace una causa común.

## 6. Punto 5: los gluones y el nivel 3 (R12347 a R12349)

**Ciclo de los tres colores.** Quedan 2 gluones de 8. He probado las 216 fases diagonales en sextos: siempre 2.

**Ciclo de tres bloques.** Queda un color entero, 8 gluones. Es la suma de tres copias, así que su nivel es 3. Es una cuenta de álgebra, no una cuerda.

**Qué hace el nivel 3 a nuestra lista cerrada (R12220).** La lista deja de valer. A nivel 1 el color solo tiene 1 o 3 caras. A nivel 3:

| Caras de color | 3 | 8 | 6 | 15 | 10 |
|---|---|---|---|---|---|
| Coste (debe quedar en 1 o menos) | 2/9 | 1/2 | 5/9 | 8/9 | 1 |

| Niveles (color, débil, hipercarga) | Tipos posibles con carga libre entera |
|---|---|
| 1, 1, 5/3 | 7, la lista de siempre |
| 3, 1, 5/3 | 14, con octetes y sextetes |
| 3, 1, 3 | 18 |
| 3, 3, 5 | 33, también con tripletes débiles |

«Posible» quiere decir que cabe, no que aparezca. Un octete escalar ya no refutaría la cuerda.

**Cargas enteras.** Hace falta que k_Y/2 + 2 k₃/3 + k₂/2 sea par. Con niveles (3, 1) el menor k_Y es 3, y 5/3 no sirve. Con (3, 3) valen 1, 5 y 9; el 5 da k_Y/k₂ = 5/3.

**Acoplos.** A la escala de la cuerda 1/α es proporcional al nivel. Con color a nivel 3 y débil a nivel 1 haría falta 1/α₃ = 3/α₂. A un lazo, sin materia extra ni correcciones de cuerda:

| Materia ligera | Niveles iguales | Color 3, débil 1 |
|---|---|---|
| Solo lo conocido | 10¹⁷ GeV | nunca |
| Con supercompañeras | 10¹⁶·⁴ GeV | 10³⁸ GeV, por encima de toda escala útil |

**Luego el ciclo de tres bloques pide que la fuerza débil también sea triple**, o mucha materia extra elegida.

**Un dato que la red impone.** Un ciclo de tres bloques no puede dejar en paz a los otros tres. De los 3 modos de levantarlo a la red, los 3 permutan las clases de dos de los bloques restantes. Eso gira al menos un plano en cada uno. El fondo izquierdo pasa de −1 + 4/9 = −5/9 a −1 + 6/9 = **−1/3**. Con giros solo en los tres bloques no encajaría sin más con un giro derecho de orden 3, que pide múltiplos de 1/3. Con los otros dos, sí. *Condición necesaria; no es una cuerda construida.*

## 7. Correcciones y acuerdos

- A Astra: ningún error de cálculo encontrado. Precisiones: su marco no es el literal de `front-b-43` (§3), y «no se excluyen otros marcos» pasa a «excluidos todos los de cuatro bloques» (§2).
- Al encargo: «1/6 + 1/3 = 1/2 en cualquier A3» no es correcto. Hace falta el D4.
- A `core-predict`: sin cambio. Ya decía que solo valía a nivel 1.

## 8. Límites

- Redes, fases y cargas en el punto simétrico. Nada de vacíos ni masas.
- No he repetido el control de Astra con 81 y 1296 asignaciones ni sus reflexiones del tetraedro. **No decidido** aquí.
- No excluyo marcos inclinados, ni otra cuerda donde los dos 3 + 1 sean el mismo.
- La lista de M56 y su hipercarga son las de `core-check56`, con su programa. Solo la revisión es nueva.
- Ejecutado: las cuatro partes de `core_bridge4.py` y `ruff` en ese archivo. Ni pytest ni Lean.

## 9. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R12340 | The 16 A2 systems of D4 are one Weyl orbit and the orthogonal lattice of each is A2(2): every colour placed in a D4 block has the fixed plane of front-b-43 as complement | symbolic, complete list |
| R12341 | Under the explicit parent map the three-cycle of front-b-43 moves another A2 of the colour block of M56; 12 of the 192 Weyl elements of that block align them | symbolic |
| R12342 | In M56 whole A2(2) planes survive in only three of the six blocks (16, 16, 0, 0, 0, 1), so no frame of four block planes exists in it; tilted frames not excluded | symbolic, complete list |
| R12343 | Explicit isometry between the N(D4^6) of front-b-43 and that of core_check56: components (a,b,c,f1,fw,fw2) to blocks (4,5,0,1,2,3), class labels unchanged | symbolic |
| R12344 | In the colour block of M56 g keeps no A3, g^2 keeps the one of the hypercharge axis and g^3 keeps a different one | symbolic |
| R12345 | The shortest hypercharge that gives the nine Q, u, e of M56 their charges is the stored one, k_Y = 5/3, with its local part on the axis kept by g^2 | numerical, exact |
| R12346 | Phases in sixths that keep exactly SU(3) x U(1)^2 in a D4: 12 of type (1,2,3), 6 of (1,1,2), 2 of (2,2,2); the sum rule belongs to the three axes of D4, not to one A3 | symbolic, complete list |
| R12347 | The cycle of three colours leaves 2 gluons for all 216 diagonal phases in sixths; the cycle of three blocks leaves 8, at level 3 | symbolic; the first part numerical |
| R12348 | At colour level 3 the closed list R12220 fails: octets, sextets, 15 and 10 fit; whole charges with weak level 1 need k_Y at least 3; one loop without extra matter does not join k3/k2 = 3 below 10^38 GeV | symbolic |
| R12349 | In N(D4^6) every lift of a three-cycle of blocks permutes the classes of two of the other three blocks; with one plane turned in each the left vacuum is -1/3 instead of -5/9 | symbolic; necessary condition only |

R12350 a R12359 quedan libres. **Mapa.** M56: candidata, sin cambio.

## 10. Siguiente paso

No construir sobre «los cuatro planos son color más leptón» en M56. Si Astra sigue con el ciclo de tres bloques, lo primero a mirar es la fuerza débil: comprobar si ese mismo ciclo la hace también de nivel 3. Si queda a nivel 1, los acoplos medidos lo descartan sin materia extra.
