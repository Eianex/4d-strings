**Decisión en 4D que cambia: la cuerda de trabajo de la versión B pasa de M43 a su hija 51. M43 supera la prueba de «solo nuestras fuerzas», pero hace iguales charm y top. La hija 51 supera la misma prueba, hace pesado un solo quark up y prohíbe que los pares extra de d destruyan el protón.**

> **Nota del 30 de diciembre de 2026, integración 68.** Tres precisiones. En 4.3, las clases 2, 6, 29 y 30 pasan solo por cargas, no con D = 0; M54 basta para la conclusión (R11828). En 4.1, si la fuerza no es igual en las tres familias, hace falta que la suma de cargas de los quarks no sea cero, o usar las mezclas observadas: L_μ − L_τ escapa (R11826). Y la supersimetría da el escalar, no una dirección con D = 0 (R11827).

> **Nota del 30 de diciembre de 2026, integración 69.** Sobre M56, la hija 51. Un segundo programa confirma su espectro (R11880). Sus «25 pares de carga ±1/2» son 88 componentes, 28 sin carga oculta que las confine (R11888). De los 12 conjuntos guardados con W hasta cuatro campos, seis (2, 3, 7, 8, 9 y 11, contando desde 0) tienen un término de W hecho con sus propios valores, de 7 a 22 campos: no bastaba con cuatro (R11991). Su SU(3) oculto no puede quedar entero con las paridades que guardan al protón (R11981).

> **Nota del 30 de diciembre de 2026, integración 70.** **«7 de los 12 juegos se juntan a 10⁹ GeV» no se sostiene** (R11732, sustituido por R11808). Se había puesto un tope de orden 5 a las parejas de carga ±1/2 sin término, como si lo tuvieran. Con las masas de verdad no pasa ninguno de los 12. Lo que frena son esas parejas y los dobletes, no el tercer par de d. Las «12 paridades con juego» son imágenes de un mismo caso (R11800). Un juego nuevo de 27 valores sí las junta, de 10⁷ a 10⁹ GeV (R11805, `core-m56`).

# core-forces: solo nuestras fuerzas, en las cuerdas de la versión B

> **Nota del 30 de diciembre de 2026, integración 76.** Las cuentas de R11720, R11722, R11723 y R11730 se han repetido sin corte fijo y no cambian (R12664, R12666). Lo que se dice de M51 vale solo con F de tres campos. El programa guarda las raíces ocultas sin signos; no afecta a D = 0 en los puntos usados (`core-push15`).

Línea opus-5.5-high (Opus 5.6), 29 de diciembre de 2026. CORE-52. IDs R11720 a R11732, solo propuestas. Rama `opus-5.5-high/core-forces`. Un autor, sin revisar, a nivel árbol. Programa: [core_forces.py](../scripts/core_forces.py). Salidas: [core_forces.txt](../data/core_forces.txt) y [core_forces_51.json](../data/core_forces_51.json).

## 1. En una página

**El problema.** Una cuerda trae más fuerzas que las nuestras. Las nuestras son color, débil e hipercarga: 8 + 3 + 1 = 12 portadores. Las demás tienen que apagarse. Las apaga un campo escalar neutro para nosotros, sin masa, que toma un valor en el vacío y lleva carga de la fuerza extra. Es lo mismo que hace el Higgs con la fuerza débil. M53 y M55 (versión A) cayeron porque les queda una fuerza extra sobre la materia ordinaria y ningún escalar la siente.

**La cuenta, paso a paso.**

1. Se toman todas las fuerzas extra que siente la materia ordinaria.
2. Se encienden los escalares neutros sin masa. Cada fuerza que alguno siente se apaga.
3. Se cuenta lo que queda. Tiene que dar cero.
4. Con supersimetría hay una condición más: las cargas de los valores encendidos se tienen que compensar en cada fuerza (D = 0).

**El resultado.** Las diez cuerdas de la versión B dan **cero** en el paso 3. En nueve lo he calculado aquí con D = 0 para el grupo entero; M51 tiene el cálculo guardado. En M43 quedan exactamente 12 portadores de 66: los nuestros y ninguno más.

**La letra pequeña.** El protón pide además una paridad: solo se encienden los escalares pares. Con la paridad guardada, M46 y M47 vuelven a tener una fuerza de más, B − L (bariones menos leptones).

**Por qué la B pasa y la A no.** Lo decisivo es la supersimetría del lado derecho, no los estados bajo cero:

1. Si una fuerza extra no es anómala, actúa igual en las tres familias y deja pasar las masas, solo puede ser B − L (más algo de hipercarga).
2. B − L sobre una familia no suma cero: falta el neutrino derecho. En tres familias faltan tres unidades.
3. La cuerda es consistente, así que tiene fermiones neutros con esa carga.
4. **Con supersimetría, cada uno de esos fermiones trae un escalar con la misma carga.** Ese escalar puede apagar B − L.
5. Sin supersimetría el escalar puede faltar. En M53 falta.

**La frase del encargo es falsa.** «Hacen falta estados girados bajo cero para quedarse solo con nuestras fuerzas» tiene contraejemplos: M54 no los tiene y también pasa. Es cierta solo si la red de partida es pequeña (§4).

**Lo primero que falla en la hija 51.** Las fuerzas. Con las masas permitidas hasta cuatro valores, solo se juntan cerca de 10⁹ GeV y con gauginos a 3 TeV. A 10¹⁰ GeV ya fallan por 0,93, y el límite es 0,5.

## 2. La tabla de las diez cuerdas

«Quedan» cuenta los portadores de fuerza en un punto genérico con D = 0 para el grupo entero, raíces incluidas. «Extra» cuenta las fuerzas conmutantes que aún siente la materia ordinaria, fuera de las nuestras. La violación de D es menor que 10⁻²⁹ en todas las filas calculadas.

| Cuerda | k_Y | Portadores | Quedan, todos los escalares | Extra | Quedan, solo los pares | Extra con paridad |
|---|---|---|---|---|---|---|
| M30 | 3 | 118 | 90 (12 + E6 oculto) | **0** | 90 | **0** |
| M33 | 5/3 | 56 | 15 | **0** | 15 | **0** |
| M36 | 5/3 | 66 | 33 | **0** | 34 | **0** |
| M37 | 5/3 | 62 | 22 | **0** | 25 | **0** |
| M38 | 5/3 | 70 | 25 | **0** | 37 y 25 (dos paridades) | **0** |
| **M43** | 5/3 | 66 | **12** | **0** | 15 | **0** |
| M44 | 5/3 | 68 | 36 | **0** | 36 | **0** |
| M46 | 3/2 | 54 | 35 | **0** | 36 | **1: B − L** |
| M47 | 3/2 | 56 | 35 | **0** | 36 | **1: B − L** |
| M51 | 5/3 | – | 12 (guardado) | **0** | no queda paridad | – |
| M54, control, cumple Cero | 7/3 | 48 | 26 | **0** | no tiene paridad | – |

- Los portadores que quedan de más pertenecen a grupos ocultos. La materia ordinaria no los siente.
- **M43 ya tenía la prueba hecha**: por cargas en `guarded-build` y con D = 0 completo en `m42-few-values` (R10645). Faltaba repetirla con otro programa. Aquí se repite: D del Cartan 3 × 10⁻¹⁴, D de las raíces 0, quedan 40 = 12 + 28 (SO(8) oculto entero) y ninguna carga sobre la materia.
- **M51 no se ha recalculado.** Los datos son de `core-m51` (R11140, R11145).
- El cero de M46 y M47 con paridad coincide con R10680.

*Numérico, un autor. Es una condición necesaria. D = 0 no es un vacío: falta F = 0 a todos los órdenes y fijar los tamaños.*

## 3. Lo primero que falla en cada una (de informes guardados)

| Cuerda | Primer fallo |
|---|---|
| M30 | k_Y = 3 deja las fuerzas lejos, y el protón decae a primer orden cuando los quarks ligeros son ligeros |
| M33 | con las paridades que conservan el top las fuerzas no se juntan (R10406); con la guardada se pierde el top |
| M36 | D = 0 choca con F = 0 si los grupos que confinan quedan enteros (R10463); rotos, las fuerzas fallan por 1,82 |
| M37 | el mismo choque; rotos, fallan por 0,61 a 10⁹ GeV |
| M38 | las fuerzas fallan por 3,5 a 10⁹ GeV y hay dos up iguales |
| M43 | dos up pesados iguales por simetría exacta de copias (R10961, R10966); después, fuerzas y protón por pares de d |
| M44 | el protón por intercambio de pares de d; fuerzas solo hasta unos 10⁹ GeV |
| M46, M47 | B − L sin romper con la paridad que protege el protón |
| M51 | el Higgs ligero no toca al up y no hay protección del protón |

## 4. Por qué pasa la versión B

### 4.1 El argumento (*simbólico, a mano*)

Se llama X a la fuerza extra. Se pide que siga viva con todos los escalares neutros encendidos, y se busca una contradicción.

**Hipótesis.** (a) X no es anómala. (b) Actúa igual en las tres familias. (c) Permite las masas de up, down y electrón con un par de Higgs. (d) La materia extra con carga es pesada, así que sus masas respetan X y no suma en las anomalías. (e) Hay supersimetría del lado derecho.

1. Las masas dan: Q + u + h = 0, Q + d − h = 0, L + e − h = 0.
2. La anomalía débil-débil-X da 3 × (3Q + L) = 0. Luego **L = −3Q**.
3. Quedan dos números libres, Q y h. Son la hipercarga y B − L. Se quita la parte de hipercarga y **X = b (B − L)**.
4. La anomalía gravitatoria por familia es 6Q + 3u + 3d + 2L + e. Los quarks dan 6Q − 6Q = 0. Los leptones dan −2 + 1 = **−1**. En tres familias, −3b.
5. El total de la cuerda es cero. Los campos neutros para nosotros tienen que sumar +3b, así que alguno lleva X.
6. Con (e), ese campo tiene un escalar compañero sin masa con la misma X. Al encenderlo, X se rompe. **Contradicción.**

Dicho de otro modo: con supersimetría, *si la materia extra puede ser pesada, no queda fuerza extra sobre la materia ordinaria*.

**Lo que no demuestra.** D = 0 pide cargas de los dos signos, y eso se comprueba cuerda a cuerda. Tampoco incluye la paridad de materia: si el escalar compañero es impar, no se puede encender. Es justo lo que pasa en M46 y M47.

### 4.2 La prueba al revés (*numérica*)

Se toman las lecturas guardadas de la versión A y se añade a cada fermión neutro el escalar que tendría con supersimetría. Es un experimento de cuentas, no una cuerda nueva.

| k_Y | Lecturas con fuerza extra | Se quedan sin ella al añadir escalares |
|---|---|---|
| 17/3 | 397 | **397** |
| 8/3 | 48 | **48** |
| 5/3 | 464 | 184, entre ellas las de la clase 49 (M53) |

En las 280 que resisten, 228 tienen la fuerza solo sobre u y d. Ahí no se cumple alguna hipótesis de 4.1.

### 4.3 La frase sobre los estados bajo cero

- **Falsa en general.** M54 cumple Cero y la versión B, y pasa con D = 0 completo. En la versión A pasan las clases 2, 6, 29 y 30 a 17/3 (R11646).
- **Tampoco bastan ni son siempre los que actúan.** En las nueve cuerdas calculadas de la versión B, los campos de la clase g² bastan para apagar todas las fuerzas extra. En M44, M46 y M47 esa clase no empieza bajo cero.
- **Cota que sí vale.** Si la red de partida tiene número de Coxeter h ≤ 6 (es el caso de M43 y M44), cumplir Cero deja como mucho 28 portadores y harían falta 30 (R11627). Ahí los estados bajo cero sí son necesarios, por esa cuenta y no por la rotura.
- **La explicación del encargo no se sostiene.** Se decía que en la versión A la carga es demasiado grande para caber en un estado ligero. En M53 el estado más corto que siente solo B − L tiene p² = 5/14, y en los puntos fijos cabe hasta 4/3. La carga cabe. Lo que falta es el escalar.

## 5. La mejor candidata: la hija 51 de M43

**Qué es.** M43 con un desplazamiento de orden 3 de las cargas. Equivale a cambiar la red de partida. La operación 2 × 3 y las frases de la versión B no cambian. Está guardada en `m43_shift.json`; el primer control que pedía la integración 58 es el que se hace aquí.

**Las 21 hijas de M43 y la cuerda C1.** Con todos los escalares, todas dan extra 0 y D = 0 completo. Con la paridad guardada hay correcciones:

| Hijas | Con su paridad guardada |
|---|---|
| 128, 164, 172, 205 | queda **una** fuerza extra |
| 203 | quedan **dos** |
| 72, 122 | no se halla D = 0 para el grupo entero |
| las otras 14 y C1 | extra 0 |

Los siete casos con problemas se han repetido con seis arranques más y dan lo mismo.

**Por qué contar cargas no bastaba.** Contando solo cargas, esas siete hijas también dan 0. Pasa lo mismo que con el Higgs: sus dos componentes sienten la fuerza débil y la hipercarga, pero al encender un solo doblete queda siempre una mezcla viva, el electromagnetismo. Aquí la mezcla es entre una fuerza extra y un grupo oculto. Solo se ve pidiendo D = 0 para el grupo entero.

Con el SO(8) o SO(10) oculto entero y su propia paridad pasan 37, 43, 51, 110, 156, 164 y 172.

**Por qué la 51.**

1. Un solo quark up tiene masa de primer orden. En M43 hay dos iguales por una simetría exacta, contra lo medido: el top pesa más de cien veces el charm.
2. De sus paridades, 256 distintas hacen **impares los tres pares extra de d**. Entonces los términos QQd̃, QLd y ued̃ están prohibidos a todos los órdenes mientras la paridad no se rompa. Era el primer obstáculo de `guarded-build`.
3. De esas 256, **192** dejan además un solo up pesado, ninguna fuerza extra sobre la materia, neutrinos con masa de Majorana permitida, D = 0 completo y masa permitida por cargas para todo par extra.
4. Con SO(8) entero quedan 41 = 12 + 28 + 1. El 1 es una fuerza oculta que la materia ordinaria no siente.
5. En 12 paridades hay conjuntos de 14 a 21 valores, con 1 a 8 escalas libres, en los que ningún término cúbico ni de cuatro campos obliga a apagar un valor.

**Cómo salen esos 12 conjuntos** (órdenes contados hasta cuatro valores):

| Cantidad | En los 12 conjuntos |
|---|---|
| QQQL y uude directos | ninguno hasta cuatro valores |
| Top | cúbico, uno solo |
| Charm con el mismo Higgs | desde 3 o 4 valores en 9; en los otros 3, ninguno hasta cuatro |
| Down más pesado | un valor |
| Leptón más pesado | cúbico con un Higgs; de 1 a 4 valores con los otros |
| mu del Higgs del top | ninguno hasta cuatro valores |
| Pares de d | dos con un valor; el tercero, más de cuatro |
| Fuerzas a 10⁹ GeV, gauginos y higgsinos a 3 TeV | error de 0,32 a 0,82; **7 de 12 bajo el límite 0,5** |
| Lo mismo a 10¹⁰ GeV | de 0,93 a 1,52: ninguno |
| Con todos los supercompañeros a 10⁹ GeV | de 2,4 a 2,7: ninguno |

**M43 va mejor en fuerzas.** Con la misma prueba generosa, su conjunto guardado da error 0 a 10⁹, 10¹⁰ y 10¹¹ GeV. El error 1,76 guardado aparece al imponer también las masas reales y el protón. La 51 gana en sabor y protón y pierde margen en fuerzas. Con masas del todo libres tiene sitio hasta 3 × 10¹³ GeV; lo que lo cierra son los pares con masa de orden alto.

**Reservas.** La 110 tiene más margen en fuerzas, pero ninguna paridad que haga impares todos sus pares de d. La 164 se queda sin conjunto a cuatro campos en la paridad guardada.

**El cálculo que más puede cambiar la elección.** Buscar en la 51 un conjunto con D = 0 y F = 0 en el que los pares extra ganen masa a menos orden, y con esas masas reales comprobar a la vez fuerzas y protón. Se puede parar pronto: si ninguna de las 192 paridades da error menor que 0,5 a 10¹⁰ GeV, la 51 cae y se vuelve a la 110.

## 6. Impuesto, observado, deducido, contraejemplo

| Enunciado | Tipo | Confianza | Contraejemplo o límite |
|---|---|---|---|
| La operación 2 × 3 a la derecha, supersimetría derecha y las cargas quietas | IMPUESTO | – | el 3 no se deduce |
| La red de partida, el desplazamiento y la paridad de cada cuerda | IMPUESTO | – | listas parciales |
| Tres familias y sus cargas en estas cuerdas | OBSERVADO | guardado | se eligieron por ello |
| Las diez cuerdas se pueden quedar sin fuerza extra sobre la materia | OBSERVADO | numérico | M46 y M47 con paridad |
| Con supersimetría, materia extra pesada implica solo nuestras fuerzas | DEDUCIDO | simbólico, a mano | no incluye D = 0 ni paridad |
| Hacen falta estados bajo cero | **CAE** | numérico | M54; clases 2, 6, 29, 30 |
| Lo anterior, con h ≤ 6 | DEDUCIDO antes | R11627 | redes mayores |
| En la 51 los pares de d no destruyen el protón | DEDUCIDO | numérico, por cargas | si la paridad se rompe |

## 7. Correcciones

- **R10662.** «B − L roto» en las hijas de M43 sigue siendo cierto por cargas. Con D = 0 para el grupo entero y la paridad guardada queda una mezcla viva sobre la materia en 128, 164, 172, 203 y 205, y en 72 y 122 no he hallado D = 0 completo. No he comprobado que esa mezcla sea B − L.
- **`core_m53.left_over`** es correcto con todos los escalares encendidos. Si se le añade una paridad cuenta de menos: a M47 le daba 0 y son 1.
- **El argumento de la carga demasiado grande** (contexto del encargo) no explica M53.

## 8. Límites

- Un autor y un programa. Las matrices del grupo y D = 0 no se han repetido con otro código, salvo el conjunto de M43.
- F solo se ha mirado por reglas de selección, hasta cuatro campos en la 51. No hay vacío.
- La fuerza oculta de sobra en la 51 puede mezclarse con la hipercarga. No calculado.
- Las fuerzas son a un bucle, con masas máximas y margen de un factor 3; un par sin término hasta cuatro valores se trata como de orden cinco. Una prueba así puede descartar, no confirmar.
- La 51 tiene estados con carga eléctrica fraccionaria sueltos (al menos 25 pares de carga ±1/2). Pueden recibir masa, varios solo a orden alto.
- No se ha hecho lista nueva. La lista de hijas de M43 cubre el 21 % de las filas.

## 9. Para el registro (propuestas)

| ID | Statement | Status |
|---|---|---|
| R11720 | In M30, M33, M36, M37, M38, M43, M44, M46 and M47 the massless neutral scalars leave no extra non-anomalous force on ordinary matter, with D = 0 for the whole group | numerical |
| R11721 | With their stored matter parities M46 and M47 keep one extra force, B − L; the other seven keep none | numerical |
| R11722 | At a generic D = 0 point M43 keeps exactly the 12 generators of the Standard Model out of 66 | numerical |
| R11723 | The stored 15-value set of M43 has D = 0 for all 66 generators and leaves 12 + SO(8); recomputed with a second program | numerical |
| R11724 | With a right supercharge, a non-anomalous family-universal force allowed by the Yukawas is broken by some massless neutral scalar if all extra charged matter can be heavy (charges only; no D = 0, no parity) | symbolic |
| R11725 | Adding the missing scalar partners to the stored law A readings removes the extra force in all 397 at 17/3, all 48 at 8/3 and 184 of 464 at 5/3 | numerical |
| R11726 | Left states below zero are not needed to be left with only our forces: M54 obeys Zero and passes with D = 0 | numerical |
| R11727 | In nine strings of version B the scalars of the class g² alone switch off every extra force on matter; in M44, M46 and M47 that class does not start below zero | numerical |
| R11728 | In M53 a state that feels only B − L needs p² ≥ 5/14, below the 4/3 allowed at the fixed points: size of the charge is not the obstruction | symbolic |
| R11729 | The 21 daughters of M43 and C1 pass with every scalar; with the stored parity 128, 164, 172, 205 keep one extra force and 203 two; no whole D = 0 was found for 72 and 122 (12 starts); counting charges alone misses this | numerical |
| R11730 | Daughter 51 of M43 has 256 distinct parities with its three extra d pairs odd; 192 pass one heavy up, only our forces on matter, whole D = 0 and masses allowed for every pair | numerical |
| R11731 | For 12 of these parities there are sets of 14 to 21 values with SO(8) whole, no obstruction to F = 0 up to four fields and no direct QQQL or uude up to four values | numerical |
| R11732 | In these 12 sets the forces can meet within 0.5 at 1e9 GeV with gauginos and higgsinos at 3 TeV in seven, and in none at 1e10 GeV (largest masses, slack 3) | numerical |

R11733 a R11739 quedan libres.

**Mapa.** M30, M33, M36, M37, M38: en reserva, sin cambio; pasan la prueba de fuerzas extra. M43: en reserva como madre; charm = top. **Hija 51 de M43: candidata**; falta juntar fuerzas y protón con masas reales. Hija 110: en reserva, más margen en fuerzas. Hija 164: en reserva; su paridad guardada deja una fuerza extra. M44: abierta. M46, M47: apartadas, B − L con paridad. M51: abierta, sin cambio. M54: control. M53, M55: apartadas, sin cambio.

## 10. Siguiente paso

El de §5: en la hija 51, órdenes de masa más bajos para el tercer par de d y los dobletes, y con ellos fuerzas y protón en el mismo conjunto. Decide si la 51 sigue siendo la candidata.

## Nota al integrar (30 de diciembre, integración 67)

- La hija 51 de M43 se llama **M56** en los textos.
- Repetidos `length`, `classes`, `point`, `window` y `partner`: misma salida. No se han repetido `table`, `daughters`, `lean`, `oddd` ni `look`. La prueba rehace los recuentos guardados.
- M33 y M38 figuraban apartadas en el mapa por sus fuerzas. Pasan a «en reserva» por orden del coordinador; sus fallos no cambian.
