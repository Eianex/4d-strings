**Decisión en 4D que cambia: la versión B sigue siendo una regla para el último paso, no una ley de los tres. Pero ya no hace falta poner «2 × 3». Basta con pedir «dos primos distintos»: entonces solo caben el 2 y el 3, y sale D = 4.**

**No hay una sola frase que dé 26, 10 y 4 como únicas salidas.** La ley honesta más corta tiene dos.

> **Nota del 30 de diciembre de 2026, integración 71.** La frase «una operación que junta dos primos distintos» es suficiente, pero en la versión B no hace falta: con supersimetría y materia distinta de la antimateria, el tercio de vuelta en tres planos ya da D = 4 (R12031, R12053). La fórmula con −1/6, 1/72 y 1/144 describe el giro con el 2 de más, no la causa del 4 (R12052).

> **Nota del 30 de diciembre de 2026, integración 72.** Astra reproduce por su cuenta las listas de este informe (R8391). En los tres giros que quedan, toda pareja que puede dar materia con mano genera un grupo de orden múltiplo de 3. Es una condición necesaria: no demuestra que haya familias, y los dos primos siguen impuestos.

# core-steps: una frase para los tres pasos, y por qué 2 × 3

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. IDs R11740 a R11752, solo propuestas. Rama `opus-5.5-high/core-steps`. Un autor, sin revisar, a nivel árbol. Programa: [core_steps.py](../scripts/core_steps.py), diez segundos; salida en [core_steps.txt](../data/core_steps.txt).

## 1. En una página

**La ley en dos frases.**

1. *La cuerda de solo bosones tiene 24 vibraciones libres, y el lado que lleva el espín del electrón tiene 8.* De ahí 24 + 2 = 26 y 8 + 2 = 10.
2. *Una sola operación gira ese lado, conserva una carga supersimétrica de cada clase, no mueve las cargas del otro lado y junta dos primos distintos; lo que queda quieto es el espacio.* De ahí 2 + 2 = 4.

**Qué es nuevo en la segunda.** Antes se ponía el 2 × 3 a mano. Ahora solo se pide que los primos sean dos y distintos. Cuáles son sale solo:

1. **El 2** puede girar una dirección: basta cambiarle el signo.
2. **El 3** necesita 2 direcciones: un triángulo vive en un plano.
3. **El 5** necesita 4. Gira dos planos con ángulos distintos, 1/5 y 2/5. La carga pide que el tercer plano gire la suma o la resta, que también son quintos. Pero a un quinto no le basta un plano. **No cabe.**
4. **El 7** necesita las 6 que hay. Cabe solo, y no deja sitio a otro primo.
5. Los siguientes necesitan 10 o más. No caben.

El único par que cabe es **2 y 3**. Con los dos juntos se cae D = 6 y queda D = 4. *Demostrado a mano y listado por código.*

**Por qué se para en 4.** El paso siguiente sería añadir un tercer primo. No cabe ninguno.

**La versión A dice lo mismo por otro camino.** En ella el espacio disponible es 24 dividido por las maneras de cerrar la cuerda, y cada primo nuevo p multiplica las maneras por 1 + p:

| Primos distintos | La cuenta que más espacio deja | Direcciones | D |
|---|---|---|---|
| ninguno | 24 ÷ 1 | 24 | **26** |
| uno | 24 ÷ (1 + 2) | 8 | **10** |
| dos | 24 ÷ [(1 + 2) × (1 + 3)] | 2 | **4** |
| tres | 24 ÷ [(1 + 2) × (1 + 3) × (1 + 5)] | 1/3: no cabe ni una | – |

Con otros dos primos, el mejor caso es 24 ÷ [(1 + 2) × (1 + 5)] = 1,33. No llega a un plano. **También aquí el único par es 2 y 3.**

Esta tabla sí es una sola frase para los tres pasos: *junta un primo más cada vez y deja todo el espacio que quepa.* Tiene dos defectos:

- Da máximos, no valores obligados.
- Necesita «ninguna cuerda girada empieza bajo cero» a la izquierda, y M30, M43 y M51 no lo cumplen.

**Lo primero que falla.** El 10. En la versión B, una operación de orden 2 deja D = 6, no 10. El 10 viene de elegir la supercuerda, no de una operación. Su escalera es 10 → 6 → 4.

**Lo que sigue impuesto.** Que haya dos primos. El 7 solo y el 8 = 2 × 2 × 2 también dejan únicamente D = 4.

| Enunciado | Tipo | Confianza |
|---|---|---|
| Supercuerda a la derecha; una operación; carga; fase; lo quieto es espacio | IMPUESTO | – |
| Que la operación junte dos primos distintos | **IMPUESTO**, más débil que «2 × 3» | – |
| Esos primos son 2 y 3; D = 4; no cabe un tercero | **DEDUCIDO** en B y, aparte, en A | *simbólico* |
| Hay electrones, con espín 1/2 | OBSERVADO; lleva a la supercuerda | – |
| El doblete de quarks tiene hipercarga 1/6: junta el 3 del color y el 2 de la débil | OBSERVADO; sugiere los dos primos, no los obliga | – |

## 2. La frase única: qué he probado

| Frase | Paso 1 | Paso 2 | Paso 3 | Paso siguiente | Veredicto |
|---|---|---|---|---|---|
| B leída al pie de la letra: el primo nuevo más pequeño, una carga conservada, lo quieto es espacio | no habla de 26 | **6** | 4 | el 5 no cabe | falla en el 10 |
| El 2 es el signo, y luego se añade un tercio; sin pedir carga ni Cero | – | 10 | **6 o 4** | – | falla en el 4 |
| La misma con Cero a la izquierda y «todo el espacio que quepa» | 26 | 10 | 4 | 1/3 de dirección | **vale, como máximos**; la incumplen M30, M43 y M51 |
| Un giro de orden 2 sobre 24 bosones derechos que no baje de cero | 26 | 10 en número | – | – | sale el 8, no los electrones |
| Dos primos distintos | – | – | **4** | no cabe un tercero | **vale en A y en B**, solo desde el paso 3 |

### La operación del paso 2, en las palabras de B

Es el signo. Como giro, es **una vuelta entera**: las posiciones vuelven a su sitio y un electrón cambia de signo. Por eso no gasta ninguna dirección, y las 8 siguen quietas. «La operación que solo deja D = 10» existe, pero no explica nada: deja 10 porque ya había 8.

El 2 de B es otro. En (1, 1, 2)/6, la operación hecha tres veces da media vuelta a dos planos. Sobre cuatro estados de espín da los signos +, −, −, +. El signo del paso 2 da −, −, −, −. **No son la misma operación.** Lo decía ya `core-both`. Aquí tiene una consecuencia: los pasos de B empiezan en 10.

1. Sin girar: 8 direcciones quietas. D = 10.
2. Con el 2: media vuelta a dos planos. Quedan 8 − 4 = 4. D = 6.
3. Con el 3: gira también el tercer plano. Quedan 8 − 6 = 2. D = 4.

### ¿Puede una operación llevar de 24 a 8?

Doy media vuelta a k de los 24 bosones derechos. La clase girada empieza en −1 + k/16. Sin tocar la izquierda, los niveles solo casan si k es múltiplo de 8.

| k | Empieza en | Quietas | D |
|---|---|---|---|
| 8 | −1/2 | 16 | 18 |
| **16** | **0** | **8** | **10** |
| 24 | +1/2 | 0 | no queda espacio |

Pedir «que no baje de cero, y que quede espacio» deja k = 16 y D = 10. El número sale. La cuerda no: sobre E8 × E8 el resultado es otra vez una cuerda de solo bosones, con la red de SO(32). Sigue el taquión y no hay electrones. *Fracciones exactas y teoría de redes conocida, a mano.*

En la literatura el paso de 26 a 10 dentro de la cuerda bosónica se hace con un **truncamiento**: se enrollan 16 direcciones en la red E8 × SO(16) y se guarda solo una parte de los estados ([Englert, Houart y Taormina](https://arxiv.org/abs/hep-th/0106235), leído el resumen). Quitar estados no es aplicar una operación. Ellos dicen que falta su causa dinámica.

## 3. Por qué 2 × 3

### La demostración en B

Hipótesis: supercuerda a la derecha; una operación; la derecha conserva una carga de cada clase; la izquierda solo recibe fases; lo quieto a la derecha es espacio; hay espacio. El orden es el del giro derecho.

1. La carga deja los giros (0, a, b, a + b). Giran como mucho 6 direcciones.
2. Un giro que contiene una vuelta de orden m gasta φ(m) direcciones, porque sus ángulos vienen todos juntos: φ(5) = φ(10) = 4, φ(7) = φ(14) = φ(9) = φ(18) = 6. Los demás órdenes con un 5, un 7 o un primo mayor piden 8 o más.
3. **El 5 cae.** Gasta dos planos, con ángulos (1, 2)/5 o (1, 3)/10. El tercer plano tendría que girar la suma o la resta: 1, 2 o 3 quintos. Un quinto no cabe en un solo plano, y tampoco puede ser cero.
4. **El 7 no se mezcla.** Gasta los tres planos, así que el orden es 7 o 14. Con 14 los ángulos son catorceavos impares. Tres impares nunca suman 14 ni 0. Queda el 7 solo.
5. **Dos primos distintos: solo 2 y 3.** Los órdenes que quedan son 6 y 12. El 18 gastaría los tres planos con dieciochoavos impares, y tres impares nunca suman 18 ni 0.
6. D = 6 con orden 12 no cabe: φ(12) = 4 pide los ángulos 1/12 y 5/12, y la carga los pide iguales. Con orden 6 queda (1, 1)/6. Su determinante es 1 y pide una red par de rango 4 con una sola clase, que no existe (`core-complete`, `core-depths`).
7. **Queda D = 4.** M30, M43, M51 y M54 son ejemplos. ∎

**Un repaso útil.** El argumento del paso 6 vale para la operación **y para todas sus potencias**. Eso quita también el giro (1, 5, 6)/12: hecho dos veces es (1, 5, 0)/6, que es el mismo caso prohibido. Con dos primos quedan tres giros:

| Giro | Red | Observación |
|---|---|---|
| (1, 1, 2)/6 | E6 | el de M30, M43, M51 y M54 |
| (1, 2, 3)/6 | A2 + D4, A5 + A1, E6 | con exp(2πiY) en los dos E8 y red E6, es la misma lista de estados que el primero |
| (1, 4, 5)/12 | E6 | lo mismo (`core-check`, R11003) |

**El 12 no es un rival:** lleva los mismos primos y la misma D.

### La demostración en A

La cota (Astra, R2462; `core-zero`) es (D − 2) × maneras ≤ 24. Usa Una, Cero y que todo lo interno gire.

1. Con dos primos distintos, el orden 6 tiene 12 maneras. El siguiente con menos es el 10, con 18.
2. Un plano pide 2 × maneras ≤ 24. Solo cumple el 6, y lo llena: 2 × 12 = 24.
3. Una sola dirección (D = 3) no puede quedar: un giro derecho que respeta la supercuerda deja quieto un número par.
4. Con tres primos hay al menos 72 maneras. 24 ÷ 72 = 1/3.
5. **Luego D = 4 y los primos son 2 y 3.** ∎

No hace falta la frase «Peldaño» de `core-chain`. M50 y M52 son ejemplos.

**Las dos demostraciones usan argumentos distintos.** Comparten la supercuerda, una sola operación y que lo quieto es espacio. A habla de energía a la izquierda. B habla de redes y ángulos a la derecha. Que lleguen al mismo par es una coincidencia que no sé explicar. *La coincidencia está demostrada; su causa, no.*

### Los rivales con un solo primo: 7 y 8

| | **2 × 3** | 7 | 8 | 12 |
|---|---|---|---|---|
| Primos | 2 y 3 | 7 | 2 | 2 y 3 |
| Giros que caben | (1,1,2)/6; (1,2,3)/6 | (1,2,4)/7 | (1,2,3)/8; (1,3,4)/8 | (1,4,5)/12 |
| Red derecha y sus clases | E6: 3; A2 + D4 y A5 + A1: 12 | A6: 7 | D6: 4; D5 + A1: 8 | E6: 3 |
| Independientes a la izquierda | 22 | 22 | 22 | 22 |
| Copias netas de un tipo de materia | 1 y 2 en E6; 1 en las otras | 1 | 1 y 2 en D6; 1 en la otra | 1 |
| ¿Materia distinta de antimateria? | puede | puede | puede | puede |
| ¿Lo prohíbe algo con tres familias? | no; M30, M43, M51 | no; sin ejemplo aquí | no; sin ejemplo aquí | no |
| Maneras × 2 direcciones, tope 24 | **24, justo** | 16, sobra | 24, justo | 48, no cabe |
| Color y débil separados en un E8 sin U(1) de más | **sí, y es el único** | no: deja una U(1) | no | no |
| Cuerdas publicadas con materia tipo MSSM | 1481 | 1 | **3431** | 1474 |

*Copias: tabla completa de estados derechos, nueva para 8, 12 y A5 + A1. Última fila: búsqueda al azar de [1808.06622](https://arxiv.org/abs/1808.06622), tabla de giros simples, sumando geometrías. Allí giran los dos lados y hay desplazamientos extra: es otra clase de cuerdas.*

**¿Qué distingue entonces al 2 × 3?**

- **Ser el más pequeño que solo deja D = 4:** cierto (R11605). Es un gusto por lo pequeño.
- **Ser el único par de primos:** cierto. Hay que querer dos primos.
- **Los primos ya presentes:** a medias. El 2 de los fermiones no es el 2 del giro. El 3 es el primero que separa materia de antimateria. Pero si se usa ese dato, el 3 solo ya da D = 4 y el 2 sobra.
- **Los datos:** no lo eligen. En la búsqueda publicada gana el 8.
- **El color y la débil:** es la mejor pista. El doblete de quarks junta un 3 y un 2, medidos. Si la operación es exp(2πiY) en los dos E8, su orden contiene los dos primos (`core-check`, R11002) y la frase 2 da D = 4. Pero esa igualdad es una hipótesis, y M30, M43 y M51 no usan solo esa operación.

**Qué hace cada primo en (1, 1, 2)/6.** El 3 ya gira los tres planos: por sí solo deja 2 direcciones. El 2 no quita ninguna más. Su papel es **cerrar la otra puerta**: con el 3 solo cabe también (0, 1, 1)/3, que da D = 6.

## 4. Qué queda de las energías

        (1/6) ÷ (1/24 + 1/48 + 1/72 + 1/144) = 2

**A la derecha, en las cuerdas de B, término a término:**

| Término | Qué es | ¿Sigue en B? |
|---|---|---|
| 1/24 | bosón de una dirección del espacio | sí, siempre |
| 1/48 | su compañero | sí, siempre |
| 1/72 | compañero de un plano girado 1/6 | solo si el giro se escribe (1, 1, 2)/6 |
| 1/144 | bosón de ese plano | ídem |
| 1/6, arriba | el primer compañero del plano girado 1/3; paga el vacío | ídem |
| los otros dos planos | −1/24 y +1/24: suman cero | ídem |

- Con (1, 2, 3)/6 el vacío es 0. Con (1, 4, 5)/12 es −1/12. La cuerda de exp(2πiY) en E6 admite las tres escrituras. El −1/6 derecho es de la escritura, no de la cuerda.
- Tras las proyecciones, el estado más bajo de cada clase derecha empieza en 0.
- La fórmula es cierta y **no es el motivo** de D = 4. El motivo es que no cabe otra red.

**A la izquierda, como reparto del espacio entre clases** (`core-share`). Cada dirección gasta 6/144, 3/144, 2/144 y 1/144 en las cuatro clases. Eso es 1/24 + 1/48 + 1/72 + 1/144 = 1/12, en cualquier cuerda de una operación de orden 2 × 3. Lo que cambia es el numerador:

| Cuerda | Suma de profundidades | Ceros | (Profundidades ÷ 6) ÷ (1/12) | ¿Da 2 sin restar nada? |
|---|---|---|---|---|
| **M54** | 1 | 0 | **2** | **sí** |
| M30 | 4 | 3 | 8 | no |
| M43 | 5 | 4 | 10 | no |
| M51 | 6 | 5 | 12 | no |

**M54 es la única de las cuatro donde la fórmula sale por los dos lados.** Pero 1/72 significa cosas distintas en cada uno: a la derecha, un compañero en un plano girado; a la izquierda, la parte que gasta una dirección del espacio en la clase del 2. Son iguales en número. No conozco una razón común. En M52 la fórmula es literal a la derecha, con profundidad real 1/6 (`core-right`), pero M52 no conserva la carga y no es de B.

## 5. Impuesto, observado, deducido

| Paso | Impuesto | Observado | Deducido | Contraejemplo |
|---|---|---|---|---|
| 1. 24 + 2 = 26 | cuerda de solo bosones | – | 26 | – |
| 2. 8 + 2 = 10 | supercuerda en un lado | electrones | 10; **no** sale de un giro de orden 2 | en B, orden 2 da 6 |
| 3. 2 + 2 = 4 | una operación, carga, fase, lo quieto es espacio, **dos primos distintos** | hay espacio | **2 y 3; D = 4** | sin fase: T⁴/Z₆, D = 6. Con un primo: el 3 deja D = 6 |
| 4. Un primo más | lo mismo | – | **no cabe** | – |
| ¿Es obligatorio tener dos primos? | – | – | **no** | 7 y 8 dan D = 4; M20 y M21 usan solo el 3 |

## 6. Correcciones y límites

- **A `core-replace` y `core-depths`:** en sus tablas, el orden 12 tiene dos giros para D = 4. Solo cabe uno con giro únicamente a la derecha. (1, 5, 6)/12 falla en su segunda potencia. `core-split` ya decía que no existe sin giro izquierdo; aquí está la razón por potencias. Las conclusiones de aquellos informes no cambian.
- **Al encargo:** «los órdenes 7, 8 y 12 dejan solo 4» es cierto, pero el 12 lleva los mismos primos que el 6. Los rivales de verdad son dos, 7 y 8.
- «Dos primos distintos» se refiere al giro derecho en B y a la operación entera en A. En M50 el 2 es el signo; en M30 es media vuelta de dos planos.
- Si la izquierda también gira (M1, 610), la demostración de B no se aplica.
- Las cotas de A, la condición de las 8, 4 o 2 direcciones y los niveles de M30, M43, M51 y M54 se citan. No los he rehecho.
- «Copias netas» es lo que permite el lado derecho. No es un número de familias. No he construido cuerdas de orden 7 ni 8.
- La parte 2 no dice que no exista otra frase única. Dice que las probadas fallan.
- No he buscado en la literatura si la frase de los dos primos está escrita. No la presento como nueva.
- En la tabla de copias, cada desplazamiento se ha comprobado contra su giro: misma energía y misma traza en el primer nivel.
- Ejecutado: `core_steps.py` entero y `ruff` sobre ese archivo. Ni pytest ni Lean. Ninguna lista nueva de cuerdas.

## 7. Registro propuesto

| ID | Título | Estado |
|---|---|---|
| R11740 | A turn (0,a,b,a+b) of a lattice of rank at most six whose order has two different primes has only the primes 2 and 3; 5 never fits and 7 fits alone | symbolic, by hand; complete list |
| R11741 | VERSION B with 'the right order joins two different primes' in place of 'order 2 x 3': the primes 2 and 3 and D = 4 both come out, and no third prime fits | symbolic, from R11740 and R11604 |
| R11742 | VERSION A: an operation with two different primes and nothing turned below zero leaves a plane of space only at order six, with 2 x 12 = 24; with three primes the ceiling is 1/3 of a direction | symbolic, uses R2462 or R11285 |
| R11743 | The most room for space with 0, 1, 2 different primes is 24, 8, 2: one sentence for 26, 10, 4 in version A, as ceilings only | symbolic, from R11742 |
| R11744 | In version B an operation of order 2 leaves D = 6, so its ladder is 10, 6, 4; the sign of step 2 is a whole turn that uses no direction and is not the order-2 part of the turn (1,1,2)/6 | symbolic |
| R11745 | Half a turn of 24 right bosons with the left untouched starts at -1 + k/16; not below zero and with space left gives k = 16 and eight still directions, but on E8 x E8 the result is again a bosonic string, without electrons | symbolic |
| R11746 | The determinant test applied to every power also removes the right-only turn (1,5,6)/12; with two primes only (1,1,2)/6, (1,2,3)/6 and (1,4,5)/12 remain | symbolic |
| R11747 | Net copies allowed by right-only turns: 1 or 2 for (1,2,3)/8 on D6; 1 for (1,3,4)/8 on D5 + A1, (1,4,5)/12 on E6, (1,2,3)/6 on A5 + A1 and (1,2,4)/7 on A6 | symbolic, complete table of right states |
| R11748 | The order-3 part of (1,1,2)/6 alone leaves two directions; the order-2 part removes none, it excludes the D = 6 alternative | symbolic |
| R11749 | In version B the third-step formula is an identity of the writing (1,1,2)/6 on the right and of the sharing by classes on the left; among M30, M43, M51 and M54 only M54 has both without subtracting zeros | symbolic; stored depths |
| R11750 | Orders 7 and 8 also leave only D = 4 with a single prime, and a published random search has 3431 strings of order 8, 1481 of order 6 and 1 of order 7: data do not select 2 x 3 | symbolic and literature, arXiv:1808.06622 |
| R11751 | If exp(2 pi i Y) in both E8 is the operation, its order brings the two primes and R11741 gives D = 4; the identification is imposed | symbolic, from R11002 |
| R11752 | No single sentence tested gives 26, 10 and 4 as the only outcomes; shortest law of today: two sentences (24 and 8 free vibrations; one operation joining two different primes) | verdict |

R11753 a R11759 quedan libres.

**Mapa.** Ningún modelo cambia de estado. M54: **laboratorio**, la única de las cuatro en que la fórmula del tercer paso sale por los dos lados. Órdenes 7 y 8 solo a la derecha: **abierto**, sin cuerda construida.

**Siguiente paso.** Buscar por qué harían falta dos primos. Pregunta concreta: en una cuerda de B, ¿obliga el doblete de quarks, con el color y la débil separados y sin U(1) de más en su bloque, a que el orden derecho contenga el 2 y el 3, sin suponer que la operación es exp(2πiY)? En un E8 sin U(1) sí ocurre a la izquierda. Falta saber si vale cuando los grupos vienen de varias piezas, como en M30 y M43. Si M43 lo cumple por esa razón, el dato de los quarks daría los dos primos y, con ellos, D = 4.

## Nota al integrar (30 de diciembre, integración 67)

- Repetido entero: misma salida. La prueba rehace aparte los giros con sus potencias y las maneras de cerrar.
- La forma recomendada de la ley es desde ahora la de `core-lineas`, sección 7 (R11791). «Dos primos distintos» sigue siendo la forma más corta de la versión B.
- En R11747 el título del registro dice «0 o 1» donde la tabla guardada tiene ceros en algunas clases.
