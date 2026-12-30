**Decisión en 4D que cambia: con el tercio solo y la red derecha E6, el tres es el menor número de familias posible que no es cero. En M60 no hay que explicar por qué son pocas. En M56 el tres es uno más entre los permitidos. Es un punto a favor de M60, con un precio: la red E6 se elige, y ninguna condición física encontrada la selecciona.**

**Veredicto: el enunciado es cierto con esa hipótesis y falso sin ella.** Con una línea que toque también el lado derecho salen números netos de 1, 2 y 4.

# core-number: ¿es tres el menor número de familias?

> **Nota del 30 de diciembre de 2026, integración 85.** R12312 decía «no comprobado en una cuerda»: sí lo estaba, con un signo de orden 2 (R9084), y ahora tiene su razón (R13790). «De tres en tres» es un teorema con dos condiciones puestas a mano; nada observado pide la segunda, la red E6 (R13788, R13822).

> **Nota del 30 de diciembre de 2026, integración 73.** El tres es el menor número que no es cero, no una predicción: 6 y 9 también valen, y la red E₆ se elige. M60 sigue abierta y M56 sigue siendo la candidata.

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. CORE-78. IDs R12300 a R12313, solo propuestas. Rama `opus-5.5-high/core-number`. Un autor, sin revisar, a nivel árbol. Programa: [core_number.py](../scripts/core_number.py), 34 segundos; salida en [core_number.txt](../data/core_number.txt).

**No es una idea nueva.** El 3 de los puntos en E6 y el 1 en A2 + A2 + A2 están publicados, y también que de ahí vienen las tres familias: [Beye, Kobayashi y Kuwakino, arXiv:1311.4687](https://arxiv.org/abs/1311.4687), abierto en el texto. En este repositorio la cuenta ya estaba en R9084, R9528, R11203 y R12041. Lo que añado es qué hipótesis hace falta, dónde se rompe y cuánto vale el argumento.

## 1. En una página

**Número neto** es el de copias de una mano menos el de copias con la carga contraria. Es el que no cambia al encender campos.

1. **Los planos.** El tercio gira tres planos. Cada plano da un fermión derecho con la misma fase. Un campo de la cuerda sin girar sale entonces **3** veces.
2. **Los puntos fijos.** Un campo de la cuerda girada sale √(27 ÷ 3) = √9 = **3** veces. El 27 es 3 × 3 × 3, un 3 por plano. El otro 3 es el número de clases de E6.
3. **La suma.** Toda carga trae 3 × (entero) por los planos y 3 × (entero) por los puntos. El número neto es 0, 3, 6, 9…
4. **El dato.** Se observa que la materia no es el espejo de la antimateria. Eso quita el 0.
5. **La conclusión.** El menor es **3**.

**Qué añade a la ley 26 → 10 → 4.** En el paso 3 aparecen a la vez dos cosas con los mismos tres planos:

- las direcciones que quedan: 8 − 2 × 3 = 2, y 2 + 2 = 4;
- las copias de los campos de plano: 3.

En M60 los tres quarks dobles Q son de plano: *hay uno por cada plano girado*. El 3 de u y d, si nacen en los puntos, es el otro, √9.

**Lo que no dice.** No dice que sean tres. También valen 6 y 9.

| Enunciado | Tipo | Primer fallo |
|---|---|---|
| Supercuerda a la derecha, un tercio de vuelta en tres planos, solo a la derecha | **IMPUESTO** | con dos medias vueltas no hay tres obligado (§5) |
| Ninguna otra operación toca el lado derecho | **IMPUESTO** | una línea que lo toque da 1, 2, 4 |
| La red derecha es E6 | **IMPUESTO** | en A2 + A2 + A2 los puntos dan 1 copia |
| Materia distinta de antimateria | **OBSERVADO** | – |
| Hay exactamente tres familias | **OBSERVADO** | usado como filtro en las 14 cuerdas, no como resultado |
| Todo número neto es múltiplo de tres | **DEDUCIDO** | – |
| Tres es el menor que no es cero | **DEDUCIDO** | – |
| Son tres y no seis | **no se deduce** | 320 cuerdas guardadas tienen lecturas con seis |

## 2. La demostración, paso a paso

*Simbólico, a mano; las listas de momentos, por código con fracciones exactas.*

**Planos.** A la izquierda, un estado de carga P con P² = 2 y fase 1/3. A la derecha, energía cero sin momento, porque cualquier momento derecho cuesta. Quedan los tres fermiones de los planos, los tres con la misma fase. Son 3 copias, **en cualquier red derecha**.

**Puntos, en E6.** Se puede escribir el giro como un desplazamiento y contar a mano:

1. E6 contiene A2 + A2 + A2. Sus vectores tienen clases (0,0,0), (1,1,1) y (2,2,2).
2. Su dual tiene las clases (a, b, c) con a + b + c múltiplo de 3.
3. El tercio de vuelta equivale a sumar (1, 0, 0). *Comprobado: los dos dejan 18 de las 72 raíces.*
4. Un estado sin masa necesita momento derecho de norma 2/3. Con suma 1 solo hay tres clases así: (1,0,0), (0,1,0) y (0,0,1).
5. Cada una tiene **tres** vectores de esa norma. Y las tres clases van con cargas izquierdas distintas.

Luego cada carga izquierda sale 3 veces. Las tres copias tienen la misma energía a los dos lados, así que la proyección las conserva o las quita juntas.

**Puntos, en A2 + A2 + A2.** El giro es sumar 1/3 del vector (1, 1) en cada A2. En cada una de las 27 clases hay **un** solo vector de norma 2/3. Sale 1 copia.

**Encender campos** no lo cambia: solo pueden adquirir masa parejas de manos opuestas, y las fuerzas que quedan están dentro de las de la izquierda.

**Sin supersimetría** el número neto sigue igual si el signo añadido actúa solo en los fermiones y en la izquierda. Aparece un fermión más por carga, sin plano, pero sus cargas vienen siempre en parejas P y −P y no suma nada al neto. *A mano, sin comprobar en una cuerda sobre E6.*

## 3. ¿Aguanta si se añaden operaciones?

| Se añade | Red derecha que queda | ¿Múltiplo de tres? |
|---|---|---|
| Líneas que solo tocan la izquierda, las que se quieran, de cualquier orden | **E6** | **sí, siempre** |
| Una línea que toca también la derecha y no se reduce a lo anterior | A2 + A2 + A2 | **no** |
| Más líneas después de esa, solo a la izquierda | A2 + A2 + A2 o de vuelta a E6 | no, o sí |
| Una media vuelta más a la derecha, como en M56 | E6 | no: N = 2a + b + T (R12100, R12101) |

**Por qué aguanta con las de la izquierda.**

1. Una línea así no pone fase a los vectores puramente derechos. La red derecha nueva contiene a E6.
2. Una red par que contenga a E6 y tenga el mismo tamaño ha de ser E6: el cuadrado del índice divide a 3, luego el índice es 1.

El mismo argumento vale para cualquier operación que solo actúe a la izquierda, también si junta dos copias de una fuerza: a la derecha no cambia nada.

**Por qué se rompe con las otras.**

1. La línea tiene que respetar el giro. Eso deja 9 desplazamientos derechos. Uno es trivial.
2. Los otros 8 dejan 18 de las 72 raíces de E6. La red pasa a ser A2 + A2 + A2. *Comprobado con las 72 raíces.*
3. Los puntos se separan en tres lugares, con desplazamientos V, V + W y V + 2W.

        antes:    N = 3 × (planos) + 3 × n
        después:  N = 3 × (planos) + n₀ + n₁ + n₂

**Las tres copias iguales se convierten en tres lugares distintos, y cada uno puede dar un número distinto.**

**Contraejemplo.** Red izquierda E8 × E8 × E6, desplazamiento V y línea W, los dos de orden 3. Las coordenadas exactas están en la salida.

| Fuerza | N | Cuenta |
|---|---|---|
| E6 | **1** | 3 × 0 + 0 + 0 + 1 |
| SO(10) | **1** | 3 × 0 + 0 + 0 + 1 |
| E6 | **2** | 3 × 0 + 0 + 3 − 1 |
| E6 | **4** | 3 × 1 + 0 + 1 + 0 |

*Numérico: cargas en enteros, 400 cuerdas de una búsqueda corta que solo buscaba el contraejemplo. La anomalía se cancela en las 400. De 650 números netos positivos, 323 no son múltiplos de tres. No es una estadística de nada: es una muestra al azar.*

Coincide con R8346: en los espacios con puntos fijos de siempre, el múltiplo de tres se pierde solo con tres líneas independientes.

**Una precisión sobre «la red derecha es E6».** No es una propiedad fija de la cuerda. El ejemplo de libro, un tercio en los dos lados, tiene 9 + 27 = 36 familias a cualquier tamaño:

- en el punto E6, los 27 son 9 cargas × 3 copias;
- en el punto A2 + A2 + A2, los 27 son 27 cargas × 1 copia.

Las *copias* dependen del punto. El *número neto* no. La hipótesis correcta es más débil: **basta que la cuerda se pueda llevar a un punto con red derecha E6.** La cuerda con N = 1 no se puede llevar allí.

## 4. Las 14 cuerdas guardadas

**Qué se puso y qué salió.** `core_second2.py` solo guarda lecturas con tres familias netas y nada más neto. *El tres de las 14 es un filtro.* Además, el programa multiplica por 3 a mano, así que tampoco prueba el 3 de los puntos.

**Una prueba de ese 3 que no lo usa.** La anomalía de cada fuerza SU(N) debe anularse:

        3 × (suma de los planos) + copias × (suma de los puntos) = 0

Despejo «copias» en las 14. **Sale 3, sin excepción, en todas las fuerzas SU(N) donde los puntos suman algo.** *Numérico, seis decimales.* Confirma la cuenta de la sección 2 por otro camino.

**¿Se ven 3, 6 y 9?** Sí, antes del filtro. En las 631 cuerdas de orden 3 con color y fuerza débil de las cuatro listas completas:

| Q netos en alguna lectura | 0 | 3 | 6 | 9 | 12 | 15 | 18 |
|---|---|---|---|---|---|---|---|
| Cuerdas | 377 | 362 | 320 | 116 | 47 | 12 | 3 |

- 104 solo dan 0. Quedan 527.
- En 362 de ellas el menor es 3. En 140 es 6. En 25 es 9 o más.
- *Tres es posible en dos de cada tres, y no es obligado.*

En las propias 14, mirando otras parejas de color y fuerza débil, salen 0, 3, 6 y 9. En M60 aparecen 0, 3 y 6.

## 5. El otro camino: dos medias vueltas

Hay tres clases giradas. La cuerda sin girar no suma nada al neto (R12189). Queda N = N₁ + N₂ + N₃.

**Corrección a R12183.** «En D6 las copias son 2, 2 y 2» vale para una manera de colocar las medias vueltas. Hay otras dos:

| Cómo giran las seis direcciones de D6 | Copias por clase |
|---|---|
| cambiando de signo coordenadas | 2, 2, 2 |
| una de ellas intercambia dos parejas | 1, 2, 1 |
| las tres intercambian | 1, 1, 1 |

*Exacto, por determinantes; las tres dejan quietas cero direcciones y no mueven las clases de D6.* Con el tercio no pasa: en E6 solo hay un giro de orden 3 sin direcciones quietas.

Con 2 copias, la otra media vuelta puede conservar las dos con la misma mano, o una de cada mano. Cada carga suma 2, 0 o −2. Con 1 copia suma 1 o −1.

| | Un tercio, E6 | Dos medias vueltas, copias 2, 2, 2 | Dos medias vueltas, alguna copia 1 | 2 × 3 en E6 (M56) |
|---|---|---|---|---|
| Números netos | 0, 3, 6, 9… | 0, 2, 4, 6… | cualquiera | cualquiera |
| Menor que no es cero | **3** | 2 | 1 | 1 |
| ¿Tres posible? | sí | **no** | sí | sí |
| ¿De dónde saldría? | 3 × 1 | – | 1 + 1 + 1, 2 + 1, 3 + 0 + 0 | 2 + 1, o con lo que nace en g |
| Qué hay que elegir | la red E6; que el entero sea 1 | – | la red, y cuánto da cada clase | a, b y T |
| ¿Copias iguales? | sí | – | no | dos y una |

**Lo que necesitan las medias vueltas para dar tres:** una red con alguna clase de una copia, y luego una elección por clase. La imagen «una familia por plano» es posible y no es mínima: con las mismas reglas cabe una sola.

## 6. ¿Hay una razón física para E6?

**No he encontrado ninguna.**

| Candidata | ¿Elige E6? | Por qué |
|---|---|---|
| Un solo quark up pesado | no | en E6 el término de tres campos da (m, m, 0). M60 lo evita con un término de cuatro. En A2 + A2 + A2 una sola masa está permitida sin más. Si acaso, va en contra |
| La lista cerrada de cargas ligeras | no | solo mira la izquierda (R12220) |
| Que no quede tamaño neutro | no | con giro solo a la derecha no queda en ninguna red (R12200) |
| El número de fuerzas | no | lo fija la red izquierda y el desplazamiento |
| Tres familias | no | hay un modelo publicado de tres generaciones en A2 + A2 + A2, con Q repartidos en 2 + 1 (arXiv:1311.4687, sección 4) |
| Brevedad | es una preferencia | E6 es «el tercio y nada más toca la derecha». Toda cuerda sobre A2 + A2 + A2 es una sobre E6 con una línea más |

La última fila es exacta y se ve a mano. El vector (1, 1, 1) une A2 + A2 + A2 con E6, y va pegado a un vector izquierdo. Ese vector, usado como línea, lleva a E6. *Pero también se puede empezar en A2 + A2 + A2 con una sola operación.* No obliga.

## 7. El precio

*Solo resultados guardados.* Tres copias iguales tienen acoplos iguales. En el punto simétrico nada distingue una familia de otra.

- **M60 sí las separa.** El primer término de masa pide un Higgs H y un campo φ. Si cada uno está encendido en una sola copia, pesa un solo quark up (R12121). El top sale con coeficiente 1,58057.
- **Lo pesado y lo ligero no nacen distintos.** La familia pesada es la que señalan los campos encendidos. La ley pone tres iguales; *el vacío* elige una. Las otras dos pesan menos porque sus términos llevan más campos.
- **Qué se elige:** en qué copia están H y φ. Son elecciones, no números pequeños puestos a mano. Falta el coeficiente del charm y F = 0 con seis campos.
- **En M56** es al revés. El 2 separa una familia de las otras dos desde el principio, y el número tres deja de ser el menor.

## 8. Entonces, ¿M60 o M56?

| | M60 | M56 |
|---|---|---|
| Menor número de familias | 3 | no está protegido |
| Cómo sale el tres | 3 × 1 | 2 + 1, de seis |
| Un up pesado | lo elige el vacío | lo permite el 2 |
| Se impone | la red E6, y que solo el tercio toque la derecha | lo mismo y además el 2 |

**Peso del argumento: moderado.** Quita una pregunta a M60. No la convierte en candidata: sigue abierta por F = 0, el charm y las cargas ±1/2.

## 9. Correcciones

- **R12183 y la tabla del §3 de `core-halves`:** «D6: 2, 2 y 2» pasa a «2, 2, 2; 1, 2, 1; o 1, 1, 1, según cómo giren».
- **Al encargo:** «una línea que toque la derecha» rompe el enunciado solo si no se reduce a una de la izquierda. De los 9 desplazamientos derechos posibles, uno se reduce y ocho no.
- **A la lectura de R12047:** esas listas no prueban el 3 de los puntos, lo suponen. La cuenta de anomalías sí lo prueba.

## 10. Límites

- Nivel árbol y teoría de perturbaciones. No digo nada de efectos no perturbativos.
- «El menor» supone que la naturaleza no tiene por qué usar el menor. Nada obliga a que el entero sea 1.
- El contraejemplo tiene fuerzas E6 y SO(10), no las del Modelo Estándar. Basta para romper el enunciado.
- La tabla de cuerdas cuenta las que tienen al menos una lectura con ese número. No es una probabilidad.
- En las medias vueltas doy ejemplos de colocación, no una lista completa.
- Ejecutado: `core_number.py` con `hand`, `break`, `halves` y `stored`, y `ruff` sobre él. Ni pytest ni Lean.

## 11. Registro propuesto

| ID | Título | Estado |
|---|---|---|
| R12300 | With one third of a turn in three planes on the right only and right lattice E6, every charged massless type has 3 x (planes) + 3 x (points) copies, so its net number is a multiple of three and three is the least that is not zero; this allows three and does not predict it | symbolic; sharpens R9084 and R11203; copies known, arXiv:1311.4687 |
| R12301 | Written as the shift (1,0,0) on A2 + A2 + A2 inside E6, the points have three right momenta of norm 2/3 in each of three classes; on A2 + A2 + A2 one in each of 27 | symbolic, exact fractions |
| R12302 | Any further operation that acts only on the left keeps the right lattice E6, because E6 has no larger even lattice of rank six; the multiple of three survives | symbolic |
| R12303 | A line that respects the turn and moves the right side has nine right shifts, one equal to a left one; the other eight take E6 to A2 + A2 + A2 and replace 3 n by n0 + n1 + n2 | symbolic, checked on the 72 roots |
| R12304 | COUNTEREXAMPLE: with one such line over E8 x E8 x E6 there are strings with net number 1, 2 and 4 of E6 multiplets and 1 of SO(10) | numerical, integer charges, anomalies cancel in 400 strings |
| R12305 | The number of copies depends on the point of the moduli space and the net number does not: 27 = 9 x 3 at the E6 point and 27 x 1 at the A2 + A2 + A2 point of the same string; it is enough that some point has right lattice E6 | symbolic |
| R12306 | In the 14 stored order-3 strings the anomaly of every SU(N) factor, with three copies of the planes, gives exactly three copies of the points | numerical, six decimals |
| R12307 | In the 631 order-3 strings with SU(3) and SU(2) of the four complete lists the net quark doublets of the readings are 0, 3, 6, 9, 12, 15 and 18; the least non-zero is 3 in 362, 6 in 140, 9 or more in 25 | numerical, from stored lists; three families of the 14 are an input |
| R12308 | Two half turns on D6 have (2,2,2), (1,2,1) or (1,1,1) copies according to how they are placed | symbolic, determinants by code; corrects R12183 |
| R12309 | With copies (2,2,2) every net number of two half turns is even, so three is impossible; with a class of one copy the least non-zero number is one | symbolic |
| R12310 | None of six conditions (one heavy up, closed list of charges, no neutral size, number of forces, three families, brevity) selects E6 against A2 + A2 + A2 | verdict |
| R12311 | Every string of the third with right lattice A2 + A2 + A2 is one with E6 plus one line | symbolic |
| R12312 | A sign that acts only on fermions and on the left adds one fermion per charge without plane, always in opposite pairs: the multiple of three survives without supersymmetry on E6 | symbolic, by hand, not checked in a string |
| R12313 | The least-number argument favours M60 (third alone) over M56, where N = 2a + b + T protects no number; in M60 the vacuum, not the turn, chooses the heavy family | heuristic, uses R12100, R12101 and R12121 |

R12314 a R12319 quedan libres.

## 12. Para el mapa y siguiente paso

- **M60:** abierta, sin cambio de estado. Gana una razón: tres es su menor número de familias.
- **M56:** candidata, sin cambio.
- **Vía «el número tres sale de la ley»:** en reserva. Da «múltiplo de tres», con la red E6 puesta a mano.

**Siguiente paso exacto.** Una pregunta corta sobre el vacío de M60: los tres Q son uno por plano. ¿Hay una solución de D = 0 y F = 0 con seis campos en la que H y φ estén en una sola copia *sin haberlo pedido*? Si las tres copias encendidas por igual tienen siempre más energía o no son solución, la familia pesada también saldría sin elegirla.
