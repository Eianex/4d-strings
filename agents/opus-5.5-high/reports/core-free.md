**Decisión en 4D que cambia: «campos internos libres» sale del tronco de la ley. D = 4 no lo necesita. Se queda solo en la rama que cuenta tamaños.**

**Y ya estaba demostrado.** R8300 y R8340, del 27 de diciembre, no suponen un interior libre. La frase entró después, con R11820, que es otra afirmación, y `core-statement` la puso por error en el eslabón del 4. Aquí lo separo, lo compruebo y digo qué la sustituye. No hay física nueva.

# core-free: ¿necesita el 4 que el interior sea libre?

> **Nota del 31 de diciembre de 2026, integración 95.** En R12522, k₂ es el nivel izquierdo menos el derecho (R15380).

> **Nota del 31 de diciembre de 2026, integración 94.** La fuente de R12521 es la sección 2.4 de SLAC-PUB-4282, ecuaciones 2.15 y 2.16, y la 2.2 para portadores a medias entre los dos lados. Prueba en toda dimensión: R15260.

> **Nota del 30 de diciembre de 2026, integración 77.** **CORRECCIÓN a R12522** (R12781, `core-d8check`): los tripletes netos por doblete son 12 ÷ k₂, sin k₃; «12 k₃ ÷ k₂» es el índice de quinto orden. La conclusión no cambia. La frase del paso 3 necesita además «cuerda cerrada», color sin mano neta y nada más con mano que lleve color y débil (R12784, R12785).

> **Nota del 30 de diciembre de 2026, integración 76.** **CORRECCIÓN al §2** (R12680, `core-trunk`): «dos direcciones grandes, las demás no» deja la lista de lo impuesto. Con «grande» dentro de la definición de D la frase era en parte circular; la forma sin esa palabra es R12681. «Un solo lado con compañeros» pasa a «como mucho un juego por lado» (R12686).

> **Nota del 30 de diciembre de 2026, integración 75.** Registrado como R12520 a R12525. Repetido al integrar, con la misma salida. El DOI de la fuente de R12521 se ha comprobado aparte.

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. IDs R12520 a R12525, solo propuestas. Rama `opus-5.5-high/core-free`. Un autor, sin revisar, a acoplo débil. Programa: [core_free.py](../scripts/core_free.py), menos de un segundo, fracciones exactas; salida en [core_free.txt](../data/core_free.txt).

## 1. Una página para el propietario

**La pregunta.** «Interior» es todo lo que la cuerda lleva además de nuestro espacio. Hasta ahora decíamos: son seis direcciones planas, y las seis giran. ¿Y si el interior es otra cosa, curvada o sin forma de espacio? ¿Sigue saliendo 4?

**Sí.** La cuenta solo mira nuestro lado: las direcciones que vemos y las cargas del quark.

**Paso a paso, bajando desde 10.** En cada fila:

1. Resto 2 a D: el tiempo y la dirección en que avanza la partícula.
2. Divido entre 2: cada pareja de direcciones da un signo de espín, + o −.
3. La antipartícula cambia todos los signos. Si el número de signos es impar, cambia de mano. Si es par, conserva la mano.

| D | D − 2 | Signos | Mano de la antipartícula | ¿Cabe nuestro quark? |
|---:|---:|---:|---|---|
| 10 | 8 | 4 | la misma | no |
| 9 | 7 | – | no hay mano | no |
| 8 | 6 | 3 | la contraria | no, por las sumas cuánticas |
| 7 | 5 | – | no hay mano | no |
| 6 | 4 | 2 | la misma | no |
| 5 | 3 | – | no hay mano | no |
| **4** | **2** | **1** | **la contraria** | **sí** |
| 3 | 1 | – | no hay mano | no |

**Qué quark.** El que vemos: el quark zurdo siente la fuerza débil y el antiquark zurdo no. Si los dos tuvieran siempre la misma mano, irían juntos y sentirían lo mismo. Eso quita 10 y 6. Sin mano no se puede ni decir, y eso quita los impares.

**Por qué cae el 8.** Ahí la mano sí vale. Falla otra cosa: los quarks dejan una suma cuántica que no da cero, un producto de tres colores y dos débiles.

1. La cuerda tiene un solo campo que puede compensar.
2. Ese campo trata a todas las fuerzas a la vez. Si compensa «color³ × débil²», trae también «color² × color³».
3. Ese segundo término solo se anula si sobran 12 tripletes de color de una mano por cada doblete de quarks. *No los vemos: el color no tiene mano neta.*

En ningún paso hace falta saber cómo es el interior.

**Qué se pierde.** «Las seis direcciones internas giran» solo tiene sentido si hay seis direcciones planas. En su lugar queda una frase que vale siempre:

> **Si la materia tiene mano, todas las fuerzas salen del lado de las cargas. Ninguna sale del lado del espín.**

Una dirección plana y quieta daría justo una fuerza de ese segundo tipo, y cada partícula tendría una gemela de la otra mano. Por eso, *cuando el interior es plano*, la frase general dice que ninguna dirección queda quieta.

**El hueco honrado.** El dato del quark se midió en cuatro dimensiones. Un mundo de 6 u 8 con las sobrantes enrolladas, visto de lejos, es un mundo de 4 con interior. Así que la frase exacta es:

> **D es el número de direcciones grandes, vacías e iguales en todos sus puntos, en las que los quarks tienen su mano. Ese número es 4.**

No dice que las demás sean pequeñas ni por qué. Dice algo sobre ellas: si se enrollan sin más, como un tubo, cada quark sale con las dos manos. *La mano tiene que nacer de algo especial del interior: un punto fijo, una curvatura o un campo.*

**La ley queda así.**

1. Una cuerda: **26**.
2. Un lado con espín: **10**, como máximo.
3. El quark no es el espejo del antiquark: bajando desde 10, el primero que lo admite es **4**, y es el único.

Los pasos 1 y 2 dan el número exacto si no hay interior; con interior, son un techo.

## 2. Impuesto, observado, deducido

| Frase | Tipo |
|---|---|
| Cuerda cerrada a acoplo débil, un solo lado con compañeros de espín | IMPUESTO |
| Nuestro espacio es plano y vacío, con intensidad constante | IMPUESTO |
| El interior es una teoría normal: probabilidades positivas y energías separadas | IMPUESTO; sustituye a «campos libres» y pide mucho menos |
| Dos direcciones grandes, las demás no | IMPUESTO, sin cambio |
| El quark zurdo siente la débil, el antiquark zurdo no | OBSERVADO |
| El color no tiene mano neta, y nada más con color y débil la tiene | OBSERVADO |
| D ≤ 10 | **DEDUCIDO**: el interior no puede tener contenido negativo |
| D = 4 | **DEDUCIDO** de lo anterior; es un vínculo con un dato medido en 4D, no una explicación |
| Color, débil e hipercarga del quark salen del lado de las cargas | **DEDUCIDO**; ya no se impone |

**Contraejemplo que lo tumbaría:** un segundo campo compensador en D = 8. Existe fuera de aquí, en cuerdas con branas. En la débilmente acoplada, no.

## 3. ¿Usa un interior libre algún paso?

| Paso | Qué necesita del interior | ¿Libre? |
|---|---|---|
| D ≤ 10 | contenido derecho 15 − 3D/2, no negativo | no |
| Mano en 10, 9, 7, 6, 5, 3 | nada: partícula, antipartícula y giros del espacio | no |
| Quark sin masa: color y débil a la izquierda | la supersimetría *de la superficie* en ese lado | no |
| Un solo campo de dos índices | que el vacío interior sea único | no |
| Sumas cuánticas de D = 8 | recuento con signo: energías separadas y consistencia en el toro | no |

**El campo de dos índices.** Pide un índice de espacio de cada lado. Con eso el coste ya está gastado y al interior le toca coste cero: solo el vacío. Por eso hay exactamente uno. Uno de cuatro índices no cabe. *Simbólico, a mano.*

**D = 8 con niveles cualesquiera** (*simbólico, exacto*). C es el color, W la débil, k₃ y k₂ sus niveles, N el número neto de dobletes de quarks.

1. Las quintas potencias dan N × tr C³ × tr W² ÷ 12.
2. El campo aporta (k₃ tr C² + k₂ tr W² + …) × α tr C³. Hace falta α k₂ = N ÷ 12.
3. Queda α k₃ × tr C² × tr C³. Con color equilibrado no lo paga nadie, y k₃ > 0. Luego α = 0 y N = 0.
4. Si el color no está equilibrado, sobran 12 × (k₃ ÷ k₂) tripletes por doblete. A niveles iguales son 12, como ya decía R8300.

**Lo que se puede afinar.** A nivel 2 no hace falta prohibir *todo* resto con color. Basta lo que lleve a la vez color y fuerza débil. Un octete o un sextete sin débil no estorba si el color total está equilibrado. El contraejemplo conocido lo respeta: 4 (3,2) + (3̄,3) + 5 (3̄,1) lleva una pieza con las dos cosas, (3̄,3).

**Las fuerzas a la izquierda.** Si una fuerza no abeliana saliera del lado del espín, el fermión más ligero tendría energía (C + 1/4) ÷ k con SU(2) y (C + 1) ÷ k con SU(3), con C ≥ 0. Nunca cero: no habría *ningún* fermión sin masa, en ninguna D. Rehecho en el programa.

**Fuentes abiertas.**

- [Dixon, Kaplunovsky y Vafa, SLAC-PUB-4282](https://www.slac.stanford.edu/pubs/slacpubs/4250/slac-pub-4282.pdf), conclusiones: en la heterótica de D = 4, una fuerza abeliana del lado del espín destruye la mano, y una no abeliana elimina todo fermión sin masa. Todas las fuerzas salen del otro lado, con contenido 22 como mucho. No depende de cómo se enrolle. *La frase del recuadro es suya.*
- [Tachikawa, arXiv:2103.12211](https://arxiv.org/abs/2103.12211), introducción: la entrada es cualquier teoría interior de contenido (26 − D, 15 − 3D/2), venga o no de un espacio. Atribuye a Schellekens, Warner y colaboradores la ausencia de anomalías perturbativas en toda D. Esos originales no los he abierto.
- [Tachikawa y Yamashita, arXiv:2108.13542](https://arxiv.org/abs/2108.13542), introducción: el mismo planteamiento, con teoría interior unitaria.
- [Gato-Rivera y Schellekens, arXiv:1003.6075](https://arxiv.org/abs/1003.6075), solo el resumen: cuerdas con materia de una mano y tres familias cuyo interior se arma con modelos mínimos, no con seis campos planos. *Un interior así existe y da D = 4.*

## 4. Qué necesita campos libres y qué no

| Afirmación | ¿Libre? | Qué queda en general |
|---|---|---|
| D = 4 | no | igual |
| Gravitón, dilatón y axión, 2 × 2 = 4 | no | igual, siempre |
| 44 estados de fotón neutro | a medias | 44 = 22 × 2 es el máximo |
| Lista corta de cargas y familias enteras | no | igual: solo mira el coste de las cargas |
| «Las seis internas giran» (R11820, R8391 de Astra) | **sí** | ninguna fuerza sale del lado del espín |
| 192 = 48 + 144, y los 132 tamaños | **sí** | no hay nada que contar |
| «Ningún tamaño neutro» | **sí**, y además que los dos lados no compartan ángulo (R12389) | **no se sigue de la mano**: con giros iguales quedan 18 o 12 (R12200) |
| 1/24 + 1/48 por dirección, 1/72, 1/144 | **sí** | solo las direcciones de nuestro espacio |

El «8 − 6 = 2» del paso 3 es, por tanto, la lectura para interior plano. En general: el lado del espín tiene 15 unidades, cada dirección nuestra gasta 3/2, y 15 − 4 × 3/2 = 9 son del interior.

## 5. Lo primero que falla

**No explica el 4.** Al quitar esta frase la ley es más general y dice menos del interior. La única frase de peso que queda impuesta es «dos direcciones grandes, seis no», y nada de aquí la toca.

**«Enrollar sin más»** (*simbólico*). Una partícula de una mano en D = 6 da en cuatro dimensiones una zurda y una diestra con la misma carga. En D = 8, dos y dos. En D = 10, cuatro y cuatro. Vale también para D = 8, donde la mano sí podía existir.

## 6. Correcciones

- **A `core-statement`:** en el eslabón 3, «campos internos libres» no es condición de D = 4, solo de «ninguna dirección interna queda quieta». En su §4, la frase impuesta 1 pierde «con campos internos libres».
- **A R12282 y R11821:** quitar esa hipótesis para D = 4 y dejarla para «seis giran».
- **A la frase de «sin restos con mano»:** basta pedirlo a lo que lleva color y débil a la vez.
- **Al encargo:** D = 8 no usa un interior libre en ningún sitio. Con interior general, 26 y 10 son techos.

## 7. Límites

- La cancelación general de anomalías se apoya en la bibliografía citada y en R8340, de esta línea. No la he demostrado de nuevo.
- La forma floja del dato (el quark *derecho* no siente la débil) sigue sin bastar: R8382 y R8383.
- «Energías separadas» excluye interiores infinitos. Ahí habría más direcciones grandes, y la cuenta empezaría con otra D.
- Sin branas y a acoplo débil. No cubre intensidad que cambie de un punto a otro.
- **Ejecutado:** `core_free.py` y `ruff` sobre él. Ni pytest ni Lean.

## 8. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R12520 | 'Free inner right fields' is not a hypothesis of D = 4: with any unitary inner theory of discrete spectrum, one side with partners and the observed quark, D = 4 is the only value from 3 to 10; already contained in R8300 and R8340 | symbolic, uses R8300, R8340, R12283; verdict on R12282 and R11821 |
| R12521 | In any heterotic vacuum with handed matter every force comes from the charge side: an abelian force of the spin side pairs the two hands and a non-abelian one leaves no massless fermion; for free inner fields this contains 'no inner direction is still' | literature, SLAC-PUB-4282 (D = 4); the non-abelian energy redone for every D |
| R12522 | In D = 8 at any levels net triplets per quark doublet are 12 k_3 / k_2; with balanced colour only matter that carries both colour and weak force must be excluded | symbolic, exact; sharpens R8300 |
| R12523 | Only 'all six inner directions turn', 48 of 192, the 132 sizes and the energies per inner direction need free fields; the four universal states, at most 44 photon states, the list of light charges and whole families do not | verdict, uses R11820, R12284, R12389 |
| R12524 | D in the law counts the large, empty, uniform directions in which quarks have their hand; it does not say that the others are small nor why | verdict |
| R12525 | Plain curling from D = 10, 8 or 6 to four gives every charge both hands in equal number: the hand must come from fixed points, curvature or fields of the interior | symbolic |

R12526 a R12539 quedan libres.

**Mapa.** La ley: **abierta**, con una frase impuesta menos en el tronco. Ninguna cuerda cambia de estado.

## 9. Siguiente paso

Que `core-statement` y el texto de la ley recojan la corrección. No hace falta más cálculo aquí. Lo que queda por atacar es «dos grandes, seis no», y R12525 da una pista concreta: *¿puede crecer una dirección interna sin que el punto que da la mano al quark deje de ser especial?* La respuesta para M56 y M60 empieza en `core-close`: ver si la pareja que abre la dirección toca los puntos donde viven los quarks.
