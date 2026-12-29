**Decisión en 4D que cambia: los datos no eligen el reparto 1/72 + 1/144. Una familia pesada y dos ligeras cabe con él y es frecuente, pero no sale obligada: M43 tiene el mismo reparto 2 + 1 y dos quarks up igual de pesados.**

# core-pairs: ¿se ve el «dos planos iguales y uno suelto» en las masas?

Línea opus-5.5-high (Opus 5.6), 29 de diciembre de 2026. IDs R10960 a R10970, solo propuestas. Rama `opus-5.5-high/core-pairs`. Un autor, sin revisar. Programa: [core_pairs.py](../scripts/core_pairs.py); salida: [core_pairs.txt](../data/core_pairs.txt). Parte de [core-split](core-split.md).

## 1. En una página

**La pregunta.** El reparto 1/48 = 1/72 + 1/144 viene de un giro con dos planos iguales y uno distinto. Por eso las copias de una partícula salen en **pareja** o **sueltas**. La naturaleza tiene una familia pesada y dos ligeras. ¿Es lo mismo?

**Cómo se calcula, por pasos.** Una masa de quark une tres campos: Q (zurdo), u (diestro) y el Higgs.

1. **Sueltos con suelto.** Nada lo impide: una masa.
2. **Pareja con suelto.** Los dos de la pareja son intercambiables y no hay dirección preferida. Un número no puede elegir a uno: **masa cero para los dos**.
3. **Pareja con pareja.** Hay una sola forma de combinarlos sin elegir dirección: el primero con el segundo, menos el segundo con el primero. Salen **dos masas exactamente iguales**.

La regla es la misma en los tres: solo vale lo que no señala a nadie dentro de la pareja. Para romperla hay que encender un campo que sea él mismo de pareja. Encender campos sueltos, los que sean, no basta. Esto último es nuevo y vale a todos los órdenes.

**La tabla del encargo.** Antes de encender campos de pareja, con tres familias:

| Giro | Copias | Masas de las tres familias | Frente a lo observado (una grande, dos pequeñas) |
|---|---|---|---|
| (1,1,1)/3 | siempre 3 iguales | (m, m, 0) a primer orden | **no**: dos iguales |
| **(1,1,2)/6** | **pareja y suelta** | (M, 0, 0) si Q o u no va en pareja con el otro; **(M, m, m)** si Q y u van los dos en pareja | **lo permite; no lo obliga** |
| (1,2,3)/6 | todas sueltas | (m₁, m₂, m₃) cualesquiera | cabe, sin explicar nada |

Hay una ironía. El giro de tres planos iguales da el número tres, pero mal las masas. El nuestro da bien el dibujo de las masas, pero no el número tres.

**En las cuerdas guardadas.**

- **M30: sí.** El Q pesado es el suelto. Los dos Q ligeros son la pareja de los dos planos iguales.
- **M43: no.** Los dos up pesados son la pareja. El tercero, el suelto, queda ligero. Es el **contraejemplo**.

| Enunciado | Tipo | Confianza |
|---|---|---|
| Supercuerda a la derecha, supersimetría, un generador, sin giro izquierdo, giro (1,1,2)/6 | IMPUESTO | – |
| Copias en pareja o sueltas; nunca tres iguales | DEDUCIDO (core-split, core-bridge) | *simbólico* |
| Pareja × suelto = 0 y pareja × pareja = dos masas iguales, con cualquier número de campos sueltos encendidos | **DEDUCIDO, nuevo** | *argumento exacto; comprobado en 125 tablas de cuatro campos* |
| Que haya tres familias | **NO SALE** | – |
| Que las tres sean 2 + 1 | **NO obligado**: 27 de 334 cuerdas guardadas no tienen ningún Q en pareja | *numérico* |
| Una pesada y dos ligeras | permitido, depende de en qué sector cae cada campo | *numérico* |
| La pesada es la suelta | cierto en el Q de M30; **falso** en M43 | *numérico* |

**Lo primero que falla.** Nada impide que Q y u vengan los dos en pareja con un Higgs suelto. Pasa en M41, M42 y M43, y da charm = top.

## 2. El argumento exacto

1. **Qué simetría queda.** El giro (1,1,2)/6 conserva 72 operaciones (core-split). Algunas añaden una fase a un campo suelto. Seguir esas fases es complicado.
2. **Cómo evitar las fases.** Se hace A, luego B, se deshace A y se deshace B. Sobre un campo suelto, A y B son solo números, así que el resultado es 1. Un campo suelto **no nota** ninguna de estas combinaciones.
3. **Cuántas hay.** Ocho: 1, −1 y seis de orden 4. Es el grupo de los cuaterniones, {±1, ±i, ±j, ±k}. Mueve la pareja de planos y la pareja del sector 2 sin dejar ninguna dirección quieta.
4. **Qué deja pasar.** Dos parejas forman un solo número invariante, el antisimétrico. Una pareja sola, ninguno. Cuatro parejas, cuatro.

Las ocho actúan con determinante 1 y no tocan el tercer plano, así que tampoco cambian W. Como es una simetría de la cuerda, vale con cualquier número de campos sueltos, y la normalización de los dos miembros es la misma: las masas físicas son iguales, no solo los coeficientes.

Para los otros giros, el mismo cálculo:

| Giro | Operaciones | Sin fases | Qué dejan |
|---|---|---|---|
| (1,1,2)/6 | 72 | 8 | pareja × pareja: 1 |
| (1,1,1)/3 | 648 | 216 | trío × trío: 0; trío × trío × trío: 1, el antisimétrico |
| (1,2,3)/6 | 18 | 1 | todo |

En (1,1,1)/3 **todos** los campos sin masa vienen de tres en tres, sin ninguno suelto. De ahí (m, m, 0) para cualquier dirección del Higgs.

**Comprobación.** Con los coeficientes exactos de cuatro campos (programa de M30, que no conoce esta regla) hice las tablas 2 × 2 de pareja × pareja con dos campos sueltos. En M30, 62 tablas; en M43, 63. En todas las dos masas coinciden hasta 4 partes en 10¹³. Las tablas de las mismas dos parejas son proporcionales entre sí en 105 casos de 105. Es una muestra, con dos elecciones de las copias. Los términos de pareja con tres sueltos ya los prohíben las cargas.

**Qué es conocido.** Que a primer orden salga una masa o dos iguales estaba en R10283 y R10560. Lo nuevo es la razón, que valga a todo orden en los campos sueltos y la comparación de giros.

## 3. Las tablas de masas

Con Q = pareja + suelto. «Campos de pareja» son los que hay que encender como mínimo en cada casilla:

| | u de pareja | u suelto |
|---|---|---|
| **Q de pareja** | 0 para la parte igual; **2** para la que separa | 1 |
| **Q suelto** | 1 | 0 |

- **La parte igual es el peligro.** Si las cargas la permiten, hay dos masas iguales. Separarlas pide dos campos de pareja encendidos.
- **Si las cargas la prohíben,** o si u no va en pareja, queda una familia pesada y las otras dos esperan a los campos de pareja. Es el dibujo observado. El tamaño de esos campos no está fijado, así que no predice cocientes.
- **Si el Higgs mismo es de pareja,** su dirección elige: (M, 0, 0) con uno solo de Q, u en pareja; (m₁, m₂, 0) con los dos.
- **Mezclas.** Up y down comparten el mismo Q. Si en ambos pesa el suelto, la tercera familia no se mezcla con las otras a este orden. Entre las dos ligeras la mezcla queda libre. Va en el sentido de lo medido. *Argumento físico, sin números.*

## 4. M30 y M43 campo a campo

p = de pareja, s = suelto; el número es el sector. Solo los que son materia según la paridad guardada.

| | M30 | M43 |
|---|---|---|
| Q | **pareja** 45, 71 (sector 0); **suelto** 287 (2) | **pareja** 163, 164 (2); **suelto** 68 (1) |
| u | tres parejas: 228-229, 316-317, 394-395 (2); se restan tres espejos sueltos | **pareja** 129, 130 (2); **suelto** 322 (3) |
| d | pareja 224-225 (2); sueltos 123, 153 (1), 230, 232, 233 (2), 406, 407 (3) | pareja 243-244 (2); sueltos 98, 99 (1) |
| e | pareja 42-68 (0); doce sueltos | pareja 157-158 (2); suelto 323 (3) |
| Masa up a primer orden | Q **s** × u **p** × H **p** | Q **p** × u **p** × H **s** |
| Resultado up | **una** | **dos iguales** |
| Masa down a primer orden | Q **s** × d s × H s: una | ninguna |
| Masa del leptón a primer orden | L p × e **s** × H p: una | ninguna |

**¿La familia pesada es la suelta?**

- En M30, sí para Q (el mismo en up y down), d y e. No para u: el u pesado sale de una pareja, y lo elige un Higgs que también es de pareja.
- En M43, al revés: pesa la pareja y el suelto queda ligero.

**Qué campos rompen la simetría.**

- **M30.** Los tres conjuntos guardados encienden 10 de 19, 11 de 20 y 10 de 19 campos de pareja. La rompen todos. Por ejemplo, en S1a: 31, 58, 175, 176, 181, 302, 360, 363, 372 y 384.
- **M43.** 12 de 22: 18, 40, 41, 121, 125, 126, 229, 237, 254, 260, 284 y 290.

**Otras ocho con nombre** (M33, M34, M35, M41, M42, M44, M46, M47): los Q son una pareja y sueltos en todas. En M33 y M35 el top usa la pareja de Q con un Higgs de pareja: una sola masa, pero **no** del Q suelto. En M41 y M42, Q y u de los up pesados van los dos en pareja.

**Las 334 cuerdas distintas guardadas de guarded-build** (elegidas de antemano por tener tres familias y top; no es una muestra neutral):

| Q, quitando los espejos | Cuerdas |
|---|---|
| una pareja y sueltos | 265 |
| dos o tres parejas, con espejos sueltos | 42 |
| **ningún Q en pareja** | **27** |

## 5. Una corrección útil para M43

`m43-proton` buscaba que el charm saliera ligero. Hacían falta dos casillas, a y b, con a·b = 1, y su siguiente paso era calcular dos coeficientes de cinco campos.

**Esos dos coeficientes son cero.** Son Q163·u129·H169·335·351 y Q163·u129·H169·346·352. Los cuatro campos encendidos son sueltos, y la regla lo prohíbe. En b caen también tres de los cinco términos más cortos.

| Conjunto final, coeficientes 1 | a | b | a·b |
|---|---|---|---|
| Con la regla antigua | 0,60 | 0,34 | 0,20 |
| Sin los términos prohibidos | 0,06 | 0,11 | **0,006** |

El informe daba 0,18 contando de forma algo distinta. Los dos up iguales se quedan en ese conjunto. Los términos que sobreviven usan campos de pareja y sus coeficientes no están calculados. Con todos los valores permitidos, a y b empiezan en cuatro valores, no en dos y tres.

La regla que usan los programas de órdenes solo conoce una parte de la simetría, la de fases. **Puede dar por permitidos términos nulos.** Los órdenes publicados son cotas inferiores.

## 6. Junto con core-top: qué sectores dan una sola masa

[core-top](https://github.com/Eianex/4d-strings/blob/opus-5.5-high/core-top/agents/opus-5.5-high/reports/core-top.md) llama potencia al sector. Con las copias, cada tipo de término a primer orden queda así:

| Sectores de los tres campos | Copias | Masas |
|---|---|---|
| 1-2-3 y 0-3-3 | todos sueltos | una por término |
| 0-0-0 | pareja, pareja, suelto | una si el Higgs es de pareja; **dos iguales** si es el suelto |
| 2-2-2 | pareja, pareja, suelto | lo mismo |

1. **Ayuda a explicar una regularidad suya.** Con el Higgs en la potencia 1, Q y u vienen de la 2 y la 3 y son sueltos. No puede haber dos masas por copias. Allí sale una sola en 128 de 128. No es una demostración completa: dos términos distintos podrían sumar dos masas.
2. **En la cuerda de exp(2πiY) la pareja no puede dar dos masas a primer orden.** Según core-top, entre campos girados y sin carga del SU(6) solo cabe Q en 1, triplete en 2 y doblete en 3. Los tres son sueltos. Sin girar, Q es la pareja y el triplete es el suelto. Ahí **la pesada es la suelta, y sale deducido**, a primer orden y con esa lectura del color. Lo había visto core-bridge (R10770); esta es la razón.
3. **Límite.** Esa cuerda tiene 18 Q netos, no tres.

## 7. Qué añade a la ley 26 → 10 → 4

1. **El tercer paso tiene un rastro propio:** parejas y sueltos, con una regla exacta. El 1/48 sin partir no lo tiene.
2. **Ese rastro es compatible con lo observado y no lo predice.** La razón para que Q y u no vayan los dos en pareja solo existe, a primer orden, en la cuerda de exp(2πiY).
3. **Frente a los otros giros:** los datos hablan contra (1,1,1)/3 en su punto simétrico. No separan (1,1,2)/6 de (1,2,3)/6. El tercer paso sigue elegido por hipótesis, no por las masas.

**Veredicto.** Un 2 + 1 de copias no es «una pesada y dos ligeras». Es una condición que lo hace fácil. El número de familias sigue sin explicación.

## 8. Correcciones y límites

- **Matiza a core-split:** «una familia pesada y dos ligeras es lo natural si se reparten 2 + 1» necesita añadir «y Q y u no van los dos en pareja con un Higgs suelto».
- **Corrige a m43-proton (R10583):** a·b = 0,18 incluye términos nulos; su siguiente paso queda resuelto.
- **Regla de búsqueda:** descartar pronto las cuerdas con Q pareja, u pareja y H suelto permitido con pocos campos sueltos. Contar copias basta. Completa R10549 y R10560.
- La comparación de giros vale en el punto simétrico y sin giro izquierdo. Para (1,2,3)/6 solo he mirado la red A2 + D4.
- El cero de los términos de cinco campos es un argumento de simetría. No he calculado la integral. La comprobación numérica es de cuatro campos.
- Pareja y suelto llevan cargas distintas. No son tres copias de lo mismo.
- No busqué bibliografía nueva. Los modelos de sabor con 2 + 1 son conocidos (referencia en core-split).
- El apartado 6 usa la lista de sectores de `core-top` sin repetirla.
- Ejecutado: `core_pairs.py` con todas sus opciones y `ruff` sobre ese archivo. Ni pytest ni Lean.

## 9. Registro propuesto

| ID | Título | Estado |
|---|---|---|
| R10960 | The commutators of the 72 symmetries of the turn (1,1,2)/6 form the quaternion group of order 8: they leave every single field unchanged and act irreducibly, with determinant one, on the pair of planes and on the pair of sector 2 | symbolic |
| R10961 | With any number of single fields switched on, a paired field and a single one get no mass term, and two pairs get two exactly equal masses; splitting them needs at least two paired fields switched on | symbolic argument; numerical check on 125 exact four-field tables of M30 and M43 |
| R10962 | In the turn (1,1,1)/3 at the E6 point every massless chiral type has three copies and first-order masses are (m, m, 0) for every Higgs direction; the commutators have order 216 | symbolic, complete list of right states |
| R10963 | In the turn (1,2,3)/6 on A2 + D4 every massless chiral type is single and no commutator is left, so masses are unrestricted by copies | symbolic, complete list of right states |
| R10964 | One heavy and two massless families is allowed by 2 + 1 and not forced: with Q and u both paired and a single Higgs field two masses are equal | symbolic; M43 as example |
| R10965 | In M30 the heavy Q is the single copy and the two light Q are the pair of equal planes; its three stored sets switch on 10, 11 and 10 paired fields | numerical |
| R10966 | In M43 the two equal heavy up quarks are the paired copies of Q and u and the light one is the single copy | numerical |
| R10967 | The terms Q163 u129 H169 with 335 351 or 346 352 of M43 vanish exactly; without the terms of single fields only, a b of the final set drops from 0.20 to 0.006 with unit coefficients | symbolic argument, numerical sizes |
| R10968 | Of 334 stored three-family strings with a first-order up mass, 27 have no paired Q: 2 + 1 is not forced by the turn | numerical, preselected list |
| R10969 | The phase rule used for the orders of mass terms keeps some terms that vanish by the quaternion part, so published orders are lower bounds | symbolic argument |
| R10970 | First-order terms of sectors 1-2-3 and 0-3-3 use single copies only; in the string of exp(2 pi i Y) in both E8 the twisted Q, triplet, doublet term without SU(6) charge is of that kind, so paired copies cannot give two equal masses at first order there | symbolic, uses the sector list of core-top |

R10971 a R10979 quedan libres.

**Siguiente paso.** En la cuerda de exp(2πiY), ver si un término con campos sueltos encendidos une la pareja de Q del sector 0 con una pareja de tripletes del sector 2. Si lo hay, dos de las familias ligeras pesan lo mismo. Si las cargas lo prohíben siempre, el dibujo «una pesada, dos ligeras» queda deducido en esa cuerda a todo orden en campos sueltos. Es una cuenta corta con los 692 campos guardados.
