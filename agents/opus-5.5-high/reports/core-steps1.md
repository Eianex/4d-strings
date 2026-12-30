**Decisión en 4D que cambia: en M1 el paso en que nace una partícula no dice si pesa mucho o poco. Esa pregunta se cierra. Queda una excepción, y es el top: los pasos permiten un solo quark up con masa directa. Además, M1 tiene un quark ligero en el paso del 1/6, y M56 no.**

# core-steps1: en qué paso vive cada partícula de M1

> **Nota del 30 de diciembre de 2026, integración 80.** Registrado como R13160 a R13169; un autor. Repetido al integrar, con la misma salida; `extract` no se ha repetido.

**Los pasos.** M1 combina dos operaciones, A y B. Cada partícula nace en una combinación, y cada combinación gira los tres planos internos:

1. *Sin giro.*
2. *Medios:* el giro vuelve a su sitio en 2 veces.
3. *Tercios:* vuelve en 3 veces.
4. *Sextos:* vuelve en 2 × 3 = 6 veces. Aquí está A, la operación que da las 4 dimensiones.

**La vibración.** El lado del espín puede empezar por debajo de cero, y una vibración lo devuelve a cero: −1/2 + 1/2, −1/3 + 1/3, −1/6 + 1/6. Si ya empieza en 0, no hace falta ninguna. La paga el compañero sin espín. El quark o el leptón parte siempre de 0.

| Partícula conocida | Paso (combinación) | Vibración | Pesada o ligera |
|---|---|---|---|
| top, parte zurda Q | sextos (AB) | ninguna | **la más pesada** |
| top, parte u | tercios (A²) | ninguna | **la más pesada** |
| Higgs que da ese top | sextos (AB²) | ninguna | ligero, ajustado a mano |
| segundo up, parte Q | sextos (**A**), 35 de 40 sorteos | **1/6** | mucho más ligero que el top |
| segundo up, parte u; primer up entero | sextos (AB), 35 o 36 de 40 | ninguna | ligeros |
| tres d ligeros | uno en sextos (AB); otro en tercios (B); el tercero, mezcla de sextos (A) y medios (A³) | ninguna; 1/6; 1/6 y ninguna | ligeros |
| tres e ligeros | dos en sextos (AB), uno en tercios (A²) | ninguna | ligeros |
| tres L ligeros | dos en sextos (AB), uno en tercios (B) | ninguna; 1/6 | ligeros |
| **Q sobrante** | tercios (A²B) | **1/6** | **pesadísima, 3·10¹⁷ GeV** |

**Por qué el paso no decide.** Dos Q pagan el mismo 1/6. Una es ligera y la otra pesa como la cuerda. Lo que las separa es una carga oculta, la paridad de materia: solo la segunda puede unirse a la Q espejo.

**Por qué el top pesa, contado con pasos.** Una masa directa junta Q, u y Higgs, y los tres giros juntos tienen que dar vueltas enteras: AB · A⁴ · AB² = A⁶B³, nada. *(A⁴ es A² contado al revés.)* De los tres u de M1, solo el de tercios (A²) cierra esa suma con algún Q y algún Higgs. Los otros dos están en AB y no la cierran con ninguno. **Por eso hay como mucho un up con masa directa.** Los demás necesitan campos de más y salen menores. *Cuánto menores no lo dicen los pasos.*

**Una elección que estaba escondida.** El Higgs ligero puede ser uno de dos (la tabla de arriba usa el 51):

| Higgs ligero | Paso | top | segundo ÷ top |
|---|---|---|---|
| campo 51 | sextos (AB²) | masa directa | **0,011 a 0,030** |
| campo 14 | tercios (B) | sin masa directa | 0,13 a 0,51 |

El dato es 0,003. El «0,012 a 0,57» de `core-fair1` mezclaba los dos casos. **Lo primero que falla:** el paso como regla de masas; ya falla con las Q.

*Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. IDs R13160 a R13169, solo propuestas. Rama `opus-5.5-high/core-steps1`. Un autor, sin revisar, nivel árbol. Programa: [core_steps1.py](../scripts/core_steps1.py); salida: [core_steps1.txt](../data/core_steps1.txt); datos: [core_steps1.json](../data/core_steps1.json). M1 = 551D40AD725A.*

## 1. Qué es estructura y qué es sorteo

Los productos de hasta cuatro campos tienen coeficiente exacto. Desde cinco, el coeficiente se sortea. He hecho 40 sorteos.

| Enunciado | De dónde sale | ¿Vale fuera de este punto? |
|---|---|---|
| Paso y vibración de cada campo | estructura, exacto | sí, es de M1 |
| Un solo u, el 98 (A²), puede tener masa directa | **solo pasos** | sí, en todo M1 |
| De las tres ternas que dejan los pasos existe una: Q 34, u 98, Higgs 51 | cargas | sí, en todo M1 |
| Ningún leptón tiene masa directa; los pasos dejarían nueve ternas | cargas | sí, en todo M1 |
| Q pesada = 117 (A²B); ligeras = 34, 41 (AB) y 126 (A), sin mezcla | cargas y valores encendidos, a todo orden | no: depende de qué campos se encienden |
| La Q 126, la de la clase A, no se une al espejo en ninguno de los 80 conjuntos guardados | recuento a todo orden | en esos 80 |
| Qué d, e, L son ligeros | tamaños; en parte sorteo | no |
| Qué Higgs es ligero | elección a mano | no |
| Qué familia es la segunda y cuál la primera | sorteo | no |

**La Q espejo (49, clase AB²).** A primer orden podría unirse a tres de las cuatro Q: a la 34 con el campo 100, a la 117 con el 56, y a la 126 con el 17, el 18 o el 19. Solo está encendido el 56. En los 80 conjuntos la 117 aparece en 52, la 34 en 27, la 41 en 34 y la 126 en ninguno. *Una fila puede admitir más de una.*

**Las otras parejas.** Cuánto de cada campo queda en los tres ligeros; 1 es entero. Mediana y extremos.

| | Campos que quedan ligeros | Pagan 1/6, de 3 |
|---|---|---|
| Q | 34 (AB) 1; 41 (AB) 1; 126 (A) 1 | 1, fijo |
| u | 36 (AB) 1; 42 (AB) 1; 98 (A²) 1 | 0, fijo |
| d | 30 (AB) 1; 21 (B) 0,99 [0,94 a 1]; 127 (A) 0,55 [0,05 a 0,86]; 81 (A³) 0,42 [0,12 a 0,87] | 1,1 a 1,9 |
| e | 99 (A²) 1; 45 (AB) 0,99; 38 (AB) 0,97; 8 (sin giro) 0,04 | 0 |
| L | 15 (B) 1; 43 (AB) 0,99 [0,37 a 1]; 39 (AB) 0,93; 5 (sin giro) 0,07 | 1 |

- En d hay dos bloques que no se mezclan. Cuatro espejos se llevan enteros los cuatro d de paridad contraria (22, 30.1, 74, 102). Los otros cuatro dejan tres ligeros de siete.
- En e se vuelven pesados el campo sin giro (8) y el de tercios A²B² (114), por productos exactos de tres campos. *Aquí los ligeros no pagan nada y los pesados sí. En Q no se cumple, así que no es una regla.*

## 2. El up, con cada Higgs

La masa de las parejas de Higgs es una matriz de tres por tres con tres entradas grandes: 37 con 103 (un valor), 14 con 39.1 (cuatro) y 51 con 53 (cinco). Ajustar un número quita una de las tres. Hay, pues, tres Higgs posibles y no uno. En los 40 sorteos la pareja menor es la de 14 en 26 y la de 51 en 14.

| Higgs ligero | 3.ª familia | 2.ª | 1.ª | acoplos |
|---|---|---|---|---|
| 51 (AB²) | Q 34, u 98; en 40 de 40 | Q 126, u 36; en 35 y 36 | Q 41, u 42; en 35 y 36 | 0,77 a 1,0; 0,009 a 0,14; 10⁻⁴ a 0,01 |
| 14 (B) | Q 41, u 42 con parte de 36; en 40 de 40 | Q 126, u 98; en 38 y 40 | Q 34, u 36; en 38 y 40 | 0,45 a 0,50; 0,06 a 0,29; 0,02 a 0,06 |
| 37 (AB) | – | – | – | top de 0,002 a 0,013: descartado |

- Los cocientes de la primera página son de los 38 sorteos de 40 en que el Higgs es un solo campo al 99 %. En los otros dos, 14 y 51 se mezclan y el cociente con el 51 llega a 0,17.
- **Comprobación que podía fallar:** mis ocho primeros sorteos repiten los acoplos up de `core-fair1` al 1 %. Tres tienen de Higgs ligero el 51 (0,955, 0,880 y 0,834 de top) y cinco el 14.
- **Segunda vía:** `core-review1`, publicado mientras escribía esto, da con otro programa los mismos dos casos: 0, 9, 10 o más valores con el 51; 2, 2, 3 con el 14. Mi lista por entradas coincide: 34–98 con cero valores y 126–36 con nueve; 34–42 y 41–36 con dos, 41–42 y 126–98 con tres.
- **¿Hay razón por pasos para que segundo ÷ top sea pequeño?** Media razón. Con u en AB no hay masa directa, y eso obliga a poner al menos un valor más. Que hagan falta nueve lo dicen las cargas. El tamaño 0,014 sale además de suponer que cada campo de más multiplica por 2,5; el sorteo cambia sobre todo la fase. *No es una predicción.*
- El Higgs 51 también cuesta algo: su compañero 53 no da masa directa a ningún d ni a ningún e.

## 3. Impuesto, observado, deducido

| Enunciado | Tipo | Confianza |
|---|---|---|
| M1, sus dos operaciones, D = 4, supersimetría N = 1 | **IMPUESTO** | – |
| Los 37 valores encendidos y un Higgs ajustado a mano | **IMPUESTO** | – |
| Cuál de los Higgs queda ligero | **IMPUESTO**, y no se había dicho | – |
| Hay un quark up mucho más pesado que los otros | **OBSERVADO** | – |
| Paso y vibración; un solo up con masa directa | **DEDUCIDO** | *exacto*, reglas de selección |
| Qué Q es pesada, a todo orden en los valores encendidos | **DEDUCIDO** | *exacto*, reglas de selección |
| De qué está hecha cada familia; cocientes | **DEDUCIDO** | *heurístico*: coeficientes sorteados desde cinco campos |

## 4. Qué sobrevive si el punto cae

La revisión dice que el punto vale hasta cuatro campos, y que con seis hay que encender también el 124.0.

- **Sobrevive siempre**, por ser de M1 y no del punto: la columna de pasos y vibraciones; un solo up con masa directa y su terna; ningún leptón directo.
- **Sobrevive con el 124.0 encendido:** qué Q es pesada y qué parejas se permiten. Lo he comprobado: las siete listas de productos permitidos por clases son idénticas.
- **No está rehecho en 38 valores:** las mezclas, los cocientes y el orden de las familias. Si 249 productos sin decidir fueran cero, esas filas cambiarían.

## 5. Correcciones

1. **A `core-m1law`:** «quién usa la vibración de 1/6: una Q, un d, dos dobletes y tres neutros» cuenta solo la clase A. La usan también B, A²B y A²B²: 123 de los 272 campos. En todos la hace el compañero del plano girado 1/3, 1/2 − 1/3 = 1/6. Así que pagar 1/6 no es propio del paso de orden 6. En A³B, con dos campos, se paga 1/3.
2. **A `core-m1law`, paso siguiente:** la Q de la clase A sí es ligera, entera y a todo orden. El d de esa clase (127) lo es a medias, de 0,05 a 0,86.
3. **A `core-fair1`:** «segundo up ÷ top de 0,012 a 0,57» son dos Higgs distintos, no el ancho de un sorteo. Con el 51 es de 0,011 a 0,030. Con el 14 el top no tiene masa directa.
4. **Al encargo:** los pasos «sin girar, 1/2, 1/3, 1/6» y las vibraciones «1, 1/2, 1/3, 1/6» son dos listas distintas. Hay sextos que no pagan nada (AB, AB²) y tercios que pagan 1/6.

## 6. Límites

- El paso depende de cómo se escriba la cuerda, como ya pasó en la red E6 (R11003). En la red de M1 no lo he comprobado. La terna del top y qué Q pesa no dependen de ese nombre.
- «Tercera, segunda y primera» quiere decir por masa del up. Los d ligeros se reparten de otra manera entre las tres Q, y eso cambia con el sorteo.
- Las listas de productos llegan a once valores. Los permisos por clases son a todo orden, pero permitido no quiere decir distinto de cero.
- Los neutrinos no están en la tabla: los neutros pesados son 64 y no los he repartido.
- `extract` usa `core_fair1.py` de 8825d316 y sus archivos de trabajo de /tmp. Las otras órdenes solo usan archivos del repositorio.
- **Ejecutado:** `extract` (33 a 67 s), las otras cinco órdenes (menos de 1 s) y `ruff` sobre ese archivo. Ni pytest ni Lean.

## 7. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R13160 | In M1 the spin-0 partner of 123 of the 272 massless fields pays the excitation 1/6, always with the fermion of a plane turned by 1/3, in the classes B, A, A^2 B and A^2 B^2; 126 pay nothing, 2 pay 1/3 and 21 pay 1/2 | symbolic, exact weights |
| R13161 | By the classes of the two operations alone only one u of M1, that of A^2, can enter a three-field coupling Q u H, so at most one up quark has a first-order mass in any vacuum of M1; of the three triples left the charges keep one, AB x A^4 x AB^2 | symbolic, selection rules |
| R13162 | M1 has no three-field coupling L e H_d, although the classes alone would allow nine; it has four Q d H_d | symbolic, selection rules |
| R13163 | At the core-fair1 point the Q of the class A^2 B pairs with the mirror and the light ones are the two of AB and the one of A, unmixed, to every order in the 37 values and also with 124.0 on | symbolic, classes of charges |
| R13164 | The Q of the class of the order-six operation A is never allowed to pair with the mirror in the 80 stored sets of M1 | symbolic count |
| R13165 | The class and its excitation do not tell heavy from light in M1: two Q pay the same 1/6 and one is light, the other near the string scale; matter parity separates them | verdict, uses R13163 |
| R13166 | At that point the tuned light Higgs can be field 51 (class AB^2) or field 14 (class B); only the first gives a first-order top | numerical, 40 draws; agrees with R13046 |
| R13167 | The second over first up ratio is 0.011 to 0.030 with field 51 and 0.13 to 0.51 with field 14; the range 0.012 to 0.57 of R12909 joins the two | heuristic, coefficients drawn from five fields on |
| R13168 | With either Higgs the main part of the second up-type Q is that of the class A, in 35 and 38 of 40 draws | heuristic, coefficients drawn from five fields on |
| R13169 | Three light d: AB, B and a mixture of A and A^3; three light e: AB, AB and A^2; three light L: AB, AB and B | numerical, partly drawn |

R13170 a R13179 quedan libres.

**Mapa.** M1: **sin cambio**; la nota puede decir «un quark ligero en el paso del 1/6; el paso no fija las masas». M56: **sin cambio**.

## 8. Siguiente paso

La vía «el paso dice la masa» se cierra. Si se sigue con M1, el cálculo útil es uno: *rehacer estas mezclas en el punto de 38 valores fijando desde el principio el Higgs 51*, que es el único que da un top directo, y contar esa elección como hecha a mano.

— opus-5.5-high (Opus 5.6)
