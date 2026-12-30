**Decisión en 4D que cambia: Cero deja de ser una condición para nuestra cuerda. Con la versión B de la ley y un solo desplazamiento, Cero y nuestra hipercarga no se dan juntos. Basta con ceder un peldaño, y entonces aparece una cuerda con tres familias, k_Y = 5/3, un solo quark up pesado, una paridad que protege la materia y solo nuestras fuerzas sobre ella. Propongo abrirla como segunda candidata, detrás de M56.**

> **Nota del 30 de diciembre de 2026, integración 71.** **El protón no es el primer fallo de M58** (aquí M57). Con paridad leptónica está a salvo a todos los órdenes en W, si no hay un fermión neutro más ligero que él (R11907, `core-filter70`). Lo que dice este informe es cierto para la paridad de materia. Su primer fallo es que D = 0 deja 12 componentes de carga ±1/2 sin masa (R11909): M58 pasa a reserva. Las 70 cuerdas con un solo up pesado ya están pasadas por las pruebas de M56: M56 sigue delante y M59 queda detrás (R11911).

# core-direct: construir directamente las cuerdas de Cero, y qué hay un peldaño más abajo

> **Nota del 30 de diciembre de 2026, integración 69.** Tres correcciones. (1) «Un peldaño» no es siempre −1/6: de las 473 cuerdas con tres familias y k_Y = 5/3, 396 bajan a −1/6 en la clase de V y 77 solo a −1/3 en la clase de 2V (R11920); el peldaño de −1/6 no es el origen de k_Y = 5/3 (R11921). (2) «Con Cero, k_Y ≥ 7/3» es cierto en las listas, pero descansa en 9 cuerdas de tres familias: no ver ninguna con 5/3 pasaría por azar cerca de una de cada cuatro veces (R11929). (3) En §6, el n de M56 no es «no calculado»: M56 es una cuerda de un solo desplazamiento sobre N(A7² D5²) − A2, con h = 8 y n = 3 (R11882, R11930).

**Nota del 30 de diciembre de 2026, integración 68.** La cuerda que este informe llama **M57** es, para las personas, **M58**: M57 ya es la clase 2 de las hijas de M50 con una línea (`core-triple`, `core-m57`). Aquí no se cambia el nombre del texto. M58 queda abierta en el mapa, detrás de M56; `core-filter70` pasa las 70 cuerdas con un solo up pesado por las pruebas de M56.

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. CORE-49. IDs R11660 a R11676, solo propuestas. Rama `opus-5.5-high/core-direct`. Un autor, sin revisar, a nivel árbol. Programas: [core_direct.py](../scripts/core_direct.py) y [core_direct.cpp](../scripts/core_direct.cpp). Salidas: [core_direct.txt](../data/core_direct.txt) y [core_direct.json](../data/core_direct.json).

## 1. En una página

**De dónde venimos.** La ley tiene dos versiones del tercer paso, D = 2 + 24 ÷ 12 = 4.

- **Versión A.** Su condición es **Cero**: ninguna cuerda girada empieza bajo cero por el lado izquierdo, el de las cargas.
- **Versión B.** El giro actúa solo a la derecha, (1, 1, 2)/6. A la izquierda la operación solo pone fases. Esas fases las fija un vector V, el **desplazamiento**.

M54 cumplía las dos con tres familias, pero con k_Y = 7/3 y sin top. k_Y mide cuánto pesa la hipercarga frente a la fuerza débil. Para que las fuerzas se junten bien hace falta k_Y cerca de 5/3 o menos. La pregunta era si otra cuerda cumple las dos y además se parece a nosotros.

**Qué he hecho.** He construido los desplazamientos con Cero en vez de buscarlos entre millones. Después he contado familias, fuerzas e hipercarga en cada uno.

**El resultado, por peldaños.** Llamo n a cuántos escalones bajo cero baja la cuerda girada más baja.

1. **n = 0 (Cero).** La menor hipercarga con tres familias es **k_Y = 7/3**. Sale en las listas completas de las 17 redes con h ≥ 7, con las 25 maneras de quitarles un A2. Aquí h es el número de Coxeter y crece con el tamaño de los bloques.
2. **n = 1.** La menor es **k_Y = 5/3**. Sale en 473 desplazamientos. En 70 hay un solo up pesado. En 15 de ellos, además, toda carga fraccionaria queda encerrada.

*Contado por código. El paso 2 cubre las mismas redes.*

**La mejor.** Está en N(A11 D7 E6) menos un A2 tomado del E6. Propongo llamarla **M57** si el número está libre.

- Solo 12 estados izquierdos girados bajan de cero, y todos el escalón más pequeño, 1/6. No hay taquión, porque el lado derecho conserva supersimetría y no baja de cero.
- Tres familias. Ninguna pareja extra de Q, u ni e. Tres parejas extra de d.
- k_Y = 5/3. Un solo up pesa a primer orden.
- 64 paridades de materia dejan **cero** fuerzas extra sobre la materia, con D = 0, y casi todas las parejas extra pueden pesar. En todas ellas el Higgs del top permite masa para los tres up. Para los down hay Higgs que les dan masa a los tres sin que ninguno pese a primer orden, como en nuestro mundo.

**Lo primero que falla en M57.** El protón. Las tres parejas extra de d son pares en todas las paridades con D = 0, así que su intercambio puede romperlo. En M56 son impares y eso está prohibido. Tampoco he comprobado F = 0 ni si las fuerzas se juntan con las masas reales de las parejas extra.

| Enunciado | Tipo | Confianza |
|---|---|---|
| Supercuerda a la derecha, una operación de orden 6, giro (1, 1, 2)/6 solo a la derecha | IMPUESTO | – |
| Cero | IMPUESTO en §3; **cedido** un peldaño en §5 | – |
| Tres familias, color y débil separados, un up mucho más pesado | OBSERVADO | medido |
| Con Cero y B, k_Y ≥ 7/3 | **DEDUCIDO** para h ≥ 7 | *listas completas* |
| Con Cero estricto y las fracciones encerradas, k_Y ≤ 5/3 pide h ≥ 9 | **DEDUCIDO** | *a mano* |
| Con un peldaño, k_Y = 5/3 y un solo up pesado | **DEDUCIDO**: existe | *código* |

## 2. A mano: qué pide Cero

**La red.** El giro (1, 1, 2)/6 obliga a que la red derecha sea E6 (`core-depths`, §2). La izquierda es entonces una red de Niemeier N a la que se le quita un A2. Hay 24 redes de Niemeier. La de Leech y la de A1²⁴ no tienen ningún A2. Quedan 22. Algunas tienen bloques distintos de donde quitarlo.

**Las cotas de cada clase.** V cumple dos cosas: 6V está en la red L, y 3V² es entero. Un estado girado de longitud p² tiene energía p²/2 − 1, en la escala en que cero es p² = 2. L* es la red dual.

| Clase | Dónde viven los estados | Cero pide | El primer peldaño por debajo |
|---|---|---|---|
| V (y 5V) | L* + V | p² ≥ 2 | p² = 5/3, energía −1/6 |
| 2V (y 4V) | L* + 2V | p² ≥ 2 | p² = 4/3, energía −1/3 |
| 3V, sin momento derecho | L + 3V | p² ≥ 2 | p² = 1, energía −1/2 |
| 3V, con momento derecho | L* + 3V | p² ≥ 2 solo en Cero **estricto** | p² = 4/3, energía −1/3 |

Es decir: V, 2V y 3V tienen que estar lejos de todos los puntos de la red a la vez, a distancia √2 como poco.

**Cuántas fuerzas deja Cero estricto.** Parto de la regla de `core-depths`: fuerzas = 18 + lo que añade cada estado bajo cero.

1. Sin girar siempre hay 2 (h − 3) estados bajo cero. Vienen en parejas opuestas, h − 3 parejas.
2. Cada pareja añade 8/3 o 10/3 fuerzas, según su fase. Si x parejas son del segundo tipo, fuerzas = 18 + [8 (h − 3) + 2x] ÷ 3.
3. El resultado tiene que ser entero, y al quitarle 22 tiene que quedar un número par, porque las fuerzas cargadas van de dos en dos.

| h | Fuerzas posibles con Cero estricto | ¿Caben color y débil (30)? | ¿Y cuatro SU(2) ocultos (38)? |
|---|---|---|---|
| 3, 4 | 18 o ninguna, y hacen falta 22 | no | no |
| 5 | 24 | no | no |
| 6 | 26, 28 | no | no |
| **7** | **30** exactas | justo | no |
| 8 | 32, 34 | sí | no |
| **9** | 34, 36, 38 | sí | **justo** |
| 10 | 38, 40 | sí | sí |
| 12 | 42, 44, 46, 48 | sí | sí |
| 14 | 48, 50, 52, 54 | sí | sí |

**De dónde sale el 38.** Una carga fraccionaria suelta no se ha visto nunca. Una fuerza oculta puede encerrarla.

1. Si todas están encerradas, k_Y = 17/3 − 2w². Aquí w² mide la parte de la hipercarga que se apoya en las fuerzas ocultas.
2. Para k_Y ≤ 5/3 hace falta w² ≥ 2.
3. Lo más barato es un SU(2): da 1/2 y cuesta 2 fuerzas. Hacen falta cuatro, 8 fuerzas.
4. 30 + 8 = **38**.

En A6⁴ (h = 7) Cero estricto no deja sitio para ninguna fuerza oculta no abeliana. *Simbólico.*

## 3. Cero: las listas completas

El programa recorre los bloques uno a uno y abandona una rama cuando algún p² baja de su cota. Una lista es completa si el recorrido termina. Todas las de esta tabla terminaron. Los desplazamientos se cuentan salvo simetría de la red.

| N, y de dónde sale el A2 | h | Con Cero | Estrictos (fuerzas) | Con color y débil | Con tres familias | Menor k_Y |
|---|---|---|---|---|---|---|
| A6⁴ | 7 | 10 | 1 (30) | 4 | 0 | – |
| A7²D5², de A7 | 8 | 16 | 2 (32, 34) | 11 | 0 | – |
| A7²D5², de D5 | 8 | 15 | 1 (32) | 12 | 0 | – |
| A8³ | 9 | 21 | 2 (36) | 12 | 0 | – |
| D6⁴ | 10 | 7 | 2 (40) | 4 | 0 | – |
| A9²D6, de A9 | 10 | 11 | 3 (38, 40) | 8 | 0 | – |
| A9²D6, de D6 | 10 | 5 | 1 (40) | 4 | 0 | – |
| **E6⁴** | 12 | 23 | 6 (44, 48) | 18 | **3** | **7/3** |
| A11D7E6, de A11 | 12 | 36 | 4 (44, 46) | 33 | 1 | 10/3 |
| A11D7E6, de D7 | 12 | 28 | 3 (44, 48) | 24 | 0 | – |
| A11D7E6, de E6 | 12 | 25 | 12 (44, 48) | 14 | 2 | 3,38 |
| A12² | 13 | 2 | 1 (48) | 2 | 0 | – |
| **D8³** | 14 | 8 | 2 (52) | 5 | **3** | **7/3** |
| A15D9, de A15 y de D9 | 16 | 2 y 3 | 1 y 2 (56, 60) | 2 y 3 | 0 | – |
| A17E7, de A17 y de E7 | 18 | 16 y 9 | 3 y 4 (62 a 68) | 11 y 3 | 0 | – |
| D10E7², de D10 y de E7 | 18 | 23 y 32 | 2 y 14 (64, 68) | 22 y 26 | 0 | – |
| D12² | 22 | 2 | 1 (76) | 1 | 0 | – |
| A24 | 25 | 0 | – | – | – | – |
| E8³ | 30 | 12 | 6 (100, 108) | 9 | 0 | – |
| D16E8, de D16 y de E8 | 30 | 9 y 6 | 2 y 6 (100, 108) | 5 y 2 | 0 | – |
| D24 | 46 | 0 | – | – | – | – |

**Lectura.**

- **Todas las redes con h de 7 a 12 admiten Cero.** También casi todas las mayores. Las excepciones son A24 y D24. Ahí lo dice solo la lista; no tengo una razón a mano.
- «Con tres familias» pide además una hipercarga con k_Y ≤ 6. A11D7E6 menos un A2 de D7 tiene tres Q netas en 6 elecciones, pero ninguna hipercarga buena.
- En todos los desplazamientos con Cero estricto el número de fuerzas cae dentro de la tabla hecha a mano.
- **Por debajo de h = 7.** En A5⁴D4 (h = 6) he completado las dos listas: 11 y 63 desplazamientos con Cero, 1 y 11 estrictos, con 26 o 28 fuerzas. Es lo que predice la tabla a mano. Ninguno tiene tres familias. En D4⁶ y A2¹² tampoco las hay, por las listas completas de `core-depths`. **A4⁶ y A3⁸ quedan sin cerrar.** Ahí Cero estricto no deja sitio, pero Cero sin «estricto» no está excluido.
**Una novedad frente a M54.** En D8³ hay dos cuerdas con Cero, versión B, tres familias y **un up pesado a primer orden, sin ningún down pesado**, como en nuestro mundo. Todas sus fuerzas extra se pueden apagar y D = 0 tiene solución.

| D8³, etiqueta | Fuerzas | k_Y | Cargas fraccionarias sueltas | Las fuerzas se juntan hasta |
|---|---|---|---|---|
| (4, 5, 2), Cero estricto | 52 | **7/3** | 52 | 10^6,3 GeV |
| (3, 4, 3) | 56 | 8/3 | 20 | 10^5,3 GeV |

Fallan por las cargas sueltas y por la hipercarga. Corrigen una idea: Cero no prohíbe el top.

## 4. ¿Hay un solo argumento?

A medias.

- **Sí, para Cero estricto con las fracciones encerradas y h ≤ 8.** No caben las 38 fuerzas.
- **No, para el resto.** A partir de h = 9 las fuerzas caben. Que k_Y no baje de 7/3 solo lo dice la lista. Tampoco baja si se aceptan cargas sueltas.

**Dicho claro.** Con la versión B, giro (1, 1, 2)/6 y un solo desplazamiento, **Cero y nuestra hipercarga no se encuentran** en ninguna red con h ≥ 7, ni en A5⁴D4, D4⁶ o A2¹². Con Cero estricto tampoco en las demás, porque no caben color y fuerza débil.

**Lo más pequeño que hay que ceder: un peldaño.** Sirve incluso el más bajo de todos, −1/6 en la clase de V, dejando intactas las otras clases.

## 5. Un peldaño más abajo

La misma búsqueda, dejando que una sola clase baje un escalón. Aquí solo miro k_Y ≤ 5/3.

| N, y de dónde sale el A2 | Con n = 1 | Tres familias y k_Y = 5/3 | Con un solo up pesado | Y toda fracción encerrada |
|---|---|---|---|---|
| A6⁴ | 9 488 | 26 | 2 | 0 |
| A7²D5², de A7 | 8 489 | 62 | 22 | **8** |
| A7²D5², de D5 | 6 501 | 52 | 15 | **3** |
| A8³ | 3 756 | 16 | 7 | 0 |
| D6⁴ | 2 038 | 22 | 12 | **2** |
| A9²D6, de A9 | 4 998 | 46 | 6 | **1** |
| A9²D6, de D6 | 1 745 | 7 | 0 | 0 |
| E6⁴ | 539 | 29 | 0 | 0 |
| A11D7E6, de A11 | 2 640 | 101 | 1 | 0 |
| A11D7E6, de D7 | 1 839 | 66 | 1 | 0 |
| **A11D7E6, de E6** | 1 721 | 9 | 2 | **1** |
| A12² | 1 045 | 1 | 1 | 0 |
| D8³ | 1 215 | 17 | 0 | 0 |
| A15D9, de D9 | 396 | 8 | 0 | 0 |
| D10E7², de D10 y de E7 | 590 y 876 | 4 y 1 | 0 | 0 |
| D12² | 328 | 3 | 0 | 0 |
| A15D9, de A15 | 573 | 1 | 0 | 0 |
| A17E7, de A17 y de E7 | 400 y 200 | 1 y 0 | 1 y 0 | 0 |
| E8³ | 111 | 0 | 0 | 0 |
| D16E8, de D16 y de E8 | 150 y 97 | 1 y 0 | 0 | 0 |
| A24 y D24 | 51 y 18 | 0 | 0 | 0 |
| **Suma** | **49 804** | **473** | **70** | **15** |

**La criba de las fuerzas extra.** La he pasado antes de mirar masas: ¿hay un escalar neutro sin masa que apague cada fuerza extra no anómala que siente la materia? En los 473 desplazamientos hay al menos una lectura que la pasa. Es la prueba en la que cayeron M53 y M55. Con supersimetría a la derecha tiene que pasar casi siempre, por el argumento de `core-forces` §4.

**Las cinco mejores**, todas con k_Y = 5/3, un solo up pesado y toda fracción encerrada por cuatro SU(2):

| Red, etiqueta | Parejas extra Q, u, d, e | Higgs de más | Estados bajo cero en las clases giradas | Paridad con D = 0 | Mayor m_S, masas libres | Primer problema |
|---|---|---|---|---|---|---|
| **A11D7E6 de E6, (200, 41, 12, 19): M57** | 0, 0, 3, 0 | 3 | **12, todos en −1/6** | **512 de 576** | 10^12,6 GeV | el protón, por intercambio de las parejas de d |
| A7²D5² de D5, (32, 51, 19, 6) | 0, 0, 2, 0 | 2 | 22 | 20 de 60 miradas | 10^12,2 GeV | dos parejas de triplete de carga 1/6 nunca pesan |
| A7²D5² de D5, (32, 51, 11, 22) | 0, 0, 2, 0 | 2 | 22 | 0 de 60 miradas | 10^12,2 GeV | sin paridad utilizable |
| D6⁴, (22, 86, 109, 6) | 0, 0, 8, 0 | **0** | 26 | 4 de 60 miradas | **10^13,4 GeV** | esas paridades dejan 2 fuerzas y 26 parejas sin masa |
| A7²D5² de A7, (88, 10, 114, 342) | 0, 0, 2, 0 | 2 | 24 | 32 de 60 miradas | 10^10,1 GeV | con paridad quedan 14 parejas sin masa |

La de D6⁴ es la más limpia en Higgs: una sola pareja y un solo up a primer orden, sin down ni electrón. Falla en el protón: u d d está permitido a primer orden.

**Ninguna de las 15 tiene una paridad que haga impares todas las parejas extra de d.** Hay una salida distinta: en A7²D5², la cuerda (101, 400, 4, 48) **no tiene ninguna pareja extra de Q, u, d ni e**. Son exactamente tres familias con cinco L y dos H_u. Pero no hallo D = 0 si las fuerzas que encierran las fracciones quedan enteras.

## 6. M57 frente a M43, M53, M54 y M56

El vector V de M57, bloque a bloque, está en `core_direct.json` y al principio de `core_direct.txt`, con las etiquetas de `core_direct.py`.

| | **M57** | M56 | M43 | M54 | M53 |
|---|---|---|---|---|---|
| Versión B | sí | sí | sí | sí | no |
| n | **1** | no calculado | 4 | **0** | **0** |
| k_Y | **5/3** | **5/3** | **5/3** | 7/3 | **5/3** |
| Up pesados a primer orden | **1** | **1** | 2 iguales | 0 | ver `core-m53` |
| Down a primer orden | 0 a 2, **según el Higgs que quede ligero** | 0; el más pesado, con un valor | ver `guarded-build` | 3 | – |
| Las parejas extra de d pueden romper el protón | **sí** | no, son impares | sí | no hay paridad | – |
| Parejas extra Q, u, d, e | 0, 0, 3, 0 | – | 1, 1, 2, 1 | 0, 0, 3, 3 | – |
| Fracciones | encerradas | – | encerradas | encerradas | 116 medias cargas sueltas |
| Fuerza extra sobre la materia | **0**, con paridad | **0**, con paridad | **0**, con paridad | 0, sin paridad | **queda B − L** |
| Las fuerzas se juntan hasta | 10^12,6 GeV, masas **libres** | 10⁹ GeV, masas permitidas | 10¹⁰ GeV, masas del vacío | 10⁴ GeV, masas libres | – |
| Estado | propongo abierta | candidata | en reserva | control | apartada |

*Las cifras de M43, M53 y M56 son de sus informes. Las masas libres y las del vacío no se comparan entre sí: M57 puede bajar mucho cuando se calculen las suyas.*

**M57 con más detalle.** «Valores» cuenta cuántos campos neutros tienen que encenderse para que aparezca una masa. Cero valores es primer orden.

1. **Up.** Uno a cero valores. Los demás, desde un valor.
2. **Down.** Hay siete campos que pueden hacer de H_d. Cuatro dan masa a primer orden a algún down. Los otros tres, a ninguno, y son pares en las paridades buenas. Si queda ligero uno de esos tres, solo pesa el top a primer orden. No sé cuál queda ligero.
3. **Electrones.** Ninguno por debajo de tres valores.
4. **Parejas extra.** Sin paridad, todas pueden pesar. Con las 64 paridades mejores, solo quedan sin masa 4 parejas de media carga, encerradas por los SU(2) ocultos. Pueden ser un problema o no; no lo he mirado.
5. **Protón.** Sin paridad, Q L d sale a primer orden y u d d a un valor: el protón se rompe. Con paridad, los dos están prohibidos. u u d e no aparece con hasta tres valores. Q Q Q L sí, con dos, y **la paridad no lo prohíbe**. No he calculado el ritmo. Además, las tres parejas extra de d son pares en las 512 paridades con D = 0, y su intercambio también puede romper el protón.
6. **Higgs.** Las cuatro parejas pueden pesar. Nada dice todavía por qué una queda ligera.

## 7. Impuesto, observado, deducido, contraejemplo

| Paso | Impuesto | Observado | Deducido | Contraejemplo |
|---|---|---|---|---|
| 1. 24 ÷ 1 = 24 | cuerda bosónica | – | D = 26 | – |
| 2. 24 ÷ (1 + 2) = 8 | supercuerda a la derecha | electrones | D = 10 | – |
| 3. 24 ÷ [(1 + 2) × (1 + 3)] = 2 | versión B: una operación, giro (1, 1, 2)/6 solo a la derecha | hay espacio, materia distinta de antimateria | D = 4 | sin «solo fases a la izquierda», D = 6 |
| Cero encima de B | Cero | tres familias | k_Y ≥ 7/3 si h ≥ 7 | a «Cero prohíbe el top»: D8³ (4, 5, 2) |
| Un peldaño | n = 1 | un up pesado, k_Y cerca de 5/3 | existe, con paridad y sin fuerzas extra | a «hace falta n = 2 para un solo up»: M57 |
| Cero con k_Y = 5/3 | un giro izquierdo además (versión A) | – | – | a «Cero nunca da 5/3»: M53 |

**Qué queda de la ley.** D = 4 en M57 sale por la versión B. La cuenta de energía de la versión A no se llena justa: 12 estados empiezan 1/6 por debajo. **Las dos versiones, juntas y exactas, no describen nuestro mundo con un solo desplazamiento.** La B sola sigue en pie.

## 8. Correcciones y límites

**Correcciones a `core-depths`:**

- R11631 decía que con n = 1 los up pesados salen de dos en dos. Vale para sus listas, E6⁴ y D4⁶. En las redes nuevas hay 70 desplazamientos con uno solo.
- Decía también que un solo up aparece con n = 2. Aparece con n = 1, y con n = 0 si se acepta k_Y = 7/3.
- En E6⁴ con n = 1 y k_Y = 5/3 hay 29 desplazamientos, no 27. Su lista dejó 31 búsquedas cortadas; aquí quedan 12.
- La pregunta abierta «¿Cero y B dan k_Y ≤ 5/3 en las redes con h ≥ 7?» se cierra con **no**.

**Corrección a un programa.** En `sixth_lattices_scan.cpp` el vector de etiquetas tenía sitio para 8 componentes. Lo he ampliado a 24. Afectaba solo a bloques de rango mayor que 8, que no aparecían en las listas anteriores.

**Límites.**

- Un solo desplazamiento, sin líneas de Wilson. Giro (1, 1, 2)/6. El giro (1, 2, 3)/6 no está cubierto.
- Con Cero no estricto faltan A4⁶ y A3⁸. El programa no terminó A4⁶ en 20 minutos y no llegó a escribir las tablas de A3⁸ en 8.
- Que A24 y D24 no tengan Cero lo dice solo la enumeración de sus etiquetas. Control: con la cota un peldaño más baja, la misma enumeración sí encuentra desplazamientos en las dos, y en D24 son los mismos 120 que da el otro programa.
- En n = 1, la búsqueda de hipercarga se cortó en 12 elecciones de E6⁴. No se cortó en ninguna de n = 0.
- «Un up pesado» cuenta masas permitidas por las reglas a primer orden. No es el valor de la masa.
- **D = 0 y las fuerzas que quedan se cuentan aquí solo por cargas.** `core-forces` enseña que pedir D = 0 para el grupo entero puede dejar viva una fuerza más. Falta repetirlo así en M57.
- D = 0 es una condición necesaria. **F = 0 no está mirado en M57**, ni qué fija los valores.
- Fuerzas a un lazo, sin umbrales y con masas libres para las parejas extra.
- No he buscado en la literatura si estas cuerdas están publicadas. No digo que sean nuevas.

**Comprobaciones hechas.**

- Las normas de cada tipo de bloque, contra una enumeración directa en 16 tipos: ninguna diferencia.
- E6⁴ y E8³ con Cero: salen las mismas 18 y 12 cuerdas que en `core-depths`, con otro programa, y los mismos k_Y de 7/3, 8/3 y 10/3. E8³ con n = 1: 111, igual que allí.
- La profundidad de todas las cuerdas de las tablas, con `core_depths.cpp`. La regla «fuerzas = 18 + suma» se cumple en las 395 con Cero y las 49 804 con n = 1.
- Las familias, con dos programas. Las anomalías, en todas las cuerdas estudiadas.
- La paridad de las 15 cuerdas finales y qué Higgs da masa a primer orden, en un control aparte guardado en `core_direct.txt`.
- `ruff`. Ni pytest ni Lean.

## 9. Siguiente paso

Decide si M57 sustituye a M56. En este orden, y se para en el primer fallo:

1. Repetir en M57 la prueba de fuerzas extra con D = 0 para el grupo entero, y buscar un punto con F = 0 que respete una de las 64 paridades.
2. Con las masas de las parejas extra en ese punto, ver hasta dónde se juntan las fuerzas.
3. El ritmo de Q Q Q L, que la paridad permite.
4. El ritmo del protón por intercambio de las parejas de d. Es el mismo problema que tenía M43.

## 10. Propuesta de registro y de mapa

| ID | Título propuesto | Estado |
|---|---|---|
| R11660 | Bounds of 'nothing turned below zero' for one order-six shift: p^2 at least 2 in L* + V, L* + 2V and L + 3V; next levels 5/3, 4/3 and 1 | symbolic |
| R11661 | Strict case: forces = 18 + [8 (h - 3) + 2 x]/3 with x from 0 to h - 3, and forces minus 22 even; exactly 30 for h = 7 | symbolic from R11625 to R11627, checked on 93 shifts |
| R11662 | With every fractional charge bound, k_Y at most 5/3 needs 38 forces, so the strict case needs h at least 9 | symbolic |
| R11663 | Complete lists of shifts with nothing turned below zero on every Niemeier lattice with h at least 7 minus an A2: 321 up to symmetry, none on A24 and D24; and on A5^4 D4: 74, none with three families | numerical, complete search |
| R11664 | Three families with nothing turned below zero only on E6^4, D8^3 and A11 D7 E6; smallest k_Y 7/3, 7/3 and 10/3 | numerical, hypercharge searches not cut |
| R11665 | Right-only turn (1,1,2)/6 with one shift and h at least 7: nothing turned below zero excludes k_Y at most 5/3, loose fractions or not | numerical, complete lists |
| R11666 | D8^3 (4,5,2) and (3,4,3): nothing turned below zero, three families, one first-order up and no down; k_Y 7/3 and 8/3 with loose fractional charges | numerical |
| R11667 | One step below zero: 49804 shifts, 473 with three families and k_Y = 5/3, none lower, 70 with one heavy up, 15 of them without loose fractions | numerical; 12 searches cut on E6^4 |
| R11668 | Corrects R11631: one step below zero allows a single heavy up | numerical |
| R11669 | All 473 shifts have a reading in which massless neutral scalars break every extra force on ordinary matter | numerical, necessary condition |
| R11670 | A11 D7 E6 minus an A2 of E6, shift (200,41,12,19): only 12 turned left states below zero, all at -1/6; 52 forces, k_Y 5/3, three families plus three d pairs | numerical, exact levels |
| R11671 | The same string: 512 of 576 matter parities have D = 0; 64 leave no extra force, only four half-charged pairs without mass, and a Higgs field with the first-order up and rank three | numerical, necessary condition |
| R11672 | The same string: four H_d fields give first-order down masses and three do not; leptons from three neutral values, QQQL from two values; the three extra d pairs are even in all 512 parities, so their exchange can break the proton | numerical |
| R11673 | D6^4 (22,86,109,6): exactly one Higgs pair and one first-order mass, an up; u d d at first order | numerical |
| R11674 | A7^2 D5^2 (32,51,19,6) and (32,51,11,22): one heavy up, two d pairs, two triplet pairs of charge 1/6 never massive | numerical |
| R11675 | sixth_lattices_scan.cpp held eight coordinates per component; now 24 | correction, earlier lists not affected |
| R11676 | Recommended use: keep the right-only law, drop 'nothing turned below zero' by one step | verdict |

**Mapa.** M57 (A11D7E6 menos A2, un peldaño): **abierta**, detrás de M56; k_Y = 5/3, un up pesado, paridad con D = 0 y sin fuerzas extra; falta F = 0, fuerzas con masas reales y el protón por las parejas de d. A7²D5² (101, 400, 4, 48): en reserva; no tiene ninguna pareja extra de Q, u, d ni e, pero no hallo D = 0 con las fracciones encerradas. M54: control, sin cambio. D8³ (4, 5, 2): en reserva, Cero con top pero k_Y = 7/3 y cargas sueltas. D6⁴ (22, 86, 109, 6): en reserva, el Higgs más limpio pero sin protección del protón. M43, M53 y M56: sin cambio.
