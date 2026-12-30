**Decisión en 4D que cambia: ninguna de las 70 cuerdas supera a M56 en conjunto. La cuerda de trabajo sigue siendo M56. La primera candidata detrás pasa a ser la D6⁴ (16, 28, 40, 17), para la que propongo la etiqueta M59, y adelanta a M58. Protege el protón mejor que M56 y junta mejor las fuerzas, pero deja el quark charm casi sin masa.**

> **Nota del 30 de diciembre de 2026, integración 71.** En el mapa M56 es **candidata**, no viva. Visto al leer los datos: en el punto de M59 con error 0,21, y en los otros 20, dos dobletes débiles de carga ±1/2 no tienen ningún término de masa hasta 16 valores (campo `no term` de `branches_59…`); con los 85 campos pares encendidos los tienen con 15 y 21. El «ninguna» de la tabla del §3 es con todo encendido. A cambio, `core-fourth` anota a favor de M59 que ninguna simetría la obliga a strange = muon (R12113). **Corregido por `core-charm59`:** «al menos 11 valores» para el charm vale solo con el Higgs 291; con el 286 basta uno (R12140). El punto de 65 valores no es un vacío a cuatro campos (R12148), y con la paridad que guarda al protón no hay ninguno (R12146). M59 queda **en reserva**.

# core-filter70: ¿cuál es nuestra mejor cuerda un peldaño por debajo de Cero?

> **Nota del 31 de diciembre de 2026, integración 91.** **La frase buena (R14620):** 21 de 70 cuerdas tienen una regla que frena la desintegración del protón; en 15 deja partículas de más sin masa; quedan 6; en 3 toda pareja puede pesar; en ninguna se ha hallado un equilibrio.

> **Nota del 30 de diciembre de 2026, integración 89.** **CORRECCIÓN**, con el programa ya arreglado (`core-m1mark`, sección 6). Había dos fallos: un doblete emparejado consigo mismo y una prueba de masas que olvidaba el reloj. Pasan por alguna protección 6 cuerdas, no 21, y todo el filtro ninguna, no 3 (R14367, R14368). Las trialidades también cambian: 1 pasa a 0 y 3 a 2 en la última columna.

> **Nota del 30 de diciembre de 2026, integración 88.** **CORRECCIÓN** (`core-protonthree`, R14245, R14246). `lists` y `lost` emparejan un doblete real consigo mismo, y ese término vale cero. Con paridad bariónica o leptónica quedan siempre dos dobletes de carga ±1/2 sin masa hasta el Higgs. «Parejas de más sin masa: ninguna» es falso para M59, 3 y 34: ninguna de las 70 pasa el filtro entero. Los recuentos por cargas y las trialidades se mantienen. Programa por corregir.

> **Nota del 30 de diciembre de 2026, integración 78.** El error 0,21 de M59 es con masas libres. Por sus cargas necesita un reparto de 310 (R12863).

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. CORE-61. IDs R11900 a R11919, solo propuestas. Rama `opus-5.5-high/core-filter70`. Un autor, un programa, sin revisar, a nivel árbol y con supersimetría. Programa: [core_filter70.py](../scripts/core_filter70.py). Salidas: [core_filter70.txt](../data/core_filter70.txt) y [core_filter70.json](../data/core_filter70.json).

## 1. En una página

**De dónde venimos.** El paso 3 de la ley, en su versión B, usa una sola operación 2 × 3 y da D = 2 + 24 ÷ 12 = 4. Si se cede un peldaño en la condición Cero salen 473 cuerdas con tres familias y k_Y = 5/3. En 70 hay un solo quark up pesado. Todas tienen exactamente 3 Q, 3 u y 3 e. La pregunta es cuál se parece más a nuestro mundo.

**Qué pedimos, por pasos.**

1. **Que el protón viva.** Hace falta una simetría que prohíba los procesos que lo rompen. Las cuerdas traen además quarks d de más, y su intercambio tampoco debe romperlo.
2. **Que no haya fuerzas de más.** Algunos campos neutros toman un valor en el vacío, como hace el Higgs. Sus cargas se tienen que equilibrar (D = 0) y sus interacciones también (F = 0). Al final, sobre la materia ordinaria solo deben actuar nuestras 12 fuerzas.
3. **Que todo lo que sobra pese.**
4. **Que las tres fuerzas se junten** a la escala de la cuerda.

**Qué queda.** De las 70 pasan el paso 1, el 2 y el 3 (con las cargas y con F hasta tres campos) solo tres. Son la 3, la 34 y la 59, y las tres usan la misma protección, la **paridad bariónica**. M58 pasa el 1 y el 2, y tropieza en el 3.

**Las tres ideas nuevas.**

- *La paridad de materia no sirve aquí.* De las 70, solo una la tiene con las parejas extra inofensivas. Las otras necesitan la mitad de esa paridad. Si el número bariónico se conserva salvo en parejas, el protón ya no puede deshacerse en leptones, aunque los leptones puedan cambiar.
- *M58 mejora en el protón y falla en otro sitio.* Con **paridad leptónica** su protón queda a salvo a todos los órdenes. Pero con D = 0 se apagan para siempre 8 campos neutros, y 12 componentes de carga ±1/2 se quedan sin masa.
- *M59 es fuerte en fuerzas y floja en familias.* En un punto con D = 0 y F = 0 hasta tres campos, sin ajustar nada, las fuerzas se juntan con error 0,21 a 10⁸ GeV. El límite es 0,5. En cambio, el charm necesita al menos 11 valores multiplicados y sale casi sin masa.

**Qué añade a la ley 26 → 10 → 4.** La ley no cambia. Lo que dice es que el peldaño por debajo de Cero contiene cuerdas que rivalizan con M56, y nombra lo primero que falla en cada una.

| Enunciado | Tipo | Confianza |
|---|---|---|
| Versión B, una operación 2 × 3, un peldaño bajo Cero, cuatro dimensiones grandes elegidas de antemano | IMPUESTO | – |
| La paridad se elige entre las que la cuerda tiene; qué campos se encienden y cuánto | IMPUESTO | – |
| Tres familias, un up mucho más pesado, protón estable, ninguna fuerza larga de más, ninguna carga fraccionaria suelta | OBSERVADO | medido |
| En las 70, ninguna simetría de orden 2, igual para las tres familias, da carga a W | DEDUCIDO | *código* |
| Tres cuerdas pasan los pasos 1, 2 y 3 | DEDUCIDO | *código* |
| En M58, D = 0 deja 12 componentes de carga ±1/2 sin masa | DEDUCIDO | *código*, con un motivo a mano |
| **Primer fallo de M59** | la masa del charm | *código*, hasta 14 valores |

## 2. El embudo

W es la energía de interacción, el superpotencial. Una simetría es buena si la respetan todos los términos de W a cualquier orden. He contado las de orden 2 y 3 que tratan igual a las tres familias.

| Protección | Prohíbe | Deja pasar |
|---|---|---|
| Paridad de materia | Q L d, u d d | QQQL, u u d e |
| Paridad bariónica | u d d, QQQL, u u d e | Q L d (cambia leptones) |
| Paridad leptónica | Q L d, QQQL, u u d e | u d d (cambia bariones de dos en dos) |
| Trialidad bariónica (orden 3) | u d d, QQQL, u u d e | Q L d |
| Trialidad bariónica y leptónica | las cuatro | – (prohíbe también la masa de Majorana de los neutrinos) |

El protón necesita romper a la vez el número bariónico y el leptónico. Basta con proteger uno de los dos. La excepción es un fermión neutro más ligero que el protón, como un gravitino. En ese caso la paridad leptónica no basta.

**Cuántas de las 70 quedan tras cada filtro.** Una cuerda puede contar en varias filas.

| Protección | 1. Existe | 2. D = 0 por cargas, sin fuerza de más | 3. Las parejas de d no rompen el protón | 4. Toda pareja puede pesar |
|---|---|---|---|---|
| Paridad de materia | 50 | 32 | 1 | 1 |
| Paridad bariónica | 39 | 24 | 18 | 17 |
| Paridad leptónica | 34 | 11 | 7 | 7 |
| Trialidad bariónica | 31 | 2 | 2 | 1 |
| Trialidad bariónica y leptónica | 24 | 4 | 4 | 3 |
| Paridades de materia y leptónica juntas | 30 | 1 | 1 | 1 |

*Aviso: en las columnas 3 y 4 cuento por cargas. El paso siguiente exige D = 0 para el grupo entero.*

**D = 0 para todo el grupo, y después F = 0 con los términos de tres campos.** Coeficientes iguales, con los signos que fija la simetría oculta.

| Primer fallo | Cuerdas (número de lectura) |
|---|---|
| Ninguna protección deja las parejas inofensivas, sin fuerzas de más y D = 0 por cargas | 49 cuerdas |
| D = 0 falla para el grupo entero | 11, 26, 32, 33, 70, 73, 74 |
| No encuentro punto común de D y F | 0, 1, 23, 41, 45, 48 |
| Queda una fuerza de más sobre la materia | 16, 49, 62, 66 |
| Una pareja nunca pesa | 60 |
| Parejas de carga ±1/2 sin masa cuando D = 0 | 78 (M58) |
| **Pasan** | **3, 34, 59** |

*La lista de lecturas está en el JSON. Una cuerda puede tener dos lecturas, según dónde se ponga la hipercarga: 48 y 49 son la misma. En algunas cuerdas hay otras protecciones que fallan por otro motivo; pongo la que llega más lejos. De la 26 miré 300 de 384 paridades. «No encuentro punto» son búsquedas con varios arranques, no una demostración.*

## 3. Las cinco mejores, junto a M56

Comparo todas con el convenio de [core-m56](core-m56.md), que ya está cerrado. Un término con n valores pesa 1,94·10¹⁷ g √X · (0,317 g √X)ⁿ⁻¹ GeV, con coeficiente 1. X mide el tamaño del valor al cuadrado. Gauginos y higgsinos a 3 TeV. Es bueno un error de 0,5 o menos.

| | **M56** | **M59** (59) | M58 (78) | (3) | (34) | (45) |
|---|---|---|---|---|---|---|
| Red y etiqueta | hija 51 de M43 | D6⁴ (16, 28, 40, 17) | A11D7E6 (200, 41, 12, 19) | A7²D5² − A7 (36, 61, 95, 274) | A7²D5² − D5 (36, 204, 24, 48) | A8³ (60, 155, 106) |
| Protección | paridad de materia | paridad bariónica | paridad leptónica | bariónica | bariónica | de materia |
| Parejas extra de d | 3, impares | 2, inofensivas | 3, inofensivas | 2, inofensivas | 2, inofensivas | 0 |
| QQQL y u u d e | permitidos; primero a 6 y 9 valores en su juego | **prohibidos siempre** | **prohibidos siempre** | prohibidos siempre | prohibidos siempre | permitidos |
| D = 0 y F = 0 a tres campos | sí | sí | sí | sí | sí | **no lo encuentro** |
| Fuerzas que quedan | 23 (12 nuestras) | **12, solo las nuestras** | 24 (12 nuestras) | 12 | 12 | 12 |
| Cargas ±1/2 y otras fracciones | sin encerrar | sin encerrar | **encerradas** por cuatro SU(2) | sin encerrar | sin encerrar | sin encerrar |
| Parejas de más sin masa con D = 0 | ninguna | ninguna | **12 componentes** | ninguna | ninguna | ninguna |
| Órdenes de los up, todo encendido | (1 4 3; 4 3 4; 4 3 0) | (6 4 0; **13 13 11; 13 13 13**) | (3 3 3; 3 3 3; 0 3 3) | (3 5 0; 5 5 5; 5 5 3) | (3 5 0; 5 5 5; 5 5 3) | (6 4 0; 3 3 6; 3 3 6) |
| Error, todo a X = 1: 10⁷ / 10⁸ / 10⁹ / 10¹⁰ | 0 / 0 / 0,32 / 0,72 | **0 / 0 / 0 / 0** | 3,39 / 1,91 / 0,78 / 0,51 | 0,66 / 0,86 / 1,48 / 1,83 | 0,94 / 1,65 / 1,98 / 2,31 | 0 / 0 / 0 / 0 |
| Lo mismo a X = 6 | 0 / 0 / 0 / 0 | 0 / 0 / 0 / 0 | 1,62 / 0,49 / 0 / 0 | 0 / 0 / 0,20 / 0,42 | 0 / 0,65 / 0,95 / 1,31 | 0 / 0 / 0 / 0 |
| Mejor error a 10⁸ en puntos con D = F = 0 sin ajustar | 2,75 (0 en su juego ajustado) | **0,21** | 6,1 | no calculado | no calculado | no hay punto |
| **Primer fallo** | F = 0 a seis campos (core-m56) | charm casi sin masa | cargas ±1/2 sin masa | fuerzas | fuerzas | F = 0 a tres campos |

Para la 3 y la 34, los órdenes de los up se miraron hasta 4 valores; 5 quiere decir «más de 4». «Sin encerrar» en M56 viene de sus parejas de carga ±1/2, que no sienten ninguna fuerza oculta que las ate; no lo he recalculado aquí.

**Qué es observación y qué es preferencia.**

- *Hechos medidos:* el protón no se desintegra, no hay fuerzas largas de más, no se ven cargas fraccionarias sueltas y el charm pesa unas milésimas del top.
- *Preferencias:* k_Y = 5/3, que las fuerzas se junten a un lazo sin correcciones de la cuerda, que las parejas pesen a pocos valores y que la simetría trate igual a las tres familias. Una cuerda que falle una preferencia no queda descartada.

## 4. M59, la nueva primera candidata

**Lo que tiene.**

- Con paridad bariónica, u d d, QQQL y u u d e son cero a todos los órdenes en W. El intercambio de los dos quarks d de más tampoco rompe el protón.
- Hay 16 paridades con D = 0, F = 0 a tres campos y exactamente nuestras 12 fuerzas.
- Con semillas fijas salen 21 puntos. El mejor en fuerzas tiene 54 valores: error 0,77, **0,21**, 0,88 y 1,85 a 10⁷, 10⁸, 10⁹ y 10¹⁰ GeV. Una ecuación F, la del campo 302, queda ahí con un producto solo, porque su compañero vale menos que mi corte de 10⁻³.
- Otro punto tiene 65 valores y **ninguna ecuación F con un producto solo, hasta cinco campos**. Es la condición necesaria que da la simetría. Sus errores son 2,07, 0,76, 0,88 y 1,85: por poco, no pasa. No he ajustado los tamaños en ninguno.
- El Higgs del top solo recibe masa con cuatro valores o más.

**Lo que falla, en orden.**

1. **El charm.** Solo una fila de la matriz de los up tiene términos con menos de 11 valores. Con todos los tamaños a X = 1, 11 valores dan una fracción de unas 10⁻⁷ del top. Con X = 6 darían unas 5·10⁻³, del orden del medido, pero pide encenderlo todo al máximo. En los tres mejores puntos el charm no tiene término hasta 14 valores, o lo tiene a 11.
2. **Fracciones con color.** Las cuatro componentes con color y carga fraccionaria pesan solo con 10 a 16 valores. Serían ligeras y nadie las encierra.
3. **Un dato a mi favor que hay que rebajar:** los errores salen con 1/α en 12, el borde de mi barrido.

## 5. M58: el protón deja de ser el problema

**Corrección a [core-direct](core-direct.md).** Ese informe daba el protón como primer fallo de M58 (allí M57). Es cierto solo para la paridad de materia. Con paridad leptónica, Q L d, QQQL y u u d e son cero a todos los órdenes, y las tres parejas de d no pueden mediar la desintegración. Hay 24 paridades con D = 0, F = 0 a tres campos y solo nuestras fuerzas sobre la materia.

**El fallo nuevo.** Por pasos:

1. Cuatro SU(2) ocultos quedan enteros. Las 120 componentes con carga fraccionaria son dobletes de uno de ellos. Las cargas sueltas quedan encerradas, como se quería. *Comprobado en los puntos D = F = 0.*
2. Esos mismos SU(2) apagan 8 campos neutros. Dos SU(2) ven un único doblete cada uno (153 y 154 en uno, 159 y 160 en el otro). D = 0 pide que las dos componentes valgan lo mismo y que su producto sea cero, así que ambas son cero. Entonces tampoco se pueden equilibrar los otros cuatro (47, 48, 85 y 86). En cuatro arranques de cuatro salen a cero.
3. Sin esos 8 campos, 10 componentes de carga ±1/2 sin color ni fuerza débil, y 2 de dobletes débiles, no tienen ningún término hasta 24 valores.
4. En 20 puntos con F = 0 el error de las fuerzas a 10⁸ GeV va de 6 a 17.

El encierro y la masa tiran en sentidos opuestos. Queda abierta la opción de romper uno de los SU(2). Además hay un juego de 71 valores sin masa de primer orden para el Higgs del top, con F protegida hasta cuatro campos salvo por los campos que el punto apaga.

## 6. (101, 400, 4, 48), la que no tiene parejas de más

- No tiene ninguna simetría de orden 2 o 3 que proteja el protón. Q L d aparece sin ningún valor. No encuentro u d d, QQQL ni u u d e hasta 3 valores, pero nada los prohíbe.
- Sin exigir que las fuerzas ocultas queden enteras, **D = 0 sí tiene solución**, también con F = 0 a tres campos. Quedan exactamente 12 fuerzas.
- El precio: los SU(2) que ataban las fracciones se rompen y las cargas fraccionarias quedan sueltas. A cambio, todas pueden pesar con 1 a 4 valores.

No es una salida para el protón. En reserva.

## 7. Correcciones y límites

- **Corrección a mi propio cálculo.** La primera cuenta de fuerzas trataba como de orden 5 toda pareja sin término hasta 4 valores. Con ella M58 parecía ganar a M56 y a todas. core-m56 ya había visto ese error en M56. Con las masas de verdad M58 cae.
- *Simetrías:* solo de orden 2 y 3, iguales para las tres familias. Una de orden 4 o mayor podría salvar otras cuerdas. En M56 y en todas, la única simetría que da carga a W es la de orden 3 del giro, y no trata igual a las familias.
- *F = 0:* resuelto a tres campos. A cuatro y cinco solo miro que ningún producto quede solo. M56 tiene resuelto F a cuatro campos: su prueba es más dura.
- *Comparación desigual:* M56 tiene un juego ajustado y las demás no. A igual trato, sin ajustar, M59 junta las fuerzas mejor que M56 (0,21 frente a 2,75 a 10⁸ GeV).
- *Coeficientes:* todos 1. core-ratio56 mostró en M56 que un término permitido puede valer cero.
- Fuerzas a un lazo, sin umbrales de la cuerda. Sin gravedad ni energía del vacío.
- Los filtros no son demostraciones de imposibilidad.

**Comprobado.** El programa recupera las 70 etiquetas con sus hipercargas, las 576 paridades de materia de M58 en core-direct y las 192 paridades buenas de M56. Con todo encendido, su error para M56 a 10⁹ GeV es 0,32; core-m56 da 0,28 con todo encendido y su propio conteo. Ruff limpio. Sin pytest, sin Lean y sin segundo programa.

## 8. Recomendación y paso siguiente

**Seguir construyendo sobre M56.** Abrir M59 como primera candidata, con una pregunta que se para en el primer fallo:

1. ¿Hay un juego de valores de M59 con un término para el charm de 11 valores o menos y un cociente charm/top de unas milésimas? Si no lo hay, M59 pasa a reserva.
2. Si lo hay, buscar con el programa entero de core-m56 un juego con D = 0, F = 0 a cuatro campos y fuerzas, con coeficientes calculados.

**Propuestas de registro (en inglés, sin inscribir).**

- **R11900** (`numerical`): In the 70 one-step strings with three families, k_Y = 5/3 and one first-order up mass, no family-universal discrete symmetry of order 2 or 3 gives W a charge.
- **R11901** (`numerical`): Matter parity with harmless extra d pairs and D = 0 by charges without an extra force on matter exists in one of the 70 strings.
- **R11902** (`numerical`): Baryon parity does so in 18 strings, lepton parity in 7, baryon-lepton triality in 4 (counts by charges).
- **R11903** (`numerical`): With D = 0 of the whole group, a common zero of cubic F and masses allowed for every extra pair, strings 3, 34 and 59 remain, all with baryon parity.
- **R11904** (`numerical`): D6^4 (16,28,40,17) has points with D = cubic F = 0, exactly the 12 known gauge bosons left, and a one-loop miss of 0.21 at 1e8 GeV (coefficients 1).
- **R11905** (`numerical`): One such point (65 values) has no F equation with a single term up to five fields.
- **R11906** (`numerical`): In that string two of the three up-type masses need at least 11 values.
- **R11907** (`numerical`): M58 with lepton parity forbids Q L d, QQQL and u u d e to all orders and has D = cubic F = 0 points without an extra force on matter. It corrects the first failure given in core-direct.
- **R11908** (`numerical`): At the D = 0 points found for M58 four hidden SU(2) stay whole and every fractional field is a doublet of one of them.
- **R11909** (`numerical`): There eight neutral fields vanish and 12 half-charged components have no mass term up to 24 values.
- **R11910** (`numerical`): A7^2 D5^2 (101,400,4,48) has no protecting symmetry of order 2 or 3; D = cubic F = 0 is solvable once the binding forces may break, and its fractional charges are then unbound.
- **R11911** (`heuristic`): M56 stays the working string; D6^4 (16,28,40,17) is the first candidate behind it.
- R11912 a R11919: libres.

**Mapa.** M56: **vivo**, cuerda de trabajo. M59 (D6⁴ 16, 28, 40, 17): **candidato**, falla el charm. M58: **en reserva**, 12 componentes de carga ±1/2 sin masa. A7²D5² (36, 61, 95, 274): **en reserva**, fuerzas. A7²D5² (36, 204, 24, 48): **en reserva**, fuerzas. A8³ (60, 155, 106): **en reserva**, sin punto F = 0 encontrado. A7²D5² (101, 400, 4, 48): **en reserva**, nada protege el protón.
