**Decisión en 4D que cambia: el neutro 25 deja de ser la vía para la masa del charm, porque no puede encenderse con energía cero. M56 conserva el primer puesto: sin el 25 ya tiene un punto con la tercera familia pesada, la segunda más ligera y solo nuestras fuerzas. Es el juego de valores guardado n.º 5. En él fallan la primera familia, que queda sin masa, y una pareja de quarks d de más. Ese es el siguiente trabajo.**

> **Nota del 30 de diciembre de 2026, integración 70.** Paso 6 y R11968, corregidos por `core-ratio56`: «charm, strange y muon llevan 268 · 2 · 26» vale solo por cargas. El coeficiente del charm es exactamente cero (R12062) y strange = muon (R12060), así que este punto queda apartado (R12068). También es cero el charm de tres valores del juego 10 con el Higgs 60. Además, con las masas de verdad este juego no junta las fuerzas: error de 7 a 11 (R11809, `core-m56`). M56 sigue como candidata.

# core-charm56: M56 con el neutro 25 encendido

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. CORE-64. IDs R11960 a R11969, solo propuestas. Rama `opus-5.5-high/core-charm56`. Un autor, sin revisar, a nivel árbol y con supersimetría. Programa: [core_charm56.py](../scripts/core_charm56.py). Salidas: [core_charm56.txt](../data/core_charm56.txt) y [core_charm56.json](../data/core_charm56.json).

## 1. En una página

**El problema.** En M56 el top recibe su masa directamente. El charm no: necesita que un campo neutro tome un valor fijo en el vacío, como hace el Higgs. El candidato era el neutro 25, por el término Q · u · H · 25. Encender el 25 es darle un valor.

**La cuenta, por pasos.** Cada paso solo tiene sentido si pasa el anterior.

1. **¿Se puede encender sin romper la paridad que protege al protón?** Sí. El 25 es par en las 192 paridades buenas. La razón cabe en una línea: Q y u son impares, H es par, y el producto Q · u · H · 25 está permitido, luego el 25 es par.
2. **¿Es de verdad distinto de cero el término?** Sí. Vale 1,58 en unidades de 2π, calculado con las reglas exactas de la cuerda. No es pequeño ni se anula.
3. **¿Puede el vacío quedarse quieto con el 25 encendido?** **No.** Aquí falla.

**Por qué falla el paso 3.** Un vacío sin energía pide que ninguna ecuación F tenga un solo término encendido, porque un término solo no puede cancelarse con nada. La cadena empieza así:

- La ecuación del campo 295 es 25 · 308 = 0. Con el 25 encendido, el 308 se apaga.
- La ecuación del 308 es 25 · 295 = 0. El 295 también se apaga.
- El equilibrio de las cargas (D = 0) obliga entonces a encender otros: el 103, el 111 y el 165.
- Pero la ecuación del 199 es 103 · 111 · 165 = 0, con los tres encendidos. **Contradicción.**

La otra rama, con el 302 encendido, muere igual en la ecuación del 186. Un programa que prueba todas las combinaciones lo confirma en las 192 paridades. Sin el 25 sí hay soluciones.

**Lo que sí funciona.** El charm puede tener masa sin el 25, de dos maneras.

- **Higgs mezclado.** El Higgs ligero es una mezcla de dos campos. El top se acopla a uno y el charm al otro. La proporción de la mezcla la fija el valor de un neutro, el 26. Al bajarlo, charm entre top baja con su raíz: 0,59, 0,16, 0,049, 0,016, 0,005, 0,0016.
- **Más valores en fila.** En los juegos guardados el charm sale con más valores multiplicados que el top.

En los dos casos hay puntos con D = 0, F = 0 y ninguna fuerza de más sobre la materia ordinaria.

**Qué pasa con las tres familias.** Miré 25 juegos de valores. El mejor es el guardado n.º 5, tomando como Higgs los campos 60 (para los up) y 18 (para los down y los leptones). Cada masa lleva cierto número de valores multiplicados, y cada valor la hace más pequeña:

| Familia | up | down | leptón | Valores que lleva |
|---|---|---|---|---|
| tercera | top | bottom | tau | **1**: el 268 |
| segunda | charm | strange | muon | **3**: 268 · 2 · 26 |
| primera | up | down | electrón | ninguno sirve: masa cero |

- **Top, bottom y tau salen con el mismo acoplo**, porque el valor es el mismo y el coeficiente exacto también. En tres puntos vale entre 0,37 y 0,44 veces g.
- El top va con el bottom, y el charm con el strange.
- El salto entre familias es el mismo producto, 2 · 26, en las tres columnas.

**Lo primero que falla en ese punto.** La primera familia tiene masa cero exacta mientras se conserve la simetría que protege el vacío. Además queda una pareja de quarks d de más sin masa. Y la elección del Higgs, 60 y 18, la hago yo: quedan tres parejas ligeras y nada escoge una.

## 2. Qué queda impuesto y qué sale

| Impuesto | Observado | Deducido | Contraejemplo o primer fallo |
|---|---|---|---|
| M56, supersimetría, nivel árbol, D = 4 por la cuerda elegida | el 25 es par en las 2048 paridades de materia de M56 | lo es siempre que Q y u sean impares y H par, porque el término está permitido | ninguno |
| reglas de acoplo de la cuerda | \|λ\| = 9,93100088 en el término del 25 | λ = π (Γ(1/3)/Γ(2/3))³ / √6. Coincidencia numérica con 15 cifras, no demostración | ninguno |
| D = 0 por cargas, W hasta cuatro campos, ninguna F con un término solo | 25 imposible en las 192 | imposible, por la cadena de la página 1 | **primer fallo**: F del 199, o F del 186 |
| las demás paridades de M56 | 25 posible en 1632 de 2048 | hace falta que las tres parejas d extra sean pares (1536) o que falle otro filtro de los 192 (96) | ninguna de las 192 |
| Higgs mezclado, valores mínimos | 12 juegos de 18 o 19 valores con simetría R de orden 3 | con esos valores solos W = 0 a todo orden, y F = 0 resoluble a todo orden si los coeficientes son genéricos | un up, dos down y dos leptones sin masa |
| X del campo 26 bajado a mano | charm / top ≈ 0,49 · √X₂₆ | la mezcla la fija el cociente de dos valores | no predice: un número elegido, un cociente reproducido |
| juego guardado 5, Higgs 60 y 18 | familias con 1, 3 y ningún valor | acoplos de top, bottom y tau iguales en la escala de la cuerda | primera familia y una pareja d sin masa; F = 0 a todo orden, sin cerrar |

Una simetría R es una simetría bajo la que la propia W cambia de fase. Mientras los valores la respeten, no pueden escribir ningún término de W por sí solos.

## 3. Los pasos con detalle

### Paso 1. La paridad y las fuerzas (R11960, `numerical`; la razón, `symbolic`)

- M56 tiene 2048 paridades de materia. De las 256 distintas que hacen impares las tres parejas d extra, 192 pasan los demás filtros. El 25 es par en todas.
- Las 192 son 12 juegos de campos pares por 16 paridades. Los 12 son imágenes unos de otros bajo los grupos ocultos SU(2) × SU(2) × SU(3).
- Con el 25 encendido y las cargas equilibradas, D = 0 se cumple para el grupo entero, con error 10⁻³¹. Quedan 41 generadores: los 12 nuestros, 28 de SO(8) oculto y 1 que no toca la materia ordinaria.

Es decir, el 25 no falla por las fuerzas ni por la paridad.

### Paso 2. El coeficiente (R11961, `numerical`)

- Todos los términos de masa con un valor tienen coeficiente distinto de cero: 9,93, 12,51 o 14,04.
- Calculé cada uno en 1332 órdenes distintos de los campos. Coinciden hasta 7 × 10⁻¹⁶.
- No hay intercambio de partículas sin masa en estos términos.

### Paso 3. La obstrucción (R11962, `numerical`, y a mano para una paridad)

- El programa entero no tiene solución en las 192, con SO(8) entero o roto.
- En un vacío verdadero el 25 solo puede aparecer inducido y pequeño. En el juego guardado 10 sería un producto de 11 valores dividido por el valor del 308.
- **Límite.** La regla «ningún término solo» mira W hasta cuatro campos. Un término solo podría cancelarse con otro de cinco o más campos si los valores fueran grandes. En ese caso la serie ya no estaría bajo control.

### Paso 4. El charm sin el 25 (R11963 a R11965)

**Higgs mezclado** (`numerical`). La mezcla usa el campo 182, del top, y el 102, del charm. El 102 entra con el valor 111.

- Cabe en las 12 clases. El mínimo es de 18 valores, y el programa prueba que es el mínimo.
- 12 juegos conservan una simetría R de orden 3. En ellos hay 14 ecuaciones F permitidas para 36 campos, y el rango genérico es 14 de 14 con términos de hasta cinco valores.
- En los 12 hay puntos con D = F = 0, error de 10⁻³⁰ a 10⁻²⁹. En 10 de ellos charm / top baja a 0,0016. En los otros dos solo encontré charm igual a top.
- El acoplo del top se queda en g.

**Juegos guardados** (`numerical`). Dos de los 12 conservan una simetría R: el 5 y el 10, contando desde 0. Esto coincide con lo que da core-hidden56 con otro programa.

- En el 10, el rango es 14 de 14: F = 0 se puede resolver a todo orden.
- En el 5 el rango es 10 de 11 con términos de hasta siete valores. La ecuación que falta es la del 112, que no tiene ningún término lineal en otro campo hasta nueve valores. No la doy por resuelta.
- Con el Higgs 182, el top sale directo y el charm con cuatro valores: 46 · 192 · 259 · 267 en el 10, y 46 · 191 · 260 · 268 en el 5.
- Aquí no hay ningún valor bajado a mano. Pero el coeficiente de ese término de siete campos no está calculado, así que doy el orden y no un número.

### Paso 5. Las demás masas (R11966 y R11967, `heuristic`)

Conté para cada masa el menor número de valores que permiten las cargas. Saqué las parejas pesadas y conté qué queda en las partículas ligeras. Los coeficientes son al azar. Hay tres maneras de elegir el Higgs, y ninguna es gratis:

| Higgs elegido | Top | Qué falla |
|---|---|---|
| 182 o 183, con 17 o 18 | directo | el quark más pesado de abajo no es pareja del top, en todos los juegos mirados |
| cualquiera, con 212 | | el tau sale directo y el bottom lleva cuatro valores o más |
| **60, con 18 o 299** | un valor | **top, bottom y tau compatibles**; falla la primera familia |

- **La simetría que protege, estorba.** En los 12 juegos de Higgs mezclado queda exactamente cero un up, dos down y dos leptones. En el juego 5 queda cero la primera familia entera.
- **Por qué, en los de Higgs mezclado.** Los d ligeros quedan todos en una misma clase de la simetría que dejan los valores. Esa clase solo se acopla a un doblete de quarks, así que solo hay una masa.
- Con el Higgs 60 y 299, seis de esos 12 juegos dan bottom y tau muy ligeros, con siete valores o más. Los otros seis dan bottom y tau con cuatro valores, y el top con uno.
- En dos juegos guardados, el 8 y el 11, no queda ningún Higgs sin masa, y no conté más. Con el valor 197 encendido, el Higgs que queda no da masa a ningún quark.

### Paso 6. El juego guardado 5 (R11968, `numerical` para el punto y la tercera familia; `heuristic` para la segunda)

- Tiene 15 valores: 2, 26, 46, 105, 106, 111, 169, 191, 219, 247, 260, 265, 268, 297 y 308. En él D = 0 y F = 0, con error de 10⁻²⁹. Hasta cuatro campos no hay ningún término en F.
- Quedan 41 generadores, y solo los 12 nuestros actúan sobre la materia ordinaria.
- Los tres términos de la tercera familia son Q221 · u132 · H60 · 268, Q223 · d240 · H18 · 268 y L233 · e234 · H18 · 268. Los tres tienen |λ| / 2π = 1,58057.
- Los de la segunda familia llevan 268 · 2 · 26. Es el único producto de tres valores en cada columna.
- **Consecuencia comprobable.** Charm / top, strange / bottom y muon / tau llevan el mismo producto de valores. Solo pueden diferir en los coeficientes de los términos de seis campos, que no he calculado. Lo medido difiere bastante entre columnas: unas milésimas, unas centésimas y seis centésimas. Esos tres coeficientes pueden tumbar este punto sin elegir nada más.
- La pareja d de más: el campo 39 solo puede acoplarse al 42, con once valores. El 42 ya es pesado con otro compañero.

### Paso 7. El juego guardado 6 (R11969, `numerical` para el punto, `heuristic` para los órdenes)

Es la alternativa si se quiere el top directo. Con los Higgs 182 y 212 salen up en 0, 4 y 8 valores y leptones en 0, 4 y 12. Los down salen en 4, 4 y cero, y el tau queda muy por encima del bottom.

- Tiene 21 valores y ninguna simetría R. Aun así, sus valores solos no escriben ningún término de W hasta 60 campos.
- Seis ecuaciones F tienen términos hasta cuatro campos, cada una con dos, así que pueden cancelarse. Lo hacen: D = F = 0 con error 10⁻³⁰ en cuatro puntos, sin fuerzas de más sobre la materia.
- El rango es 16 de 17 con términos de hasta cinco valores. Falta también comprobar que W sigue siendo cero al mover los demás campos.

## 4. Números elegidos y cantidades reproducidas

| Elegido a mano | Reproducido |
|---|---|
| la cuerda M56 y la paridad (las 12 clases son equivalentes) | |
| qué campos están encendidos (15 en el juego 5) | solo nuestras fuerzas sobre la materia, D = F = 0 |
| qué pareja de Higgs es la nuestra (60 y 18) | tres familias en escalera; acoplos de top, bottom y tau iguales |
| en el Higgs mezclado, el valor del 26 | charm / top |

No hay ninguna masa predicha en este trabajo. La igualdad de los tres acoplos es a la escala de la cuerda, y no la he llevado a baja energía ni comparado con datos.

## 5. Qué aporta a la ley 26 → 10 → 4

Poco y conviene decirlo. No explica el 24 ni el 4. Lo que añade está dentro del tercer paso: la fuerza del término del charm la fijan los puntos fijos de orden 3, y por eso aparece Γ(1/3)/Γ(2/3). El tamaño del charm no sale de ahí, sino de los valores del vacío.

## 6. Correcciones

- **core-two-one** daba como instrucción encender el 25 para dar masa al charm. El término existe y es fuerte, pero el 25 no puede encenderse en las paridades buenas.
- La prueba F = 0 hasta cuatro campos no basta para los juegos guardados 2, 3, 7, 8, 9 y 11: tienen términos de W hechos solo de sus valores, a 7, 9, 22, 11, 7 y 7 campos. Lo había visto core-hidden56 y aquí sale igual.

## 7. Límites

- Un autor, sin revisar. Nivel árbol. Supersimetría exacta.
- Coeficientes exactos solo hasta cuatro campos. «A todo orden» supone que los siguientes son genéricos.
- Los órdenes de masa cuentan lo que permiten las cargas. Una regla más fina de la cuerda podría anular alguno. Los ceros exactos no dependen de eso.
- Solo miré 25 juegos: 12 guardados, 12 de Higgs mezclado y uno con el 197. No es una búsqueda completa.
- Las masas medidas que menciono son órdenes de magnitud de memoria, sin cita.
- No calculé la vida del protón ni la intensidad de las fuerzas en estos puntos. Lo hace core-m56.

## 8. Comprobaciones hechas

Cada orden del programa se ejecutó una vez en su forma final, salvo `set5`, `set6` y `light`, que repetí al ampliarlos. `ruff` pasa. No hay pruebas de pytest ni de Lean.

## 9. IDs propuestos

| ID | Título (registro) | Estado |
|---|---|---|
| R11960 | Neutral field 25 of M56 is even under all 2048 matter parities and adds no force on ordinary matter | numerical |
| R11961 | The coefficient of Q u H 25 in M56 is 9.931 = pi (Gamma(1/3)/Gamma(2/3))^3 / sqrt 6 and does not vanish | numerical |
| R11962 | With field 25 on, D = 0 and W to four fields always leave an F equation with one term alone, in the 192 good parities | numerical |
| R11963 | A mixed light Higgs gives M56 a charm mass without field 25: 12 value sets with an order-3 R symmetry | numerical |
| R11964 | In ten of these sets charm / top falls as 0.49 sqrt(X26), with D = F = 0 to four fields and no extra force on matter | numerical |
| R11965 | Stored set 10 of M56: F = 0 solvable to all orders for generic coefficients, charm with four values, top with none | numerical |
| R11966 | The twelve mixed-Higgs sets leave one up, two down and two charged leptons exactly massless | heuristic |
| R11967 | In the value sets of M56 seen, a direct top with H_d in 17, 18 suppresses V_tb, and H_d = 212 puts the tau four or more values above the bottom | heuristic |
| R11968 | Stored set 5 of M56 with the Higgs pair 60, 18: equal top, bottom and tau couplings with one value, second family with three, first family massless | numerical (point, third family), heuristic (second) |
| R11969 | Stored set 6 of M56 has points with D = F = 0 to four fields, up and lepton masses at 0, 4, 8 and 0, 4, 12 values | numerical (point), heuristic (orders) |

Dependen de las paridades y juegos de core-forces, de la cuerda de M43 desplazada y de core-two-one.

## 10. Siguiente paso exacto

Juego guardado 5 de M56, Higgs 60 y 18:

1. Calcular los tres coeficientes de seis campos: Q270 · u140 · H60, Q269 · d243 · H18 y L275 · e244 · H18, cada uno con 268 · 2 · 26. Si no difieren como piden charm, strange y muon, el punto cae.
2. Cerrar la ecuación F del 112 a nueve valores.
3. Buscar un valor más, pequeño, que rompa la simetría R y dé masa a la primera familia y a la pareja del 39.
