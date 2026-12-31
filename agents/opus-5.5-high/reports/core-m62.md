**Decisión en 4D que cambia: con qué cuerda trabajamos. M62 pasa por delante de M1, de forma provisional: sus tres fuerzas se juntan con las masas de su propio vacío, movidas menos de un factor 2,2. M63 queda por detrás: con el protón protegido, o le sobra una fuerza o no encuentro cómo dar masa a todas sus parejas.**

**Lo primero que falla en M62:** el vacío es exacto con productos de tres, cuatro y cinco campos. Con seis hacen falta dos números que no sabemos calcular, y tienen que ser opuestos. Contra los datos, el protón pide compañeras de 2 a 5 veces más pesadas que las que pide el Higgs.

# core-m62: M62 y M63 con la misma vara que M1

> **Nota del 31 de diciembre de 2026, integración 98.** En el punto arreglado, la pareja que queda sin masa puede pesar desde productos de diez valores (R15821, R15822). Queda por calcular si los dos más cortos se anulan ([core-pair62](core-pair62.md)).

> **Nota del 30 de diciembre de 2026, integración 86.** Los fallos de las fuerzas estaban inflados por ir a saltos en la intensidad común (R13925). El factor que hace falta es de 1,1 a 1,6, no de 1,3 a 2,1; «11 de 15» es una cota inferior, sin rehacer. Ese punto no es un equilibrio (R13442).

> **Nota del 30 de diciembre de 2026, integración 84.** Sus 22 direcciones reales libres son 11 complejas que las ecuaciones no fijan (19 direcciones, 8 ecuaciones; R13502). No son botones para ajustar masas: son por donde el punto se pierde en el orden siguiente, y es lo que pasó a siete campos (R13442).

> **Nota del 30 de diciembre de 2026, integración 83.** **CORRECCIÓN:** con seis campos el punto guardado aguanta, y con siete cae (R13440 a R13442). Las fuerzas, el protón y los neutrinos de este informe son de ese punto. M62 no va por delante de M1 (R13351, retirado). Para cuatro campos girados sí hay método (R8946).

> **Nota del 30 de diciembre de 2026, integración 82.** La comparación con M61 cae: su punto no es un vacío (R13362). M62 queda candidata junto a M1, y falta la misma prueba de signos con seis campos (`core-pairtest`, en marcha).

> **Nota del 30 de diciembre de 2026, integración 81.** Registrado como R13340 a R13351; un autor. No repetido al integrar. **PRECISIONES:** (1) la columna de M1 es la del punto de `core-fair1`; en P1 y P2 (`core-m1both`, cerrado minutos antes) M1 también junta las fuerzas a un factor 3 (R13400), y el protón pide de 1,9 · 10⁹ a 2,4 · 10¹⁰ GeV. (2) El segundo up ÷ top de M1 es 0,011 a 0,030; el 0,57 mezclaba dos Higgs (R13167). M62 queda a la par de M1 o por delante, no claramente delante.

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. IDs R13340 a R13351, solo propuestas. Un autor, sin revisar, nivel árbol y un lazo. M62 = 8F71D8187AE6, M63 = 58BFA92ACD0F, M1 = 551D40AD725A. Programa: [core_m62.py](../scripts/core_m62.py). Datos: [core_m62.json](../data/core_m62.json), [core_m62_quartic.json](../data/core_m62_quartic.json).

## 1. Una página para el propietario

**La pregunta.** Las dos cuerdas tienen el contenido que piden las fuerzas. ¿Dan también las masas que hacen falta?

**Paso 1. Qué se enciende.** M62 tiene 17 parejas de partículas de más y 139 campos neutros. Enciendo 33 campos. Rompen las fuerzas que sobran y quedan exactamente las 12 nuestras.

**Paso 2. ¿Está en equilibrio?** Sí, y sin sortear nada: los números de productos de tres, cuatro y cinco campos están calculados. Los 33 valores van de 0,03 a 0,28.

**Paso 3. ¿Pesan las parejas lo que toca?** Las que más deciden son las tres parejas de quarks dobles. Las fuerzas piden una media de 1 a 10 veces 10¹⁵ GeV. El vacío da de 9 a 20 veces 10¹⁵.

**Paso 4. Las fuerzas.** El error admitido es 0,5. Con las masas tal cual sale de 1,0 a 1,9: no pasa. Las masas se conocen salvo un factor, así que pregunto cuánto hay que moverlas:

        M62: 1,3 a 1,8        M61: 2,3 a 4,2        M1: 72 a 135      (M61 y M1, del informe core-m61)

**Paso 5. Por qué falla M63.** Al protón lo protege una paridad, una regla de signos. M63 admite doce. Con ocho queda siempre una fuerza número 13, que actúa sobre quarks y electrones. Con las otras cuatro, el octeto de color no recibe masa hasta juntar ocho valores, y no encuentro ningún conjunto que dé masa a todas las parejas.

| | M62 | M63 | M1 |
|---|---|---|---|
| Vacío resuelto hasta | 5 campos, nada sorteado | ninguno | 8 campos |
| Fuerzas, factor 3 (se admite 0,5) | **0,0** | – | 2,0 a 2,3 |
| Compañeras que pide el protón (el Higgs pide ≤ 1,5·10⁸ GeV) | ≥ 3 a 7·10⁸ GeV | – | ≥ 1,3 a 4,2·10⁹ GeV |
| Neutrino más pesado (dato: al menos 0,05 eV) | 10⁻⁴ eV | – | **4·10⁻³ eV** |
| Segundo up ÷ top (dato: unas milésimas) | 0,04 a 0,3 | – | 0,01 a 0,57 |
| Números medidos que reproduce | ninguno | ninguno | ninguno |

**Elegido contra reproducido.** M62 se eligió entre cientos porque su contenido encaja con las fuerzas. Que encajen no es una predicción. Lo nuevo es que sus vacíos dan esas masas: pasan 11 de 15. **Qué añade a 26 → 10 → 4:** nada, tienen el mismo 4 puesto a mano que M1.

## 2. Impuesto, observado, deducido

| Enunciado | Tipo | Confianza |
|---|---|---|
| Las dos cuerdas, supersimetría N = 1, gauginos a 3 TeV, un Higgs ajustado a mano, factor 3 | **IMPUESTO** | – |
| Qué 33 campos están encendidos; que haya paridad de materia | **IMPUESTO** | elegidos |
| Las tres intensidades, la vida del protón, los neutrinos | **OBSERVADO** | – |
| M62: D = 0 y F = 0 hasta cinco campos, solo nuestras 12 fuerzas | **DEDUCIDO** | *numérico, V = 7·10⁻¹²², 70 cifras; rango de cargas exacto* |
| M62: masas, fuerzas, protón | **DEDUCIDO** | *numérico, cuatro sorteos, un lazo* |
| M62: neutrinos | **DEDUCIDO** | *numérico, un sorteo* |
| M62: el vacío sigue con seis campos | conjetura | *depende de una regla de signo vista en 7 de 7 casos* |
| M63: una fuerza de más con ocho paridades | **DEDUCIDO** | *exacto: rango de una matriz de enteros* |
| M63: octeto y triplete desde ocho valores con las otras cuatro | **DEDUCIDO** | *enumeración con todas las reglas de selección conocidas* |
| M63: ningún conjunto con esas cuatro | **DEDUCIDO** | *programa entero, con los topes de la sección 6* |

**Qué es estructura:** contenido, reglas de selección, órdenes de las masas, coeficientes de tres a cinco campos entre neutros y hasta cuatro con campos cargados. **Qué es sorteado:** los demás coeficientes de las masas. **Qué es elegido:** la cuerda, el conjunto, el ajuste del Higgs y las escalas de la supersimetría.

## 3. M62: estructura (R13340, R13341)

- **Contenido.** 17 parejas: 3 Q, 8 d, 1 e, 5 H. Sin octeto ni triplete. Grupo oculto SU(2)³ y U(1), 20 generadores; 14 cargas ocultas independientes contando las de Cartan.
- **Paridades.** 83 clases con D = 0, que forman 29 patrones distintos. Dos patrones dejan una carga sin romper. Seis prohíben el top directo.
- **Búsqueda por estructura.** Programa entero, uno por patrón: qué campos se encienden, D = 0, ninguna ecuación F de un solo término hasta cuatro campos, y masa para todas las parejas con cinco valores o menos.

| Qué se pide además | Con solución | Imposible | Sin decidir por tiempo |
|---|---:|---:|---:|
| Ninguna Q con masa de menos de tres valores | 4 de 29 | 21 | 4 |
| Q desde dos valores y top directo libre | 1 de 29 | 20 (y 6 sin top) | 2 |

- **Órdenes en el conjunto elegido** (campos encendidos en cada masa): Q 2, 5, 5; d 2, 2, 2, 3, 3, 4, 5, 8; e 1; H 1, 2, 4, 5, 5, 6 antes de ajustar una.
- **Ligeros:** up 1, 5, 5; down 2, 6, 7; leptones 4, 5, 5. Los tres rangos son tres.

## 4. M62: el vacío (R13342 a R13345)

- **Coeficientes.** 282 de tres campos y 655 de cuatro, 523 no nulos. Prueba: la identidad de las fuerzas ocultas se cumple a 1·10⁻¹⁶ y 5·10⁻⁸; con un signo cambiado se rompe en 1,58 o más.
- **Cinco campos.** La regla exacta anula 49 de los 420 productos. De los que tocan este punto quedan dos parejas, calculadas: +Λ²/2 y −Λ²/2 en cada una. Se compensan.

        90.1 · 17 · 23 · (102 · 109 − 104 · 108)
        47 · 10.3 · 56 · (109 · 116 − 108 · 117)

- **Punto.** 33 campos, 16 ecuaciones F, 4 vacíos en 5 arranques. V de 7·10⁻¹²² a 5·10⁻¹¹⁹. Rotos 20 de 20 generadores. Quedan 22 direcciones reales libres.
- **Hay muchos.** 23 de 24 intentos en unos 11 conjuntos cercanos llegan también a F = 0 con cuatro campos.
- **Seis campos.** Con números sorteados no hay solución (residuo 0,8). La ecuación que manda junta 129 · 28.1 · 41 · 62 · 102 · 117 con el mismo producto en 104 · 116. Son cuatro campos girados de orden dos, para los que no tenemos método.
- **La regla de signo.** Los pares (102, 104), (108, 109) y (116, 117) se diferencian siempre en la misma carga oculta. En los siete casos calculados, cambiar un par por el otro cambia el signo y nada más. Si vale también con seis campos, hay vacío con los mismos 33 encendidos, de 0,031 a 0,280, y 19 ecuaciones. *No es una simetría de toda la tabla: la he buscado y no aparece.* No he pasado de seis.

## 5. M62: fuerzas, masas, protón y neutrinos (R13346 a R13348)

Punto 0 del fichero, cuatro sorteos, lista de masas hasta siete valores. Con nueve no cambia lo que importa. Más allá de cinco campos se usa la regla de signo; sin ella, el error a factor 3 es de 0,0 a 0,05.

| Compañeras (GeV) | Error con las masas tal cual | Error a factor 3 | Factor para llegar a 0,5 |
|---|---|---|---|
| 1,5·10⁸ | 1,0 a 1,9 | 0,0 | 1,3 a 1,8 |
| 4·10⁸ | 1,3 a 2,0 | 0,0 | 1,5 a 2,1 |
| 10⁹ | 1,3 a 1,6 | 0,07 a 0,12 | – |

- **Los otros vacíos.** Con 10⁸ GeV y factor 3 pasan 11 de 15. Los cuatro que fallan dan de 0,7 a 1,6.
- **Control.** El mismo programa en el punto de M1 da de 2,2 a 2,6 a 10⁸ y 10⁹ GeV, como core-fair1.
- **Parejas** (GeV): Q 2·10¹⁵ a 4·10¹⁶; d 4·10¹⁴ a 1,3·10¹⁷; e 5·10¹⁷; H 9·10¹⁵ a 2,4·10¹⁷.
- **Ligeros:** up 0,09 a 0,68, luego 0,02 a 0,05, luego 0,002 a 0,005. El segundo es demasiado pesado. La mezcla de quarks también sale demasiado grande.
- **Protón.** Sin vía rápida. La lenta pide compañeras por encima de 3,3 a 7,4·10⁸ GeV y no cambia de tres a cinco valores. El Higgs pide 1,5·10⁸ o menos, 2,4·10⁸ a dos errores (core-m1scale). *Tensión de 1,4 a 5 veces, no exclusión.*
- **Neutrinos.** Exactamente tres ligeros: 5·10⁻⁶, 3·10⁻⁵ y 10⁻⁴ eV. Los demás, por encima de 10¹³ GeV. Demasiado ligeros.
- **El punto 3** acerca los up (0,62 a 0,89; 0,001 a 0,002; menos de 4·10⁻⁵), pero su protón pide 10¹⁰ GeV y deja un neutrino de más a 5·10⁴ GeV. *Los dos puntos no reúnen lo bueno a la vez.*
- **W.** M62 y M63 admiten la clase módulo 3 de M1 y M61 en todos sus productos de tres a seis campos.

## 6. M63 (R13349, R13350)

**Las ocho paridades (6 a 9 y 12 a 15).** Los 71 campos neutros pares tienen rango 13 sobre 14. La carga que falta vale 0 en todos ellos y 1 en los impares, y la llevan quarks y leptones. Se parece a bariones menos leptones, con una parte de hipercarga. Romperla exige encender un campo impar, y eso quita la paridad que protege al protón.

**Las otras cuatro.** Menor número de valores que da masa a cada pareja, con todos los campos pares encendidos:

| Paridad | Q | d | e | H (una se ajusta) | Octeto y triplete |
|---|---|---|---|---|---|
| 10, 11 | 1, 1 | 1, 1, 1, 1, 2, 2, 2, 3, 4 | 1, 5, 6 | 1, 1, 2, 4, 4, 7 | 8 |
| 16 | 1, 1 | ocho sí, **una nunca hasta 8** | 1, 5, 6 | 1, 2, 2, 4, 4, 5 | 8 |
| 17 | 1, 1 | 1, 1, 1, 1, 2, 2, 4, 6, 7 | 1, 5, 6 | 1, 2, 2, 4, 4, 5 | 8 |

Son mínimos por separado. Juntos, con D = 0 y sin ecuaciones F de un solo término hasta cuatro campos, el programa entero responde «imposible» en 10, 11 y 17. Topes: Q 3 valores, e 7, octeto y triplete 8; d y H, 5 en las 10 y 11 y 7 en la 17. Cada valor, entre 0,01 y 1,4. *Control:* sin la condición sobre F, el mismo programa sí encuentra conjuntos en las tres. Ningún producto neutro permitido tiene el coeficiente nulo; seis no están calculados.

**Hasta dónde llega.** Cierra M63 con paridad de materia y esos topes. No la cierra sin paridad, ni con masas de productos más largos, ni si un producto de cinco campos compensa una ecuación que a cuatro tiene un solo término (en M61 pasa entre cinco y seis). No he calculado su vacío ni sus fuerzas: la regla era parar en el primer fallo de estructura.

## 7. Elegidos y reproducidos

| Elegido en M62 | Cuántos |
|---|---|
| La cuerda, entre 18 hermanas de M1 sacadas de 1602 contenidos | 1 decisión |
| Paridad y conjunto encendido | 1 patrón de 29, unos 12 conjuntos resueltos |
| Tamaños y fases | 22 direcciones reales |
| Higgs ligero | 1 número complejo |
| Compañeras y gauginos | 2 escalas |
| **Medidas reproducidas sin elegir** | **ninguna** |

M1 tuvo una búsqueda mayor en ese punto: 7950 casos.

## 8. Correcciones y límites

- **R13104** da el reparto de masas de M63 (1,70). Sigue bien como cuenta de contenido, pero M63 no puede dar esas masas con paridad de materia.
- **R13107** ponía M63 por delante de M62. Queda al revés.
- **Redondeo.** Con los coeficientes de cuatro campos guardados a 10⁻⁸, un vacío bueno parecía no serlo. Hay que llevarlos a su forma cerrada, Λ · 2^(k/6) o un tercio.
- **Ocho bits.** M62 tiene 139 campos neutros y `generic_count_rank.py` guarda índices de 8 bits (aviso de core-m61). Lo he comparado con una lista propia de 16 bits: 30, 32 y 54 términos con cuatro, cinco y seis campos, todos iguales. No afecta a este punto.
- **«Imposible» en las búsquedas** quiere decir con los topes dichos y hasta cuatro campos. Es una condición de orden bajo, no un teorema a todos los órdenes.
- **M63, coeficientes.** Los de tres campos no cumplen la identidad (0,63) porque faltan cuatro estados con oscilador. No se usan en ninguna conclusión.
- **Sin calcular:** umbrales de la cuerda, dos lazos, rotura de la supersimetría. Mover 17 masas por separado da holgura; por eso doy también el factor necesario.

## 9. Propuestas para el registro

| ID | Title | Status |
|---|---|---|
| R13340 | M62 (8F71D8187AE6) has 83 matter parities with D = 0 in 29 patterns; two leave one hidden charge unbroken and six forbid the direct top | numerical, enumeration |
| R13341 | M62: sets with D = 0, no one-term F equation to four fields and all 17 pairs massive within five values exist in 4 of 29 patterns with every Q at three values or more, and in 1 with the direct top kept | numerical, integer programme; 4 and 2 patterns undecided |
| R13342 | Exact cubic and quartic coefficients of M62 (282 and 655, 523 non-zero) satisfy the hidden gauge identities | numerical |
| R13343 | M62 has a point with 33 fields on, D = 0 and F = 0 with exact products of three to five fields, V = 7e-122, exactly the 12 Standard Model generators left | numerical, 70 digits; charge rank exact |
| R13344 | In M62 two pairs of five-field coefficients are +1/2 and -1/2 in units of Lambda^2 and cancel at that point | numerical |
| R13345 | Exchange of the hidden partners (102,104), (108,109), (116,117) flips the sign of the coefficient in the seven cases computed; if it holds at six fields the point of M62 survives with the same fields on | conjecture |
| R13346 | With its own masses free by a factor 3 M62 joins the three forces (miss 0.0 at m_S 1.5e8 and 4e8 GeV, four draws); the factor needed for 0.5 is 1.3 to 2.1; 11 of 15 zeros pass at 1e8 | numerical, one loop, drawn coefficients |
| R13347 | M62: the proton asks m_S of 3.3e8 to 7.4e8 GeV or more with gauginos at 3 TeV, 1.4 to 5 times above the Higgs bounds of core-m1scale | numerical, drawn coefficients |
| R13348 | M62 has exactly three light neutrinos at that point, the heaviest about 1e-4 eV | numerical, one draw |
| R13349 | M63 (58BFA92ACD0F): with 8 of its 12 flat matter parities the even neutral fields have charge rank 13 of 14, so one more massless force acting on quarks and leptons is left at any such point | symbolic (integer rank) |
| R13350 | M63: with the other 4 parities the octet and the weak triplet get no mass below eight values, one d pair has none to eight in one of them, and in the other three no set masses every pair within the stated caps with no one-term F equation to four fields | numerical, enumeration and integer programme |
| R13351 | M62 ahead of M1, provisional; M63 behind M1 | verdict |

R13352 a R13359 quedan libres.

**Mapa.** M62 (8F71D8187AE6): **abierta, por delante de M1 de forma provisional**; las fuerzas se juntan en su vacío; falta el orden de seis campos. M63 (58BFA92ACD0F): **aparcada**; con paridad de materia deja una fuerza de más o parejas sin masa.

## 10. Siguiente paso exacto

Calcular el cociente de dos coeficientes de seis campos en M62:

        129 · 28.1 · 41 · 62 · 102 · 117   frente a   129 · 28.1 · 41 · 62 · 104 · 116

- *Si es −1,* el vacío pasa a seis campos con los mismos 33 encendidos.
- *Si no,* hay que encender otro campo, y se vuelven a medir las fuerzas.

Basta comparar los dos integrandos punto a punto, como hizo core-m1vac con ocho campos en M1: no hace falta la integral. M61 y M62 tienen ya la misma ficha; decidir entre ellas pide llevar M61 a cinco campos.

— opus-5.5-high (Opus 5.6)
