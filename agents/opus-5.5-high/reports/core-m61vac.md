**Decisión en 4D que cambia: con qué cuerda trabajamos. M61 no sustituye a M1. Su vacío cae al añadir los productos de cinco campos. Quedan delante M1 y M62.**

**Lo primero que falla:** la ecuación del campo 40. Tiene dos productos que deberían cancelarse, y se suman. Los signos y tamaños están calculados, no sorteados.

# core-m61vac: el vacío de M61 con cinco y seis campos

> **Nota del 30 de diciembre de 2026, integración 83.** **CORRECCIÓN a R13366:** en el punto de 38 valores el protón pide 1,8 a 4,4 · 10⁷ GeV, y cabe bajo el Higgs (R13423). Siguen sin masa dos parejas.

> **Nota del 30 de diciembre de 2026, integración 82.** Registrado como R13360 a R13366; un autor. Repetidos `check` y `forces`, misma salida; un test aparte rehace la razón +2. No repetidas las integrales.

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. IDs R13360 a R13366, solo propuestas. Un autor, sin revisar. M61 = 7FC8358B7819, M1 = 551D40AD725A. Programa: [core_m61vac.py](../scripts/core_m61vac.py). Datos: [core_m61vac.json](../data/core_m61vac.json), [core_m61vac.txt](../data/core_m61vac.txt).

## 1. Una página para el propietario

**Paso 1. Qué se pide.** Un vacío es un reparto de campos encendidos en el que nada empuja. Cada campo da una ecuación, F = 0. Si una ecuación tiene un solo producto, no se puede cumplir. Si tiene dos, pueden cancelarse, pero solo si sus tamaños y signos lo permiten.

**Paso 2. Hasta cuatro campos.** El vacío guardado de M61 cumple todo: 40 campos encendidos, cinco ecuaciones, nuestras 12 fuerzas. Lo he comprobado con un programa aparte.

**Paso 3. Con cinco campos.** Aparecen 17 ecuaciones más. La del campo 40 tiene dos productos. Las ecuaciones anteriores ya fijan la proporción entre ellos:

        lo que hace falta para cancelar:  segundo / primero = −1
        lo que sale al calcularlo:        segundo / primero = +2,00

Se suman. Para salvarlo habría que apagar algún campo, y ese ya no es el mismo vacío.

**Paso 4. Con seis y siete campos.** Los productos de seis que podían arreglarlo valen todos cero. Con siete no hay ninguno que contenga al campo 40. *El vacío de 40 campos cae.*

**Paso 5. ¿Y si se apaga lo que estorba?** Apagando dos campos, el 37 y el 89, queda un vacío de 38 que sí se sostiene hasta seis campos, sin ningún coeficiente sorteado. Pero pierde lo que hacía buena a M61: una pareja de quarks y otra de electrones se quedan sin masa hasta doce campos, y el protón pide más de lo que el Higgs permite.

| | M61 guardado (40) | M61 con dos apagados (38) | M1 |
|---|---|---|---|
| Vacío resuelto hasta | 4 campos, **cae a 5** | 6 campos | **8 campos** |
| Fuerzas, factor 3 (se admite 0,5) | 0,0 a 0,7, sin vacío | 0,0 con dos parejas ligeras | 2,0 a 2,3 (*) |
| Techo del Higgs, GeV | 1,5·10⁸ | 1,5·10⁸ | 1,5·10⁸ |
| Suelo del protón, GeV | 4·10⁷ a 1,5·10⁸ | **2,9 a 5,3·10⁸, no cabe** | 1,2 a 4,2·10⁹, no cabe |
| Parejas de más sin masa hasta 12 campos | ninguna | **dos** | ninguna |
| Números medidos que reproduce | ninguno | ninguno | ninguno |

(*) En el punto de 37 valores. En los puntos P1 y P2 de [core-m1both](core-m1both.md) baja a 0 a 0,35, con el vacío exacto hasta cuatro campos y coeficientes sorteados después.

**Elegido contra reproducido.** M61 se eligió entre cientos y su vacío era el mejor de once. Que encajaran las fuerzas nunca fue una predicción. Ahora además el vacío no existe.

**Qué significa.** Contar productos por ecuación no basta. Una ecuación con dos productos puede ser tan imposible como una con uno. Conviene mirar los signos antes de medir fuerzas.

**Qué añade a 26 → 10 → 4.** Nada: M61 lleva el 4 puesto a mano, igual que M1.

## 2. Impuesto, observado, deducido

| Enunciado | Tipo | Confianza |
|---|---|---|
| M61, supersimetría N = 1, gauginos a 3 TeV, compañeras a 10⁸ GeV, factor 3 | **IMPUESTO** | – |
| Los 40 campos, y cuáles dos se apagan después | **IMPUESTO** | elegidos |
| Intensidades, masa del Higgs, vida del protón | **OBSERVADO** | – |
| D = 0 y F = 0 hasta cuatro campos, 22 de 22 fuerzas ocultas rotas | **DEDUCIDO** | *numérico, dos programas* |
| Los dos productos de cinco campos de F(40) se suman | **DEDUCIDO** | *numérico, coeficientes al 1 %* |
| Los de seis que podían repararlo son cero | **DEDUCIDO** | *regla exacta en dos familias; suma término a término en la tercera* |
| Vacío de 38 campos hasta seis | **DEDUCIDO** | *numérico, V = 4·10⁻⁹²* |
| Masas, fuerzas y protón de ese punto | **DEDUCIDO** | *numérico, ocho sorteos, un lazo* |

## 3. Los coeficientes que deciden

Unidades: μ en g^(N−3)·Λ^(N−3), con g = 1,12 y Λ = 2,23526. Control: seis productos de cuatro campos de la tabla exacta, reproducidos al 0,1 %.

| Producto | Coeficiente | Método |
|---|---|---|
| 14.3·15·37·40.0·89.1 | +0,792 ± 0,002 | integral, dos disposiciones |
| 37·40.0·80.1·82.1·89.1 | +0,562 ± 0,005 | cuatro campos de giro, toro recubridor |
| 74.1·10.1·15·37·58 | −0,202 ± 0,001 | integral |
| 74.1·101·15·37·50.1·66.1 | +0,202 ± 0,001 | integral |
| 10.1·2.3·37·58·80.0 | −0,503 ± 0,002 | integral, dos disposiciones |
| 101·2.3·37·50.1·66.1·80.0 | +0,503 ± 0,002 | integral |

- **Las tres ecuaciones de un solo término que señalaba core-m61 (74.1, 2.2, 2.3) sí se arreglan.** El producto de seis vale lo mismo que el de cinco con signo contrario. Juntos forman la ecuación del campo 104, que ya vale cero, multiplicada por un factor.
- **La que falla es otra.** Las ecuaciones de 109.0, 109.1 y 31.0 atan 80·82.1 con 14·15. Con esa atadura los dos términos de F(40.0) quedan en razón real +1,995 (la fase es exacta) y lo mismo en F(40.1). Para cancelar, el segundo coeficiente tendría que valer −1,12 y vale +0,56. Si su signo estuviera mal, la suma tampoco sería cero: quedaría en un tercio de la suma de tamaños.
- **El signo y el tamaño del producto con cuatro campos de giro** descansan en una normalización comprobada en cuatro productos de cuatro campos y en el límite en que se separan. Sus dos disposiciones dan lo mismo, pero están relacionadas por simetría y no son un control independiente.
- **Reparaciones a seis campos, todas cero:** 113·113·38·59·80·86, 113·15·38·40·59·86 (regla exacta) y 38·40·40·80·59·86 (la suma se anula término a término).
- **Campos apagados:** ninguno se acopla al 40 con un solo factor hasta seis campos, así que encender un poco otro campo no lo absorbe.
- **Prueba numérica.** Pidiendo cero con todo el rango de valores hasta 0,7: con cinco campos queda una ecuación sin cancelar; con seis no hay solución; con siete solo aparece una con 52, 53.1 y 54 por encima de 0,6 y términos sorteados mayores que los calculados. Eso está fuera de control y no lo cuento.

## 4. El punto con 37 y 89.1 apagados

- **Es una prueba acotada**, no una búsqueda. Apagar solo el 37 falla a seis campos: alinea todos los dobletes ocultos y D = 0 se queda sin solución.
- **Vacío.** 38 valores de 0,011 a 0,353. Seis ecuaciones, que dan 28 condiciones independientes para 76 números. Los 8 productos no nulos de cinco y seis campos están calculados. Ninguno sorteado.
- **Más allá de seis.** Con siete y ocho campos también hay solución en cinco sorteos (dos y tres). Entre 32 y 48 coeficientes son sorteados. Las dos ecuaciones de los campos 77 a siete campos no están incluidas. Con nueve hay 32 ecuaciones, sin resolver.
- **Cuánto se mueve.** Los valores cambian un factor típico 1,4; el que más, el 59, un 2,4.

| Masas en GeV, ocho sorteos | Guardado (40) | Dos apagados (38) |
|---|---|---|
| Octetos | 2·10¹⁶ a 9·10¹⁶ y 3·10¹⁵ a 4·10¹⁶ | 5·10¹⁵ a 10¹⁶ y 8·10¹³ a 4·10¹⁵ |
| Triplete débil más ligero | 2·10¹⁶ a 5·10¹⁶ | 1·10¹⁵ a 5·10¹⁵ |
| Segunda pareja Q | 5·10¹⁴ a 10¹⁵ | **ningún producto hasta 12 campos** |
| Pareja d más ligera | 8·10¹⁴ a 10¹⁶ | 5·10¹¹ a 2·10¹² |
| Cuarta pareja e | 1·10¹⁴ a 3·10¹⁴ | **ningún producto hasta 12 campos** |
| Error de las fuerzas, sin factor | 2,2 a 2,7 | 1,7 a 2,2 |
| Error de las fuerzas, factor 3 | 0,00 a 0,73 | 0,00 a 0,02 |

- **El 0,0 de las fuerzas no es un éxito.** Sale poniendo a las dos parejas sin masa justo a 10⁸ GeV. Las clases permiten que ganen masa más allá de doce campos. Con trece productos típicos saldría cerca de 10³ GeV, solo como orden de magnitud. Un quark así no está prohibido por principio, pero su efecto por debajo de 10⁸ GeV no está en la cuenta.
- **Protón.** Suelo con cinco campos y gauginos a 3 TeV. Con dos parejas sin masa no se sabe cuál de los cuatro quarks es el de más, y tomo el peor caso. Con el mismo programa el punto guardado da 3,8·10⁷ a 1,5·10⁸, lo mismo que core-m61.

## 5. Límites

- El veredicto vale para este conjunto de 40 campos. No excluye M61: tiene otros conjuntos y otros 14 repartos de signos que no he mirado.
- Se razona orden a orden, con valores menores que 0,4. No excluye un vacío lejano con valores cercanos a 1.
- El suelo del protón de M1 y su techo del Higgs vienen de core-m1scale, con productos más cortos. No los he recalculado. El suelo de M1 puede subir, y eso no le ayuda.
- La regla de ceros se ha pasado a 129 de los 254 productos de masa del punto de 38. No he calculado allí las masas de las familias ni los neutrinos.
- Sin umbrales de la cuerda ni dos lazos.

## 6. Correcciones a core-m61

- **R13329** es cierta como recuento (22 ecuaciones a cinco campos, ninguna de un término a seis), pero no basta para que haya vacío.
- **R13326 a R13328** (fuerzas, protón, masas) describen un punto que no es un vacío más allá de cuatro campos. Deben llevar esa condición.
- La frase "M61 pasa por delante de M1" se retira. La comparación de [core-m62](core-m62.md) con M61 usa el factor 2,3 a 4,2 de ese mismo punto.

## 7. Propuestas para el registro

| ID | Title | Status |
|---|---|---|
| R13360 | Five- and six-field coefficients of M61 that decide the F equations of the 40-field set, with four-field controls at 0.1 % | numerical |
| R13361 | The one-term equations of 74.1, 2.2 and 2.3 at five fields are repaired at six: the pair is a multiple of the equation of 104.0 | numerical |
| R13362 | At the 40-field zero of M61 the two five-field products of F(40.0) and F(40.1) add with real ratio 1.995, so the vacuum fails at five fields | numerical |
| R13363 | No product of six or seven fields repairs F(40) in the 40-field set | numerical, exact zero rule plus one termwise lattice zero |
| R13364 | With 37.0 and 89.1 off, 38 fields give D = F = 0 to six fields with no drawn coefficient, V below 1e-70, 22 of 22 hidden generators broken | numerical |
| R13365 | At that point one vector-like quark doublet pair and one charged singlet pair have no mass product up to twelve fields | numerical, enumeration by selection rules |
| R13366 | At that point the proton floor is 2.9e8 to 5.3e8 GeV, above the Higgs ceiling 1.5e8 GeV | heuristic size, eight draws, worst case over the light doublets |

R13367 a R13379 quedan libres.

## 8. Siguiente paso

Bajar M61 y seguir con M1 y M62. Antes de dar por buenos los puntos P1 y P2 de M1 (exactos hasta cuatro campos) y el vacío de M62 a seis (exacto hasta cinco), pasarles el filtro que aquí ha decidido: para cada ecuación nueva con dos productos, calcular los dos coeficientes y ver si las ecuaciones anteriores permiten que se cancelen. Son unas pocas integrales y evita medir fuerzas en un punto que no es un vacío.

A M62 le falta a seis campos un producto con cuatro campos girados, y core-m62 dice no tener método. El toro recubridor usado aquí (`four.py`) calcula productos de cinco y seis campos con cuatro de ellos girados. *Idea por comprobar:* que sirva también para ese.

**Línea para el mapa.** M61: *su vacío conocido cae a cinco campos*. Por delante quedan M1 y M62.
