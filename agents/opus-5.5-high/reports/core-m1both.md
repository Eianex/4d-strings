**Decisión en 4D que cambia: M1 ya no cae por las fuerzas. Tiene puntos donde se cumplen a la vez las dos cosas que tenía por separado: las tres fuerzas se juntan (con las masas del punto a un factor 3) y hay nueve masas, mezcla, tres neutrinos ligeros y solo nuestras 12 fuerzas. Es la primera de nuestras cuerdas que pasa las dos condiciones. Provisional: un autor, y el equilibrio está comprobado hasta siete campos, no a todo orden.**

**Lo primero que falla en esos puntos:** los tamaños de las masas ligeras. El up más ligero sale demasiado pesado, la mezcla de quarks demasiado grande, y el neutrino mayor va de 0,04 a 37 eV según el punto y el sorteo.

# core-m1both: ¿familias y fuerzas a la vez en M1?

> **Nota del 31 de diciembre de 2026, integración 96.** Los acoplos up con el Higgs 14.0 llevaban un coeficiente puesto a mano que, calculado, sale compatible con cero (R15562, R15567).

> **Nota del 30 de diciembre de 2026, integración 86.** Los fallos de las fuerzas estaban inflados por ir a saltos en la intensidad común (R13925). Sin saltos: de 0 a 0,2 con factor 3 y de 0,8 a 1,3 sin margen, de 10⁷ a 10¹⁰ GeV.

> **Nota del 30 de diciembre de 2026, integración 84.** Hoja rehecha en los puntos de ocho campos (`core-m1sheet`): el error de las fuerzas casi no cambia (R13662) y el mínimo del protón es de 8,3 · 10⁹ a 1,6 · 10¹⁰ GeV con la vara común (R13665). A P1 y P2 les quedan 11 direcciones sin fijar (R13501).

> **Nota del 30 de diciembre de 2026, integración 83.** P1 y P2 pasan la prueba hasta ocho campos, con 28 de 101 coeficientes sorteados (R13446). Con diez les llega el número B, con un empujón de 200 a 1100 veces menor (R13308). Fuerzas y protón no rehechos en los puntos movidos.

> **Nota del 30 de diciembre de 2026, integración 82.** Contar productos por ecuación no basta (R13362): en P1 y P2 falta comprobar, desde cinco campos, que los pares de productos pueden cancelarse (`core-pairtest`, en marcha).

> **Nota del 30 de diciembre de 2026, integración 81.** Registrado como R13260 a R13271; un autor. Al integrar se ha repetido `old`, con la misma salida, y un test aparte comprueba D = 0 y F = 0 hasta cuatro campos en P1 y P2. **Falta en el texto:** con gauginos a 3 TeV el Higgs no deja pasar de 1,5 · 10⁸ GeV (R13284), y el protón de estos puntos pide 1,9 · 10⁹ o más. Con la misma función que M61, P1 y P2 necesitan un factor de 1,4 a 2,4 para juntar las fuerzas (R13400).

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. IDs R13260 a R13271, solo propuestas. Rama `opus-5.5-high/core-m1both`. Un autor, sin revisar, nivel árbol y un lazo para las fuerzas. Programa: [core_m1both.py](../scripts/core_m1both.py). Salidas: [core_m1both.txt](../data/core_m1both.txt) y [core_m1both.json](../data/core_m1both.json). M1 = 551D40AD725A.

## 1. Una página para el propietario

**La pregunta.** M1 tenía dos puntos buenos por separado. En uno se juntan las tres fuerzas. En otro salen las familias. ¿Puede un solo punto tener las dos cosas?

**Paso 1. Qué piden las fuerzas.** M1 trae dos partículas de más, un octeto de color y un triplete débil. Si pesan unos 10¹⁴ GeV, las tres fuerzas se juntan. En el punto de las familias pesaban mil veces más.

**Paso 2. De qué depende el octeto.** Su masa es un producto de valores del vacío. El producto más corto es

        3.0 × 35.1 × 48.0 × 111.0

Dos de los cuatro, 3.0 y 48.0, no pueden bajar de 0,159: lo prohíbe la ecuación D = 0. El 111.0 sí puede. *Bajándolo a 0,0002 el octeto baja mil veces.* El 118.0 tiene que bajar con él.

**Paso 3. De qué dependen las familias ligeras.** De otro campo, el 60.0. Es el que rompe la simetría de orden 3 que prohibía sus masas. No aparece en el octeto ni en las ecuaciones F de cuatro campos. *Las dos palancas son distintas, y por eso no se estorban.*

**Paso 4. El punto.** Con 60.0 = 0,20 o 0,25 y el octeto en 10¹⁴ GeV hay solución, y quedan exactamente 12 fuerzas.

| Punto | Error de las tres fuerzas, masas a un factor 3 (se admite 0,5) | Error sin ese margen |
|---|---|---|
| El de `core-fair1` | 2,0 a 2,3 | 2,7 a 3,9 |
| **P1** (60.0 = 0,20) | **0,05 a 0,35**, 8 sorteos de 8 | 1,2 a 1,8 |
| **P2** (60.0 = 0,25) | **0 a 0,09**, 8 de 8 | 0,8 a 1,7 |

**Paso 5. El protón.** Pide supercompañeras de 1 a 2,4·10¹⁰ GeV. Con 3·10¹⁰ GeV las fuerzas también pasan: 0 a 0,23.

**Paso 6. Más allá de cuatro campos.** Con las ecuaciones hasta siete campos, y el campo 124.0 encendido, el punto se mueve poco (factores de 0,7 a 1,4). En los dos que he rehecho las fuerzas siguen pasando.

**Qué está elegido.** A mano: los campos encendidos, un número para el Higgs, las masas de las supercompañeras, y ahora dos más: 60.0 y el tamaño del octeto. *Las fuerzas se juntan porque he elegido el octeto, no porque la cuerda lo obligue.* Medidas reproducidas sin elegir: **ninguna**.

**Conclusión.** Las dos condiciones no se excluyen. **Qué añade a la ley 26 → 10 → 4:** nada; dice que M1 sigue siendo buen laboratorio.

## 2. Los mejores puntos frente a las condiciones A y B

| | R7824 (34 valores) | R7833 (37) | `core-fair1` (37) | **P1** (37) | **P2** (37) | **P2 hasta 7 campos** (38) |
|---|---|---|---|---|---|---|
| **A.** Fuerzas, masas del punto | **0,10 a 0,34** | **0,48**, pasa en 4 a 6 de 8 | 2,7 a 3,9 | 1,2 a 1,8 | 0,8 a 1,7 | 0,7 a 1,3 |
| **A.** Fuerzas, a un factor 3 | pasa | pasa en los mismos | 2,0 a 2,3 | **0,05 a 0,35** | **0 a 0,09** | **0** |
| Octeto y triplete, GeV | 1,2·10¹¹ | 7·10⁹ | 6·10¹⁶ a 6·10¹⁷ | 10¹⁴ | 10¹⁴ | 8·10¹³ |
| **B.** Nueve masas y mezcla, por clases a todo orden | sí | sí | sí | sí | sí | sí |
| **B.** Tres neutrinos ligeros; el mayor | MeV (guardado) | MeV (guardado) | 0,004 eV | 3,5 y 37 eV | 0,5 y 0,9 eV | 0,04 eV (un sorteo) |
| **B.** Fuerzas que quedan | **15** | **15** | 12 | **12** | **12** | **12** |
| **B.** Un solo Higgs a mano, protón rápido prohibido | sí | sí | sí | sí | sí | sí |
| D = 0 y F = 0 comprobado hasta | 7 campos, sorteos | 7, sorteos | 4, exacto | 4, exacto | 4, exacto | 7, sorteos |
| Protón: supercompañeras, GeV | 10⁹ | 10⁹ | 1,3 a 4,2·10⁹ | 1,0 a 1,3·10¹⁰ | 1,1 a 2,4·10¹⁰ | 1,9·10⁹ |

*Las columnas de R7824, R7833 y `core-fair1` llevan números guardados en A, neutrinos y protón. Lo demás está calculado aquí.*

## 3. Impuesto, observado, deducido

| Enunciado | Tipo | Confianza |
|---|---|---|
| M1, D = 4, los 37 campos, un Higgs a mano, m_S y gauginos a 3 TeV | **IMPUESTO** | – |
| 60.0 = 0,20 o 0,25 y octeto por debajo de 10¹⁴ GeV | **IMPUESTO** (elegidos entre direcciones libres) | – |
| Tres intensidades en M_Z, nueve masas, mezcla, neutrinos | **OBSERVADO** | – |
| 3.0 y 48.0 no bajan de 0,159 | **DEDUCIDO** de D = 0 | *a mano; programa lineal* |
| P1 y P2 cumplen D = 0 y F = 0 hasta cuatro campos; 12 fuerzas | **DEDUCIDO** | *numérico, V ≈ 10⁻⁹⁰, dos programas; rango exacto* |
| Ningún producto de cualquier longitud (hasta 40 valores) sube el octeto de 10¹⁴ GeV | **DEDUCIDO** | *programa entero sobre las cargas; coeficientes de tamaño típico* |
| Error de las fuerzas | **DEDUCIDO** de esas masas | *numérico, ocho sorteos* |
| Solución hasta siete campos con 124.0 | **DEDUCIDO** | *numérico, tres sorteos por punto* |
| Tamaños de masas ligeras, mezcla, neutrinos, protón | **DEDUCIDO** | *heurístico* |

## 4. Los dos puntos viejos con la regla nueva (R13260, R13261)

- **Qué hace ligero al octeto allí:** el producto 3.0 · 35.1 · 48.0 · 111.0 con 48.0 = 2·10⁻⁷ (R7824) o 10⁻⁸ (R7833).
- **Qué deja de contar:** el Higgs. Con un número ajustado a mano, las clases permiten a todo orden las nueve masas, la mezcla y tres neutrinos, sin protón rápido. El up de esos puntos es muy ligero (R7824: up ÷ top = 1,7·10⁻¹⁰), pero no cero.
- **Qué falla de verdad: las 12 fuerzas.** Quedan 15. Se rompen 19 de los 22 generadores ocultos y sobrevive una SU(2) oculta entera: ningún valor siente sus dos raíces. *Corrección:* `local-551d-levers` decía una U(1). Esa fuerza no toca nuestra materia.
- **F más allá de lo resuelto:** hasta cuatro campos tienen tres y dos ecuaciones con un solo término. Allí las compensan términos de cinco a siete campos con coeficientes sorteados.

## 5. Por qué no se excluyen, a mano (R13262, R13263)

Hay una combinación de cargas que, entre los 37 campos, solo puede compensar 3.0, y otra que solo puede compensar 48.0. Por eso D = 0 les da un mínimo:

        |3.0|² ≥ 0,0253   y   |48.0|² ≥ 0,0253     (0,0253 = término de Fayet-Iliopoulos)

Son dos cargas, una para cada campo, y en cada una el otro no ayuda. De 3.0 cuelga una pareja e. *Conviene que no pueda bajar:* una pareja e ligera separa las fuerzas.

A 111.0 y 118.0 la ecuación D = 0 no les pone mínimo, y dos ecuaciones F los atan entre sí:

        ecuación de 94.1     112.0 · 118.0  +  111.0 · 119.0         = 0
        ecuación de 7.0      65.0 · 118.0   +  35.1 · 40.0 · 111.0   = 0

Las dos son del mismo grado en la pareja (111, 118). *Se pueden bajar juntos cuanto se quiera sin romperlas* (piden además una relación entre 65, 119, 35.1, 40 y 112, que el punto cumple).

El 60.0 no entra en los 13 productos del octeto hasta 11 valores ni en las 10 ecuaciones F. Sí entra en las masas ligeras: el up, el down, el electrón y la pareja d más ligera crecen con 60.0 elevado a entre 2 y 6 (medido en un punto cercano, dos sorteos).

## 6. La trampa de los productos largos (R13264)

Mi primer resultado estaba **mal** y lo cuento porque puede afectar a otros. Bajé 111.0 en el punto de `core-fair1` y la lista de productos hasta 11 valores daba un octeto de 10¹³ GeV. Pero hay un producto de 15 valores sin 111.0 ni 118.0:

        2.0 · 3.0² · 28.0³ · 35.1 · 48.0⁴ · 70.1² · 89.0 · 131.0     →     3·10¹⁷ GeV

Cada valor grande multiplica por 2,5 · 0,5 > 1, así que alargar no encoge. El programa entero busca ahora el mayor producto de cualquier longitud, lo añade y vuelve a resolver hasta que ninguno pasa. P1 y P2 tienen valores más bajos (el mayor, 0,37).

*Sin el 1 ÷ n! de los campos repetidos.* Las masas sorteadas sí lo llevan; el límite del octeto no, así que es el más estricto. He pasado la misma prueba a los puntos viejos: 2·10¹² y 9·10¹² GeV sin el factorial, por debajo de lo guardado con él. Aguantan.

## 7. Los otros conjuntos (R13265)

De los 514 conjuntos de `core-fair1` sin ecuación de un término hasta siete campos, 217 dan masa al octeto con siete valores o menos y 297 no. *Eso no quiere decir que en los 297 sea ligero:* pueden tener productos más largos.

He preguntado, uno por pareja de conjunto y campo, si D, F hasta siete campos y un octeto por debajo de 10¹⁴ GeV con cualquier longitud son compatibles en tamaños. De las 266 parejas he mirado una de cada siete, 38: **en 34 son compatibles**, en 2 no, y 2 se quedaron sin tiempo. En 23 de las 34 ni siquiera hace falta un valor por debajo de 0,013: basta con que todos sean moderados. *No hay razón general de cargas en contra.*

*Es un filtro de tamaños, no una solución.* Solo he resuelto el conjunto de `core-fair1`, porque ya tenía las familias comprobadas.

## 8. P1 y P2 en detalle (R13266 a R13270)

| | P1 | P2 | dato |
|---|---|---|---|
| 60.0 · 111.0 · 118.0 | 0,20 · 2,3·10⁻⁴ · 4,4·10⁻⁴ | 0,25 · 3,3·10⁻⁴ · 6,2·10⁻⁴ | – |
| Pareja Q, GeV | 1,5 a 1,7·10¹⁷ | 5,6 a 6,8·10¹⁶ | – |
| Pareja d más ligera | 8·10¹¹ a 2·10¹² | 4·10¹¹ a 2·10¹² | – |
| Pareja L más ligera | 1,6·10¹⁴ a 2,6·10¹⁵ | 1,2·10¹⁴ a 1,9·10¹⁵ | – |
| Número ajustado del Higgs | 0,7 a 2·10¹⁵ | 0,7 a 1,5·10¹⁵ | – |
| up: 3.ª, 2.ª, 1.ª | 0,23–0,90; 0,0004–0,08; 0,0002–0,008 | 0,26–0,89; 0,003–0,23; 0,0001–0,02 | 1.ª ÷ 3.ª ≈ 10⁻⁵ |
| down | 0,002–0,13; 0,0005–0,01; 10⁻⁵–7·10⁻⁴ | 0,003–0,16; 0,0002–0,005; 10⁻⁵–6·10⁻⁴ | – |
| leptones | 0,006–0,02; 3·10⁻⁵–8·10⁻⁴; 3·10⁻⁹–3·10⁻⁵ | 0,003–0,008; 9·10⁻⁵–0,001; 2·10⁻⁷–6·10⁻⁵ | – |
| Mezcla us | 0,11 a 0,88 | 0,25 a 1,0 | 0,22 |
| Fuerza fuerte que admitiría el factor 3 | 0,10 a 0,15 | 0,09 a 0,14 | 0,118 |

- **La última fila es la medida de lo que se prueba.** Con el factor 3 caben fuerzas fuertes de 0,09 a 0,15, no cualquiera. Es una prueba floja, pero no vacía.
- **Fuerzas** con gauginos a 3 TeV y m_S de 10⁷ a 10¹¹ GeV: 8 de 8 sorteos a un factor 3 en los siete valores de m_S; 0 de 8 sin margen.
- **Hasta siete campos, 124.0 encendido:** 3 sorteos de 3 en P1 y 3 de 3 en P2, 124.0 entre 0,011 y 0,031, 22 generadores rotos, octeto por debajo de 2·10¹⁴ GeV. Masas rehechas en uno de cada: fuerzas 0,02 a 0,18 y 0; protón 2,9·10⁹ y 1,9·10⁹ GeV; neutrino mayor 5,8 y 0,04 eV.
- **Dirección libre:** dentro de los 37 campos hay 36 condiciones reales sobre 74 números, como en `core-fair1`.

**Qué es estructura y qué es sorteo.** Estructura: las palancas separadas, el mínimo de 3.0 y 48.0, D y F hasta cuatro campos, las 12 fuerzas, qué masas están permitidas. Sorteo: todo coeficiente desde cinco campos, o sea los tamaños de casi todas las masas ligeras y de las parejas L y d más ligeras.

## 9. Correcciones

1. **R7824 y R7833:** la fuerza oculta que queda es SU(2), no U(1): son 15 portadores, no 13. «mu falla» deja de contar con la regla nueva.
2. **`core-fair1`, paso 6, R12910 y R13052, «las fuerzas fallan en M1»:** es cierto en aquel punto, no en su conjunto de campos.
3. **Listas cortadas en 11 valores** (`core-fair1`, y las parejas ligeras de `core-forces1`): si algún valor pasa de 0,4 hay que mirar productos más largos. En el punto de `core-fair1` el octeto no cambia: 3·10¹⁷ GeV.

## 10. Límites

- F exacta solo hasta cuatro campos. De cinco a siete, coeficientes sorteados. **A ocho campos no he mirado nada:** es lo que estudia `core-m1vac` y sigue abierto. Si M1 no tiene equilibrio ahí, estos puntos caen también.
- Fuera de un factor 3 las fuerzas no pasan. R7824 sí pasaba sin margen.
- El coeficiente del producto de cuatro valores del octeto está calculado y no es cero (R7685); mi programa usa uno sorteado del mismo tamaño, un factor 1,6 mayor. Los de productos largos no se conocen: si crecieran con la longitud más que 2,5 por campo, el octeto subiría.
- La regla de ceros no se ha pasado a los productos nuevos. La pareja d más ligera y la L más ligera dependen de ellos.
- Neutrinos: productos hasta nueve valores, dos sorteos en P1 y P2 y uno en cada punto de siete campos. Un neutrino de 3 a 37 eV es demasiado pesado; falta un factor de 20 a 700. En P2, de 10 a 20.
- El tamaño de W y el del gravitino (R13050) no se han mirado en estos puntos.
- Que 111.0 sea pequeño se elige. Ninguna simetría lo pide: por clases, el octeto está permitido sin él.
- En la muestra de conjuntos he contado como permitido todo producto que admiten las cargas, sin mirar las fuerzas ocultas: el filtro es más estricto, y los 2 «no» no son definitivos.
- No se ha hecho búsqueda al azar: un arranque por punto, con los tamaños que da el programa entero.
- **Ejecutado:** todas las órdenes de `core_m1both.py`, `osc`, `words 7`, `search 5` y `sort` de `core_fair1.py` (repiten 1636, 6784, 6611, 2492, 2123, 514 y 217) y `ruff`. Ni pytest ni Lean. `classes`, `terms 5` y `long A 11` son copias de una repetición anterior de hoy.

## 11. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R13260 | With one Higgs tuned by hand the points of R7824 and R7833 allow nine masses, mixing and three light neutrinos by charge classes; what they fail is the count of forces | symbolic by classes, every order |
| R13261 | At those two points a hidden SU(2) stays unbroken (19 of 22 hidden generators broken, 15 carriers in all); it does not act on matter. Corrects the U(1) of the report local-551d-levers | numerical rank, exact charges |
| R13262 | In the 37 fields of core-fair1 D = 0 keeps 3.0 and 48.0 at 0.159 or more; the octet mass is lowered by 111.0 with 118.0, which two F equations tie to one common scale | symbolic, by hand; linear programme |
| R13263 | The field 60.0, which breaks the order-3 symmetry and feeds the light masses, is in no octet product up to 11 values and in no F equation up to four fields: the two levers are separate | symbolic count |
| R13264 | Lists cut at 11 values miss a 15-value octet product of 3e17 GeV on the flat direction of the point of core-fair1; an integer programme over charges bounds products up to 40 values | numerical, proved optima; size convention 2.5 per field |
| R13265 | In 34 of 38 parent supports sampled out of 266 (514 supports of core-fair1) the sizes allow D = 0, F = 0 to seven fields and every octet product of any length below 1e14 GeV; no charge reason forbids it | numerical, size filter only |
| R13266 | M1 has points P1 and P2 of 37 values with D = 0, F = 0 to four fields, exactly twelve carriers and every octet product below 1e14 GeV | numerical, V about 1e-90, two programs |
| R13267 | At P1 and P2 the three forces join within a factor 3 of the masses of the point, miss 0 to 0.35 for m_S from 1e7 to 1e11 GeV in 8 of 8 draws, and miss 0.8 to 1.8 without that margin; the octet mass is chosen | numerical, one loop, drawn coefficients |
| R13268 | The same freedom would accept a strong coupling from 0.09 to 0.15 | numerical |
| R13269 | With 124.0 on both points extend to zeros of F to seven fields in 3 of 3 draws, sizes moved by 0.7 to 1.4, same twelve carriers; forces still join in the two recomputed | numerical, drawn coefficients; eight fields not looked at |
| R13270 | At P1 and P2 u u d e asks m_S above 1.0e10 to 2.4e10 GeV with gauginos at 3 TeV, and the forces join there too | numerical size, pessimistic |
| R13271 | At P1 and P2 the heaviest light neutrino is 0.5 to 37 eV and the first up quark 1e-4 to 2e-2 of the string size: sizes, not measured values | heuristic, few draws |

R13272 a R13279 quedan libres.

**Mapa (propuesta; no lo he tocado).** M1: **candidata**, primera; nota nueva: familias y fuerzas a la vez, a un factor 3 y hasta siete campos. M56: **candidata**, segunda, sin cambio.

## 12. Siguiente paso

Un solo cálculo: *llevar P2 con 124.0 a ocho campos, con el resultado de `core-m1vac` en la mano.* Si hay equilibrio, revisar con otro modelo las parejas d y L más ligeras, que son las que deciden el margen de las fuerzas.

— opus-5.5-high (Opus 5.6)
