**Decisión en 4D que cambia: las dos versiones de la ley ya no se excluyen. Hay cuerdas que cumplen las dos y tienen tres familias. Pero «Cero» no se pone como condición para elegir nuestra cuerda: con ella y la versión B juntas, en las listas miradas, la hipercarga no baja de 7/3 y falta la masa del top.**

# core-depths: una cuerda que cumple las dos versiones de la ley

> **Nota del 30 de diciembre de 2026, integración 68.** `core-direct` ha hecho las listas completas de las 17 redes con h ≥ 7. Con Cero y la versión B, k_Y sigue sin bajar de 7/3 (R11665). Tres correcciones: con n = 1 sí puede haber **un solo** up pesado, en 70 desplazamientos de redes que aquí no se miraron (R11668, corrige R11631); los de N(E6⁴) con n = 1 y k_Y = 5/3 son 29 y no 27, porque aquí se cortaron 31 búsquedas; y Cero no prohíbe el top (R11666).

Línea opus-5.5-high (Opus 5.6), 29 de diciembre de 2026. IDs R11620 a R11633, solo propuestas. Rama `opus-5.5-high/core-depths`. Un autor, sin revisar, a nivel árbol. Programas: [core_depths.py](../scripts/core_depths.py) y [core_depths.cpp](../scripts/core_depths.cpp). Salidas: [core_depths.txt](../data/core_depths.txt) y [core_depths.json](../data/core_depths.json).

## 1. En una página

**De dónde venimos.** La ley tiene dos versiones para el tercer paso.

- **Versión A.** Su frase clave es **Cero**: ninguna cuerda girada empieza bajo cero por el lado de las cargas. Da 24 ÷ [(1 + 2) × (1 + 3)] = 2 direcciones, y D = 2 + 2 = 4.
- **Versión B.** Sus frases clave son **Carga** (el giro derecho conserva una carga supersimétrica de cada clase) y **Fase** (a la izquierda la operación solo multiplica por fases). Con orden 2 × 3 solo cabe D = 4. La cumplen M30, M43 y M51.

Hasta hoy no conocía ninguna cuerda con tres familias que cumpliera las dos. `core-hyper` (R11540 a R11553) ha hallado Cero con tres familias y k_Y = 5/3 en hijas de M50, como M53. Esas son de la versión A: su lado izquierdo también gira y no conservan Carga. Aquí miro las que además cumplen B.

**La medida.** Llamo **n** al número de peldaños bajo cero. Cada clase girada baja de 1/6 en 1/6, de 1/3 en 1/3 o de 1/2 en 1/2. Cero es n = 0. He contado n en ocho listas guardadas, 2 050 519 desplazamientos en total.

**El resultado, por pasos.**

1. **n = 0.** Hay tres cuerdas con tres familias, y color y fuerza débil separados. Su menor hipercarga es **k_Y = 7/3**. Las tres están en la red N(E6⁴) − A2.
2. **n = 1.** Hay 136 en las listas. Ya aparece **k_Y = 5/3**. Los quarks up pesados a primer orden salen siempre de dos en dos, al menos cuando k_Y ≤ 5/3 y las cargas fraccionarias se pueden encerrar.
3. **n = 2.** Aparece k_Y por debajo de 5/3, hasta 1,45, y cuerdas con **un solo** up pesado.

M30 tiene n = 3 y M43 tiene n = 4. *Contado por código en las listas dichas. Es una tendencia, no una ley.*

**La cuerda que cumple todo lo de A y B a la vez.** Es V = (22, 22, 126, 15, 15) sobre N(E6⁴) − A2, con k_Y = 7/3. Propongo llamarla **M54** si el número está libre. Cumple Cero en el sentido más estricto. En ella D = 4 sale por dos caminos distintos:

- por la cuenta de energía, 24 ÷ 12 = 2, que se llena justo;
- por la red del lado derecho, que con dos planos girados 1/6 no existe.

**Lo primero que falla en ella.** El quark top no tiene masa a primer orden: necesita al menos tres valores neutros. Los down, en cambio, sí la tienen, y tres a la vez. Es lo contrario de lo observado. **No es mejor que M43 ni que M30.** Queda como laboratorio.

| Enunciado | Tipo | Confianza |
|---|---|---|
| Supercuerda a la derecha, una operación, giro (1, 1, 2)/6 solo a la derecha | IMPUESTO | – |
| Nada girado bajo cero (Cero) | **IMPUESTO**; ninguna causa conocida en el paso 3 | – |
| Hay cuerdas con todo eso y tres familias | **DEDUCIDO** | *código, dos programas* |
| Si Cero es estricto, color y débil separados no caben en las redes pequeñas (h ≤ 6) | **DEDUCIDO** | *cuenta exacta sobre una premisa numérica* |
| Con Cero y B, k_Y ≥ 7/3 en N(E6⁴) − A2 | DEDUCIDO | *lista completa de esa red* |
| Con Cero y B, k_Y ≥ 7/3 siempre | **no sé** | quedan redes sin mirar. Sin B es falso: M53 tiene 5/3 |
| Tres familias; el up más pesado es mucho más pesado que los down | OBSERVADO | medido |

## 2. El paso clave de B, revisado a mano

Hipótesis, todas: supercuerda a la derecha; una sola operación; el giro derecho conserva una carga de cada clase; las cargas de la izquierda no se mueven, solo reciben una fase; el orden que se cuenta es **el del giro derecho sobre las coordenadas**.

1. Sea N la red de los momentos puramente derechos en los planos que giran. Si (izquierda, derecha) es un estado, también lo es (izquierda, derecha girada). La resta es (0, derecha − girada). Está en N.
2. Entonces 1 − g lleva la red dual N* dentro de N. El número de clases de N divide a det(1 − g).
3. Dos planos con 1/6: cada plano da 2 − 2 cos 60° = 1. El determinante es 1 × 1 = 1. N tendría que ser par, de rango 4 y de una sola clase. Esas redes piden rango 8, 16, 24… **No existe.**
4. (1, 1, 2)/6: 1 × 1 × 3 = 3. La red es E6. **Existe.**
5. (1, 2, 3)/6: 1 × 3 × 4 = 12. Cabe, por ejemplo, en A5 + A1.

| Orden del giro derecho | Dos planos (D = 6) | Tres planos (D = 4) |
|---|---|---|
| 2 | det 16, cabe | – |
| 3 | det 9, cabe | (1, 1, 1): 27 |
| 4 | det 4, cabe | (1, 1, 2): 16 |
| 5 | – | – |
| **6** | **det 1, no hay red** | (1, 1, 2): 3; (1, 2, 3): 12 |
| 7 | – | (1, 2, 4): 7 |
| 8 | – | (1, 2, 5): 4; (1, 3, 4): 8 |
| 12 | – | (1, 4, 7): 3; (1, 5, 6): 4 |

«Cabe» quiere decir que el determinante lo permite. **El paso es correcto.** Un aviso: si la operación tiene orden 2 × 3 pero el giro derecho solo orden 3, D = 6 vuelve a caber. La frase tiene que decir «el giro derecho».

## 3. Los peldaños en las listas

| Red (menos un A2) | Desplazamientos | n = 0 | n = 1 | n más frecuente | Con n = 0 y tres familias |
|---|---|---|---|---|---|
| E8 × E8 × E6 (sin quitar nada) | 1 137 | 12 | 111 | 3 | 0 |
| **N(E6⁴)** | 15 906 | **18** | 437 | 3 | **3** |
| N(D4⁶) | 152 123 | 0 | 395 | 3 | 0 |
| N(A2¹²) | 195 838 | 0 | 11 | 3 | 0 |
| N(A5⁴D4), SU(5) oculto | 248 655 | 0 | 0 | 3 | 0 |
| N(A5⁴D4), SU(6) oculto | 49 842 | 0 | 0 | 3 | 0 |
| N(A5⁴D4), SU(4) oculto | 752 701 | 0 | 3 | 3 | 0 |
| N(A4⁶), SU(5) oculto | 634 316 | 0 | 0 | 3 | 0 |

Las cuatro primeras son completas dentro de su condición: color y débil sin romper, y en la primera todos. Las cuatro últimas piden además el grupo oculto que se indica. *Niveles exactos. En 90 desplazamientos al azar, la profundidad del balance coincide con la de `core_replace.py`.*

**Las tres con n = 0:**

| V | k_Y | Fuerzas | Fuerzas no abelianas, con las nuestras | D = 0 con los campos neutros |
|---|---|---|---|---|
| **(22, 22, 126, 15, 15)** | **7/3** | 48 | SU(3)³ × SU(2)⁴ | sí |
| (22, 47, 138, 9, 14) | 8/3 | 56 | SU(3)⁵ × SU(2)² | sí; quedan estados fraccionarios sueltos |
| (22, 124, 138, 4, 20) | 10/3 | 60 | SU(3)⁵ × SU(2)⁴ | sí |

Sus búsquedas de hipercarga no se cortaron, así que 7/3 es el mínimo de esa red. En la segunda, 8/3 es el punto más corto de una familia con dos direcciones libres.

**Con n = 1 y tres familias: 136.** Son 129 en N(E6⁴) y 7 en N(D4⁶). En N(E6⁴), 27 tienen k_Y = 5/3, y las 27 dan masa a primer orden a algún up. Cinco de ellas no dejan cargas fraccionarias sueltas, y en las cinco pesan dos up iguales. *En 31 elecciones de color y débil de esa lista la búsqueda de hipercargas se cortó.*

**Con n = 2, k_Y ≤ 5/3, up a primer orden y sin fracciones sueltas: 91.** Son 49, 22, 7, 3 y 10 en E6⁴, D4⁶, A2¹², A5⁴D4 con SU(5) y A4⁶. **En 22 pesa un solo up.** No he hecho este recuento en las otras dos listas de A5⁴D4.

## 4. ¿Cuántas fuerzas piden las familias, y cuántas deja Cero?

**La regla.** El número de fuerzas es una suma exacta:

        fuerzas = 18 + lo que añade cada estado izquierdo bajo cero

Cada estado añade algo positivo. El 18 y la idea son de `core-least` y `core-rank`. Aquí doy la tabla completa de lo que añade cada uno y la compruebo **en los 2 050 519 desplazamientos, sin un fallo**. Los valores salen de una serie calculada con error menor que 0,00001. La comprobación usa fracciones exactas.

**El argumento.**

1. En la clase sin girar siempre hay algunos estados bajo cero, con un momento derecho. Se cuentan sin hacer listas. Una red de Niemeier con número de Coxeter h, al quitarle un A2, tiene **2 × (h − 3)**.
2. Cada uno añade 5/3 o 4/3 fuerzas.
3. Si ninguna clase girada tiene nada bajo cero, ni siquiera con momento derecho, no hay más sumandos. Entonces

        fuerzas ≤ 18 + 2 × (h − 3) × 5/3

4. Rango 22 da 22 fuerzas. Un color separado añade 6 y una fuerza débil separada, 2. **Hacen falta 22 + 6 + 2 = 30.**

| h | Redes | Tope de fuerzas | ¿Caben 30? |
|---|---|---|---|
| 3 | A2¹² | 18 | no |
| 5 | A4⁶ | 24,7 | no |
| 6 | D4⁶, A5⁴D4 | 28 | **no** |
| 7 | A6⁴ | 31,3 | por número, sí |
| 12 | E6⁴ | 48 | sí, y la cuerda de k_Y = 7/3 lo llena |
| 30 | E8³ | 108 | sí |

**Entonces la respuesta es doble.** En las redes donde han salido M43 (h = 6), M46 y M47 (h = 5), Cero estricto y nuestras fuerzas **se excluyen**. En N(E6⁴) no. Tres familias con color y débil piden 30 fuerzas, no más: el número de fuerzas por sí solo no prohíbe k_Y ≤ 5/3.

*Límites del argumento.* Si se permite que la clase g³ baje de cero con momento derecho, el tope no vale. En D4⁶ y A2¹² la lista completa dice que tampoco así hay n = 0. En A5⁴D4 y A4⁶ solo lo dicen las listas parciales. **No tengo un argumento para k_Y ≥ 7/3.** Solo tengo la lista de N(E6⁴).

## 5. Las cuatro que «casi» llegaban

`core-replace` vio cuatro cuerdas a un solo peldaño de Cero. **En realidad están a dos.** El balance suma los estados de cada clase con signos. En esas cuatro, la clase del tercio tiene estados en −1/3 con signo + y con signo −, en igual número:

| Red | V | Estados en −1/3, clase del tercio | n en el balance | n real |
|---|---|---|---|---|
| D4⁶ | (18, 3, 14, 75, 56, 2) | 2 − 2 = 0 | 1 | **2** |
| A5⁴D4 | (35, 3, 377, 55, 3) | 3 − 3 = 0 | 1 | **2** |
| A2¹² | (0, 5, 2, 10, 10, 10, 16, 15, 27, 6, 3) | 2 − 2 = 0 | 1 | **2** |
| A4⁶ | (8, 0, 66, 51, 100, 5) | 2 − 2 = 0 | 1 | **2** |

El balance no los ve, pero las cuerdas giradas están ahí. Para Cero hay que contar estados, no la suma con signos.

**La mejor de las cuatro es la de A5⁴D4,** con k_Y = 1,56:

- **Familias:** tres netas, sin Q ni u espejo. Dos Q están en la clase del tercio y una en la del signo.
- **Fuerzas:** 58 en total. Ocultas, SU(5) × SU(3) × SU(2).
- **Balance:** 1 + 1 = 2 en la suma con signos.
- **D = 0:** sí, con los campos neutros. Todas las parejas extra pueden pesar.
- **Unión de las tres fuerzas:** posible hasta m_S ≈ 10¹³ GeV, si la masa de cada pareja es libre.
- **Falla, primero:** quedan cargas fraccionarias que ninguna fuerza oculta encierra. Después, ningún up pesa a primer orden: hace falta un valor neutro. Y u d d está permitido a primer orden si no se impone una de sus 256 paridades de materia.

**¿Mejor que M43 y M30?** Que M30, en hipercarga y en fuerzas con masas libres, sí. Como candidata, no: le falta el top a primer orden y le sobran las fracciones. M43 sigue delante.

## 6. La cuerda (22, 22, 126, 15, 15)

| | Esta | M43 | M30 |
|---|---|---|---|
| n | **0** | 4 | 3 |
| k_Y | 7/3 | **5/3** | 3 |
| Fuerzas | 48 | no contado aquí | 118 |
| Parejas extra Q, u, d, e | 0, 0, 3, 3 | 1, 1, 2, 1 | 2, 7, 13, 28 |
| Up pesados a primer orden | **0** | 2 iguales | **1** |
| Down pesados a primer orden | 3; con un solo Higgs, 2 | ver `guarded-build` | 1 |
| Paridades de materia | **0** | 384 | 34 |
| Mayor m_S, masas extra libres | **10⁴ GeV** | cerca de 10¹⁰, con masas del vacío | fallan con las del vacío |

*Las columnas de M43 y M30 vienen de sus informes y no son comparaciones con el mismo método.*

**Lo que tiene de bueno.**

- Las tres Q vienen de la clase sin girar, **una por cada plano interno**. Los tres u vienen de la clase del tercio.
- Es muy pobre en materia extra: ninguna Q ni u de más.
- Las cargas fraccionarias se pueden encerrar con SU(2) × SU(2) × SU(3) ocultos.
- D = 0 tiene solución, todas las parejas extra pueden pesar y no queda ningún U(1) de más si se encienden todos los neutros.
- Q Q Q L no aparece con hasta cuatro valores neutros. u u d e pide cuatro.

**Lo que falla, por orden.**

1. El top no pesa a primer orden y tres down sí.
2. No hay paridad de materia. Q L d está permitido a primer orden y u d d con tres valores. Juntos rompen el protón. *No he calculado el ritmo.*
3. Las tres fuerzas solo se juntan con las supercompañeras por debajo de unos 10 TeV, aun con todas las masas libres.
4. F = 0 no está mirado.

**Lo que no cumple de la versión A.** A pide además **Peldaño**: que al repetir la operación salga el signo solo. Aquí no hay ese signo, porque hay supersimetría. Lo que se une es Cero con la versión B.

## 7. Impuesto, observado, deducido

| Paso | Impuesto | Observado | Deducido | Contraejemplo |
|---|---|---|---|---|
| 1. 24 ÷ 1 = 24 | cuerda bosónica | – | D = 26 | – |
| 2. 24 ÷ (1 + 2) = 8 | supercuerda a la derecha | electrones | D = 10 | – |
| 3. 24 ÷ [(1 + 2) × (1 + 3)] = 2 | una operación, todo gira, Carga, Fase, 2 × 3 a la derecha | hay espacio | **D = 4**; con Cero además, el sitio se llena | sin Fase, D = 6 (T⁴/Z₆) |
| Cero junto con B | Cero | tres familias, color y débil separados | existe; pide h ≥ 7 si es estricto | a «A y B se excluyen»: V = (22, 22, 126, 15, 15) |
| Cero en nuestro mundo | – | un up mucho más pesado que los down | no lo da ninguna de las tres | a «Cero es necesario»: M30 y M43 |

**Qué recomiendo.** Enunciar la ley con la versión B. Decir que Cero es **compatible** con ella y que con las dos juntas el sitio se llena. No usar Cero para elegir la cuerda de nuestro universo. Tampoco retirarlo como falso.

## 8. Correcciones y límites

- **A `core-replace`, sección 6:** en E8 × E8 × E6 con giro solo a la derecha hay 12 cuerdas con n = 0, no dos. Aquella cuenta usaba un único elemento de E6. Tienen entre 100 y 140 fuerzas. Seis cumplen además Cero estricto.
- **A `core-replace`, secciones 2 y 5:** las cuatro de «n = 1» tienen n = 2. Y su tabla decía 17/3 como hipercarga más baja con Cero y tres familias. Con giro solo a la derecha es 7/3; en las hijas de M50, 5/3 (`core-hyper`).
- **A la pregunta abierta de `core-chain`:** «Cero, tres familias y k_Y ≤ 5/3» la responde `core-hyper` con M53, que no cumple B. Pidiendo también B sigue sin ejemplo. Queda descartada solo para N(E6⁴), N(D4⁶) y N(A2¹²) menos un A2, y E8 × E8 × E6, con un desplazamiento y nivel 1.
- El número n depende de la forma de escribir la cuerda (`core-invariant`). «Hay una escritura con n = 0» no depende.
- **Redes no miradas** con h ≥ 7: A6⁴, A7²D5², A8³, A9²D6, D6⁴, A11D7E6 y mayores. Ahí Cero no está excluido y no sé qué k_Y dan.
- Fuerzas a un lazo, sin umbrales. Hipercargas hasta k_Y = 6 para n = 0 y 1, y hasta 5/3 para n = 2.
- El programa que rehízo los niveles es distinto del de `core_replace.py`. Las tres familias de las tres cuerdas las dan dos programas anteriores, `sixth_susy_scan.py` y `sixth_lattices_scan.cpp`.
- No he buscado en la literatura si estas cuerdas están publicadas. No digo que sean nuevas.
- Ejecutado: `core_depths.py` en sus cinco partes, 90 comparaciones de profundidades y `ruff`. Ni pytest ni Lean. Ninguna red nueva. Las listas de desplazamientos son las ya hechas; la cabecera del programa dice cómo rehacerlas.

## 9. Registro propuesto

| ID | Título | Estado |
|---|---|---|
| R11620 | Right-only turn that keeps one supercharge of each kind: classes of the pure right lattice divide det(1 - g); det 1 for (1,1)/6 excludes D = 6 at right order six; table for orders 2 to 12 | symbolic, recheck of R11604 and R11605 |
| R11621 | The order in R11604 must be the order of the right turn on the coordinates; total order six with right order three leaves D = 6 open | symbolic; example R11080 |
| R11622 | Steps below zero n of 2050519 stored shifts with the right-only turn (1,1,2)/6 on eight lists; n = 0 in 12 of E8 x E8 x E6 and 18 of N(E6^4)-A2, none in the other six lists | numerical, exact levels |
| R11623 | Three strings on N(E6^4)-A2 have nothing turned below zero, a right-only turn, three net families and separate colour and weak force; k_Y = 7/3, 8/3, 10/3 | numerical, two programs |
| R11624 | With nothing turned below zero the smallest k_Y with three families on N(E6^4)-A2 is 7/3 | numerical, complete list, searches not cut |
| R11625 | Table of the forces added by one left state below zero for the 108 charge classes; forces = 18 + sum holds on all 2050519 shifts | numerical series to 1e-5; exact check by counting |
| R11626 | A Niemeier lattice of Coxeter number h minus an A2 has 2 (h - 3) unturned left vectors of norm 4/3 | symbolic |
| R11627 | Nothing turned below zero, even with right momentum: forces at most 18 + (10/3)(h - 3); separate colour and weak force need 30, so h at least 7 | symbolic from R11625 and R11626 |
| R11628 | The string (22,22,126,15,15): 48 forces, equal to that bound; one Q from each internal plane, no extra Q or u pairs, D = 0 solvable | numerical |
| R11629 | The same string has no first-order up mass (three neutral values at least), rank three for down quarks, no matter parity, and its forces meet only for m_S up to about 1e4 GeV with free masses | numerical, one loop |
| R11630 | The four strings of R11602 with one step in the balance have two: states at -1/3 in class g^2 cancel by sign | numerical, exact levels |
| R11631 | With n = 1 there are 136 three-family shifts in the lists; k_Y = 5/3 occurs; without loose fractions all five with k_Y = 5/3 have two equal heavy up quarks | numerical; 31 searches cut on N(E6^4)-A2 |
| R11632 | With n = 2, k_Y at most 5/3, a first-order up mass and no loose fractions: 91 shifts in five lists, 22 with one heavy up | numerical |
| R11633 | Recommended use: 'nothing turned below zero' is compatible with R11604 but is not a filter for our universe | verdict |

R11634 a R11639 quedan libres.

**Mapa.** V (22, 22, 126, 15, 15), M54 si está libre: **laboratorio**; une las dos versiones, pero sin top ni paridad de materia. M43 y M30: candidatas, sin cambio.

**Siguiente paso.** Buscar n = 0 directamente en las redes con h entre 7 y 12 que faltan, sin hacer la lista entera. La condición obliga a que V esté lejos de todos los puntos de la red, así que hay muy pocos: 18 de 15 906 en N(E6⁴). Si alguna da k_Y ≤ 5/3 con un up pesado, Cero vuelve a ser una guía. Si no, se queda como caso límite de la versión B, y la vía de Cero es la de M53.

## Nota al integrar (30 de diciembre, integración 66)

- Se han repetido `hand` y `series`: misma salida. El recuento de las listas y las búsquedas de familias no se han repetido.
- **Corrección de una suma.** Las ocho listas de la sección 3 suman **2 050 518** desplazamientos, no 2 050 519. El registro lleva el número corregido.
- M53 está apartada desde `core-m53`: conserva una fuerza B − L sin masa (R11644). Su 5/3 sigue siendo cierto.

## Nota al integrar (30 de diciembre, integración 67)

- **CORRECCIÓN (`core-steps`, R11746).** El giro (1, 5, 6)/12 de la tabla del orden 12 no cabe girando solo a la derecha: su cuadrado es (1, 5, 0)/6. La conclusión no cambia.
- M54 se queda sin fuerzas de más sobre la materia con D = 0 entero (`core-forces`, R11726).
