**Decisión de la construcción en 4D:** la próxima cuerda debe buscarse con **k_Y entre 1,05 y 1,4**, y ya no con 5/3. Ese intervalo existe en nuestras listas y la mejor cuerda encontrada (M39, k_Y = 7/5) pasa a ser **candidata**. No es todavía la base: con valores concretos sus fuerzas solo se encuentran si m_S ≲ 10⁷ GeV.

# Qué hipercarga necesita la próxima cuerda (R10500–R10519)

> **Nota (integración 57, 29 de diciembre de 2026).** **Condición que faltaba.** El k_Y de 1,05 a 1,40 vale si **todas** las supercompañeras pesan lo mismo. Con gauginos a 3 TeV y las parejas atadas a cargas independientes sale de 1,60 a 1,70 (R10602, [mass-relation.md](mass-relation.md)). El primer valor de cada masa llevaba un factor 0,317·g que no le toca, y **todas las masas salían 4,4 veces pequeñas** (R10641, `first_value.py`). Las cuentas de M39 no se han repetido: está apartada por otro motivo.

> **Nota (integración 56, 29 de diciembre de 2026).** Registrado como R10500 a R10507. Repetido `low_ky_rule.py`: mismos datos. **Corregido por [low-ky-2.md](low-ky-2.md):** (1) «las fuerzas de M39 solo se encuentran si m_S ≲ 10⁷ GeV» vale si todas las supercompañeras pesan lo mismo; con gauginos a 3 TeV llegan a 10¹⁰ GeV, y entonces el k_Y que no pide ayuda sube a 1,44–1,46 (R10541, R10543). (2) No hace falta un campo neutro con |B−L| = 2: basta que las cargas permitan (L H_u)². (3) **M39 queda apartada** (R10540). Que falten B−L y Majorana en 255 de 255 paridades es de estas tres redes: en N(A4⁶) hay tres cuerdas que las tienen (R10544).

Fecha: 29-12-2026. Comentario de inicio en #857. k_Y es el número que dice cuánto pesa la hipercarga frente a las otras dos fuerzas al nivel de la cuerda (en SU(5) vale 5/3). m_S es la masa de las supercompañeras. «Desajuste» es el mayor error en 1/α de las tres fuerzas; el límite que usamos es 0,5.

## 1. Resultado, empezando por lo que falla

1. **Con masas concretas, M39 falla para m_S ≥ 10⁹ GeV.** El mejor conjunto de valores que cumple D = 0 da un desajuste de 0,00 a 3 TeV, 0,01 a 10⁵ GeV, 0,46 a 10⁷, 0,92 a 10⁹ y 1,18 a 10¹⁰. Para ello cada masa puede moverse un factor 10. Con un factor 3 ya falla a 3 TeV (1,09) (numerical).
2. **Queda un U(1) de más: B−L.** En las 255 paridades de materia con D = 0 (25 hipercargas) sobra sin romper justo B−L, y los neutrinos no reciben masa de Majorana (numerical).
3. **M39 deja cargas fraccionarias sueltas.** Tiene 62 estados fraccionarios sin carga oculta; ninguna fuerza oculta puede confinarlos.
4. **Lo que mejora.** M39 tiene k_Y = 7/5, tres familias, D = 0, todas las parejas con masa permitida por las cargas, y los términos del top, de otro quark u, de un quark d y de un leptón encendidos a la vez. A 10¹⁰ GeV, con la misma cota optimista, el desajuste baja de 4,3 (M33, k_Y = 5/3) a 0,5.
5. **4/3 no aparece** en estas listas. El mínimo con top cúbico es 29/21 = 1,381.

## 2. Impuesto, deducido, contraejemplo

| Pieza | Estado | Contraejemplo o límite |
|---|---|---|
| Giro supersimétrico (1/6,1/6,1/3), retículos Niemeier menos A2, color y débil de nivel uno | IMPUESTO | – |
| k_Y < 1,665 en la búsqueda | IMPUESTO | en N(E6⁴) no sale ninguna |
| Paridad de materia | IMPUESTO | sin ella B−L sí puede romperse |
| k_Y ≥ 1 a nivel uno | DEDUCIDO (apartado 4) | 7/6 existe en otra clase (R721) |
| k_Y ≈ 1,40–1,29 sin parejas | DEDUCIDO (un bucle) | con parejas baja |
| B−L sin romper | OBSERVADO en 255 de 255 | no hay demostración |
| Top fuera de los Higgs pesados en M39 | DEDUCIDO (programa entero) | F = 0 completo sin resolver |

## 3. Paso 1: el k_Y que hace encontrarse las fuerzas

Un bucle, sin umbrales, escala de cuerda M = 5,27·10¹⁷·g GeV, un par de Higgs ligero (numerical):

| m_S (GeV) | 3·10³ | 10⁵ | 10⁷ | 10⁸ | 10⁹ | 10¹⁰ | 10¹¹ | 10¹² |
|---|---|---|---|---|---|---|---|---|
| k_Y sin parejas | 1,40 | 1,37 | 1,34 | 1,33 | 1,32 | 1,31 | 1,30 | 1,29 |
| 1/α en la cuerda | 27,0 | 29,3 | 32,3 | 33,8 | 35,3 | 36,8 | 38,2 | 39,7 |
| 1/α₂ − 1/α₃ que queda | −1,7 | −1,5 | −1,4 | −1,3 | −1,2 | −1,2 | −1,1 | −1,0 |

- **Incertidumbre:** ±0,05 a 3 TeV y ±0,034 a 10¹² GeV, si cada 1/α se mueve 0,5.
- **k_Y no lo arregla todo.** La última fila no depende de k_Y. Sin parejas siguen faltando entre 1 y 1,7 unidades entre la fuerza débil y la fuerte. Hace falta alguna pareja con color.
- **Con parejas el valor baja.** Con el contenido de M39 y la cota optimista de masas pide 1,24 (3 TeV), 1,18 (10¹⁰) y 1,16 (10¹²). Con las masas del conjunto concreto X ≥ 1, sin factor libre, el mejor valor es 1,05–1,10 para cualquier m_S, con desajuste 0,4.

De ahí el intervalo 1,05–1,4. El extremo bajo corresponde a muchas parejas ligeras y el alto a ninguna.

## 4. Paso 2: el mínimo a nivel uno

El electrón e^c no tiene color ni carga débil, y su hipercarga es 1. Su peso en el lado izquierdo es Y²/k_Y y no puede pasar de 1 en un estado sin masa, así que **k_Y ≥ 1** (symbolic, una línea). En SU(5) ese peso es 3/5. Los quarks u piden solo k_Y ≥ 2/3.

Del registro, sin rehacer:

- Si todas las cargas del retículo son las del Modelo Estándar, k_Y = 5/3 + 4m (R720). Bajar de 5/3 exige cargas fraccionarias.
- Tres familias no fuerzan 5/3: hay un caso con 7/6 (R721), que refutó la conjetura R623.
- Si una fuerza oculta confina todas las fracciones, k_Y = −7/3 − 4h más un múltiplo de 4, donde h es el peso del centro oculto (R730). Con SU(3)×SU(3)×SU(5), h = 16/15 y sale 7/5. El factor 5 abre ese valor, que no está en la lista 4/3, 3/2, 5/3 de centros hechos con 2 y 3.
- El Modelo Estándar solo pide ≈ 1,26–1,34 (R371).

No se cita bibliografía: no se ha abierto ninguna sobre k_Y < 5/3.

## 5. Paso 3: qué se cortaba y qué sale ahora

**Las búsquedas anteriores sí tiraban valores bajos.** Las salidas ya contenían hipercargas aisladas desde 1,40. Se perdían después, en los filtros «sin carga fraccionaria suelta» y «un solo u pesado». Las familias de hipercargas con una dirección libre no se guardaban nunca, y entre 516 y 953 elecciones quedaban cortadas por el límite de la búsqueda.

La nueva búsqueda guarda las familias en su punto más corto. **Ninguna quedó cortada con k_Y < 1,665** (numerical):

| Lista | Hipercargas con top cúbico | Menor k_Y | Sin exigir top cúbico |
|---|---|---|---|
| N(A5⁴D4) − A2 | 55 | 1,381 | 109 |
| N(D4⁶) − A2 | 65 | 1,394 | 110 |
| N(A2¹²) − A2 | 59 | 1,450 | 157 |
| N(E6⁴) − A2 | 0 | 5/3 | 0 |

**4/3 no sale ni aislado ni dentro de una familia**, porque el punto más corto de todas está en 1,381 o más. No es una imposibilidad general: solo vale para estas cuatro listas y con tres familias.

**3/2 sale en cinco cuerdas y ninguna sirve** (numerical):

| Cuerda con k_Y = 3/2 | Top cúbico | Qué falla primero |
|---|---|---|
| (18,3,8,72,93,3) en N(D4⁶) | sí | D = 0 posible, pero 14 parejas no reciben masa nunca |
| (18,0,123,78,19,1) en N(D4⁶) | sí | D = 0 sin solución |
| (0,5,5,5,10,10,9,6,0,6,0) en N(A2¹²) | sí | D = 0 sin solución |
| (18,8,64,39,41,1) en N(D4⁶) | no | D = 0 sin solución |
| (30,1,115,92,18) en N(A5⁴D4) | no | D = 0 sin solución |

**Límite:** esta tabla recoge las hipercargas aisladas y el punto más corto de cada familia. Una familia también pasa por 3/2 en puntos más largos. En ellos solo se buscó si todas las fracciones se pueden confinar (búsqueda completa, ninguna con 3/2). No se probó D = 0 allí.

## 6. Paso 4: pruebas baratas

De las filas con top cúbico y D = 0 posible, todas las parejas pueden ser masivas en 9 de N(A5⁴D4) y 29 de N(A2¹²). Las fuerzas con masas **libres** se encuentran a 10⁹ GeV en las 9 primeras y en 1 de las otras. Con masas por órdenes:

| Cuerda | k_Y | Desajuste a 3 TeV / 10¹⁰ GeV (cota optimista) | Qué falla |
|---|---|---|---|
| **M39**, V = (29,1,289,338,17) | 7/5 | 0,0 / 0,5 | valores concretos, B−L, fracciones sueltas |
| **M40**, V = (32,2,55,44,3) | 7/5 | 6,2 / 2,2 | tres dobletes de carga fraccionaria se quedan en m_S |
| (41,3,295,15,12) | 67/45 | 0,0 / 1,1 | sin top cúbico |
| (34,1,238,327,12) | 89/57 | 1,1 / 2,9 | fuerzas |
| (0,5,2,10,2,10,16,21,3,0,15) en N(A2¹²) | 14/9 | 1,5 / 3,4 | fuerzas |
| (32,2,8,288,1) | 47/30 | 1,0–3,1 | dos parejas sin masa |
| M33, control | 5/3 | 2,2 / 4,3 | fuerzas |

La cota optimista enciende todos los campos al tamaño máximo (0,56 por valor) y deja un factor 10 a cada masa. No es un vacío.

**M40** es la única con top cúbico y todas las fracciones confinables. Con las masas de sus tres parejas (1,2) de carga ±1/6 libres pasaría, pero ningún término del superpotencial se las da.

### M39 en detalle

SU(5)×SU(4) oculto se mantiene entero; SU(2) oculto se rompe. Dieciséis paridades cumplen D = 0 y dan el mismo resultado, salvo que el quark d usa el campo 111 o su compañero 112.

- **Top:** hay dos términos sin ningún valor, pero usan el Higgs 211, que es el más pesado. El Higgs ligero natural es el 82. Con él hay dos quarks u con un solo valor cada uno (campos 29 o 30, y 195 o 196). El top no sale con acoplo g, sino g por un valor.
- **Todo encendido a la vez:** un programa entero halla conjuntos de 10 a 29 campos con D = 0, sin ecuaciones F cúbicas de un solo término, con esos Yukawas, un d, un leptón y los tres Higgs pesados masivos.
- **Protón:** el término uude está permitido con un solo valor en 4 de 81 combinaciones. QQQL no aparece hasta tres valores.
- **Fuerzas con el tamaño real de cada valor** (factor 10 libre, coeficientes 1):

| Conjunto | 3 TeV | 10⁵ | 10⁷ | 10⁹ | 10¹⁰ |
|---|---|---|---|---|---|
| Todos iguales al máximo (cota) | 0,00 | 0,00 | 0,00 | 0,37 | 0,58 |
| X ≥ 2 (28 campos) | 0,00 | 0,01 | **0,46** | 0,92 | 1,18 |
| X ≥ 1 (29 campos) | 0,17 | 0,52 | 1,00 | 1,47 | 1,68 |
| Menos campos (10) | 2,04 | 2,39 | 2,86 | 3,32 | 3,54 |

X es el cuadrado del valor en las unidades de D = 0. Como referencia, los conjuntos concretos de M33 daban de 6,3 a 11,9 a 10¹⁰ GeV con el mismo factor 10. La mejora es real, aunque no basta para m_S alta.

### El U(1) B−L

En los conjuntos con paridad, los neutros impares tienen |B−L| = 1 y los pares 0 (en un solo caso, además, 8,5). Falta un neutro con |B−L| = 2, que rompería B−L conservando la paridad. La salida conocida es que un neutrino derecho tome valor a m_S. Eso rompe la paridad y reabre desintegraciones del protón cuyo tamaño no se ha calculado (idea, *heuristic*).

## 7. Libro de cuentas de M39

- **Elegidos:** retículo, V, dirección de Y, paridad, m_S, los tamaños de 10 a 29 valores y un factor por cada grupo de parejas.
- **Reproducidos:** ninguno como predicción. Las tres familias y las cargas conocidas se piden en la búsqueda. Las tres fuerzas dentro de 0,5 hasta 10⁷ GeV tampoco cuentan: hay más números elegidos que medidos.
- **Reservados:** ninguno. No se ha hecho ningún sorteo.

## 8. Correcciones y límites

- **Corrección a `sixth-lattices`:** su lista no era completa por debajo de 5/3, por los dos filtros y las familias omitidas del apartado 5.
- **Corrección propia:** la primera cuenta de U(1) tomaba por enteros grupos ocultos rotos y no veía B−L. Se rehizo todo. `low_ky_confined.py` conserva la cuenta antigua, avisada en el código, y su número de U(1) no se usa.
- Un bucle, sin umbrales de la cuerda. Coeficientes 1. Donde no hay término hasta tres valores se supone que aparece con cuatro.
- D = 0 se exige en las cargas de Cartan. F = 0 no se ha resuelto. No hay vacío.
- La escala débil (término μ del Higgs 82, que aparece con tres valores) no sale sola.
- No se ha ejecutado pytest ni Lean. Solo `ruff` y los programas citados.

## 9. Títulos propuestos para el registro

- **R10500** (numerical): One-loop k_Y that lets the gauge couplings meet at the string scale without extra pairs falls from 1.40 (m_S = 3 TeV) to 1.29 (1e12 GeV), error 0.03-0.05; the alpha_2 - alpha_3 gap of 1.0-1.7 in 1/alpha is independent of k_Y and needs coloured pairs.
- **R10501** (symbolic): At level one a massless e^c forces k_Y >= 1.
- **R10502** (numerical): Supersymmetric (1/6,1/6,1/3) twist on Niemeier minus A2: uncut search for k_Y < 1.665 with three families and a cubic up mass gives 55, 65, 59, 0 hypercharges on A5^4 D4, D4^6, A2^12, E6^4; least 29/21, 46/33, 1.450; 4/3 absent.
- **R10503** (numerical): Only one of these strings with a cubic up mass (M40, k_Y = 7/5) has all fractional charges confinable, and three of its pairs get no superpotential mass; the forces then miss by 0.9-6.2.
- **R10504** (numerical): In all 255 matter parities with D = 0 found for 25 hypercharges below 5/3, B - L stays unbroken and Majorana masses vanish.
- **R10505** (numerical): M39 (V = (29,1,289,338,17), k_Y = 7/5) has sets with D = 0, no lone cubic F term and top, second up, down and lepton Yukawa terms on, hidden SU(5) x SU(4) whole, all pairs massive by charges.
- **R10506** (numerical): With value sizes fixed by D = 0 and a factor 10 per mass, the best M39 set found meets the forces within 0.5 only for m_S up to about 1e7 GeV; these masses prefer k_Y = 1.05-1.10.

- **R10507** (numerical): k_Y = 3/2 occurs as an isolated or shortest hypercharge in five strings of these lists; four have no D = 0 solution and the fifth leaves 14 pairs massless at every order.

Quedan libres R10508–R10519.

## 10. Siguiente paso exacto

1. **Buscar en la misma clase k_Y ≤ 1,4 con un neutro de |B−L| = 2** y D = 0. Son dos filtros sobre `low_ky_points.py` y `low_ky_pass.py`, antes de mirar masas. Conviene empezar por retículos aún no recorridos que contengan un factor A4 oculto, porque el 5 abre 7/5.
2. **En M39,** calcular el ritmo de desintegración del protón si un neutrino derecho toma valor a m_S ≈ 10⁵–10⁷ GeV. Si pasa, resolver F = 0 con el conjunto X ≥ 2. Si no, M39 se aparta.

**Datos:** `low_ky_rule.json`, `low_ky_strings.json`, `low_ky_orders.json`, `low_ky_m39.json`, `low_ky_points.json`. **Programas:** `low_ky_*.py`, y `sixth_lattices_scan.cpp` con argumentos nuevos opcionales.
