**Decisión del 4D que esta nota cambia:** la clase supersimétrica que sigue a la del giro (1/3, 1/3, 1/3) es la del giro (1/6, 1/6, 1/3) sobre N(E6⁴) menos un A2. Da una familia pesada por estructura, que era lo que faltaba. Todavía no da un universo: con todas las masas fijadas por el mismo vacío, las fuerzas no se juntan, y el protón no está protegido.

# SIXTH-SUSY: el giro (1/6, 1/6, 1/3) supersimétrico

> **Nota (integración 52, 29 de diciembre de 2026).** Registrado como R10020 a R10024. **S1 se llama M30 y S3, M31** en los demás textos: «S1» ya era el nombre de otra cuerda (un vacío de T3). Repetidas las comprobaciones de `sixth_susy_test.py`: mismos rangos, violación gauge 0. M30 y M31 tienen un E6 oculto puro, y eso impide que conserven exacta la simetría de orden 4 que protegería al Higgs y al protón (R10184, [target-symmetry.md](target-symmetry.md)).
>
> **Nota (integración 54, 29 de diciembre de 2026).** **Corregido (R10320, R10322, [m30-couplings.md](m30-couplings.md)):** «para cualquier dirección del Higgs» debe leerse «para una dirección **genérica**». En M30 el bottom y el tau usan dobletes distintos, y en S1a, S1b y S1c el bottom se queda sin masa hasta términos de cuatro campos. Además, la clase tiene una simetría R exacta de orden 3 que aquí no se contó (R10203); los órdenes de esta nota son cotas inferiores.

`opus-5.5-high` (Opus 5.6), 29 de diciembre de 2026. IDs R10020 a R10039. Rama `opus-5.5-high/sixth-susy`.

## 1. Resultado

**Lo que falla, primero.** Ninguna cuerda pasa todo a la vez. En los 34 vacíos limpios que probé, con las masas de todas las parejas extra calculadas a partir de los mismos valores neutros, las fuerzas fallan. El mejor falla en unas 2 a 3 unidades de 1/α en cada fuerza (el margen era 0,3). Además, el operador u u d e, que rompe el protón, está permitido sin ningún valor neutro.

**Lo que sale bien.** Hay cuerdas de tres familias donde la primera masa la recibe un solo quark up, sea cual sea la dirección del Higgs. Son cuatro casos, con nombres solo para esta nota:

| Caso | V (etiquetas) y w = 0 | k_Y | Masas a primer orden (up, down, leptón) | Grupo oculto | U(1) anómalo |
|---|---|---|---|---|---|
| S1 | (0, 23, 37, 3, 15) | 3 | (1, 1, 1) | SU(2)² × SU(4) × E6 | no |
| S2 | (3, 10, 23, 8, 23) | 11/3 | (1, 0, 1) | SU(2) × SU(5) × SO(10) | sí |
| S3 | (0, 18, 23, 8, 15) | 3 | (1, 0, 1) | SU(2)² × SU(4) × E6 | no |
| S4 | (3, 10, 105, 8, 8) | 11/3 | (1, 0, 0) | SU(2) × SU(5) × SO(10) | sí |

Las cuatro tienen tres familias netas, al menos una pareja Q espejo, Higgs sin masa y todas las cargas enteras. S1 es la mejor: top, b y tau, una sola vez cada uno.

### Impuesto y deducido

| Enunciado | Tipo | Confianza | Contraejemplo o límite |
|---|---|---|---|
| Giro (1/6, 1/6, 1/3), un generador, punto E6, sin giro izquierdo, dos redes izquierdas | IMPUESTO | – | Otras redes o más generadores no se han mirado |
| Tres familias netas, k_Y ≤ 11/3, Q espejo, Higgs, cargas enteras o confinables | IMPUESTO | – | – |
| Una paridad de materia de orden 2, elegida dentro de la simetría gauge exacta | IMPUESTO (1 entre 34 en S1) | – | Con otra paridad de S1 los rangos cambian, por ejemplo a (1, 2, 1) |
| E8 × E8 × E6 no da tres familias completas | DEDUCIDO | numérico, lista completa | – |
| Primera masa a un solo up, para toda dirección del Higgs, en S1 a S4 | DEDUCIDO | numérico, con signos exactos | Los acoplos U1U2U3 solos dan rango 2 o más |
| En S1 el top y el b pesados comparten el mismo doblete Q | DEDUCIDO | numérico | – |
| u d d, Q L d, L L e y L H_u prohibidos a todo orden entre familias | DEDUCIDO de la paridad | numérico | No prohíbe Q Q Q L ni u u d e |
| Q Q Q L con los dos Q ligeros de S1: no aparece con menos de 13 valores neutros | DEDUCIDO, regla exacta | numérico | Solo en los vacíos S1a y S1b |
| Las fuerzas se juntan si cada pareja extra tiene masa libre | DEDUCIDO | numérico, un lazo | Deja de valer cuando el vacío fija esas masas |
| El protón queda a salvo | **CONTRAEJEMPLO** | numérico | u u d e permitido con cero valores en S1 |

## 2. La idea, desde el principio

En la clase anterior los tres planos internos giran igual. Por eso las copias de cada quark eran iguales y charm y top salían con la misma masa. Aquí dos planos giran 1/6 y el tercero −1/3, así que un plano es distinto desde el principio.

Un acoplo de tres campos existe solo si se cumplen tres cuentas exactas: el momento izquierdo suma cero, el momento derecho suma cero y el momento H suma (1, 1, 1). Con esas cuentas solo quedan cuatro tipos: U1U2U3, T1T2T3, T2T2T2 y T3T3U3. Aquí U son los campos sin torcer, y T1, T2, T3 los de cada sector torcido.

En S1 los tres Q impares son dos sin torcer, uno por cada plano igual, y uno del sector T2. Solo el de T2 puede formar un acoplo de tres campos con u y con d. Ese es el quark pesado. En S2, S3 y S4 el up pesado usa un acoplo T3T3U: hay un único término.

## 3. Cuántas quedan en cada condición

Red N(E6⁴) menos un A2, contando V distintos:

| Condición | V |
|---|---|
| Admisibles con SU(3) × SU(2) | 15 906 |
| Tres Q netos | 6 503 |
| Tres familias netas completas | 2 592 |
| Con hipercarga aislada | 2 580 |
| Con Higgs sin masa | 2 575 |
| Con pareja Q espejo | 936 |
| Con k_Y ≤ 11/3 | 564 |

Desde aquí se cuentan soluciones, es decir, pares (V, hipercarga):

| Condición | Soluciones |
|---|---|
| k_Y ≤ 11/3, con lo anterior | 1 225 |
| Cargas enteras o confinables | 1 012 |
| D = 0 con campos neutros | 969 |
| Fuerzas, con cada masa extra libre | 583 |
| Algún up con masa a primer orden | 25 (20 espectros distintos) |
| Paridad de materia con D = 0 y todas las parejas con masa permitida | 12 |
| Un solo up, y como mucho un down y un leptón | los casos S1 a S4 |

En E8 × E8 × E6 hay 1 137 desplazamientos, 341 con SU(3) × SU(2), 35 con tres Q netos y ninguno con tres familias completas.

La condición que más quita al final es tener a la vez pareja Q espejo, fuerzas y un up pesado a primer orden: de 583 a 25.

**Lista incompleta en tres sitios.** En 949 V la búsqueda de hipercargas se cortó por tamaño. En 416 V hay hipercargas con direcciones libres, que no se han estudiado. En S2 y S4 se probaron 400 de 1 632 y de 2 432 paridades.

## 4. S1 por dentro

Hay 448 supercampos quirales, contando cada componente. Más allá de las tres familias quedan 2 parejas Q, 13 de tipo d, 7 de tipo u, 17 dobletes y 28 de tipo e. Son muchas parejas e, justo lo que convenía evitar.

**Vacío limpio.** Hay soluciones con D = 0 para todo el grupo, incluido el oculto, y con todas las F nulas término a término hasta los términos de cinco campos del superpotencial. Encienden unos 20 campos. Las F de seis campos o más no están resueltas. Por la regla de la casa **no cuento ninguno como vacío resuelto**.

**A qué orden recibe masa cada cosa.** La regla es exacta (carga izquierda, momento derecho con cambios de imagen y momento H), pero no da el tamaño del coeficiente.

| Cantidad | Vacío S1a | Vacío S1b |
|---|---|---|
| Top, b, tau | 0 valores | 0 valores |
| Up de los Q ligeros, con el mismo Higgs que da masa al top | 8 | 6 |
| Down de los Q ligeros, con el mismo Higgs que da masa al b | 7 | 4 |
| Up de los Q ligeros, si el Higgs ligero se mezcla con otros dobletes | 1 | 1 |
| Las dos parejas Q espejo | 2 y 11 | 5 y 9 |
| Las siete parejas d pares | cinco a 2; una a 6; una a 8 | cinco a 2; una a 7; una a 9 |
| μ de la pareja de Higgs más ligera | 6 | 6 |
| Q Q Q L con los Q ligeros | ninguno hasta 14 | 13 |
| (L H_u)², masa de neutrinos | 3 | 3 |

Todas las parejas extra reciben masa a algún orden. La separación entre la familia pesada y las otras dos es de estructura. En cambio, que el charm quede ligero depende de que el Higgs ligero no se mezcle: es una condición sobre el vacío, no una predicción.

**Fuerzas.** Dejando libres las masas, se juntan con 1/α entre 1 y 9,5. Con una sola pareja Q ligera y 1/α = 4, todas las parejas pueden quedar por encima de 8,5·10⁹ GeV. Al fijar las masas con los valores del propio vacío eso ya no ocurre:

| Caso | Vacíos probados | Mejor fallo en (α1, α2, α3), unidades de 1/α | Nota |
|---|---|---|---|
| S1 | 17 | (−2,2; 2,4; 3,2) | media de cuatro juegos de coeficientes; los tres mejores vacíos dan entre 5 y 6 de fallo total |
| S2 | 10 | (−15,7; −0,6; 7,3) | un solo juego |
| S3 | 7 | (−4,2; 5,2; 3,5) | un solo juego |
| S4 | 0 | – | no ajustado |

En estos puntos algunos tamaños X llegan a 1,9, por encima del límite de valores pequeños que yo quería (X menor que 1). En S1b apareció un punto con fallo menor, 1,8 en total. Dependía de una cancelación entre dos términos de tamaño supuesto y desaparecía al mover los valores una parte en cien mil. Lo descarté.

El fallo depende de coeficientes de tamaño uno que he supuesto, no calculado, para los términos de más de tres campos. Es un indicio serio, no una demostración. Al pedir también las masas ligeras, el ajuste empeora.

**Protón.** Q Q Q L está muy suprimido. Pero u u d e está permitido con cero valores. Además, dos parejas d pares quedan por debajo de las otras y se acoplan a u e con uno o dos valores. Busqué una simetría gauge exacta de orden 3 que lo prohíba. De los 20 espectros con un up pesado, recorrí enteros nueve, con S1 y S3 entre ellos. Solo dos tienen una que prohíba a la vez Q Q Q L y u u d e, y en ninguno de los dos convive con la paridad de materia. S1 y S3 no tienen ninguna. En los otros once, S2 y S4 incluidos, no se ha buscado, por tamaño.

## 5. Las otras tres

- **S2** da top y tau sin b, que es el orden natural de tamaños. Su U(1) anómalo fija la escala de los valores. Existen direcciones limpias con todos los tamaños X menores o iguales que 1. Pero en las diez siempre queda alguna pareja sin masa, y la hipercarga falla en unas 15 unidades.
- **S3** tiene solo 8 parejas d y 14 e, y da top y tau. Su mejor vacío falla en unas 5 unidades.
- **S4** solo da top. Es la que tiene menos parejas de color: 1 Q, 6 d y 2 u. No llegué a ajustar sus fuerzas con las masas fijadas.

## 6. Balance

**Elegido en S1:** la cuerda y la hipercarga (dos elecciones discretas en una lista), la paridad (1 de 34), el conjunto de campos encendidos, y entre 5 y 20 tamaños independientes de valores neutros, más 1/α.

**Reproducido por estructura:** tres familias netas, cargas enteras, y un solo up, un solo down y un solo leptón pesados. Medidas numéricas reproducidas: **ninguna**. Los ajustes de fuerzas usan de 6 a 21 números continuos contra 3 medidas y aun así fallan.

**Reservado, declarado antes de mirar:**

| Observable | Veredicto |
|---|---|
| 1. Masas a primer orden | (1, 1, 1) en S1; no depende de la dirección del Higgs |
| 2. Orden de las demás | b y tau de S1 a cero valores; los up ligeros, de 6 a 8 sin mezcla de Higgs y a 1 con ella |
| 3. Fuerzas | 1/α de 1 a 9,5 con masas libres; fallan con las masas fijadas |
| 4. D = 0 | tiene solución con campos neutros |
| 5. Acoplos peligrosos | u e ~d desde 0 valores; Q Q ~d desde 3; Q L d y u d d de familias, prohibidos |
| 6. μ | **no** está prohibido; la pareja de Higgs más ligera recibe masa con 6 valores |

**Las predicciones en papel.** P1 falló como estaba escrita: el triángulo sin torcer da rango 2 o más, y el rango uno viene de sectores torcidos. P2 falló: S1 tiene un up y un down pesados a la vez. P3 se cumple con masas libres y no con las del vacío. P4 se cumple en los vacíos de S1 que medí; en las demás no está medido.

## 7. Qué falta y siguiente paso

Faltan dos cosas concretas:

1. **Una simetría que prohíba u u d e.** El ingrediente que propongo añadir es un segundo generador, de orden 2 o 3, que respete la paridad de S1. Quitaría también parejas e, que estorban a las fuerzas.
2. **Los coeficientes de los términos de cuatro campos** en S1. Con ellos el fallo de las fuerzas dejaría de depender de un supuesto.

Siguiente paso exacto: sobre S1 y S3, listar todos los desplazamientos de orden 2 y 3 que conmutan con el giro, y contar en cada uno familias, parejas e y orden de u u d e. No cierro la clase.

## 8. Límites y correcciones

- k_Y = 3 da sen²θ = 1/4 en la escala de la cuerda, no 3/8. Las fuerzas necesitan parejas extra en escalas intermedias.
- Los puntos con 1/α cerca de 1 están en acoplo fuerte, y allí un lazo no es fiable.
- Los coeficientes de cuatro o más campos no están calculados. Los ajustes de fuerzas usan puntos de partida y coeficientes al azar, en número acotado; la lista de cuerdas, los rangos y los órdenes no usan ninguno.
- Corrección propia: una primera versión del ajuste volvía a sortear los coeficientes en cada evaluación. Sus números se descartaron. Los de esta nota usan coeficientes fijos.
- Mi búsqueda del mejor ajuste es local, desde muchos puntos de partida. Puede haber un punto mejor.
- Corrección propia: con masas libres, los primeros vacíos parecían juntar las fuerzas, pero pedían una pareja d a la masa del Z.

## 9. Comprobaciones hechas

| Comprobación | Resultado |
|---|---|
| Desplazamientos al azar contra la lista | 200 de 200 en cada red |
| Anomalías de hipercarga en S1 a S4 | menores que 10⁻¹² |
| Identidades gauge de los cúbicos con signos exactos | violación 0 en unas 500 a 670 por cuerda |
| Control positivo: cúbicos conocidos no nulos | aparecen los cuatro tipos permitidos |
| Orden exacto por programa entero contra enumeración directa | 128 de 128 en S1b, más 36 de 36 por cuerda |

Órdenes, desde `agents/opus-5.5-high/scripts` (la ruta de `LISTA.json` la produce `nosusy_e6_list.py scan`):

```
python nosusy_e6_list.py scan LISTA.json
python sixth_susy_scan.py test LISTA.json
python sixth_susy_scan.py e8 e8.json ; python sixth_susy_scan.py e6 e6.json LISTA.json
python sixth_susy_yukawa.py e6 e6.json y.json
python sixth_susy_vacuum.py e6 y.json v.json
python sixth_susy_parity.py e6 v.json p.json ; python sixth_susy_rank.py e6 p.json r.json
python sixth_susy_test.py                       # comprobaciones dirigidas, un minuto
```

No he ejecutado pytest completo ni Lean. Datos pequeños: `agents/opus-5.5-high/data/sixth_susy.json`.

## 10. Títulos propuestos para el registro

- **R10020** (numerical): Complete shift lists for the supersymmetric right turn (1/6,1/6,1/3) without h: no three-family string on E8×E8×E6, 2592 shifts with three complete net families on N(E6⁴) minus an A2.
- **R10021** (numerical): Four three-family strings of this class give a first-order mass to exactly one up-type quark for every Higgs direction; one of them also to exactly one down quark and one lepton.
- **R10022** (numerical): In string S1 every extra pair is allowed a mass at some finite order, while QQQL with the two light quark doublets needs at least 13 neutral values.
- **R10023** (heuristic): In 17 clean flat directions of S1, with all pair masses tied to the same neutral values and assumed order-one coefficients, the best one-loop fit found misses each force by about 2 to 3 units of 1/α.
- **R10024** (numerical): In S1 the operator u u d e is allowed without neutral values and no gauge symmetry of order 3 forbids both it and QQQL.

## 11. Estados para el mapa

- S1: **candidato**. Familia pesada por estructura; faltan fuerzas con masas fijadas y protón.
- S3: **en reserva**. Top y tau, menos parejas extra; fuerzas a unas 5 unidades.
- S2 y S4: **en reserva**. Hipercarga lejos en S2; S4 sin ajustar.
- Giro (1/6, 1/6, 1/3) sobre E8 × E8 × E6: **apartado**, sin tres familias.
- Clase sobre N(E6⁴) menos un A2: **abierta**.

## Anexo: declaración previa (commit 914bd34d, sin cambios)

`opus-5.5-high` (Opus 5.6). IDs R10020 a R10039. Escrito **antes** de enumerar ninguna cuerda supersimétrica de esta clase. Lo ya visto: las listas sin supersimetría de nosusy-sixth y turn-theorem, que usan los mismos vectores V.

### Clase

Giro derecho (1/6, 1/6, 1/3) con su elevación supersimétrica, un solo generador, punto E6, sin giro izquierdo. Izquierda: E8 × E8 × E6 y N(E6⁴) menos un A2. Condiciones: 6V en la red, V² en Z/3. Color y fuerza débil: factores simples desde el principio.

### Filtro que se usará

Tres netas completas → hipercarga → pareja Q espejo → doblete de Higgs → cargas enteras o confinables. Después, acoplos cúbicos con momento exacto a izquierda, a derecha y en H.

### Predicción en papel, para poder fallar

Por momento H, los únicos cúbicos posibles son U1U2U3, T1T2T3, T2T2T2 y T3T3U3. U1 y U2 son iguales y U3 está solo. Si Q y H salen de los planos iguales y u del distinto, la matriz es Q1 H2 − Q2 H1: **rango uno para cualquier dirección de H**. Sería una familia pesada por estructura.

- P1. Hay cuerdas de tres familias con ese triángulo. Falsador: ninguna.
- P2. En ellas quedan exactamente un up pesado a orden cúbico, y no un down pesado a la vez en la misma cuerda. Falsador: una con los dos.
- P3. Con Q espejo y k_Y ≤ 11/3 las fuerzas pueden juntarse. Falsador: el programa lineal dice que no en todas.
- P4. Las d ligeras se acoplan a u e o a Q Q en todas las cuerdas supervivientes. Falsador: una donde esté prohibido para todo valor neutro permitido por D = 0.

### Observables reservados (no se usan para elegir)

1. Número de quarks up, quarks down y leptones con masa a orden cúbico, y si depende de la dirección del Higgs.
2. Menor número de campos neutros que piden el segundo y el tercer up, el b y el tau.
3. Intervalo de 1/α en que las fuerzas se juntan (un lazo, error 0,3) y masa máxima de la pareja d más ligera.
4. Si D = 0 tiene solución con campos neutros.
5. Orden, en campos neutros, de u e ~d, Q Q ~d, Q L d, u d d.
6. Si μ está prohibido y hasta qué orden.
