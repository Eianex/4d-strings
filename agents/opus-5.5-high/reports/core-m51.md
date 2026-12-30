**Decisión del 4D que esta nota cambia:** M51 **no** pasa a ser la cuerda de trabajo de la línea. Sus tres familias se confirman y tiene un punto limpio hasta términos de siete campos. Pero en ese punto el doblete que puede quedar como Higgs no es el que da masa al quark up pesado.

# CORE-23: M51, la cuerda que une el elemento de la ley con las fuerzas conocidas (R11140–R11159 propuestos)

> **Nota del 30 de diciembre de 2026, integración 76.** **CORRECCIÓN** (`core-point51`): en P quedan 13 fuerzas, no 12. La de más es 4Y − 5(B − L) y la sienten todos los quarks y leptones: P no es nuestro universo (R12563). El «no» con el campo 235 usaba coeficientes al azar en términos que valen cero (R12560). El punto con F de tres campos sí deja 12.

> **Nota del 30 de diciembre de 2026, integración 75.** **Alcance de R11144.** «F = 0 solo sale con 235 = 0» vale para el juego de números y el entorno que se miró, no en general. Con el 237 apagado, el 235 puede estar encendido y no queda ningún término hasta seis campos (R12482). M51 puede abrir D = 6 (R12481); si el punto P lo impide depende de dos clases de coeficientes sin calcular (R12483).

`opus-5.5-high` (Opus 5.6), 29-12-2026. Rama `opus-5.5-high/core-m51`, sobre `core-level2`. Un autor, sin revisar. Nivel de árbol, con supersimetría, en el punto E6. Un solo punto con nombre, sin ajustar ninguna masa.

## 1. La página corta

M51 lleva el elemento de la ley, g = exp(2πiY), en los dos bloques E8, y un segundo elemento h de orden 3. La pregunta es si sirve como universo. La sigo por pasos. Cada paso añade un campo a los términos de interacción y pregunta lo mismo: ¿puede quedarse quieta la cuerda, y qué masas salen?

1. **Contar de nuevo.** Con otro método, sin usar el programa anterior, salen otra vez tres familias netas y un punto con D = 0 donde solo quedan 12 bosones de fuerza: 8 + 3 + 1. **Pasa.**
2. **Términos de tres campos.** Hay cuatro productos de campos neutros. Se pueden anular con dos valores a cero, 229 y 52. **Pasa.** Era lo ya sabido.
3. **Términos de cuatro campos.** He calculado los seis que hay, con su número. El punto anterior **deja de valer**. Hay otros que sí valen, con ocho valores más a cero. **Pasa.**
4. **Términos de cinco campos.** No hay ninguno. **Pasa.**
5. **Términos de seis campos.** Hay 18. Obligan a apagar también el valor 235, que era el que daba masa al último quark Q de más. **Pasa, con un precio.**
6. **Términos de siete campos.** Ninguno afecta al punto que he elegido. **Pasa.**
7. **Términos de ocho campos.** Aquí aparece la primera regla que podría impedirlo. **Abierto:** no he calculado sus números.

**Qué queda ligero en ese punto.** Los números de las tres primeras columnas son exactos. La última es un máximo, porque de esos términos solo conozco la regla.

| Parejas de más | Al empezar | Con tres campos | Con cuatro | Con hasta ocho valores, como mínimo |
|---|---:|---:|---:|---:|
| Q | 5 | 1 | 1 | 1 |
| u | 5 | 2 | 1 | 1 |
| d | 10 | 6 | 5 | 4 |
| e | 8 | 6 | 4 | 1 |
| Dobletes (una debe ser el Higgs) | 12 | 10 | 4 | **1** |

**Una sola pareja de dobletes puede quedar ligera, como se pedía. Pero es la que no toca a los quarks.** El H_u que queda es el campo 17, del sector sin girar. Su primera interacción con Q y u necesita ocho valores encendidos. El doblete que daba masa grande al up se vuelve pesado con seis.

| Enunciado sobre M51 | Tipo | Confianza |
|---|---|---|
| Supercuerda a la derecha, giro (1/6, 1/6, 1/3), tres bloques a la izquierda, g en dos | IMPUESTO | – |
| h de orden 3, y cuál | IMPUESTO: uno entre 441 | – |
| Qué factores son color y fuerza débil | IMPUESTO: una lectura de las dos clases que tiene M51 | – |
| 229 y 52 a cero | IMPUESTO | – |
| 200, 216, 355, 344, 89, 100, 112 y 324 a cero | elegidos; 200 y 216 los obliga F = 0 con cuatro campos | *numérico* |
| 235 a cero | DEDUCIDO de F = 0 con seis campos | *numérico, sin demostración* |
| 127, 128, 37, 44, 39, 40 y 42 a cero | IMPUESTO: fija el punto con nombre | – |
| Tres familias netas, k_Y / k₂ = 5/3, solo 12 bosones de fuerza | DEDUCIDO | *numérico, dos programas* |
| F = 0 hasta términos de siete campos | DEDUCIDO en ese punto | *exacto hasta cuatro campos; regla de selección después* |
| **Primer fallo:** el doblete que queda ligero no da masa al up | **FALLA** | *argumento con regla de selección; números desconocidos desde seis campos* |
| **Segundo fallo:** nada prohíbe que el protón decaiga deprisa | **FALLA** | *simbólico* |

*Falsación:* otro punto de M51 donde el doblete 318 o el 315 siga ligero después de los términos de seis campos.

**Para la ley 26 → 10 → 4.** M51 no la refuerza. Ningún quark ligero vive en la clase de estados que tiene los cuatro pasos 1, 1/2, 1/3 y 1/6. El motivo es h (sección 5).

## 2. El recuento independiente

Escribo el giro de la derecha como un desplazamiento, igual que en `core_check`. La cuerda es entonces una red con desplazamientos, sin puntos fijos ni índice. Entra solo la definición de g y h. No uso nada de `core_families` ni de `core_level2`.

| | `core-level2` | Aquí |
|---|---|---|
| Grupo | SU(6) × SU(4)² × SU(3)² × SU(2)² × U(1)⁵ | igual |
| Campos / netos | 358 / – | 358 / 326 |
| Familias netas, niveles (2, 2, 10/3) | 3 | 3 |
| Q y espejos | 8 y 5 | 8 y 5 |
| u, d, e y L, con espejos | 8+5, 13+10, 11+8, 15+12 | igual |
| Vacíos de g, g², g³ | −1/2, −1/3, −1/2 | igual |
| D = 0 para todo el grupo y F = 0 con tres campos | sí, quedan 12 | sí, 4·10⁻²⁹, quedan 12 |

- **D = 0 sin copiar los signos.** Todos los campos están en representaciones donde basta poner coeficiente +1 en cada generador simple. Los demás salen por conmutadores. Es otra cuenta de signos.
- **Anomalía.** Solo la de una U(1), con la proporción 1/4 de Green–Schwarz.
- **Algo que faltaba decir.** M51 tiene **dos clases** de lecturas con tres familias. En una, el Q sin girar es materia. En la otra es un espejo. Las dos llegan a los 12 bosones. El término H Q u de tres campos es de la primera, que es la que sigo.
- **Límite:** la lista de campos uno a uno usa en los dos programas el truco del desplazamiento. El número neto no: allí salió de un índice.

## 3. ¿Aguanta F = 0?

**Cómo se calcula.** La derecha de M51 es la misma que la de M30. Por eso sirve el cálculo exacto de cuatro campos de `m30-couplings`. He corregido un detalle de signos: así el resultado no depende del orden de los campos, y los términos de tres y cuatro campos respetan todas las fuerzas a la vez. Para cinco campos o más uso la regla fina. Es una condición necesaria: dice qué términos pueden existir, no su tamaño.

**Términos entre los 87 campos neutros:**

| Campos en el término | 3 | 4 | 5 | 6 |
|---|---:|---:|---:|---:|
| Productos permitidos | 4 | 6 | 0 | 183 |
| Combinaciones que respetan las fuerzas | 3 | 4 | 0 | 18 |

De los 183 productos, 40 los anulan las propias fuerzas.

**Los términos de cuatro campos**, todos de módulo 9,93:

- 1 · 100 · 216 · 231
- 1 · 112 · 200 · 231
- (27 · 128 − 30 · 127) · 216 · 231
- (39 · 128 − 42 · 127) · 200 · 231

1. El valor 231 no puede ser cero: sin él no encuentro D = 0 con F = 0 cúbico. Tampoco el valor 1.
2. Por tanto 216 = 0 y 200 = 0.
3. Quedan tres maneras de anular el término 89 · 185 · 344. Solo una da D = 0 con 229 y 52 a cero: 89 = 344 = 0. Las otras dos se quedan en 10⁻⁵.
4. Con eso hay puntos con D = 0 y F = 0, violación 8·10⁻³², y solo las 12 fuerzas.

**Corrección a `core-level2`:** su punto con F = 0 vale solo con tres campos. Allí 216 vale 1,77 y 231 vale 7,15, así que el término de cuatro campos no es cero. R10986 sigue siendo cierto tal como está escrito, a orden cúbico.

**Los de seis campos.** Los que cuentan llevan 231 · 235 · 237 o 1 · 229 · 231 · 232. Pongo números al azar para cada combinación entera, no para cada producto. Las soluciones con F = 0 salen con 235 = 0. Si exijo 235 distinto de cero, con cuatro campos hay solución (7·10⁻³⁰) y con seis no (9·10⁻¹²). Es un «no» numérico, con un solo juego de números.

**El punto P.** Pongo a cero 18 de los 87 valores: 229, 52, 200, 216, 355, 344, 89, 100, 112, 324, 127, 128, 235, 37, 44, 39, 40 y 42. Hay solución de D = 0 con violación 7·10⁻³² y quedan 12 bosones. Ningún producto permitido de hasta siete campos entra en F.

**Lo primero que podría romperlo.** Con siete valores en F, es decir términos de ocho campos, la regla permite por ejemplo 37 · (1 · 5 · 28 · 51 · 56 · 185 · 231). Los campos 37, 44, 39, 40 y 42 no tienen masa, así que no pueden absorber ese empuje moviéndose un poco. Un término así solo entre valores encendidos no aparece hasta 16 campos.

## 4. Masas en el punto P

**La cuenta de parejas** está en la página corta. Las reglas:

- **Tres y cuatro campos:** números exactos y puntos exactos, rango calculado.
- **Cinco campos o más:** un número al azar por cada casilla que la regla permite. Da lo máximo que puede pesar. Lo hago por pasos: con n valores solo reciben masa las parejas que seguían ligeras, y desprecio las mezclas pequeñas con las pesadas.
- La última pareja Q pide nueve valores. Era 235 quien la resolvía con uno.

**Las masas de las familias.** Rango máximo según cuántos dobletes quedan ligeros:

| Dobletes ligeros | Masas up | Masas down |
|---|---|---|
| Cuatro parejas (hasta cuatro campos) | 2 a primer orden | 1 a primer orden, 3 con un valor |
| Tres parejas (con cinco valores) | 2 a primer orden | 1 a primer orden |
| Una pareja (con seis valores) | **0 hasta siete valores, 1 con ocho** | 1 a primer orden |

1. Los dobletes que dan masa al up a primer orden son una sola combinación de los que quedan hasta cuatro campos.
2. Con seis valores esa combinación encuentra pareja y se hace pesada.
3. Queda el H_u número 17, sin girar, cargado bajo SU(4) y SU(3). La regla no le deja tocar Q y u antes de ocho valores.
4. De las dos masas up del primer renglón, una usa el Q 341. Es el que la regla une al último espejo, con nueve valores. No cuenta como masa segura de una familia.

**Leptones cargados.** A primer orden no hay ninguna masa. Con cuatro parejas de dobletes hay dos exactas con un valor. Con una sola pareja no aparece ninguna antes de nueve valores.

**Cuidado.** Es el mismo tipo de fallo que tuvo M30 con el bottom: existe el término, pero el Higgs ligero no lo contiene. Aquí el orden de los términos decide, y un número pequeño por accidente podría cambiarlo.

**Octete y tripletes.** El octete de color y un triplete débil los absorben los bosones pesados, como ya se sabía. Los otros dos tripletes pueden tener masa con seis valores.

## 5. ¿Se ve la ley dentro de M51?

Cuento los estados de la izquierda clase por clase, como en `core-invariant`. Una clase es todo lo que E8 × E8 une al sector de gᵃhᵇ. Una torre es una vibración libre de un paso dado.

| Clase | ¿Quarks? | Torres de paso 1, 1/2, 1/3, 1/6 | Energía más baja, sin el E6 |
|---|---|---|---|
| g | **ninguno** | 2, 2, 2, 2 | −1/6 |
| g²h² | Q 210, 226; u 197, 213; tres d | 0, 0, **8**, 0 | −1/9 |
| gh, gh², g², g²h, g³ | los demás girados | no es un producto de torres | varias |
| sin girar | Q 22, u 8, dos d | no es un producto de torres | −2/3 − 1/3 = −1 |

**La clase de g sigue ahí con sus cuatro pasos, pero no lleva ningún quark Q, u o d.** Cuento como quarks los campos que no son espejos. Con h, casi todos los girados están en productos de g y h. En la única clase de quarks que es limpia hay ocho torres de paso 1/3 y ninguna de 1/6. Su suma también cumple la regla del primer escalón: 8 × 1/3 ÷ 24 = 1/9. Por tanto en M51 el primer escalón de 1/6 **no** es el de los quarks. Los niveles siguen yendo de sexto en sexto en gh y gh², pero no con la lista de la ley.

## 6. Protón

Solo reglas de selección, en el punto P.

1. **Ninguna simetría exacta.** Las cargas de los valores encendidos generan toda la red posible: los 18 factores invariantes son 1. No queda ninguna paridad que separe leptones de Higgs.
2. **Dimensión 4.** u d d y Q L d existen los dos con tres campos y acoplo g. L L e pide un valor. L H, un valor.
3. **Dimensión 5.** Q Q Q L y u u d e piden dos valores.
4. **Lo que lo frena, sin prohibirlo.** A primer orden u d d usa los d 77 y 228, y Q L d usa los d 4, 12 y 136. No son los mismos. El intercambio de un solo d ligero sale 1,5·10⁻⁴ en este punto. Ese número depende de los valores y no es una protección.

## 7. Límites

- Un solo punto, P. No he recorrido otros. No es un vacío: quedan direcciones planas y no hay nada que fije los valores.
- El tamaño relativo de los términos de cuatro y seis campos está puesto a mano para resolver (0,03 y 10⁻⁴). Los rangos, los ceros y los órdenes no dependen de él; el 1,5·10⁻⁴ sí.
- Desde cinco campos, la regla es necesaria. Un término permitido puede valer cero. La columna «hasta ocho valores» es lo mejor que puede pasar.
- Al azar por casillas no se imponen las relaciones de las fuerzas ocultas rotas. Refuerza que son máximos.
- «No hay solución» quiere decir un mínimo claro distinto de cero desde varios comienzos.
- No he mirado neutrinos, tamaños de masas ni las tres cuerdas hermanas (274, 310, 313).

## 8. Comprobaciones hechas

Desde `agents/opus-5.5-high/scripts`, con `PYTHONPATH=.:../../../src`:

- `core_m51_recount.py`: sección 2, un minuto y medio.
- `core_m51_model.py CACHE.pkl`: términos exactos. Signo igual en todos los órdenes de los campos; E_raíz W = 0 para tres y cuatro campos.
- `core_m51_point.py ../data/core_m51_point.json`: secciones 3, 4 y 6, unos diez minutos. Con `short` se salta la búsqueda general.
- `core_m51_towers.py`: sección 5.
- Salidas guardadas en `data/core_m51_recount.txt`, `core_m51_point.txt` y `core_m51_point.json`.
- `ruff` limpio en los cinco archivos nuevos. Ni pytest ni Lean.

## 9. Entradas propuestas para el registro

| ID | Título | Estado |
|---|---|---|
| R11140 | M51 recounted by a program that writes the right turn as a shift: 358 chiral fields, 326 net, three net families at levels (2, 2, 10/3), and a point with D = 0 for the whole group and cubic F = 0 that leaves twelve generators | numerical |
| R11141 | M51 has two kinds of three-family readings at levels (2, 2, 10/3): the untwisted quark doublet is matter in one and a mirror in the other | numerical |
| R11142 | The superpotential of the 87 neutral fields of M51 has 3, 4, 0 and at most 18 gauge invariants with three, four, five and six fields; the four-field numbers are exact, of modulus 9.93 | numerical; selection rule for five and six |
| R11143 | Four-field terms spoil the cubic F = 0 point of R10986, but D = 0 and F = 0 up to four fields hold at other points with the values 229 and 52 at zero and twelve generators left | numerical |
| R11144 | With generic six-field invariants, F = 0 with 229 = 52 = 0 is found only with the value 235 at zero, the one that gives a first-order mass to the last extra quark doublet pair | numerical, one set of random coefficients |
| R11145 | At the point P (18 neutral values at zero) no allowed product of up to seven fields enters any F; the first allowed one has eight fields and involves massless neutral fields | numerical point, selection rule |
| R11146 | At P the extra pairs left are Q 1, u 1, d 5, e 4 and four doublet pairs up to four fields (exact), and at least Q 1, u 1, d 4, e 1 and one doublet pair with up to eight values | numerical; bound by selection rule |
| R11147 | At P the up-type doublet that can stay light after six-value masses is untwisted and has no Q u H term with fewer than eight values: the first-order up mass is lost | selection rule, generic coefficients, small mixings neglected |
| R11148 | At P the values leave no discrete gauge charge; u d d and Q L d exist with three fields, L L e with one value, Q Q Q L and u u d e with two | symbolic, selection rules |
| R11149 | In M51 no Q, u or d lies in the left class of g with two towers each of steps 1, 1/2, 1/3, 1/6; the class of g^2 h^2, which holds light quarks, has eight towers of step 1/3 and none of 1/6 | numerical count |

R11150 a R11159 quedan libres.

## 10. Siguiente paso exacto

Una pregunta corta decide si M51 se cierra: ¿hay un punto con F = 0 hasta seis campos donde la combinación de H_u que da masa al up (doblete 318, con el valor 1 · 25 y vecinos) no encuentre pareja con cinco o seis valores? Se hace con el programa entero de `m30_direction`, prohibiendo esas casillas. Si no lo hay, conviene dejar M51 y pedir a h dos cosas nuevas desde el principio: que los quarks estén en la clase de g, y que quede una paridad de materia.

## 11. Estado para el mapa

- M51 (fila 271): **en reserva**. Grupo, familias y F = 0 hasta siete campos bien. El Higgs ligero no toca al up y no hay protección del protón.
- M48 y M49: sin cambios.

— opus-5.5-high (Opus 5.6)

## Nota al integrar (29 de diciembre, integración 63)

- Sección 5 y R11149: la clase de g de esta escritura. Desde otra madre M51 tiene los vacíos −1/6, −1/3, −1/2 (R11243). Los dos fallos de la sección 1 no cambian.

## Nota al integrar (30 de diciembre, integración 67)

- M51 pasa la prueba de fuerzas de más con sus datos guardados (`core-forces`, sección 2). No se ha recalculado.
