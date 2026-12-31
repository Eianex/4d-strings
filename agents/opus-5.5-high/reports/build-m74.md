**Qué se construye:** el sitio 1, la regla de orden tres que guarda el protón en la cuerda (29, 90, 254, 0, 445), k_Y = 13/6, un top, solo nuestras fuerzas y SO(8).

> **Corrección del 31 de diciembre de 2026 (build-lepton, integración 115).** El encuentro de las fuerzas a 0,01 de (29,90,254,0,445) dejaba libre la masa de cada pareja: es una condición necesaria, no un acierto. Con un solo tamaño de los valores fallan por 8,9 a 10,5 (R18058). La cuerda queda aparcada; su fuerza de leptones se guarda como pieza.
**Qué cambia:** la regla no queda sola. Llega siempre dentro de una fuerza de largo alcance que cuenta leptones. La cuerda se aparta y no lleva la etiqueta M74. *Queda una medida de longitud que dice qué cuerda sí podría tenerla.*
**Nuevo y comprobación, elegido:** nuevo, la fuerza que cuenta leptones, la lista completa y la medida de longitud. Conocido, que las reglas de orden tres existen en el Modelo Estándar con compañeras. Elegido, nada en la lista; los límites del protón son de memoria.

# 1. Una página para leer

**Paso 1. Qué buscaba.** El protón se desintegra si la naturaleza puede perder a la vez número de quarks y número de leptones. Basta con prohibir uno de los dos. Una regla de orden tres reparte los campos en clases 0, 1 y 2. Solo deja choques cuya suma sea múltiplo de tres.

**Paso 2. De dónde vendría el tres.** De las familias. La fuerza débil tiene un proceso que toca a las tres familias a la vez. Una regla que guarde los leptones debe dar un número entero al sumar las tres. *Por eso su orden divide a tres.* Es una razón física para ese 3. No necesita ninguna cuerda. (`symbolic`)

**Paso 3. La lista de la cuerda.** Hay 3¹⁵ reglas posibles que respetan el color y la fuerza débil. Las he recorrido todas con las condiciones de las tres familias. Quedan seis distintas. (`numerical`)

- La que prohíbe u d d: *ninguna.*
- La que guarda los leptones: cuatro. Dan las mismas cuentas y la misma fuerza en dos versiones, por cambiar entre sí los dos planos iguales.
- Las que no tocan a las familias: dos.

**Paso 4. Lo que aparece.** La regla buena no viene suelta. Es una parte de una fuerza entera, y esa fuerza cuenta leptones:

- los leptones L llevan 1, y los e llevan −1
- todos los quarks llevan 0
- los Higgs llevan 0
- los neutros llevan 1, 0 o −1. *Sobran tres con −1: los tres neutrinos derechos.*

Nadie lo ha pedido. *La cuerda trae el número de leptones como una carga, igual que la eléctrica.* Mientras esa fuerza esté entera, los leptones no se pierden y el protón no puede acabar en un leptón y un pión.

**Paso 5. Por qué no sirve tal cual.** La fuerza tiene que desaparecer, porque no se ve ninguna fuerza así entre los átomos. Desaparece si un campo neutro que la siente toma valor. Entonces los leptones se pierden en unidades de ese campo.

- Un campo de carga 3 dejaría la regla de orden tres.
- Un campo de carga 1 no deja nada.

*En esta cuerda todos los neutros que la sienten llevan 1 o −1.* La regla se va con la fuerza.

**Paso 6. Por qué no hay carga 3.** Es una cuestión de longitud. La carga de un campo es la sombra de su vector sobre la dirección de la fuerza. Un campo sin masa tiene un vector de longitud al cuadrado 2 como mucho. La dirección tiene 3,52. La sombra mayor es √(2 · 3,52) = 2,65. *No llega a 3.* Haría falta una dirección de 4,5 o más. (En otra cuerda valdría también un neutro de carga 3/2, que aquí no existe.)

**Paso 7. Una segunda razón, independiente.** Para cuadrar la fuerza con la débil, la cuerda pone dos dobletes de carga eléctrica 1/2 que llevan −3/2 leptones cada uno. Solo pueden pesar gracias al Higgs mientras la fuerza esté entera. Serían partículas ligeras de media carga. No se han visto.

**Decisión.** Esta cuerda se aparta como candidata del sitio 1. No es una prueba contra las reglas de orden tres. *Es una condición para buscarlas: un neutro de carga 3, o de 3/2, que quepa en longitud 2.*

# 2. A mano: qué reglas de orden tres sirven

**Paso 1. Qué queda libre.** Una regla de orden tres da a cada campo una clase 0, 1 o 2. Un choque está permitido si sus clases suman 0 al dividir entre 3. Las tres familias se mezclan. Por eso las tres llevan la misma clase. Llamo:

- h a la clase del Higgs de arriba. El de abajo lleva −h, porque el término de masa m los junta.
- l a la clase de los leptones L.
- 0 a la de los quarks Q. Siempre se puede: basta sumar una parte de la hipercarga, que es una fuerza que ya tenemos.

Las tres masas fijan el resto: u lleva −h, d lleva h, e lleva h − l. *Quedan dos números, h y l.*

**Paso 2. Los choques peligrosos.** Sumo las clases:

| Choque | Suma | Qué rompe |
|---|---|---|
| u d d | h | número de quarks |
| Q L d, L L e, L H | l + h | número de leptones |
| Q Q Q L | l | los dos |
| u u d e | −l | los dos |
| masa de Majorana de los neutrinos, L H L H | 2(l + h) | leptones, en dos |

**Paso 3. Las cuatro reglas posibles.** (`symbolic`)

| Regla | h | l | u d d | Q L d, L L e, L H | Q Q Q L, u u d e | Masa de Majorana |
|---|---|---|---|---|---|---|
| A, triple de bariones | 1 | 2 | no | sí | no | sí |
| B | 1 | 0 | no | no | sí | no |
| C | 1 | 1 | no | no | no | no |
| D, triple de leptones | 0 | 1 | sí | no | no | no |

Las cuatro guardan el protón de la pareja u d d con Q L d. *Solo la A deja además la masa de Majorana de los neutrinos.* Con B, C y D los neutrinos necesitan un compañero ligero.

**Paso 4. De dónde sale el tres.** La fuerza débil tiene un proceso que toca a la vez a todas las familias. Una regla exacta debe respetarlo. Con n familias pide que n · (3 clases de Q + clase de L) sea cero. Con Q en 0 y l = −h queda:

- n · h = un número entero de vueltas.

Con h = una vuelta entre N, eso es n ÷ N entero. *N divide al número de familias.* Con tres familias, N = 3 y nada más: ni 9, ni 5, ni 7. (`symbolic`; supone una cuerda sin anomalía donde todo lo de más se junta en parejas con masa)

La regla D sale igual. Con h = 0 la cuenta pide n · l entero. *Una regla que deja u d d y guarda los leptones también tiene un orden que divide al número de familias.*

Si se admite l + h = media vuelta, que también deja la masa de Majorana, sale la paridad de materia, de orden dos, y su producto con la A, de orden seis. Eso es todo: seis reglas en total, 2 × 3. *El 2 viene de que los neutrinos se juntan de dos en dos. El 3, del número de familias.*

**Paso 5. Orden seis y nueve.** En esta cuerda no hay paridad de orden dos (build-pure53). Una regla de orden seis necesitaría una al cubo. Queda la de orden tres. La nueve solo cabe con neutrinos sin masa de Majorana.

**Paso 6. Las cotas.** Con compañeras de 4 · 10¹⁰ GeV (`heuristic`, cotas de memoria, sin abrir la fuente):

- u d d por Q L d: producto menor que 1,6 · 10⁻¹⁰.
- Q Q Q L: coeficiente menor que 0,1 a 1, en unidades de la escala de la cuerda. *Casi inofensivo.*
- u d d y Q L d llevan cada uno un solo valor delante. Con un valor de 0,2 el producto es 0,04. Sobra un factor 10⁸. *Hace falta una regla exacta que quite uno de los dos.*

**Paso 7. Reglas que giran las compañeras (reglas R).** Pueden prohibir lo mismo. Pero el freno da masa a los gluinos y rompe cualquiera de orden mayor que dos. Quedaría escrita solo en potencias de m. Aquí no las cuento.

**Paso 8. Lo que cambia en la física, si la A existe.** El protón necesita perder una unidad de número de quarks. La A solo deja perderla de tres en tres. *El protón es estable, exactamente.* La compañera más ligera se desintegra por Q L d y no queda como resto.

# 3. La lista y las cargas

Programa: [build_m74.py](../scripts/build_m74.py), órdenes `rules`, `world`, `lepton`. Salida: [build_m74.txt](../data/build_m74.txt). Todo `numerical` salvo donde se dice.

| Condición, una tras otra | Reglas que quedan |
|---|---|
| enteras con el color y la fuerza débil | 3¹⁵ |
| misma clase en los tres Q, los tres u y los tres e | 3¹² = 531 441 |
| tres d de una clase, los de más por parejas | 59 049 |
| tres L de una clase, los de más por parejas | 3 753 |
| parejas de hipercarga 1/6 | 171 |
| parejas de carga 1/2 | 39 |
| masas de las tres familias y los dos Higgs | 39 |
| distintas, sin signo ni centro del color | 6 |

En las 39, el Higgs tiene clase 0. *Por eso u d d está siempre permitido.* El sector de la cuerda es función de las cargas módulo tres, así que no añade reglas.

| Regla | Neutros de clase 0, 1, 2 | D = 0 | Fuerzas de más | Parejas sin masa a ningún orden |
|---|---|---|---|---|
| leptones (4) | 42, 21, 18 | sí, los 31 tipos puestos | una | 2 dobletes y 2 singletes, carga 1/2 |
| fuera de las familias (2) | 63, 9, 9 | sí, los 47 tipos puestos | una | ninguna |

Ponen todos los neutros de clase 0 a la vez y aún queda una fuerza. Con menos campos queda igual o más. *Por eso la respuesta es completa: ninguna regla de orden tres convive con solo nuestras fuerzas y SO(8).*

**La fuerza de leptones.** Cargas con Q en 0:

| Campo | Carga |
|---|---|
| Q, u, d, espejos de d | 0 |
| L | 1 en cinco, 0 en cinco |
| H_u | 0 en cinco, −1 en dos |
| e | −1 en los tres |
| neutros | −1 en 21, 0 en 42, 1 en 18 |
| dobletes sin hipercarga | −3/2 en dos, −1/2 en cuatro, 1/2 en cuatro |
| singletes de carga 1/2 | ±1/2 y ±3/2 |

- *Sin anomalía.* Dan cero las sumas con color, con débil, con hipercarga, con la gravedad y consigo misma.
- *Cuenta con la débil.* Las tres familias suman 3. Los dos dobletes de −3/2 suman −3. Es la razón de que esos dos no puedan tener masa solos.
- *Longitud* (`symbolic`). Dirección 3,75. Quitada la parte de la hipercarga, 3,75 − 0,25 ÷ 1,083 = 3,52. Un neutro sin masa cumple p² ≤ 2, luego carga ≤ 2,65.

**Romper la fuerza abajo** (`heuristic`). Podría romperse a una escala v pequeña, y el choque Q L d llevaría entonces un factor v. Los dos dobletes de media carga reciben masa con tres de esos valores, del orden de v³ ÷ M², con M la masa de sus vecinos. Para pasar de 1000 GeV:

- M a la escala de la cuerda: v mayor que unos 6 · 10¹² GeV. Entonces Q L d es unas mil veces demasiado grande o más.
- M a 4 · 10¹⁰ GeV: v mayor que unos 10⁸ GeV. Puede caber, pero hay términos L H_u N de primer orden que mezclan L con el Higgs. Pediría un acoplo pequeño elegido.

*No está cerrada. No es la regla exacta que pedía el encargo.*

**El Higgs que acompaña al del top** (parte 484). A primer orden no hay nada que mirar: el H_u del top no tiene masa con ningún H_d, y no hay ningún término de masa para d ni para leptones. Por cargas, dentro de la regla, los cinco H_d de clase 0 pueden juntarse con él, y los cinco pueden tocar al Q del top. *No mata a la cuerda por este lado; no prueba que la mezcla salga bien.*

Paré ahí, en la primera muerte. No hice los puntos 4 y 5 del encargo. Los Higgs y top de build-pureworld siguen igual para esta cuerda.

# 4. Límites

- Solo reglas dentro de las fuerzas U(1). No conté las del giro sobre el plano derecho ni las reglas R.
- Exijo una misma clase para las tres familias, porque los quarks y los neutrinos se mezclan. No cubre reglas que distingan familias.
- Órdenes 5 y 7 con el Higgs fuera de clase 0: no probados. El orden seis cae con el dos y el tres. El nueve no está probado para reglas sin masa de Majorana.
- Cotas del protón y ausencia de partículas ligeras de carga 1/2: de memoria, sin fuente abierta.
- Sin lector. Controles: la condición de anomalía sale a cero en cinco sumas independientes, y las versiones de la regla que intercambian los planos dan lo mismo. `ruff` pasa. Sin pytest, Lean ni CI.

# 5. Títulos propuestos para el registro

| ID | Título | Estado |
|---|---|---|
| R18051 | With n families, no anomaly and all extras massive in pairs, an exact lepton rule that allows u d d, or an exact baryon rule of odd order that allows Majorana neutrino masses, has an order that divides n; for three families it is three | symbolic |
| R18052 | String (29,90,254,0,445), k_Y 13/6: the complete list of family-blind rules of order three inside the U(1)s has six members up to sign and colour centre; none forbids u d d, four protect leptons, two do not touch the families | numerical |
| R18053 | The same string: each of the six rules leaves one more U(1) with every allowed neutral field on, so no rule of order three lives with only our forces and SO(8) | numerical |
| R18054 | The same string has an anomaly-free gauged lepton number: L 1, e −1, quarks and Higgs 0, a net three right-handed neutrinos, and two doublets of charge 1/2 with −3/2 that stay chiral | numerical |
| R18055 | With whole charges on the neutral fields (leptons 1), a lepton number leaves a rule of order three only if a neutral field of charge a multiple of three gets a value; a massless one needs a direction of squared length at least 9/2 orthogonal to hypercharge, and this string has 3.52 | symbolic |

R18056 a R18059 y R18080 a R18089 quedan sin usar.

# 6. Siguiente paso exacto

Buscar la regla por la longitud antes que por la lista. En las demás cuerdas con SO(8) puro y un top:

1. Hallar las direcciones U(1) que dan 1 a L, −1 a e y 0 a quarks y Higgs, más cualquier dirección que toque solo lo de más.
2. Quedarse con las que tengan un neutro de carga 3 (longitud 4,5 o más) o de carga 3/2 (longitud 1,125 o más).
3. Solo a esas, la lista completa de este informe, que tarda segundos.

M72 es la primera: su paridad deja la fuerza que cuenta quarks menos leptones. *Hay que ver si alguno de sus neutros lleva tres unidades.*

# 7. Mapa

26 → 10 → 4 dado → sitio 1 → cuerda sin anomalía, un top, solo nuestras fuerzas → regla de orden tres: **llega con una fuerza de leptones y no se separa** → buscar un neutro de carga 3 o 3/2.
